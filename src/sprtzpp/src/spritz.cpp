// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Spritz Gaussian puff/plume model.  The numerical recipe follows
// ``sprtz.models.spritz`` step by step (same expressions, same summation
// order) so the C++ and Python products agree to floating-point rounding.
//
// Parallel layout:
//   * receptor-loop mode: receptors are partitioned across MPI ranks and each
//     rank evaluates its receptors with OpenMP threads;
//   * gridded puff ensemble: puffs are generated once per output time, grid
//     rows are partitioned across MPI ranks and every cell is evaluated by an
//     OpenMP thread or a CUDA thread that sums puffs in Python order.  Only
//     rank 0 writes the NetCDF/CSV product.
#include "sprtzpp/spritz.hpp"
#include "sprtzpp/profile.hpp"

#include <algorithm>
#include <cstring>
#include <future>
#include <cmath>
#include <numeric>
#include <sstream>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/physics.hpp"

namespace sprtzpp::spritz {

namespace {
std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}
std::string strip(const std::string& s) {
  auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  auto e = s.find_last_not_of(" \t\r\n");
  return s.substr(b, e - b + 1);
}
}  // namespace

bool py_bool(const Json* v, bool fallback) {
  if (v == nullptr) return fallback;
  switch (v->type()) {
    case Json::Type::Null: return false;
    case Json::Type::Bool: return v->as_bool();
    case Json::Type::Int:
    case Json::Type::Double: return v->as_double() != 0.0;
    case Json::Type::String: return !v->str().empty();
    case Json::Type::Array: return !v->as_array().empty();
    case Json::Type::Object: return !v->as_object().empty();
  }
  return fallback;
}

bool truthy(const Json* v) {
  if (v == nullptr || v->is_null()) return false;
  if (v->is_bool()) return v->as_bool();
  std::string s = lower(strip(v->as_string()));
  return s == "1" || s == "true" || s == "yes" || s == "y" || s == "on";
}

// ----------------------------------------------------------------- terrain
double np_interp(double x, const std::vector<double>& xp, const std::vector<double>& fp) {
  const std::size_t n = xp.size();
  if (n == 1) return fp[0];
  if (x <= xp[0]) return fp[0];
  if (x >= xp[n - 1]) return fp[n - 1];
  std::size_t j = static_cast<std::size_t>(std::upper_bound(xp.begin(), xp.end(), x) - xp.begin()) - 1;
  if (x == xp[j]) return fp[j];
  double slope = (fp[j + 1] - fp[j]) / (xp[j + 1] - xp[j]);
  return slope * (x - xp[j]) + fp[j];
}

namespace {
// _interp_axis over the last axis of a (rows, n_source) array.
std::vector<double> interp_axis(const std::vector<double>& source_axis, const std::vector<double>& target, const std::vector<double>& values,
                                std::size_t rows, bool nearest) {
  const std::size_t ns = source_axis.size();
  std::vector<std::size_t> order(ns);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return source_axis[a] < source_axis[b]; });
  std::vector<double> src(ns);
  for (std::size_t i = 0; i < ns; ++i) src[i] = source_axis[order[i]];
  if (values.size() != rows * ns) throw DataFormatError("terrain axes must be one-dimensional, unique, and match terrain shape");
  for (std::size_t i = 1; i < ns; ++i)
    if (!(src[i] - src[i - 1] > 0.0)) throw DataFormatError("terrain axes must be one-dimensional, unique, and match terrain shape");
  if (target.front() < src.front() || target.back() > src.back())
    throw DataFormatError("terrain grid does not cover the Spritz dispersion grid");
  std::vector<double> out(rows * target.size());
  std::vector<std::size_t> pick(target.size());
  if (nearest) {
    for (std::size_t t = 0; t < target.size(); ++t) {
      std::size_t idx = static_cast<std::size_t>(std::lower_bound(src.begin(), src.end(), target[t]) - src.begin());
      idx = std::min(idx, ns - 1);
      std::size_t prev = idx == 0 ? 0 : idx - 1;
      pick[t] = std::fabs(target[t] - src[prev]) <= std::fabs(target[t] - src[idx]) ? prev : idx;
    }
  }
  std::vector<double> row(ns);
  for (std::size_t r = 0; r < rows; ++r) {
    for (std::size_t i = 0; i < ns; ++i) row[i] = values[r * ns + order[i]];
    for (std::size_t t = 0; t < target.size(); ++t)
      out[r * target.size() + t] = nearest ? row[pick[t]] : np_interp(target[t], src, row);
  }
  return out;
}

std::vector<double> transpose(const std::vector<double>& a, std::size_t rows, std::size_t cols) {
  std::vector<double> out(a.size());
  for (std::size_t r = 0; r < rows; ++r)
    for (std::size_t c = 0; c < cols; ++c) out[c * rows + r] = a[r * cols + c];
  return out;
}

// _interp_terrain_2d: values (ny_s, nx_s) -> (ny_t, nx_t)
std::vector<double> interp_terrain_2d(const std::vector<double>& values, const std::vector<double>& sx, const std::vector<double>& sy,
                                      const std::vector<double>& tx, const std::vector<double>& ty, bool nearest) {
  auto xv = interp_axis(sx, tx, values, sy.size(), nearest);  // (ny_s, nx_t)
  auto t = transpose(xv, sy.size(), tx.size());                // (nx_t, ny_s)
  auto yv = interp_axis(sy, ty, t, tx.size(), nearest);        // (nx_t, ny_t)
  return transpose(yv, tx.size(), ty.size());                  // (ny_t, nx_t)
}

std::string find_var_ci(const NcFile& f, std::initializer_list<const char*> names) {
  auto vars = f.var_names();
  for (const char* n : names)
    for (const auto& v : vars)
      if (lower(v) == lower(n)) return v;
  return "";
}

bool parse_grid_id(const std::string& id, long& iy, long& ix) {
  if (id.empty() || id[0] != 'G') return false;
  std::vector<std::string> parts;
  std::string cur;
  for (std::size_t i = 1; i < id.size(); ++i) {
    if (id[i] == '_') parts.push_back(cur), cur.clear();
    else cur += id[i];
  }
  parts.push_back(cur);
  auto to_long = [](const std::string& s, long& out) {
    if (s.empty()) return false;
    char* end = nullptr;
    out = std::strtol(s.c_str(), &end, 10);
    return end && *end == '\0';
  };
  if (parts.size() == 2) return to_long(parts[0], iy) && to_long(parts[1], ix);
  if (parts.size() < 3) return false;
  return to_long(parts[1], iy) && to_long(parts[2], ix);
}
}  // namespace

TerrainFields terrain_fields_for_grid(const std::optional<std::string>& path, const SuiteConfig& config) {
  TerrainFields out;
  if (!path) return out;
  NcFile f = NcFile::open(*path);
  std::string dem = find_var_ci(f, {"surface_altitude", "elevation_m", "dem_elevation_m", "terrain_m", "terrain"});
  if (dem.empty()) throw DataFormatError("terrain input lacks a DEM/surface altitude variable: " + *path);
  auto shape = f.var_shape(dem);
  if (shape.size() != 2) throw DataFormatError("terrain DEM variable must be two-dimensional");
  auto dims = f.var_dims(dem);
  std::string ydim = dims[0], xdim = dims[1];
  auto axis = [&](const std::string& name, std::size_t n) {
    if (f.has_var(name)) return f.get_double(name);
    std::vector<double> a(n);
    for (std::size_t i = 0; i < n; ++i) a[i] = static_cast<double>(i);
    return a;
  };
  auto sx = axis(xdim, shape[1]);
  auto sy = axis(ydim, shape[0]);
  auto gx = config.grid.x(), gy = config.grid.y();
  out.terrain_m = interp_terrain_2d(f.get_double(dem), sx, sy, gx, gy, false);
  std::string lc = find_var_ci(f, {"land_cover", "landuse_class", "landuse", "land_use"});
  if (!lc.empty() && f.var_shape(lc) == shape) out.land_cover = interp_terrain_2d(f.get_double(lc), sx, sy, gx, gy, true);
  return out;
}

void terrain_row_fields_for_receptor(const TerrainFields& t, const SuiteConfig& config, const std::string& id, ConcRow& row) {
  if (t.empty()) return;
  long iy = 0, ix = 0;
  if (!parse_grid_id(id, iy, ix)) return;
  long ny = static_cast<long>(config.grid.ny), nx = static_cast<long>(config.grid.nx);
  if (iy < -ny || iy >= ny || ix < -nx || ix >= nx) return;
  if (iy < 0) iy += ny;
  if (ix < 0) ix += nx;
  std::size_t k = static_cast<std::size_t>(iy * nx + ix);
  if (t.terrain_m) row.terrain_m = (*t.terrain_m)[k];
  if (t.land_cover) row.land_cover = (*t.land_cover)[k];
}

double source_ground_altitude_m(const Source& src, const TerrainFields& t, const SuiteConfig& config) {
  double ground = 0.0;
  if (t.terrain_m) {
    auto v = interp_terrain_2d(*t.terrain_m, config.grid.x(), config.grid.y(), {src.x}, {src.y}, false);
    ground = v[0];
  }
  return ground + src.z;
}

double source_release_height_agl_m(const Source& src) { return src.height_agl_m ? *src.height_agl_m : 0.0; }

// -------------------------------------------------------------- wind sampler
namespace {
std::vector<double> axis_values(const std::optional<std::vector<double>>& values, std::size_t size, double spacing) {
  if (values && values->size() == size) return *values;
  std::vector<double> a(size);
  for (std::size_t i = 0; i < size; ++i) a[i] = static_cast<double>(i) * spacing;
  return a;
}

void to4d(const Field& f, std::size_t& nt, std::size_t& nz, std::size_t& ny, std::size_t& nx) {
  if (f.ndim() == 2) nt = 1, nz = 1, ny = f.shape[0], nx = f.shape[1];
  else if (f.ndim() == 3) nt = f.shape[0], nz = 1, ny = f.shape[1], nx = f.shape[2];
  else if (f.ndim() == 4) nt = f.shape[0], nz = f.shape[1], ny = f.shape[2], nx = f.shape[3];
  else throw DataFormatError("meteorology u/v fields must be y,x; time,y,x; or time,z,y,x");
}

struct Bracket {
  std::size_t lower, upper;
  double weight;
};

Bracket bracket(const std::vector<double>& axis, double value) {
  const std::size_t n = axis.size();
  if (n == 1) return {0, 0, 0.0};
  bool increasing = axis[n - 1] >= axis[0];
  auto work = [&](std::size_t i) { return increasing ? axis[i] : axis[n - 1 - i]; };
  double lo = work(0), hi = work(n - 1);
  double clipped = std::isnan(value) ? value : std::min(std::max(value, lo), hi);
  // searchsorted(side="right")
  std::size_t first = 0, count = n;
  while (count > 0) {
    std::size_t step = count / 2, it = first + step;
    if (!(clipped < work(it))) first = it + 1, count -= step + 1;
    else count = step;
  }
  std::size_t upper = std::min(std::max<std::size_t>(first, 1), n - 1);
  std::size_t lower = upper - 1;
  double span = std::max(work(upper) - work(lower), 1.0e-12);
  double weight = (clipped - work(lower)) / span;
  if (!increasing) {
    std::size_t nl = n - 1 - upper, nu = n - 1 - lower;
    lower = nl;
    upper = nu;
  }
  return {lower, upper, weight};
}
}  // namespace

WindSampler::WindSampler(const Meteo& meteo, double grid_dx, double grid_dy) {
  if (meteo.u.shape != meteo.v.shape) throw DataFormatError("meteorology u/v shape mismatch");
  to4d(meteo.u, nt_, nz_, ny_, nx_);
  u_ = meteo.u.data;
  v_ = meteo.v.data;
  x_axis_ = axis_values(meteo.x, nx_, grid_dx);
  y_axis_ = axis_values(meteo.y, ny_, grid_dy);
  z_axis_ = axis_values(meteo.z, nz_, 1.0);
  // _augment_with_diagnostic_10m: add U10M/V10M as the lowest level.
  if (meteo.u10m && meteo.v10m && !z_axis_.empty() && num::nanmin(z_axis_) > 10.0 + 1.0e-6) {
    auto surface = [&](const Field& f, const char* name) {
      std::vector<double> out;
      std::size_t fnt;
      if (f.ndim() == 2) fnt = 1;
      else if (f.ndim() == 3) fnt = f.shape[0];
      else throw DataFormatError(std::string("meteorology ") + name + " must be shaped as y,x or time,y,x");
      std::size_t fy = f.shape[f.ndim() - 2], fx = f.shape[f.ndim() - 1];
      if (fy != ny_ || fx != nx_ || (fnt != nt_ && fnt != 1))
        throw DataFormatError(std::string("meteorology ") + name + " shape does not match time/y/x shape");
      for (std::size_t t = 0; t < nt_; ++t)
        out.insert(out.end(), f.data.begin() + static_cast<long>((fnt == 1 ? 0 : t) * ny_ * nx_),
                   f.data.begin() + static_cast<long>(((fnt == 1 ? 0 : t) + 1) * ny_ * nx_));
      return out;
    };
    auto u10 = surface(*meteo.u10m, "u10m"), v10 = surface(*meteo.v10m, "v10m");
    std::vector<double> z_aug = {10.0};
    z_aug.insert(z_aug.end(), z_axis_.begin(), z_axis_.end());
    std::vector<std::size_t> order(z_aug.size());
    std::iota(order.begin(), order.end(), 0);
    std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return z_aug[a] < z_aug[b]; });
    std::size_t nz2 = nz_ + 1, plane = ny_ * nx_;
    std::vector<double> nu(nt_ * nz2 * plane), nv(nt_ * nz2 * plane), nzax(nz2);
    for (std::size_t k = 0; k < nz2; ++k) nzax[k] = z_aug[order[k]];
    for (std::size_t t = 0; t < nt_; ++t)
      for (std::size_t k = 0; k < nz2; ++k) {
        std::size_t src = order[k];
        const double* su = src == 0 ? &u10[t * plane] : &u_[(t * nz_ + src - 1) * plane];
        const double* sv = src == 0 ? &v10[t * plane] : &v_[(t * nz_ + src - 1) * plane];
        std::copy(su, su + plane, &nu[(t * nz2 + k) * plane]);
        std::copy(sv, sv + plane, &nv[(t * nz2 + k) * plane]);
      }
    u_.swap(nu);
    v_.swap(nv);
    z_axis_ = nzax;
    nz_ = nz2;
  }
  t_axis_ = axis_values(meteo.time, nt_, 1.0);
}

void WindSampler::sample(double x, double y, double z, double t, double& u, double& v) const {
  Bracket bx = bracket(x_axis_, x), by = bracket(y_axis_, y), bz = bracket(z_axis_, z), bt = bracket(t_axis_, t);
  const std::size_t ti[2] = {bt.lower, bt.upper}, zi[2] = {bz.lower, bz.upper}, yi[2] = {by.lower, by.upper}, xi[2] = {bx.lower, bx.upper};
  const double tw[2] = {1.0 - bt.weight, bt.weight}, zw[2] = {1.0 - bz.weight, bz.weight}, yw[2] = {1.0 - by.weight, by.weight},
               xw[2] = {1.0 - bx.weight, bx.weight};
  double ou = 0.0, ov = 0.0;
  for (int a = 0; a < 2; ++a)
    for (int b = 0; b < 2; ++b)
      for (int c = 0; c < 2; ++c)
        for (int d = 0; d < 2; ++d) {
          std::size_t k = ((ti[a] * nz_ + zi[b]) * ny_ + yi[c]) * nx_ + xi[d];
          ou += u_[k] * tw[a] * zw[b] * yw[c] * xw[d];
          ov += v_[k] * tw[a] * zw[b] * yw[c] * xw[d];
        }
  u = ou;
  v = ov;
}

void WindSampler::vector(double x, double y, double z, double t, double& u, double& v, double& speed) const {
  sample(x, y, z, t, u, v);
  speed = std::max(std::hypot(u, v), 0.1);
}

// ------------------------------------------------------------- run helpers
std::string concentration_output_mode(const SuiteConfig& config) {
  const Json* mode_value = config.run.find("concentration_output");
  if (!mode_value) mode_value = config.run.find("CONCENTRATION_OUTPUT");
  if (mode_value == nullptr || mode_value->is_null()) {
    const Json* f = config.run.find("output_field");
    if (!f) f = config.run.find("OUTPUT_FIELD");
    if (!f) f = config.run.find("concentration_field");
    if (truthy(f)) return config.receptors.empty() ? "grid" : "both";
    return config.receptors.empty() ? "grid" : "receptors";
  }
  std::string mode = lower(strip(mode_value->as_string()));
  if (mode == "receptor" || mode == "receptors") return "receptors";
  if (mode == "grid" || mode == "field" || mode == "grid_field") return "grid";
  if (mode == "both") return "both";
  throw DataFormatError("run.concentration_output must be receptors, grid, or both");
}

std::vector<double> field_z_levels(const SuiteConfig& config) {
  return parse_field_z_levels(config.run_value({"field_z_levels", "z_levels"}));
}

std::optional<DateTime> sample_datetime(const SuiteConfig& config, double t) {
  auto start = run_datetime(config.run, {"weather_start_datetime", "simulation_start_datetime"});
  if (!start) return std::nullopt;
  return start->plus_seconds(t);
}

std::vector<double> output_times(const SuiteConfig& config) {
  const Json* iv = config.run_value({"output_interval_s"});
  if (!iv) return {0.0};
  double interval = iv->as_double();
  if (interval <= 0) throw DataFormatError("run.output_interval_s must be positive");
  auto ws = run_datetime(config.run, {"weather_start_datetime", "simulation_start_datetime"});
  auto we = run_datetime(config.run, {"weather_end_datetime", "simulation_end_datetime"});
  double default_duration;
  if (ws && we) default_duration = std::max(we->utc_seconds_f() - ws->utc_seconds_f(), interval);
  else default_duration = config.run_double({"averaging_time_s"}, interval);
  double duration = config.run_double({"output_duration_s"}, default_duration);
  if (duration <= 0) throw DataFormatError("run.output_duration_s must be positive");
  double start = config.run_double({"output_start_s"}, interval);
  if (start < 0) throw DataFormatError("run.output_start_s must be non-negative");
  double stop = duration + interval * 1.0e-9;
  long long n = static_cast<long long>(std::ceil((stop - start) / interval));
  std::vector<double> values;
  for (long long i = 0; i < n; ++i) values.push_back(start + static_cast<double>(i) * interval);
  if (values.empty()) values.push_back(duration);
  for (auto& v : values) v = std::nearbyint(v * 1e9) / 1e9;
  return values;
}

namespace {
bool before(const DateTime& a, const DateTime& b) { return a.utc_seconds_f() < b.utc_seconds_f(); }
}  // namespace

bool source_active(const SuiteConfig& config, const Source& src, const std::optional<DateTime>& when) {
  if (!when) return true;
  Json sd = src.start_datetime ? Json(*src.start_datetime) : Json();
  Json ed = src.end_datetime ? Json(*src.end_datetime) : Json();
  auto start = parse_datetime_value(&sd, "source " + src.id + " start_datetime");
  auto end = parse_datetime_value(&ed, "source " + src.id + " end_datetime");
  if (!start) start = run_datetime(config.run, {"event_start_datetime", "fire_start_datetime"});
  if (!end) end = run_datetime(config.run, {"event_end_datetime", "fire_end_datetime"});
  if (start && before(*when, *start)) return false;
  if (end && before(*end, *when)) return false;
  return true;
}

double firefighters_emission_factor(const SuiteConfig& config, const std::optional<DateTime>& when) {
  if (!when) return 1.0;
  auto start = run_datetime(config.run, {"firefighters_start_datetime"});
  auto end = run_datetime(config.run, {"firefighters_end_datetime"});
  if (!start || !end || before(*when, *start) || before(*end, *when)) return 1.0;
  return config.run_double({"firefighters_emission_factor"}, 1.0);
}

double precipitation_washout_rate(const SuiteConfig& config, const Meteo& meteo) {
  if (!truthy(config.run_value({"precipitation_washout", "use_precipitation_washout"}))) return 0.0;
  double coefficient = config.run_double({"precipitation_washout_coefficient_s_per_mm_h"}, 1.0e-5);
  double mean = meteo.precipitation_rate.data.empty() ? 0.0 : std::max(num::nanmean(meteo.precipitation_rate.data), 0.0);
  return std::max(coefficient, 0.0) * mean;
}

std::string concentration_field_z_reference(const SuiteConfig& config, const Meteo& meteo) {
  const Json* v = config.run.find("field_z_reference");
  if (!v) v = config.run.find("FIELD_Z_REFERENCE");
  if (v) return v->as_string();
  return meteo.z_reference.value_or("height_above_sea_level");
}

std::vector<Receptor> grid_receptors(const SuiteConfig& config, const std::vector<double>* z_levels) {
  std::vector<double> levels = z_levels ? *z_levels : std::vector<double>{0.0};
  auto gx = config.grid.x(), gy = config.grid.y();
  std::optional<LocalAEQD> proj;
  if (config.has_metadata_center()) proj.emplace(config.center_lat(), config.center_lon());
  std::vector<Receptor> out;
  out.reserve(levels.size() * gx.size() * gy.size());
  for (std::size_t iz = 0; iz < levels.size(); ++iz)
    for (std::size_t iy = 0; iy < gy.size(); ++iy)
      for (std::size_t ix = 0; ix < gx.size(); ++ix) {
        Receptor r;
        r.id = levels.size() == 1 ? "G" + std::to_string(iy) + "_" + std::to_string(ix)
                                  : "G" + std::to_string(iz) + "_" + std::to_string(iy) + "_" + std::to_string(ix);
        r.x = gx[ix];
        r.y = gy[iy];
        r.z = levels[iz];
        if (proj) {
          auto ll = proj->inverse(r.x, r.y);
          r.longitude = ll.first;
          r.latitude = ll.second;
        }
        out.push_back(std::move(r));
      }
  return out;
}

std::vector<Receptor> model_receptors(const SuiteConfig& config) {
  std::string mode = concentration_output_mode(config);
  if (mode == "receptors") return config.receptors.empty() ? grid_receptors(config, nullptr) : config.receptors;
  auto levels = field_z_levels(config);
  auto grid = grid_receptors(config, &levels);
  if (mode == "grid") return grid;
  std::vector<Receptor> out = config.receptors;
  out.insert(out.end(), grid.begin(), grid.end());
  return out;
}

void field_lat_lon(const SuiteConfig& config, std::vector<double>& lat, std::vector<double>& lon) {
  lat.clear();
  lon.clear();
  if (!config.has_metadata_center()) return;
  LocalAEQD proj(config.center_lat(), config.center_lon());
  auto gx = config.grid.x(), gy = config.grid.y();
  for (double y : gy)
    for (double x : gx) {
      auto ll = proj.inverse(x, y);
      lon.push_back(ll.first);
      lat.push_back(ll.second);
    }
}

std::vector<PointTemplate> point_templates(const std::vector<Receptor>& receptors) {
  std::vector<PointTemplate> out;
  for (const auto& r : receptors) {
    PointTemplate p;
    p.receptor = r.id;
    p.x = r.x;
    p.y = r.y;
    p.z = r.z;
    if (r.latitude && r.longitude) {
      p.latitude = r.latitude;
      p.longitude = r.longitude;
    }
    out.push_back(p);
  }
  return out;
}

std::map<double, std::string> output_datetimes(const SuiteConfig& config, const std::vector<double>& times) {
  std::map<double, std::string> out;
  for (double t : times)
    if (auto dt = sample_datetime(config, t)) out[t] = dt->isoformat();
  return out;
}

ConcRow receptor_row(const Receptor& rec, double time, const std::optional<DateTime>& dt, bool field, const TerrainFields& t,
                     const SuiteConfig& config) {
  ConcRow row;
  row.time = time;
  if (dt) row.datetime = dt->isoformat();
  row.receptor = rec.id;
  row.output_kind = field ? "field" : "receptor";
  row.x = rec.x;
  row.y = rec.y;
  row.z = rec.z;
  row.x_repr = rec.x_repr;
  row.y_repr = rec.y_repr;
  row.z_repr = rec.z_repr;
  terrain_row_fields_for_receptor(t, config, rec.id, row);
  if (rec.latitude && rec.longitude) {
    row.latitude = rec.latitude;
    row.longitude = rec.longitude;
  }
  return row;
}

void write_concentration(const std::string& path, const std::vector<ConcRow>& rows, const std::string& format,
                         const std::string& title, const std::map<std::string, std::string>& global_attributes) {
  std::string fmt = infer_format(path, format);
  if (fmt == "netcdf") write_cf_concentration(path, rows, global_attributes);
  else if (fmt == "calpuff")
    throw DataFormatError("CALPUFF-style binary concentration output is only available in the Python suite");
  else if (fmt == "legacy") write_legacy_table(path, title, rows);
  else write_concentration_csv(path, rows);
}

// ------------------------------------------------------------ model driver
namespace {

struct Params {
  char stability = 'D';
  std::string numerical_mode = "puff";
  double interval_mass_time = 3600.0;
  bool legacy_steady = true;
  long long puff_samples = 6;
  double initial_sigma_h = 0.0, initial_sigma_z = 0.0;
  double ambient_temperature = 293.15, mixing_height = 1000.0, washout_rate = 0.0;
  bool downwash = true;
};

Params resolve_params(const SuiteConfig& config, const Meteo& meteo) {
  Params p;
  p.stability = physics::stability_class(config.run_text({"stability"}, "D"));
  p.numerical_mode = lower(config.run_text({"numerical_mode"}, "puff"));
  double averaging = config.run_double({"averaging_time_s"}, 3600.0);
  const Json* oi = config.run_value({"output_interval_s"});
  p.interval_mass_time = oi ? oi->as_double() : averaging;
  p.legacy_steady = oi == nullptr;
  const Json* ps = config.run_value({"gaussian_puff_samples"});
  p.puff_samples = std::max<long long>(1, ps ? ps->as_int() : 6);
  p.initial_sigma_h = config.run_double({"gaussian_initial_sigma_h"}, config.run.contains("particle_sigma_h") ? config.run.at("particle_sigma_h").as_double() : 0.0);
  p.initial_sigma_z = config.run_double({"gaussian_initial_sigma_z"}, config.run.contains("particle_sigma_z") ? config.run.at("particle_sigma_z").as_double() : 0.0);
  p.ambient_temperature = num::nanmean(meteo.temperature.data);
  p.mixing_height = num::nanmean(meteo.mixing_height.data);
  p.washout_rate = precipitation_washout_rate(config, meteo);
  p.downwash = py_bool(config.run.find("stack_tip_downwash"), true);
  return p;
}

// Build the puff ensemble for one output time (Python source/sample order).
std::vector<cuda::Puff> build_puffs(const SuiteConfig& config, const Params& p, const WindSampler& wind, const TerrainFields& terrain,
                                    double sample_time, const std::optional<DateTime>& sample_dt,
                                    std::vector<physics::Sigmas>* sigmas_out = nullptr) {
  std::vector<cuda::Puff> puffs;
  double ff = firefighters_emission_factor(config, sample_dt);
  double emission_window = std::min(p.interval_mass_time, std::max(sample_time, 1.0));
  double dt = emission_window / static_cast<double>(std::max<long long>(p.puff_samples, 1));
  for (const auto& src : config.sources) {
    if (!source_active(config, src, sample_dt)) continue;
    double ground = source_ground_altitude_m(src, terrain, config);
    double release = source_release_height_agl_m(src);
    double wet_rate = std::max(src.wet_scavenging, 0.0) + p.washout_rate;
    double emission_rate = src.emission_rate * ff;
    for (long long s = 0; s < std::max<long long>(p.puff_samples, 1); ++s) {
      double age = (static_cast<double>(s) + 0.5) * dt;
      double release_time = std::max(sample_time - age, 0.0);
      double u, v, speed;
      wind.vector(src.x, src.y, std::max(ground + release, 0.0), release_time, u, v, speed);
      double cx = src.x + u * age, cy = src.y + v * age;
      double travel = std::max(speed * age, 1.0);
      double eff_h = physics::effective_release_height(release, ground, 0.0, speed, travel, src.stack_diameter, src.exit_velocity,
                                                       src.exit_temperature, p.ambient_temperature, src.heat_release, p.downwash);
      double depletion = physics::depletion_factor(age, src.decay_rate, src.deposition_velocity, p.mixing_height, wet_rate,
                                                   src.settling_velocity);
      auto sg = physics::dispersion_parameters(travel, p.stability, &age, p.initial_sigma_h, p.initial_sigma_z, src.width, src.length,
                                               std::max(src.height, 0.0));
      cuda::Puff puff{emission_rate * dt * depletion, cx, cy, eff_h, sg.sigma_x, sg.sigma_y, sg.sigma_z,
                      std::max(src.deposition_velocity, 0.0), wet_rate, p.mixing_height};
      puffs.push_back(puff);
      if (sigmas_out) sigmas_out->push_back(sg);
    }
  }
  return puffs;
}

// Evaluate the puff ensemble on grid rows [rows.start, rows.stop) for all
// levels; output layout (row, level, x).
void evaluate_grid_rows(const std::vector<double>& gx, const std::vector<double>& gy, const std::vector<double>& levels, Range rows,
                        const std::vector<cuda::Puff>& puffs, const GPUContext& gpu, std::vector<double>& conc,
                        std::vector<double>& dry, std::vector<double>& wet) {
  const std::size_t nx = gx.size(), nz = levels.size(), nr = rows.size();
  // Every element is overwritten below, so buffers reused across time steps
  // are only resized (no serial zero-fill / page faulting per step).
  conc.resize(nr * nz * nx);
  dry.resize(nr * nz * nx);
  wet.resize(nr * nz * nx);
  if (nr == 0) return;
  if (gpu.enabled()) {
    // The kernel produces (nz, nr, nx); reorder into (row, level, x).
    std::vector<double> c(nz * nr * nx), d(c.size()), w(c.size());
    if (cuda::gaussian_puff_grid(gx.data(), nx, gy.data() + rows.start, nr, levels.data(), nz, puffs.data(), puffs.size(), c.data(),
                                 d.data(), w.data())) {
      for (std::size_t k = 0; k < nz; ++k)
        for (std::size_t r = 0; r < nr; ++r)
          for (std::size_t i = 0; i < nx; ++i) {
            conc[(r * nz + k) * nx + i] = c[(k * nr + r) * nx + i];
            dry[(r * nz + k) * nx + i] = d[(k * nr + r) * nx + i];
            wet[(r * nz + k) * nx + i] = w[(k * nr + r) * nx + i];
          }
      return;
    }
    SPRTZ_LOG_WARN("CUDA Gaussian puff kernel unavailable; falling back to the OpenMP CPU path");
  }
  const double two_pi_15 = physics::two_pi_pow_1_5();
  const long long total = static_cast<long long>(nr * nz * nx);
#pragma omp parallel for schedule(static)
  for (long long idx = 0; idx < total; ++idx) {
    std::size_t i = static_cast<std::size_t>(idx) % nx;
    std::size_t k = (static_cast<std::size_t>(idx) / nx) % nz;
    std::size_t r = static_cast<std::size_t>(idx) / (nx * nz);
    double x = gx[i], y = gy[rows.start + r], z = levels[k];
    double c = 0.0, d = 0.0, w = 0.0;
    for (const auto& pf : puffs) {
      double value = physics::gaussian_puff(pf.mass, x, y, z, pf.cx, pf.cy, pf.cz, pf.sx, pf.sy, pf.sz, two_pi_15);
      c += value;
      d += value * pf.dry_factor;
      w += value * pf.wet_rate * pf.mixing_height;
    }
    conc[static_cast<std::size_t>(idx)] = c;
    dry[static_cast<std::size_t>(idx)] = d;
    wet[static_cast<std::size_t>(idx)] = w;
  }
}

// Gridded puff ensemble for one time on all ranks; full (nz, ny, nx) result on root.
void grid_time_step(const SuiteConfig& config, const std::vector<double>& levels, const std::vector<cuda::Puff>& puffs,
                    const TerrainFields& terrain, const GPUContext& gpu, std::vector<double>& conc, std::vector<double>& dry,
                    std::vector<double>& wet) {
  auto& par = Parallel::instance();
  auto gx = config.grid.x(), gy = config.grid.y();
  const std::size_t nx = gx.size(), ny = gy.size(), nz = levels.size();
  Range rows = par.partition(ny);
  // Rank-local (row, level, x) buffers persist across time steps (this runs
  // on the main thread only) so large grids are not reallocated, zeroed and
  // page-faulted serially at every step.
  static std::vector<double> lc, ld, lw;
  profile::ScopedPhase eval_phase("spritz.grid_evaluate");
  evaluate_grid_rows(gx, gy, levels, rows, puffs, gpu, lc, ld, lw);
  eval_phase.stop();
  profile::ScopedPhase reorder_phase("spritz.grid_reorder");
  // A single rank already holds every row; with MPI the rows are gathered
  // into full-size buffers first.
  std::vector<double> fc, fd, fw;
  const std::vector<double>*src_c = &lc, *src_d = &ld, *src_w = &lw;
  if (par.size() > 1) {
    fc.assign(ny * nz * nx, 0.0);
    fd.assign(fc.size(), 0.0);
    fw.assign(fc.size(), 0.0);
    std::copy(lc.begin(), lc.end(), fc.begin() + static_cast<long>(rows.start * nz * nx));
    std::copy(ld.begin(), ld.end(), fd.begin() + static_cast<long>(rows.start * nz * nx));
    std::copy(lw.begin(), lw.end(), fw.begin() + static_cast<long>(rows.start * nz * nx));
    par.gather_rows(fc, ny, nz * nx, rows);
    par.gather_rows(fd, ny, nz * nx, rows);
    par.gather_rows(fw, ny, nz * nx, rows);
    src_c = &fc;
    src_d = &fd;
    src_w = &fw;
  }
  // Every output element is written by the loop below; callers that reuse
  // the vectors avoid a serial zero-fill.
  conc.resize(nz * ny * nx);
  dry.resize(conc.size());
  wet.resize(conc.size());
  const std::vector<double>& sc = *src_c;
  const std::vector<double>& sd = *src_d;
  const std::vector<double>& sw = *src_w;
  // (row, level, x) -> (level, row, x); every output element is written once.
  const long long nyl = static_cast<long long>(ny);
#pragma omp parallel for schedule(static)
  for (long long rl = 0; rl < nyl; ++rl)
    for (std::size_t k = 0; k < nz; ++k)
      for (std::size_t i = 0; i < nx; ++i) {
        const std::size_t r = static_cast<std::size_t>(rl);
        std::size_t out = (k * ny + r) * nx + i, in = (r * nz + k) * nx + i;
        double c = sc[in], d = sd[in], w = sw[in];
        // Mask levels below the DEM and flush denormal-scale noise.
        if (terrain.terrain_m && levels[k] < (*terrain.terrain_m)[r * nx + i]) c = d = w = 0.0;
        conc[out] = c < 1.0e-30 ? 0.0 : c;
        dry[out] = d < 1.0e-30 ? 0.0 : d;
        wet[out] = w < 1.0e-30 ? 0.0 : w;
      }
}

// MPI streamed NetCDF output of one time step without a root bottleneck.
// Step 1: every rank evaluates its grid rows (row, level, x), as above.
// Step 2: the 3 * nz horizontal maps (variable v, level k; m = 3 k + v) are
//         dealt cyclically to the ranks (owner = m % size), so levels with
//         very different compressibility are spread evenly; one alltoallv
//         sends each owner its maps' rows from every rank.
// Step 3: owners apply the DEM mask and denormal flush of grid_time_step,
//         then encode_and_gather_field_maps compresses each map with the
//         dense variables' filter pipeline and concatenates the chunks on
//         rank 0, which only stores them (write_time_encoded).  The stored
//         bytes equal those of the serial writer, so the file is identical.
// On rank 0 ``chunks[v][k]`` receives every map; other ranks get nothing.
void grid_time_step_encoded(const SuiteConfig& config, const std::vector<double>& levels, const std::vector<cuda::Puff>& puffs,
                            const TerrainFields& terrain, const GPUContext& gpu, std::vector<std::vector<unsigned char>> (&chunks)[3]) {
  auto& par = Parallel::instance();
  auto gx = config.grid.x(), gy = config.grid.y();
  const std::size_t nx = gx.size(), ny = gy.size(), nz = levels.size();
  const int size = par.size(), rank = par.rank();
  Range rows = par.partition(ny);
  static std::vector<double> lc, ld, lw;
  profile::ScopedPhase eval_phase("spritz.grid_evaluate");
  evaluate_grid_rows(gx, gy, levels, rows, puffs, gpu, lc, ld, lw);
  eval_phase.stop();

  profile::ScopedPhase transpose_phase("spritz.grid_transpose");
  const std::size_t n_maps = 3 * nz;
  auto owned = [&](int r) {
    std::vector<std::size_t> maps;
    for (std::size_t m = static_cast<std::size_t>(r); m < n_maps; m += static_cast<std::size_t>(size)) maps.push_back(m);
    return maps;
  };
  const std::vector<double>* local[3] = {&lc, &ld, &lw};
  const std::size_t nr = rows.size();
  std::vector<double> send;
  std::vector<std::size_t> send_counts(static_cast<std::size_t>(size), 0);
  send.reserve(n_maps * nr * nx);
  for (int d = 0; d < size; ++d) {
    for (std::size_t m : owned(d)) {
      const std::size_t k = m / 3;
      const std::vector<double>& lv = *local[m % 3];
      for (std::size_t r = 0; r < nr; ++r) {
        const double* row = lv.data() + (r * nz + k) * nx;
        send.insert(send.end(), row, row + nx);
      }
    }
    send_counts[static_cast<std::size_t>(d)] = owned(d).size() * nr * nx;
  }
  std::vector<double> recv = par.alltoallv(send, send_counts);
  send = std::vector<double>();
  transpose_phase.stop();

  // Received layout: for each source rank s (rank order), for each owned map,
  // the rows of s.  Scatter and mask one owned map per iteration.
  profile::ScopedPhase scatter_phase("spritz.grid_scatter");
  const std::vector<std::size_t> mine = owned(rank);
  std::vector<std::size_t> source_offset(static_cast<std::size_t>(size) + 1, 0);
  for (int s = 0; s < size; ++s)
    source_offset[static_cast<std::size_t>(s) + 1] =
        source_offset[static_cast<std::size_t>(s)] + mine.size() * partition_indices(ny, size, s).size() * nx;
  std::vector<std::vector<double>> maps(mine.size());
  const long long n_mine = static_cast<long long>(mine.size());
#pragma omp parallel for schedule(static)
  for (long long jl = 0; jl < n_mine; ++jl) {
    const std::size_t j = static_cast<std::size_t>(jl);
    const std::size_t k = mine[j] / 3;
    std::vector<double>& map = maps[j];
    map.resize(ny * nx);
    for (int s = 0; s < size; ++s) {
      Range rs = partition_indices(ny, size, s);
      const double* src = recv.data() + source_offset[static_cast<std::size_t>(s)] + j * rs.size() * nx;
      std::copy(src, src + rs.size() * nx, map.begin() + static_cast<long>(rs.start * nx));
    }
    // Same masking and flushing as grid_time_step.
    for (std::size_t q = 0; q < ny * nx; ++q) {
      double v = map[q];
      if (terrain.terrain_m && levels[k] < (*terrain.terrain_m)[q]) v = 0.0;
      map[q] = v < 1.0e-30 ? 0.0 : v;
    }
  }
  recv = std::vector<double>();
  scatter_phase.stop();
  std::vector<std::pair<std::size_t, const double*>> owned_maps;
  for (std::size_t j = 0; j < mine.size(); ++j) owned_maps.emplace_back(mine[j], maps[j].data());
  encode_and_gather_field_maps(owned_maps, ny * nx, nz, chunks);
}

void point_values(const std::vector<Receptor>& points, const std::vector<cuda::Puff>& puffs, std::vector<ConcRow>& rows) {
  const double two_pi_15 = physics::two_pi_pow_1_5();
  for (std::size_t j = 0; j < points.size(); ++j) {
    double c = 0.0, d = 0.0, w = 0.0;
    for (const auto& pf : puffs) {
      double value = physics::gaussian_puff(pf.mass, points[j].x, points[j].y, points[j].z, pf.cx, pf.cy, pf.cz, pf.sx, pf.sy, pf.sz,
                                            two_pi_15);
      c += value;
      d += value * pf.dry_factor;
      w += value * pf.wet_rate * pf.mixing_height;
    }
    rows[j].concentration = c;
    rows[j].dry_flux = d;
    rows[j].wet_flux = w;
  }
}

void log_interval(const char* label, std::size_t index, double t) {
  if (Parallel::instance().is_root())
    SPRTZ_LOG_INFO("%s: concentration output interval reached index=%zu output_time_s=%.0f", label, index, t);
}

// Receptor loop (``compute_concentrations`` without the grid shortcut).
double receptor_concentration(const SuiteConfig& config, const Params& p, const WindSampler& wind, const TerrainFields& terrain,
                              const Receptor& rec, double sample_time, const std::optional<DateTime>& sample_dt, double& dry_total,
                              double& wet_total) {
  double ff = firefighters_emission_factor(config, sample_dt);
  double total = 0.0;
  dry_total = 0.0;
  wet_total = 0.0;
  const double two_pi_15 = physics::two_pi_pow_1_5();
  for (const auto& src : config.sources) {
    if (!source_active(config, src, sample_dt)) continue;
    double ground = source_ground_altitude_m(src, terrain, config);
    double release = source_release_height_agl_m(src);
    double u, v, speed;
    wind.vector(0.5 * (src.x + rec.x), 0.5 * (src.y + rec.y), std::max(0.5 * (ground + release + rec.z), 0.0), sample_time, u, v, speed);
    double dx = rec.x - src.x, dy = rec.y - src.y;
    double xdown = dx * (u / speed) + dy * (v / speed);
    double ycross = -dx * (v / speed) + dy * (u / speed);
    if (p.numerical_mode == "plume" && xdown <= 0) continue;
    double wet_rate = std::max(src.wet_scavenging, 0.0) + p.washout_rate;
    double emission_rate = src.emission_rate * ff;
    double travel_time = xdown / speed;
    double puff_age = std::min(std::max(sample_time, 1.0), p.interval_mass_time);
    double elapsed = p.legacy_steady ? travel_time : puff_age;
    double center_x = p.legacy_steady ? xdown : speed * puff_age;
    double eff_h = physics::effective_release_height(release, ground, 0.0, speed, std::max({center_x, xdown, 1.0}), src.stack_diameter,
                                                     src.exit_velocity, src.exit_temperature, p.ambient_temperature, src.heat_release,
                                                     p.downwash);
    double depletion = physics::depletion_factor(elapsed, src.decay_rate, src.deposition_velocity, p.mixing_height, wet_rate,
                                                 src.settling_velocity);
    double conc;
    if (p.numerical_mode == "plume") {
      conc = physics::gaussian_plume(emission_rate * depletion, speed, xdown, ycross, rec.z, eff_h, p.stability);
    } else if (p.legacy_steady) {
      auto sg = physics::dispersion_parameters(std::max(center_x, 1.0), p.stability, &elapsed, p.initial_sigma_h, p.initial_sigma_z,
                                               src.width, src.length, std::max(src.height, 0.0));
      double window = std::min(p.interval_mass_time, std::max(elapsed, 1.0));
      double mass = emission_rate * window * depletion;
      conc = physics::gaussian_puff(mass, xdown, ycross, rec.z, center_x, 0.0, eff_h, sg.sigma_x, sg.sigma_y, sg.sigma_z, two_pi_15);
      conc = conc / std::max(window, 1.0);
    } else {
      double window = std::min(p.interval_mass_time, std::max(sample_time, 1.0));
      double dt = window / static_cast<double>(p.puff_samples);
      conc = 0.0;
      for (long long s = 0; s < p.puff_samples; ++s) {
        double age = (static_cast<double>(s) + 0.5) * dt;
        double cx = speed * age;
        double age_h = physics::effective_release_height(release, ground, 0.0, speed, std::max({cx, xdown, 1.0}), src.stack_diameter,
                                                         src.exit_velocity, src.exit_temperature, p.ambient_temperature,
                                                         src.heat_release, p.downwash);
        double age_dep = physics::depletion_factor(age, src.decay_rate, src.deposition_velocity, p.mixing_height, wet_rate,
                                                   src.settling_velocity);
        auto sg = physics::dispersion_parameters(std::max(cx, 1.0), p.stability, &age, p.initial_sigma_h, p.initial_sigma_z, src.width,
                                                 src.length, std::max(src.height, 0.0));
        conc += physics::gaussian_puff(emission_rate * dt * age_dep, xdown, ycross, rec.z, cx, 0.0, age_h, sg.sigma_x, sg.sigma_y,
                                       sg.sigma_z, two_pi_15);
      }
    }
    total += conc;
    dry_total += conc * std::max(src.deposition_velocity, 0.0);
    wet_total += conc * wet_rate * p.mixing_height;
  }
  return total;
}

// Serialize rows for MPI gathering (numeric payload only; ids rebuilt).
void gather_receptor_values(std::vector<double>& values, std::size_t n_rows, Range local) {
  auto& par = Parallel::instance();
  if (par.size() > 1) par.gather_rows(values, n_rows, 3, local);
}

}  // namespace

bool broadcast_encoded_writes(const DenseConcentrationWriter* writer) {
  auto& par = Parallel::instance();
  if (par.size() <= 1) return false;
  std::vector<double> flag = {writer && writer->parallel_compression() ? 1.0 : 0.0};
  par.bcast(flag);
  return flag[0] != 0.0;
}

void encode_and_gather_field_maps(const std::vector<std::pair<std::size_t, const double*>>& maps, std::size_t map_values,
                                  std::size_t nz, std::vector<std::vector<unsigned char>> (&chunks)[3]) {
  auto& par = Parallel::instance();
  // Step 1: encode the owned maps (byte shuffle + deflate, as the HDF5
  // filters of the dense variables), one map per OpenMP iteration.
  profile::ScopedPhase encode_phase("dense.encode_chunks");
  std::vector<std::vector<unsigned char>> encoded(maps.size());
  const long long n_maps = static_cast<long long>(maps.size());
#pragma omp parallel for schedule(dynamic, 1)
  for (long long j = 0; j < n_maps; ++j)
    encoded[static_cast<std::size_t>(j)] = DenseConcentrationWriter::encode_field_map(maps[static_cast<std::size_t>(j)].second, map_values);
  // Step 2: self-describing payload of doubles: map index, byte count, then
  // the bytes packed into ceil(bytes / 8) doubles.
  std::vector<double> payload;
  for (std::size_t j = 0; j < maps.size(); ++j) {
    const std::size_t bytes = encoded[j].size();
    payload.push_back(static_cast<double>(maps[j].first));
    payload.push_back(static_cast<double>(bytes));
    const std::size_t at = payload.size();
    payload.resize(at + (bytes + sizeof(double) - 1) / sizeof(double), 0.0);
    if (bytes) std::memcpy(payload.data() + at, encoded[j].data(), bytes);
  }
  encoded.clear();
  encode_phase.stop();
  // Step 3: concatenate every rank's payload on rank 0 and unpack it.
  profile::ScopedPhase gather_phase("dense.gather_chunks");
  const std::vector<double> all = par.gather_concat(payload);
  if (!par.is_root()) return;
  for (auto& c : chunks) c.assign(nz, {});
  for (std::size_t at = 0; at + 2 <= all.size();) {
    const std::size_t m = static_cast<std::size_t>(all[at]), bytes = static_cast<std::size_t>(all[at + 1]);
    at += 2;
    if (m >= 3 * nz || at + (bytes + sizeof(double) - 1) / sizeof(double) > all.size())
      throw DataFormatError("corrupt encoded map payload");
    auto& dst = chunks[m % 3][m / 3];
    dst.resize(bytes);
    if (bytes) std::memcpy(dst.data(), all.data() + at, bytes);
    at += (bytes + sizeof(double) - 1) / sizeof(double);
  }
}

std::vector<ConcRow> run(const SuiteConfig& config, const std::string& meteo_path, const std::string& output,
                         const std::string& output_format, const RunOptions& options) {
  auto& par = Parallel::instance();
  profile::ScopedPhase setup_phase("spritz.setup");
  config.validate();
  Meteo meteo = read_meteorology(meteo_path);
  TerrainFields terrain = terrain_fields_for_grid(options.terrain_input, config);
  std::string fmt = infer_format(output, output_format);
  std::string mode = concentration_output_mode(config);
  Params p = resolve_params(config, meteo);
  WindSampler wind(meteo, config.grid.dx, config.grid.dy);
  auto times = output_times(config);
  std::string gpu_mode = options.gpu_backend.empty() ? config.run_text({"gpu_backend"}, "numpy") : options.gpu_backend;
  GPUContext gpu = select_gpu(gpu_mode, par.rank(), options.gpu_device);
  auto levels = field_z_levels(config);
  auto gx = config.grid.x(), gy = config.grid.y();
  std::vector<ConcRow> rows;

  const bool grid_puff = p.numerical_mode == "puff" && (mode == "grid" || (mode == "both" && fmt == "netcdf"));
  if (grid_puff && fmt == "netcdf") {
    // Streamed dense NetCDF-CF writer (_stream_gaussian_grid_concentrations).
    std::vector<Receptor> points = mode == "both" ? config.receptors : std::vector<Receptor>{};
    std::optional<DenseConcentrationWriter> writer;
    if (par.is_root()) {
      std::vector<double> lat, lon;
      field_lat_lon(config, lat, lon);
      bool ll = !lat.empty();
      writer.emplace(output, times, gx, gy, levels, point_templates(points), concentration_field_z_reference(config, meteo),
                     ll ? &lat : nullptr, ll ? &lon : nullptr, terrain.terrain_m ? &*terrain.terrain_m : nullptr,
                     terrain.land_cover ? &*terrain.land_cover : nullptr, output_datetimes(config, times));
    }
    // Frames are written in order.  With HDF5 direct chunk writes the writer
    // compresses a frame's (level, y, x) chunks with the OpenMP team itself,
    // so frames are written synchronously and no extra thread competes with
    // the compute team for cores.  Otherwise NetCDF-C compresses serially and
    // the write of frame t overlaps the computation of frame t+1 on a single
    // writer thread (one outstanding write; NetCDF calls stay serialized).
    // A single-threaded run has no team to share the compression with, so
    // it keeps the overlapped writer thread as well.
    const bool overlap_writes = writer && (!writer->parallel_compression() || Parallel::omp_threads() == 1);
    // With MPI and direct chunk writes on rank 0, every rank compresses the
    // maps it owns (grid_time_step_encoded) and rank 0 only stores bytes.
    const bool distributed = broadcast_encoded_writes(writer ? &*writer : nullptr);
    setup_phase.stop();
    std::future<void> pending_write;
    // Frame buffers are reused by synchronous writes (the overlapped writer
    // takes ownership of each frame, leaving them empty).
    std::vector<double> conc, dry, wet;
    for (std::size_t ti = 0; ti < times.size(); ++ti) {
      double t = times[ti];
      auto sdt = sample_datetime(config, t);
      profile::ScopedPhase puff_phase("spritz.build_puffs");
      auto puffs = build_puffs(config, p, wind, terrain, t, sdt);
      puff_phase.stop();
      std::vector<std::vector<unsigned char>> chunks[3];
      if (distributed)
        grid_time_step_encoded(config, levels, puffs, terrain, gpu, chunks);
      else
        grid_time_step(config, levels, puffs, terrain, gpu, conc, dry, wet);
      std::vector<ConcRow> point_rows;
      for (const auto& rec : points) point_rows.push_back(receptor_row(rec, t, sdt, false, terrain, config));
      point_values(points, puffs, point_rows);
      rows.insert(rows.end(), point_rows.begin(), point_rows.end());
      if (writer && distributed) {
        profile::ScopedPhase write_phase("spritz.write");
        if (!writer->write_time_encoded(t, chunks, point_rows))
          throw DataFormatError("dense concentration writer refused MPI-encoded chunks for " + output);
      } else if (writer && !overlap_writes) {
        profile::ScopedPhase write_phase("spritz.write");
        writer->write_time(t, conc, dry, wet, point_rows);
      } else if (writer) {
        profile::ScopedPhase wait_phase("spritz.write_wait");
        if (pending_write.valid()) pending_write.get();
        pending_write = std::async(std::launch::async,
                                   [&writer, t, c = std::move(conc), d = std::move(dry), w = std::move(wet), pr = point_rows]() {
                                     writer->write_time(t, c, d, w, pr);
                                   });
        conc.clear();  // moved-from: make the empty state explicit
        dry.clear();
        wet.clear();
      }
      log_interval("Spritz Gaussian puff", ti + 1, t);
    }
    profile::ScopedPhase close_phase("spritz.write_close");
    if (pending_write.valid()) pending_write.get();
    if (writer) writer->close();
    close_phase.stop();
    par.barrier();
    return rows;
  }

  if (grid_puff) {
    // _compute_gaussian_grid_concentrations (grid rows only).
    for (std::size_t ti = 0; ti < times.size(); ++ti) {
      double t = times[ti];
      auto sdt = sample_datetime(config, t);
      auto puffs = build_puffs(config, p, wind, terrain, t, sdt);
      std::vector<double> conc, dry, wet;
      grid_time_step(config, levels, puffs, terrain, gpu, conc, dry, wet);
      if (par.is_root()) {
        std::optional<LocalAEQD> proj;
        if (config.has_metadata_center()) proj.emplace(config.center_lat(), config.center_lon());
        for (std::size_t k = 0; k < levels.size(); ++k)
          for (std::size_t iy = 0; iy < gy.size(); ++iy)
            for (std::size_t ix = 0; ix < gx.size(); ++ix) {
              ConcRow r;
              r.time = t;
              r.receptor = levels.size() == 1 ? "G" + std::to_string(iy) + "_" + std::to_string(ix)
                                              : "G" + std::to_string(k) + "_" + std::to_string(iy) + "_" + std::to_string(ix);
              r.output_kind = "field";
              r.x = gx[ix];
              r.y = gy[iy];
              r.z = levels[k];
              if (terrain.terrain_m) r.terrain_m = (*terrain.terrain_m)[iy * gx.size() + ix];
              if (terrain.land_cover) r.land_cover = (*terrain.land_cover)[iy * gx.size() + ix];
              std::size_t q = (k * gy.size() + iy) * gx.size() + ix;
              r.concentration = conc[q];
              r.dry_flux = dry[q];
              r.wet_flux = wet[q];
              if (proj) {
                auto ll = proj->inverse(r.x, r.y);
                r.latitude = ll.second;
                r.longitude = ll.first;
              }
              if (sdt) r.datetime = sdt->isoformat();
              rows.push_back(std::move(r));
            }
      }
      log_interval("Spritz Gaussian puff", ti + 1, t);
    }
  } else {
    auto receptors = model_receptors(config);
    std::set<std::string> field_ids;
    if (mode == "grid" || mode == "both")
      for (const auto& r : grid_receptors(config, &levels)) field_ids.insert(r.id);
    Range local = par.partition(receptors.size());
    for (std::size_t ti = 0; ti < times.size(); ++ti) {
      double t = times[ti];
      auto sdt = sample_datetime(config, t);
      std::vector<double> values(receptors.size() * 3, 0.0);
      const long long n_local = static_cast<long long>(local.size());
#pragma omp parallel for schedule(dynamic, 16)
      for (long long j = 0; j < n_local; ++j) {
        std::size_t i = local.start + static_cast<std::size_t>(j);
        double d = 0.0, w = 0.0;
        double c = receptor_concentration(config, p, wind, terrain, receptors[i], t, sdt, d, w);
        values[i * 3] = c;
        values[i * 3 + 1] = d;
        values[i * 3 + 2] = w;
      }
      gather_receptor_values(values, receptors.size(), local);
      if (par.is_root())
        for (std::size_t i = 0; i < receptors.size(); ++i) {
          ConcRow r = receptor_row(receptors[i], t, sdt, field_ids.count(receptors[i].id) > 0, terrain, config);
          r.concentration = values[i * 3];
          r.dry_flux = values[i * 3 + 1];
          r.wet_flux = values[i * 3 + 2];
          rows.push_back(std::move(r));
        }
      log_interval("Spritz", ti + 1, t);
    }
  }
  if (par.is_root()) write_concentration(output, rows, output_format, "Spritz concentration and deposition table");
  par.barrier();
  return rows;
}

}  // namespace sprtzpp::spritz
