// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzWRF reader.  Selection rules mirror ``sprtz.models.spritzwrf``:
//   1. time and vertical indices are applied independently by dimension name;
//   2. ``None`` (std::nullopt) keeps the full corresponding axis;
//   3. remaining axes are ordered time, level, y, x;
//   4. staggered U/V are averaged onto the mass grid after selection;
//   5. precipitation is a rate field or the non-negative delta of the
//      accumulated RAINC+RAINNC+RAINSH totals;
//   6. T2 is returned in Celsius and RH2 (or a Q2/PSFC/T2 derivation) as a
//      unitless 0..1 rate;
//   7. WRF valid times come from ``Times``, CF ``time`` units or global
//      attributes - never from file names.
#include "sprtzpp/spritzwrf.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <set>

#include "sprtzpp/config.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/ndarray.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/numerics.hpp"

namespace sprtzpp::spritzwrf {

namespace {
const std::set<std::string> TIME_DIMS = {"time", "times", "time_counter"};
const std::set<std::string> LEVEL_DIMS = {"bottom_top", "bottom_top_stag", "level", "levels", "lev", "z", "height", "height_m"};
const std::set<std::string> Y_DIMS = {"south_north", "south_north_stag", "y", "lat", "latitude"};
const std::set<std::string> X_DIMS = {"west_east", "west_east_stag", "x", "lon", "longitude"};

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}

std::string dim_kind(const std::string& dim) {
  std::string l = lower(dim);
  if (TIME_DIMS.count(l) || l.rfind("time", 0) == 0) return "time";
  if (LEVEL_DIMS.count(l)) return "level";
  if (Y_DIMS.count(l)) return "y";
  if (X_DIMS.count(l)) return "x";
  return "";
}

std::size_t bounded(long requested, std::size_t size) {
  if (size == 0) throw DataFormatError("cannot select from an empty WRF dimension");
  long hi = static_cast<long>(size) - 1;
  return static_cast<std::size_t>(std::min(std::max(requested, 0L), hi));
}

// _select_wrf_spatial_2d_from_array
Field select_spatial(Field arr, const std::vector<std::string>& dims, const std::string& name, std::optional<long> time_index,
                     std::optional<long> level_index, const std::string& path) {
  if (!dims.empty() && dims.size() != arr.ndim())
    throw DataFormatError("variable " + name + " in " + path + " has inconsistent dimensions");
  if (dims.empty()) {
    if (!time_index && !level_index && arr.ndim() >= 2 && arr.ndim() <= 4) return arr;
    if (arr.ndim() == 4 && time_index && !level_index) return nd::take(arr, 0, bounded(*time_index, arr.shape[0]));
    if (arr.ndim() == 4 && !time_index && level_index) return nd::take(arr, 1, bounded(*level_index, arr.shape[1]));
    if (arr.ndim() == 4) {
      Field t = nd::take(arr, 0, bounded(time_index.value_or(0), arr.shape[0]));
      return nd::take(t, 0, bounded(level_index.value_or(0), t.shape[0]));
    }
    if (arr.ndim() == 3 && !time_index) return arr;
    long ti = time_index.value_or(0);
    while (arr.ndim() > 2) arr = nd::take(arr, 0, arr.shape[0] > static_cast<std::size_t>(ti) ? static_cast<std::size_t>(ti) : 0);
    return arr;
  }
  std::vector<std::string> remaining = dims;
  Field selected = std::move(arr);
  for (std::size_t axis = dims.size(); axis-- > 0;) {
    std::string kind = dim_kind(dims[axis]);
    if (kind == "time" && time_index) {
      selected = nd::take(selected, axis, bounded(*time_index, selected.shape[axis]));
      remaining.erase(remaining.begin() + static_cast<long>(axis));
    } else if (kind == "level" && level_index) {
      selected = nd::take(selected, axis, bounded(*level_index, selected.shape[axis]));
      remaining.erase(remaining.begin() + static_cast<long>(axis));
    }
  }
  std::vector<std::string> kinds;
  for (const auto& d : remaining) kinds.push_back(dim_kind(d));
  if (std::find(kinds.begin(), kinds.end(), "y") == kinds.end() || std::find(kinds.begin(), kinds.end(), "x") == kinds.end())
    throw DataFormatError("variable " + name + " in " + path + " must include y/x dimensions after selection");
  std::vector<std::size_t> ordered;
  for (const char* wanted : {"time", "level", "y", "x"})
    for (std::size_t a = 0; a < kinds.size(); ++a)
      if (kinds[a] == wanted) {
        ordered.push_back(a);
        break;
      }
  std::vector<std::size_t> perm = ordered;
  for (std::size_t a = 0; a < selected.ndim(); ++a)
    if (std::find(ordered.begin(), ordered.end(), a) == ordered.end()) {
      if (selected.shape[a] != 1)
        throw DataFormatError("variable " + name + " in " + path + " has unsupported dimension " + remaining[a]);
      perm.push_back(a);
    }
  Field out = nd::transpose(selected, perm);
  out.shape.resize(ordered.size());
  return out;
}

struct Var {
  Field data;
  std::vector<std::string> dims;
};

Var read_var(const NcFile& f, const std::string& name) {
  Var v;
  v.data.shape = f.var_shape(name);
  v.data.data = f.get_double(name);
  v.dims = f.var_dims(name);
  return v;
}

Field select_var(const NcFile& f, const std::string& name, std::optional<long> t, std::optional<long> l, const std::string& path) {
  Var v = read_var(f, name);
  return select_spatial(std::move(v.data), v.dims, name, t, l, path);
}

Field destagger(Field a, const std::vector<std::string>& dims) {
  auto has = [&](const char* n) {
    return std::any_of(dims.begin(), dims.end(), [&](const std::string& d) { return lower(d) == n; });
  };
  if (has("west_east_stag")) {
    std::size_t nx = a.shape.back(), outer = a.data.size() / nx;
    Field o;
    o.shape = a.shape;
    o.shape.back() = nx - 1;
    o.data.resize(outer * (nx - 1));
    for (std::size_t r = 0; r < outer; ++r)
      for (std::size_t i = 0; i + 1 < nx; ++i) o.data[r * (nx - 1) + i] = 0.5 * (a.data[r * nx + i] + a.data[r * nx + i + 1]);
    a = std::move(o);
  }
  if (has("south_north_stag")) {
    if (a.ndim() < 2) throw DataFormatError("staggered y dimension but no y axis");
    std::size_t nx = a.shape.back(), ny = a.shape[a.ndim() - 2], outer = a.data.size() / (nx * ny);
    Field o;
    o.shape = a.shape;
    o.shape[a.ndim() - 2] = ny - 1;
    o.data.resize(outer * (ny - 1) * nx);
    for (std::size_t r = 0; r < outer; ++r)
      for (std::size_t j = 0; j + 1 < ny; ++j)
        for (std::size_t i = 0; i < nx; ++i)
          o.data[(r * (ny - 1) + j) * nx + i] = 0.5 * (a.data[(r * ny + j) * nx + i] + a.data[(r * ny + j + 1) * nx + i]);
    a = std::move(o);
  }
  return a;
}

Field maximum0(Field a) {
  for (auto& v : a.data) v = std::isnan(v) ? v : std::max(v, 0.0);
  return a;
}

std::optional<Field> select_precipitation(const NcFile& f, std::optional<long> t, std::optional<long> l, const std::string& path) {
  for (const char* name : {"RAINRATE", "PRECIP_RATE", "precipitation_rate", "precip_rate"})
    if (f.has_var(name)) return select_var(f, name, t, l, path);
  std::optional<Var> accum;
  for (const char* name : {"RAINC", "RAINNC", "RAINSH"}) {
    if (!f.has_var(name)) continue;
    Var v = read_var(f, name);
    if (!accum) accum = std::move(v);
    else {
      if (v.dims != accum->dims) throw DataFormatError("WRF accumulated precipitation variables must use matching dimensions");
      for (std::size_t i = 0; i < v.data.data.size(); ++i) accum->data.data[i] += v.data.data[i];
    }
  }
  if (!accum) return std::nullopt;
  long time_axis = -1;
  for (std::size_t a = 0; a < accum->dims.size(); ++a) {
    std::string d = lower(accum->dims[a]);
    if (TIME_DIMS.count(d) || d.rfind("time", 0) == 0) {
      time_axis = static_cast<long>(a);
      break;
    }
  }
  if (time_axis < 0) return maximum0(select_spatial(accum->data, accum->dims, "accumulated_precipitation", t, l, path));
  std::vector<std::string> cur_dims = accum->dims;
  cur_dims.erase(cur_dims.begin() + time_axis);
  const std::size_t ta = static_cast<std::size_t>(time_axis);
  auto frame = [&](std::size_t idx) {
    return select_spatial(nd::take(accum->data, ta, idx), cur_dims, "accumulated_precipitation", 0L, l, path);
  };
  auto delta = [&](std::size_t idx) {
    Field current = frame(idx);
    if (idx == 0) return maximum0(current);
    Field previous = frame(idx - 1);
    for (std::size_t i = 0; i < current.data.size(); ++i) current.data[i] -= previous.data[i];
    return maximum0(current);
  };
  if (!t) {
    Field out;
    std::size_t nt = accum->data.shape[ta];
    for (std::size_t i = 0; i < nt; ++i) {
      Field d = delta(i);
      if (i == 0) {
        out.shape = d.shape;
        out.shape.insert(out.shape.begin(), nt);
      }
      out.data.insert(out.data.end(), d.data.begin(), d.data.end());
    }
    return out;
  }
  return delta(bounded(*t, accum->data.shape[ta]));
}

std::optional<Field> select_optional(const NcFile& f, std::initializer_list<const char*> names, std::optional<long> t, std::optional<long> l,
                                     const std::string& path) {
  for (const char* n : names)
    if (f.has_var(n)) return select_var(f, n, t, l, path);
  return std::nullopt;
}

std::optional<Field> select_temperature_2m_c(const NcFile& f, std::optional<long> t, const std::string& path) {
  auto names = {"T2", "TEMP2", "temperature_2m", "air_temperature_2m", "air_temperature"};
  auto temp = select_optional(f, names, t, 0L, path);
  if (!temp) return std::nullopt;
  std::string units;
  for (const char* n : names)
    if (f.has_var(n)) {
      units = lower(f.att_string(n, "units").value_or(""));
      units.erase(0, units.find_first_not_of(" \t"));
      units.erase(units.find_last_not_of(" \t") + 1);
      break;
    }
  if (units == "c" || units == "degc" || units == "degree_celsius" || units == "degrees_celsius" || units == "celsius") return temp;
  if (units == "k" || units == "kelvin" || num::nanmean(temp->data) > 150.0)
    for (auto& v : temp->data) v = v - 273.15;
  return temp;
}

std::optional<Field> select_rh_2m(const NcFile& f, std::optional<long> t, const std::string& path, const std::optional<Field>& t2c) {
  auto rh = select_optional(f, {"RH2", "relative_humidity_2m", "relative_humidity"}, t, 0L, path);
  if (rh) {
    bool percent = num::nanmax(rh->data) > 1.5;
    for (auto& v : rh->data) v = num::clip(percent ? v / 100.0 : v, 0.0, 1.0);
    return rh;
  }
  if (!t2c) return std::nullopt;
  auto q2 = select_optional(f, {"Q2", "specific_humidity_2m", "specific_humidity"}, t, 0L, path);
  auto ps = select_optional(f, {"PSFC", "surface_pressure", "pressure"}, t, 0L, path);
  if (!q2 || !ps) return std::nullopt;
  Field out = *q2;
  for (std::size_t i = 0; i < out.data.size(); ++i) {
    double q = std::max(q2->data[i], 0.0);
    double p = std::max(ps->data[i], 1.0);
    double tc = t2c->data[i];
    double e = q * p / std::max(0.622 + 0.378 * q, 1.0e-12);
    double es = 611.2 * std::exp((17.67 * tc) / std::max(tc + 243.5, 1.0e-6));
    out.data[i] = num::clip(e / std::max(es, 1.0e-12), 0.0, 1.0);
  }
  return out;
}

std::optional<std::string> decoded_time(const NcFile& f, std::size_t index, bool& available) {
  available = false;
  if (f.has_var("Times")) {
    auto values = f.get_strings("Times");
    if (!values.empty()) {
      available = true;
      std::size_t i = std::min(index, values.size() - 1);
      return iso_utc(values[i]);
    }
  }
  return std::nullopt;
}

std::optional<std::string> cf_time_at(const NcFile& f, std::size_t index) {
  if (!f.has_var("time")) return std::nullopt;
  std::string units = f.att_string("time", "units").value_or("");
  if (lower(units).find("since") == std::string::npos) return std::nullopt;
  auto values = f.get_double("time");
  if (values.empty()) return std::nullopt;
  auto dt = decode_cf_time(values[std::min(index, values.size() - 1)], units);
  if (!dt) return std::nullopt;
  return iso_utc(dt->isoformat());
}

std::optional<std::string> selected_datetime(const NcFile& f, long time_index) {
  std::size_t idx = static_cast<std::size_t>(std::max(time_index, 0L));
  bool avail = false;
  if (auto t = decoded_time(f, idx, avail)) return t;
  if (auto t = cf_time_at(f, idx)) return t;
  for (const char* attr : {"SIMULATION_START_DATE", "START_DATE", "valid_time", "time_datetime"})
    if (auto v = f.att_string("", attr))
      if (auto p = iso_utc(*v)) return p;
  return std::nullopt;
}

std::optional<std::vector<std::string>> selected_datetimes(const NcFile& f) {
  if (f.has_var("Times")) {
    std::vector<std::string> out;
    for (const auto& s : f.get_strings("Times"))
      if (auto p = iso_utc(s)) out.push_back(*p);
    if (out.empty()) return std::nullopt;
    return out;
  }
  if (f.has_var("time")) {
    std::string units = f.att_string("time", "units").value_or("");
    if (lower(units).find("since") != std::string::npos) {
      std::vector<std::string> out;
      for (double v : f.get_double("time"))
        if (auto dt = decode_cf_time(v, units))
          if (auto p = iso_utc(dt->isoformat())) out.push_back(*p);
      if (!out.empty()) return out;
    }
  }
  return std::nullopt;
}

std::optional<std::vector<double>> geopotential_levels(const NcFile& f, std::optional<long> level_index, std::optional<long> time_index) {
  if (!f.has_var("PH") || !f.has_var("PHB")) return std::nullopt;
  auto shape = f.var_shape("PH");
  if (shape != f.var_shape("PHB") || shape.size() != 4) return std::nullopt;
  auto ph = f.get_double("PH"), phb = f.get_double("PHB");
  std::size_t t = time_index ? bounded(*time_index, shape[0]) : 0;
  std::size_t nzs = shape[1], plane = shape[2] * shape[3];
  if (nzs < 2) return std::nullopt;
  std::vector<double> levels;
  std::vector<double> mass(plane);
  for (std::size_t k = 0; k + 1 < nzs; ++k) {
    for (std::size_t c = 0; c < plane; ++c) {
      std::size_t a = (t * nzs + k) * plane + c, b = (t * nzs + k + 1) * plane + c;
      double za = (ph[a] + phb[a]) / 9.80665, zb = (ph[b] + phb[b]) / 9.80665;
      mass[c] = 0.5 * (za + zb);
    }
    levels.push_back(num::nanmean(mass));
  }
  if (!level_index) return levels;
  return std::vector<double>{levels[bounded(*level_index, levels.size())]};
}

std::optional<std::vector<double>> level_meters(const NcFile& f, std::optional<long> level_index, std::optional<long> time_index) {
  for (const char* name : {"height_m", "height", "z", "level", "bottom_top"}) {
    if (!f.has_var(name)) continue;
    auto dims = f.var_dims(name);
    if (dims.size() != 1 || dim_kind(dims[0]) != "level") continue;
    auto values = f.get_double(name);
    if (values.empty()) continue;
    if (!level_index) return values;
    return std::vector<double>{values[bounded(*level_index, values.size())]};
  }
  return geopotential_levels(f, level_index, time_index);
}

bool has_level_dim(const NcFile& f, const char* name) {
  if (!f.has_var(name)) return false;
  for (const auto& d : f.var_dims(name))
    if (dim_kind(d) == "level") return true;
  return false;
}
}  // namespace

// Every gridded variable load_near_surface_wind may read.  They are decoded
// up front by NcFile::prefetch (parallel chunk inflation); names absent from
// the file are ignored and the values are those of the serial read.
const std::vector<std::string>& wrf_prefetch_names() {
  static const std::vector<std::string> names = {
      "XLAT", "XLAT_M", "lat", "latitude", "XLONG", "XLONG_M", "lon", "longitude", "U10", "V10", "WSPD10", "WDIR10",
      "eastward_wind", "u", "U", "northward_wind", "v", "V", "RAINRATE", "PRECIP_RATE", "precipitation_rate", "precip_rate",
      "RAINC", "RAINNC", "RAINSH", "T2", "TEMP2", "temperature_2m", "air_temperature_2m", "air_temperature", "RH2",
      "relative_humidity_2m", "relative_humidity", "Q2", "specific_humidity_2m", "specific_humidity", "PSFC",
      "surface_pressure", "pressure", "PH", "PHB"};
  return names;
}

WRFField load_near_surface_wind(const std::string& path, std::optional<long> time_index, std::optional<long> level_index) {
  NcFile f = NcFile::open(path);
  // Step 0: decode the gridded inputs with the OpenMP team (HDF5 direct
  // chunk reads); the selection logic below then reads them from memory.
  f.prefetch(wrf_prefetch_names());
  WRFField w;
  w.source_path = path;
  auto first = [&](std::initializer_list<const char*> names) -> std::string {
    for (const char* n : names)
      if (f.has_var(n)) return n;
    std::string list;
    for (const char* n : names) list += std::string(list.empty() ? "" : ", ") + n;
    throw DataFormatError("none of variables (" + list + ") found in WRF file " + path);
  };
  std::optional<long> coord_time = time_index ? time_index : std::optional<long>(0);
  w.latitude = select_var(f, first({"XLAT", "XLAT_M", "lat", "latitude"}), coord_time, 0L, path);
  w.longitude = select_var(f, first({"XLONG", "XLONG_M", "lon", "longitude"}), coord_time, 0L, path);
  std::optional<double> diagnostic_height;
  if (f.has_var("U10") && f.has_var("V10")) {
    w.u10m = select_var(f, "U10", time_index, level_index, path);
    w.v10m = select_var(f, "V10", time_index, level_index, path);
  } else if (f.has_var("WSPD10") && f.has_var("WDIR10")) {
    Field ws = select_var(f, "WSPD10", time_index, level_index, path);
    Field wd = select_var(f, "WDIR10", time_index, level_index, path);
    Field u = ws, v = ws;
    for (std::size_t i = 0; i < ws.data.size(); ++i) {
      double theta = (270.0 - wd.data[i]) * (3.141592653589793 / 180.0);
      u.data[i] = ws.data[i] * std::cos(theta);
      v.data[i] = ws.data[i] * std::sin(theta);
    }
    w.u10m = u;
    w.v10m = v;
  }
  bool model_level = (has_level_dim(f, "eastward_wind") || has_level_dim(f, "u") || has_level_dim(f, "U")) &&
                     (has_level_dim(f, "northward_wind") || has_level_dim(f, "v") || has_level_dim(f, "V"));
  auto wind_component = [&](std::initializer_list<const char*> names) {
    std::string n = first(names);
    Var v = read_var(f, n);
    Field sel = select_spatial(std::move(v.data), v.dims, n, time_index, level_index, path);
    return destagger(std::move(sel), v.dims);
  };
  if (!level_index && model_level) {
    w.u = wind_component({"eastward_wind", "u", "U"});
    w.v = wind_component({"northward_wind", "v", "V"});
  } else if (w.u10m && w.v10m) {
    w.u = *w.u10m;
    w.v = *w.v10m;
    diagnostic_height = 10.0;
  } else {
    w.u = wind_component({"eastward_wind", "u", "U"});
    w.v = wind_component({"northward_wind", "v", "V"});
  }
  w.precipitation_rate = select_precipitation(f, time_index, level_index, path);
  w.temperature_2m_c = select_temperature_2m_c(f, time_index, path);
  w.relative_humidity_2m = select_rh_2m(f, time_index, path, w.temperature_2m_c);
  for (const auto& name : f.att_names("")) w.metadata.set(name, f.att_string("", name).value_or(""));
  if (!time_index) {
    if (auto dts = selected_datetimes(f)) {
      w.metadata.set("time_datetime", (*dts)[0]);
      w.metadata.set("time_datetimes", Json(*dts));
    }
  } else if (auto dt = selected_datetime(f, *time_index)) {
    w.metadata.set("time_datetime", *dt);
  }
  w.metadata.set("time_index", time_index ? std::to_string(*time_index) : std::string("all"));
  w.metadata.set("level_index", level_index ? std::to_string(*level_index) : std::string("all"));
  std::optional<std::vector<double>> levels =
      diagnostic_height ? std::optional<std::vector<double>>(std::vector<double>{*diagnostic_height}) : level_meters(f, level_index, time_index);
  if (levels && !levels->empty()) {
    w.metadata.set("level_meters", Json(*levels));
    w.metadata.set("level_meters_kind", diagnostic_height ? "height_above_ground" : "height_above_sea_level");
    w.metadata.set("level_meters_source", diagnostic_height ? "diagnostic_10m_wind" : "wrf_vertical_coordinate");
  }
  w.time_index = time_index.value_or(0);
  return w;
}

long wrf_time_count(const std::string& path) {
  NcFile f = NcFile::open(path);
  for (const char* name : {"Time", "time"})
    if (f.has_dim(name)) return std::max<long>(1, static_cast<long>(f.dim_len(name)));
  for (const auto& var : f.var_names()) {
    auto dims = f.var_dims(var);
    auto shape = f.var_shape(var);
    for (std::size_t a = 0; a < dims.size(); ++a) {
      std::string d = lower(dims[a]);
      if (d == "time" || d == "times" || d == "datetime") return std::max<long>(1, static_cast<long>(shape[a]));
    }
  }
  return 1;
}

Json describe_wrf_input(const std::string& path) {
  namespace fs = std::filesystem;
  Json r = Json::object();
  r.set("component", "spritzwrf");
  r.set("path", path);
  bool exists = fs::exists(path);
  r.set("exists", exists);
  if (!exists) return r;
  r.set("size_bytes", static_cast<long long>(fs::file_size(path)));
  if (!netcdf_available()) {
    r.set("netcdf", "netCDF4 not installed; metadata only");
    return r;
  }
  NcFile f = NcFile::open(path);
  Json dims = Json::object();
  for (const auto& d : f.dim_names()) dims.set(d, static_cast<long long>(f.dim_len(d)));
  r.set("dimensions", dims);
  auto vars = f.var_names();
  std::sort(vars.begin(), vars.end());
  if (vars.size() > 100) vars.resize(100);
  r.set("variables", Json(vars));
  Json attrs = Json::object();
  for (const auto& a : f.att_names("")) attrs.set(a, f.att_string("", a).value_or(""));
  r.set("attrs", attrs);
  return r;
}

}  // namespace sprtzpp::spritzwrf
