// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzWRF -> SpritzMet frame workflow equivalent to the orchestration in
// ``usecases/common/wind_downscaling_cli.py``:
//   bbox -> symmetric local grid, per-frame WRF extraction, optional linear
//   vertical remapping to configured ASL heights, SpritzMet downscaling,
//   optional linear temporal downscaling, frame or row decomposition over
//   MPI ranks / OpenMP threads, and an atomic rewrite of the accumulated
//   product every --checkpoint-interval frames and at the end (rank 0 only).
// Terrain rasters are supplied pre-resampled on the exact target grid by
// ``tools/sprtzpp_terrain_inputs.py`` (GeoTIFF/COG reading stays in Python).
#include <algorithm>
#include <cctype>
#include <cmath>
#include <exception>
#include <iterator>
#include <optional>
#include <numeric>

#if defined(_OPENMP)
#include <omp.h>
#endif

#include "sprtzpp/datetime.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/parallel.hpp"
#include "sprtzpp/spritzmet.hpp"
#include "sprtzpp/profile.hpp"

namespace sprtzpp::spritzmet {

namespace {
// Enables one level of nested OpenMP teams for the guard's lifetime.
class NestedTeams {
 public:
  explicit NestedTeams(bool enable) {
#if defined(_OPENMP)
    previous_ = omp_get_max_active_levels();
    if (enable && previous_ < 2) omp_set_max_active_levels(2);
#else
    (void)enable;
#endif
  }
  ~NestedTeams() {
#if defined(_OPENMP)
    omp_set_max_active_levels(previous_);
#endif
  }
  NestedTeams(const NestedTeams&) = delete;
  NestedTeams& operator=(const NestedTeams&) = delete;

 private:
  int previous_ = 1;
};

// _linear_vertical_remap on a (1, nsrc, ny, nx) cube.
Field linear_vertical_remap(const Field& arr, const std::vector<double>& source_levels, const std::vector<double>& target) {
  const std::size_t nt = arr.shape[0], ns = arr.shape[1], plane = arr.shape[2] * arr.shape[3];
  if (source_levels.size() != ns)
    throw DataFormatError("level_meters contains " + std::to_string(source_levels.size()) + " source heights, but wind has " +
                          std::to_string(ns) + " vertical levels");
  std::vector<std::size_t> order(ns);
  std::iota(order.begin(), order.end(), 0);
  std::stable_sort(order.begin(), order.end(), [&](std::size_t a, std::size_t b) { return source_levels[a] < source_levels[b]; });
  std::vector<double> src(ns);
  for (std::size_t k = 0; k < ns; ++k) src[k] = source_levels[order[k]];
  for (std::size_t k = 1; k < ns; ++k)
    if (src[k] - src[k - 1] <= 0.0) throw DataFormatError("WRF level_meters must be distinct for vertical remapping");
  Field out;
  out.shape = {nt, target.size(), arr.shape[2], arr.shape[3]};
  out.data.assign(nt * target.size() * plane, 0.0);
  for (std::size_t t = 0; t < nt; ++t)
    for (std::size_t ti = 0; ti < target.size(); ++ti) {
      double* dst = out.data.data() + (t * target.size() + ti) * plane;
      if (ns == 1) {
        const double* a = arr.data.data() + (t * ns + order[0]) * plane;
        std::copy(a, a + plane, dst);
        continue;
      }
      std::size_t upper = static_cast<std::size_t>(std::upper_bound(src.begin(), src.end(), target[ti]) - src.begin()), lower;
      if (upper == 0) lower = 0, upper = 1;
      else if (upper >= ns) lower = ns - 2, upper = ns - 1;
      else lower = upper - 1;
      double frac = (target[ti] - src[lower]) / (src[upper] - src[lower]);
      const double* a = arr.data.data() + (t * ns + order[lower]) * plane;
      const double* b = arr.data.data() + (t * ns + order[upper]) * plane;
      for (std::size_t c = 0; c < plane; ++c) dst[c] = a[c] + frac * (b[c] - a[c]);
    }
  return out;
}

Field broadcast_levels(const Field& a, std::size_t nt, std::size_t nz) {
  const std::size_t ny = a.shape[a.ndim() - 2], nx = a.shape.back(), plane = ny * nx;
  Field out;
  out.shape = {nt, nz, ny, nx};
  out.data.resize(nt * nz * plane);
  for (std::size_t t = 0; t < nt; ++t)
    for (std::size_t k = 0; k < nz; ++k) {
      const double* s = a.data.data() + (a.data.size() == plane ? 0 : t * plane);
      std::copy(s, s + plane, out.data.begin() + static_cast<long>((t * nz + k) * plane));
    }
  return out;
}

// _expand_or_remap_wind
Field expand_or_remap(const Field& arr_in, const std::vector<double>& levels, const char* name, Json& md) {
  Field arr = arr_in;
  const std::size_t nz = levels.size();
  if (arr.ndim() == 2) return broadcast_levels(arr, 1, nz);
  if (arr.ndim() == 3) {
    bool streaming = md.contains("level_index") && md.at("level_index").is_string() && md.at("level_index").as_string() == "all" &&
                     !(md.contains("time_index") && md.at("time_index").is_string() && md.at("time_index").as_string() == "all");
    if (streaming) {
      if (arr.shape[0] == nz) {
        arr.shape.insert(arr.shape.begin(), 1);
        return arr;
      }
      if (arr.shape[0] == 1) return broadcast_levels(arr, 1, nz);
      arr.shape.insert(arr.shape.begin(), 1);
    } else {
      Field out;
      std::size_t nt = arr.shape[0], plane = arr.shape[1] * arr.shape[2];
      out.shape = {nt, nz, arr.shape[1], arr.shape[2]};
      for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < nz; ++k) out.data.insert(out.data.end(), arr.data.begin() + static_cast<long>(t * plane),
                                                            arr.data.begin() + static_cast<long>((t + 1) * plane));
      return out;
    }
  }
  if (arr.ndim() == 4) {
    if (arr.shape[1] == 1) {
      Field out;
      std::size_t nt = arr.shape[0], plane = arr.shape[2] * arr.shape[3];
      out.shape = {nt, nz, arr.shape[2], arr.shape[3]};
      for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < nz; ++k) out.data.insert(out.data.end(), arr.data.begin() + static_cast<long>(t * plane),
                                                            arr.data.begin() + static_cast<long>((t + 1) * plane));
      return out;
    }
    if (arr.shape[1] == nz) return arr;
    std::vector<double> src;
    if (const Json* lv = md.find("level_meters"); lv && lv->is_array())
      for (const auto& x : lv->as_array()) src.push_back(x.as_double());
    if (!src.empty() && src.size() == arr.shape[1]) {
      md.set("vertical_level_remapping", "linear_interpolation_from_wrf_levels");
      double mn = *std::min_element(src.begin(), src.end()), mx = *std::max_element(src.begin(), src.end());
      if (levels.front() < mn || levels.back() > mx) md.set("vertical_level_extrapolation", "linear_boundary_extrapolation");
      return linear_vertical_remap(arr, src, levels);
    }
  }
  throw DataFormatError(std::string("--field-z-levels contains ") + std::to_string(nz) + " heights, but " + name +
                        " does not match; use matching WRF levels, WRF level_meters metadata, or load a single near-surface level");
}

// _with_vertical_level_metadata
void with_vertical_levels(spritzwrf::WRFField& wrf, const std::optional<std::vector<double>>& levels) {
  Json& md = wrf.metadata;
  if (!levels) {
    bool streaming = md.contains("level_index") && md.at("level_index").is_string() && md.at("level_index").as_string() == "all" &&
                     !(md.contains("time_index") && md.at("time_index").is_string() && md.at("time_index").as_string() == "all");
    if (streaming && wrf.u.ndim() == 3 && wrf.v.ndim() == 3) {
      wrf.u.shape.insert(wrf.u.shape.begin(), 1);
      wrf.v.shape.insert(wrf.v.shape.begin(), 1);
    }
    return;
  }
  auto old_shape = wrf.u.shape;
  wrf.u = expand_or_remap(wrf.u, *levels, "u", md);
  wrf.v = expand_or_remap(wrf.v, *levels, "v", md);
  md.set("level_meters", Json(*levels));
  md.set("level_meters_source", "usecase01_command_line");
  md.set("level_meters_kind", "height_above_sea_level");
  if (old_shape != wrf.u.shape && !md.contains("vertical_level_expansion"))
    md.set("vertical_level_expansion", "single_near_surface_level_repeated");
}

// Concatenate fields along time: the destination is sized once and the
// values are copied in parallel blocks (a plain copy, so values are those of
// a serial insert).
void concat_all(Field& out, const std::vector<const Field*>& parts) {
  std::size_t total = 0, nt = 0;
  bool shape_only = false;  // a frame whose maps arrived encoded (no data)
  for (const Field* p : parts) {
    total += p->data.size(), nt += p->shape[0];
    shape_only = shape_only || p->data.empty();
  }
  if (shape_only) {
    out.shape = parts.front()->shape;
    out.shape[0] = nt;
    out.data.clear();
    return;
  }
  std::vector<double> data(total);
  std::vector<std::size_t> starts;
  std::size_t at = 0;
  for (const Field* p : parts) starts.push_back(at), at += p->data.size();
  constexpr std::size_t kBlock = 1u << 20;
  std::vector<std::pair<std::size_t, std::size_t>> work;  // (part, block)
  for (std::size_t i = 0; i < parts.size(); ++i)
    for (std::size_t b = 0; b * kBlock < parts[i]->data.size(); ++b) work.emplace_back(i, b);
  const long long n_work = static_cast<long long>(work.size());
#pragma omp parallel for schedule(static)
  for (long long w = 0; w < n_work; ++w) {
    const auto [i, b] = work[static_cast<std::size_t>(w)];
    const auto& src = parts[i]->data;
    const std::size_t lo = b * kBlock, hi = std::min(src.size(), lo + kBlock);
    std::copy(src.begin() + static_cast<long>(lo), src.begin() + static_cast<long>(hi), data.begin() + static_cast<long>(starts[i] + lo));
  }
  out.shape = parts.front()->shape;
  out.shape[0] = nt;
  out.data = std::move(data);
}

std::string resolve_frame_decomposition(const std::string& requested, std::size_t n_frames, std::size_t ranks, bool coupled_physics) {
  std::string mode = requested;
  std::transform(mode.begin(), mode.end(), mode.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  // Other decomposition names accepted by the shared CLI map to auto.
  if (mode != "frames" && mode != "rows") mode = "auto";
  // ``rows`` parallelises only the IDW stage: the row-coupled wind physics
  // (mass consistency, shear) runs on the gathered field on rank 0.  With
  // that physics enabled whole frames are faster even when some ranks idle.
  if (mode == "auto") return n_frames >= ranks || (coupled_physics && n_frames > 1) ? "frames" : "rows";
  return mode;
}

// Frame transfer for the MPI frame decomposition: a JSON header (metadata,
// strings and field shapes) plus one contiguous double payload.
// ``values`` false sends the shape only (the maps travel encoded).
void pack_field(Json& fields, std::vector<double>& payload, const std::string& name, const Field& f, bool values) {
  Json entry = Json::object();
  entry.set("name", name);
  Json shape = Json::array();
  for (std::size_t n : f.shape) shape.push_back(Json(static_cast<long long>(n)));
  entry.set("shape", shape);
  if (!values) entry.set("values", false);
  fields.push_back(entry);
  if (values) payload.insert(payload.end(), f.data.begin(), f.data.end());
}

// Drop the time-dependent field values of a frame whose maps are encoded.
void drop_field_values(LocalMeteorology& m) {
  for (Field* f : {&m.u, &m.v, &m.precipitation_rate}) std::vector<double>().swap(f->data);
  for (auto* f : {&m.u10m, &m.v10m, &m.temperature_2m_c, &m.relative_humidity_2m})
    if (*f) std::vector<double>().swap((*f)->data);
}

std::string pack_frame(const LocalMeteorology& m, std::vector<double>& payload, bool values = true) {
  Json h = Json::object();
  h.set("nx", static_cast<long long>(m.nx));
  h.set("ny", static_cast<long long>(m.ny));
  h.set("center_lat", m.center_lat);
  h.set("center_lon", m.center_lon);
  h.set("dx_m", m.dx_m);
  h.set("dy_m", m.dy_m);
  h.set("source", m.source);
  if (m.valid_datetime_utc) h.set("valid_datetime_utc", *m.valid_datetime_utc);
  if (m.valid_datetimes_utc) h.set("valid_datetimes_utc", Json(*m.valid_datetimes_utc));
  h.set("metadata", m.metadata);
  Json fields = Json::array();
  const std::size_t plane = m.x.size();
  for (const auto* pair : {&m.x, &m.y, &m.latitude, &m.longitude}) payload.insert(payload.end(), pair->begin(), pair->end());
  h.set("plane", static_cast<long long>(plane));
  pack_field(fields, payload, "u", m.u, values);
  pack_field(fields, payload, "v", m.v, values);
  pack_field(fields, payload, "precipitation_rate", m.precipitation_rate, values);
  if (m.u10m) pack_field(fields, payload, "u10m", *m.u10m, values);
  if (m.v10m) pack_field(fields, payload, "v10m", *m.v10m, values);
  if (m.temperature_2m_c) pack_field(fields, payload, "temperature_2m_c", *m.temperature_2m_c, values);
  if (m.relative_humidity_2m) pack_field(fields, payload, "relative_humidity_2m", *m.relative_humidity_2m, values);
  h.set("fields", fields);
  return h.dump(-1, false);
}

LocalMeteorology unpack_frame(const std::string& header, const std::vector<double>& payload) {
  Json h = Json::parse(header);
  LocalMeteorology m;
  m.nx = static_cast<std::size_t>(h.at("nx").as_int());
  m.ny = static_cast<std::size_t>(h.at("ny").as_int());
  m.center_lat = h.at("center_lat").as_double();
  m.center_lon = h.at("center_lon").as_double();
  m.dx_m = h.at("dx_m").as_double();
  m.dy_m = h.at("dy_m").as_double();
  m.source = h.at("source").as_string();
  if (const Json* v = h.find("valid_datetime_utc")) m.valid_datetime_utc = v->as_string();
  if (const Json* v = h.find("valid_datetimes_utc")) {
    std::vector<std::string> values;
    for (const auto& item : v->as_array()) values.push_back(item.as_string());
    m.valid_datetimes_utc = values;
  }
  m.metadata = h.at("metadata");
  const std::size_t plane = static_cast<std::size_t>(h.at("plane").as_int());
  std::size_t off = 0;
  for (auto* vec : {&m.x, &m.y, &m.latitude, &m.longitude}) {
    vec->assign(payload.begin() + static_cast<long>(off), payload.begin() + static_cast<long>(off + plane));
    off += plane;
  }
  for (const auto& entry : h.at("fields").as_array()) {
    Field f;
    std::size_t n = 1;
    for (const auto& d : entry.at("shape").as_array()) {
      f.shape.push_back(static_cast<std::size_t>(d.as_int()));
      n *= f.shape.back();
    }
    const Json* values = entry.find("values");
    if (!values || values->as_bool()) {
      if (off + n > payload.size()) throw DataFormatError("truncated MPI frame payload");
      f.data.assign(payload.begin() + static_cast<long>(off), payload.begin() + static_cast<long>(off + n));
      off += n;
    }
    const std::string name = entry.at("name").as_string();
    if (name == "u") m.u = std::move(f);
    else if (name == "v") m.v = std::move(f);
    else if (name == "precipitation_rate") m.precipitation_rate = std::move(f);
    else if (name == "u10m") m.u10m = std::move(f);
    else if (name == "v10m") m.v10m = std::move(f);
    else if (name == "temperature_2m_c") m.temperature_2m_c = std::move(f);
    else if (name == "relative_humidity_2m") m.relative_humidity_2m = std::move(f);
  }
  return m;
}

LocalMeteorology combine(const std::vector<LocalMeteorology>& items) {
  // Step 1: metadata and small fields from the first frame; the large time
  // series are filled by concat_all below instead of being copied twice.
  LocalMeteorology m;
  {
    const LocalMeteorology& first = items.front();
    m.x = first.x;
    m.y = first.y;
    m.latitude = first.latitude;
    m.longitude = first.longitude;
    m.ny = first.ny;
    m.nx = first.nx;
    m.center_lat = first.center_lat;
    m.center_lon = first.center_lon;
    m.dx_m = first.dx_m;
    m.dy_m = first.dy_m;
    m.metadata = first.metadata;
    m.source = first.source;
    m.valid_datetime_utc = first.valid_datetime_utc;
    m.valid_datetimes_utc = first.valid_datetimes_utc;
  }
  bool all10 = true, allt = true, allrh = true;
  for (const auto& it : items) {
    all10 = all10 && it.u10m && it.v10m;
    allt = allt && it.temperature_2m_c;
    allrh = allrh && it.relative_humidity_2m;
  }
  std::vector<std::string> datetimes;
  std::string source;
  // Step 2: concatenate every time series along time.
  auto gather = [&](auto member) {
    std::vector<const Field*> parts;
    for (const auto& it : items) parts.push_back(member(it));
    Field f;
    concat_all(f, parts);
    return f;
  };
  m.u = gather([](const LocalMeteorology& it) { return &it.u; });
  m.v = gather([](const LocalMeteorology& it) { return &it.v; });
  m.precipitation_rate = gather([](const LocalMeteorology& it) { return &it.precipitation_rate; });
  if (all10) {
    m.u10m = gather([](const LocalMeteorology& it) { return &*it.u10m; });
    m.v10m = gather([](const LocalMeteorology& it) { return &*it.v10m; });
  }
  if (allt) m.temperature_2m_c = gather([](const LocalMeteorology& it) { return &*it.temperature_2m_c; });
  if (allrh) m.relative_humidity_2m = gather([](const LocalMeteorology& it) { return &*it.relative_humidity_2m; });
  for (std::size_t i = 0; i < items.size(); ++i) {
    const auto& it = items[i];
    source += (i ? ";" : "") + it.source;
    if (it.valid_datetimes_utc && !it.valid_datetimes_utc->empty())
      datetimes.insert(datetimes.end(), it.valid_datetimes_utc->begin(), it.valid_datetimes_utc->end());
    else if (it.valid_datetime_utc)
      datetimes.push_back(*it.valid_datetime_utc);
  }
  if (!all10) m.u10m.reset(), m.v10m.reset();
  if (!allt) m.temperature_2m_c.reset();
  if (!allrh) m.relative_humidity_2m.reset();
  m.source = source;
  if (!datetimes.empty()) {
    m.valid_datetime_utc = datetimes.front();
    m.valid_datetimes_utc = datetimes;
  } else {
    m.valid_datetimes_utc.reset();
  }
  return m;
}

std::optional<Field> blend(const std::optional<Field>& a, const std::optional<Field>& b, double f) {
  if (!a || !b) return std::nullopt;
  Field o = *b;
  for (std::size_t i = 0; i < o.data.size(); ++i) o.data[i] = a->data[i] + f * (b->data[i] - a->data[i]);
  return o;
}

std::vector<LocalMeteorology> interpolate_frames(const LocalMeteorology& earlier, const LocalMeteorology& later, double interval_s) {
  if (interval_s <= 0.0) throw ConfigurationError("--temporal-resolution-s must be positive");
  if (!earlier.valid_datetime_utc || !later.valid_datetime_utc)
    throw ConfigurationError("temporal downscaling requires absolute UTC valid times on every input frame");
  auto start = parse_iso_datetime(*earlier.valid_datetime_utc), stop = parse_iso_datetime(*later.valid_datetime_utc);
  if (!start || !stop) throw ConfigurationError("invalid frame valid time");
  double span = stop->utc_seconds_f() - start->utc_seconds_f();
  if (span <= 0.0) throw ConfigurationError("WRF valid times must be strictly increasing for temporal downscaling");
  std::vector<double> offsets;
  std::size_t n = static_cast<std::size_t>(std::max(0.0, std::ceil((span - interval_s) / interval_s)));
  for (std::size_t i = 0; i < n; ++i) offsets.push_back(interval_s + static_cast<double>(i) * interval_s);
  offsets.push_back(span);
  std::vector<LocalMeteorology> out;
  for (double off : offsets) {
    double f = off / span;
    std::string valid = start->plus_seconds(off).isoformat();
    if (valid.size() >= 6 && valid.compare(valid.size() - 6, 6, "+00:00") == 0) valid = valid.substr(0, valid.size() - 6) + "Z";
    LocalMeteorology m = later;
    m.u = *blend(earlier.u, later.u, f);
    m.v = *blend(earlier.v, later.v, f);
    m.precipitation_rate = *blend(earlier.precipitation_rate, later.precipitation_rate, f);
    m.u10m = blend(earlier.u10m, later.u10m, f);
    m.v10m = blend(earlier.v10m, later.v10m, f);
    m.temperature_2m_c = blend(earlier.temperature_2m_c, later.temperature_2m_c, f);
    m.relative_humidity_2m = blend(earlier.relative_humidity_2m, later.relative_humidity_2m, f);
    m.valid_datetime_utc = valid;
    m.valid_datetimes_utc = std::vector<std::string>{valid};
    m.metadata.set("temporal_downscaling", "linear");
    m.metadata.set("temporal_resolution_seconds", interval_s);
    m.metadata.set("temporal_source_interval_seconds", span);
    out.push_back(std::move(m));
  }
  return out;
}

// Terrain inputs prepared by tools/sprtzpp_terrain_inputs.py.
void read_terrain_inputs(const std::string& path, std::size_t ny, std::size_t nx, DownscaleOptions& o) {
  NcFile f = NcFile::open(path);
  for (const char* name : {"dem_elevation_m", "land_cover"}) {
    if (!f.has_var(name)) continue;
    auto shape = f.var_shape(name);
    if (shape.size() != 2 || shape[0] != ny || shape[1] != nx)
      throw DataFormatError(std::string("terrain input ") + name + " does not match the SpritzMet target grid");
    auto values = f.get_double(name);
    if (std::string(name) == "dem_elevation_m") o.dem_elevation_m = values;
    else o.land_cover = values;
  }
  if (auto md = f.att_string("", "sprtzpp_terrain_metadata_json"); md && !md->empty()) o.terrain_input_metadata = Json::parse(*md);
  SPRTZ_LOG_INFO("SpritzMet: terrain inputs loaded from %s dem=%s land_cover=%s", path.c_str(), o.dem_elevation_m ? "True" : "False",
                 o.land_cover ? "True" : "False");
}

}  // namespace

int run_wind_workflow(const WindWorkflowOptions& a) {
  auto& par = Parallel::instance();
  if (a.advanced_physics) {
    if (!std::isfinite(a.bulk_richardson_number)) throw ConfigurationError("--bulk-richardson-number must be finite");
    if (a.mass_consistency_iterations < 0) throw ConfigurationError("--mass-consistency-iterations must be non-negative");
    if (!(a.mass_consistency_relaxation > 0.0 && a.mass_consistency_relaxation <= 1.0))
      throw ConfigurationError("--mass-consistency-relaxation must be in (0, 1]");
  }
  if (a.dx <= 0 || a.dy <= 0) throw ConfigurationError("--dx and --dy must be positive");
  // Grid resolution: center mode or conservative bbox snapping.
  double clat, clon;
  long nx = a.nx, ny = a.ny;
  bool bbox = a.south || a.north || a.west || a.east;
  if (!bbox) {
    if (!a.center_lat || !a.center_lon)
      throw ConfigurationError("--center-lat and --center-lon are required when --south/--north/--west/--east are omitted");
    if (nx < 2 || ny < 2) throw ConfigurationError("--nx and --ny must be at least 2");
    clat = *a.center_lat;
    clon = *a.center_lon;
  } else {
    if (!(a.south && a.north && a.west && a.east))
      throw ConfigurationError("--south, --north, --west, and --east must be supplied together");
    if (!(*a.south < *a.north) || !(*a.west < *a.east)) throw ConfigurationError("bounding box must satisfy south < north and west < east");
    clat = (*a.south + *a.north) / 2.0;
    clon = (*a.west + *a.east) / 2.0;
    LocalAEQD proj(clat, clon);
    double mx = 0, my = 0;
    for (double lon : {*a.west, *a.east})
      for (double lat : {*a.south, *a.north}) {
        auto xy = proj.forward(lon, lat);
        mx = std::max(mx, std::fabs(xy.first));
        my = std::max(my, std::fabs(xy.second));
      }
    double half_x = std::ceil(mx / a.dx) * a.dx, half_y = std::ceil(my / a.dy) * a.dy;
    nx = static_cast<long>(std::nearbyint(2.0 * half_x / a.dx)) + 1;
    ny = static_cast<long>(std::nearbyint(2.0 * half_y / a.dy)) + 1;
    SPRTZ_LOG_INFO("bbox mode: requested south=%s north=%s west=%s east=%s; adjusted grid center=(%s, %s), nx=%ld, ny=%ld",
                   py_float_repr(*a.south).c_str(), py_float_repr(*a.north).c_str(), py_float_repr(*a.west).c_str(),
                   py_float_repr(*a.east).c_str(), py_float_repr(clat).c_str(), py_float_repr(clon).c_str(), nx, ny);
  }
  if (a.field_z_levels) {
    const auto& L = *a.field_z_levels;
    if (L.empty()) throw ConfigurationError("vertical levels must contain at least one height");
    for (std::size_t i = 0; i < L.size(); ++i) {
      if (L[i] <= 0.0) throw ConfigurationError("vertical levels must be positive metres above sea level");
      if (i && L[i] <= L[i - 1]) throw ConfigurationError("vertical levels must be strictly increasing");
    }
  }
  if (a.wrf_paths.empty()) throw ConfigurationError("WRF input file is required (--wrf or --date)");
  std::vector<std::pair<std::string, long>> frames;
  for (const auto& p : a.wrf_paths) {
    if (a.time_index) frames.emplace_back(p, *a.time_index);
    else
      for (long i = 0, n = spritzwrf::wrf_time_count(p); i < n; ++i) frames.emplace_back(p, i);
  }
  DownscaleOptions o;
  o.center_lat = clat;
  o.center_lon = clon;
  o.nx = nx;
  o.ny = ny;
  o.dx_m = a.dx;
  o.dy_m = a.dy;
  o.downscaling_mode = a.downscaling_mode;
  o.gpu_backend = a.gpu_backend;
  if (a.terrain_inputs) read_terrain_inputs(*a.terrain_inputs, static_cast<std::size_t>(ny), static_cast<std::size_t>(nx), o);
  if (a.station_measurements) o.stations = read_station_measurements_csv(*a.station_measurements, clat, clon);
  if (a.advanced_physics) {
    WindPhysics p;
    p.stability = true;
    p.bulk_richardson_number = a.bulk_richardson_number;
    p.mass_consistency = true;
    p.iterations = a.mass_consistency_iterations;
    p.relaxation = a.mass_consistency_relaxation;
    o.physics = p;
  }
  SPRTZ_LOG_INFO("step 3/4 SpritzMet: downscale_wrf_to_local_grid frames=%zu grid=%ldx%ld", frames.size(), nx, ny);
  // Time-frame scheduling (usecases/common/wind_downscaling_cli.py):
  //   frames: whole frames go to MPI ranks and, when there are enough frames,
  //           to OpenMP threads; every frame runs the serial kernel, so the
  //           product is bit-identical to a serial run;
  //   rows:   every frame is split by target rows across ranks (IDW only).
  const std::size_t n_frames = frames.size();
  const std::size_t ranks = static_cast<std::size_t>(par.size());
  std::string decomposition = resolve_frame_decomposition(a.decomposition, n_frames, ranks, o.physics.has_value());
  const int omp = Parallel::omp_threads();
  std::size_t workers = 1;
  // OpenMP over frames, capped at the frames each rank owns (ceil) as in
  // Python: with fewer frames than threads the remaining threads would
  // otherwise fall back to fine-grained kernel loops, which scale poorly.
  if (decomposition == "frames" && omp > 1 && a.gpu_backend == "numpy")
    workers = std::min(static_cast<std::size_t>(omp), (n_frames + ranks - 1) / ranks);
  workers = std::max<std::size_t>(workers, 1);
  const std::size_t batch_size = decomposition == "frames" ? ranks * workers : 1;
  const long checkpoint_interval = std::max(0L, a.checkpoint_interval);
  SPRTZ_LOG_INFO("time-frame scheduling: decomposition=%s mpi_ranks=%zu workers_per_rank=%zu frames=%zu checkpoint_interval=%ld",
                 decomposition.c_str(), ranks, workers, n_frames, checkpoint_interval);
  auto load_frame = [&](std::size_t fi) {
    SPRTZ_LOG_INFO("step 2/4 SpritzWRF: loading %s time_index=%ld", frames[fi].first.c_str(), frames[fi].second);
    profile::ScopedPhase load_phase("spritzmet.load_wrf");
    spritzwrf::WRFField wrf = spritzwrf::load_near_surface_wind(frames[fi].first, frames[fi].second, a.level_index);
    with_vertical_levels(wrf, a.field_z_levels);
    if (!a.json) {
      const Json* td = wrf.metadata.find("time_datetime");
      if (!td || !td->is_string() || td->as_string().empty())
        throw DataFormatError(
            "NetCDF output requires WRF valid-time metadata from SpritzWRF. Provide a WRF file with Times, CF time units, or explicit "
            "global time attributes; Sprtz does not infer scientific datetimes from filenames.");
    }
    return wrf;
  };
  std::vector<LocalMeteorology> items;
  // MPI frames: each rank encodes the map chunks of the frames it computed
  // (the NetCDF filter pipeline), so rank 0 stores chunks instead of
  // compressing every frame itself.  Aligned with ``items``.
  const bool encode_on_ranks = par.enabled() && decomposition == "frames" && !a.json && !a.temporal_resolution_s &&
                               h5direct::available() && netcdf_available();
  std::vector<std::optional<EncodedMaps>> items_encoded;
  std::vector<EncodedMaps> batch_encoded;
  std::optional<LocalMeteorology> previous;
  long since_checkpoint = 0;
  std::size_t written = 0;
  for (std::size_t batch_start = 0; batch_start < n_frames; batch_start += batch_size) {
    const std::size_t batch_stop = std::min(n_frames, batch_start + batch_size);
    std::vector<LocalMeteorology> batch_frames;
    if (decomposition == "frames") {
      // This rank owns the contiguous slots [rank*workers, (rank+1)*workers).
      std::vector<std::size_t> own;
      for (std::size_t fi = batch_start; fi < batch_stop; ++fi)
        if ((fi - batch_start) / workers == static_cast<std::size_t>(par.rank())) own.push_back(fi);
      // Frames are loaded concurrently: NetCDF-C/HDF5 calls are serialised
      // by the library lock, while chunk inflation (NcFile::prefetch), field
      // selection and destaggering run on the frame's own threads.
      std::vector<spritzwrf::WRFField> inputs(own.size());
      {
        profile::ScopedPhase read_phase("spritzmet.read_frames(wall)");
        const long long n_load = static_cast<long long>(own.size());
        const int load_workers = static_cast<int>(std::min<std::size_t>(own.size(), static_cast<std::size_t>(std::max(omp, 1))));
        const int load_inner = std::max(1, omp / std::max(load_workers, 1));
        NestedTeams nested_load(load_workers > 1 && load_inner > 1);
        std::string load_error;
#pragma omp parallel for schedule(dynamic, 1) num_threads(load_workers) proc_bind(spread) if (load_workers > 1)
        for (long long j = 0; j < n_load; ++j) {
          if (load_workers > 1) Parallel::set_omp_threads(load_inner);
          try {
            inputs[static_cast<std::size_t>(j)] = load_frame(own[static_cast<std::size_t>(j)]);
          } catch (const std::exception& e) {
#pragma omp critical(sprtzpp_frame_load_failure)
            if (load_error.empty()) load_error = e.what();
          }
        }
        Parallel::set_omp_threads(omp);
        if (!load_error.empty()) throw DataFormatError(load_error);
      }
      std::vector<LocalMeteorology> computed(own.size());
      profile::ScopedPhase compute_phase("spritzmet.downscale_frames(wall)");
      const bool was_enabled = par.set_enabled(false);
      std::exception_ptr failure;
      const long long n_own = static_cast<long long>(own.size());
      // Two-level parallelism: frames over ``workers`` threads spread across
      // the places, and the threads left over (omp / workers per frame) run
      // the frame's own kernel loops (Jacobi sweeps, IDW, divergence) in a
      // nested team.  Every kernel loop is element-independent, so values do
      // not depend on either level.
      const int inner = workers > 1 ? std::max(1, omp / static_cast<int>(workers)) : omp;
      const NestedTeams nested(workers > 1 && inner > 1);
#pragma omp parallel for schedule(dynamic, 1) num_threads(static_cast<int>(workers)) proc_bind(spread) if (workers > 1)
      for (long long j = 0; j < n_own; ++j) {
        Parallel::set_omp_threads(inner);
        try {
          computed[static_cast<std::size_t>(j)] = downscale_wrf_to_local_grid(inputs[static_cast<std::size_t>(j)], o);
        } catch (...) {
#pragma omp critical(sprtzpp_frame_failure)
          if (!failure) failure = std::current_exception();
        }
      }
      compute_phase.stop();
      par.set_enabled(was_enabled);
      if (failure) std::rethrow_exception(failure);
      if (par.enabled()) {
        // Rank 0 receives every other rank's frames in slot order.
        const int tag = 7100;
        if (par.is_root()) {
          batch_encoded.clear();
          for (auto& f : computed) {
            if (encode_on_ranks) {
              profile::ScopedPhase encode_phase("spritzmet.encode_chunks");
              batch_encoded.push_back(encode_product_maps(f, a.netcdf_deflate_level));
              if (product_maps_chunked(f.ny, f.nx)) drop_field_values(f);
            }
            batch_frames.push_back(std::move(f));
          }
          profile::ScopedPhase receive_phase("spritzmet.receive_frames");
          for (std::size_t fi = batch_start + workers; fi < batch_stop; ++fi) {
            int source = static_cast<int>((fi - batch_start) / workers);
            std::string header;
            std::vector<double> payload;
            par.recv(header, source, tag);
            par.recv(payload, source, tag);
            batch_frames.push_back(unpack_frame(header, payload));
            if (encode_on_ranks) {
              std::string chunks;
              par.recv(chunks, source, tag);
              batch_encoded.push_back(unpack_encoded_maps(chunks));
            }
          }
        } else {
          for (const auto& f : computed) {
            // With every map encoded here, rank 0 needs only the frame's
            // shapes and metadata, not its raw field values.
            const bool values = !(encode_on_ranks && product_maps_chunked(f.ny, f.nx));
            std::vector<double> payload;
            std::string header = pack_frame(f, payload, values);
            std::string chunks;
            if (encode_on_ranks) {
              profile::ScopedPhase encode_phase("spritzmet.encode_chunks");
              chunks = pack_encoded_maps(encode_product_maps(f, a.netcdf_deflate_level));
            }
            par.send(header, 0, tag);
            par.send(payload, 0, tag);
            if (encode_on_ranks) par.send(chunks, 0, tag);
          }
        }
        for (auto& f : batch_frames) f.metadata.set("parallel", "mpi-frames");
      } else {
        batch_frames = std::move(computed);
      }
    } else {
      spritzwrf::WRFField wrf = load_frame(batch_start);
      LocalMeteorology frame = downscale_wrf_to_local_grid(wrf, o);
      if (par.is_root()) batch_frames.push_back(std::move(frame));
    }
    if (!par.is_root()) continue;
    for (std::size_t bf = 0; bf < batch_frames.size(); ++bf) {
      auto& frame = batch_frames[bf];
      if (!a.temporal_resolution_s) {
        // No temporal downscaling: the previous frame is never needed.
        items.push_back(std::move(frame));
        items_encoded.push_back(bf < batch_encoded.size() ? std::optional<EncodedMaps>(std::move(batch_encoded[bf])) : std::nullopt);
        continue;
      }
      if (previous) {
        auto extra = interpolate_frames(*previous, frame, *a.temporal_resolution_s);
        for (auto& e : extra) items.push_back(std::move(e));
      } else {
        items.push_back(frame);
      }
      previous = std::move(frame);
    }
    since_checkpoint += static_cast<long>(batch_frames.size());
    // Intermediate checkpoints keep a CF-valid partial product on disk.
    const bool last = batch_stop >= n_frames;
    if (last || (checkpoint_interval > 0 && since_checkpoint >= checkpoint_interval)) {
      // First write creates the product atomically; later checkpoints append
      // only the new frames (O(frames) total I/O) and fall back to a rewrite.
      profile::ScopedPhase write_phase("spritzmet.write");
      // Pre-encoded chunks of frames [from, items.size()) in frame order,
      // when every one of them has them.
      auto encoded_from = [&](std::size_t from) -> std::optional<EncodedMaps> {
        if (items_encoded.size() != items.size()) return std::nullopt;
        EncodedMaps merged;
        for (std::size_t i = from; i < items.size(); ++i) {
          if (!items_encoded[i]) return std::nullopt;
          for (auto& [name, chunks] : *items_encoded[i]) {
            auto& dst = merged[name];
            dst.insert(dst.end(), std::make_move_iterator(chunks.begin()), std::make_move_iterator(chunks.end()));
          }
        }
        return merged;
      };
      bool appended = false;
      if (!a.json && written > 0) {
        std::vector<LocalMeteorology> tail(items.begin() + static_cast<long>(written), items.end());
        std::string source;
        for (std::size_t i = 0; i < items.size(); ++i) source += (i ? ";" : "") + items[i].source;
        auto enc = encoded_from(written);
        profile::ScopedPhase combine_phase("spritzmet.combine");
        LocalMeteorology joined = tail.size() > 1 ? combine(tail) : tail.front();
        combine_phase.stop();
        appended = append_local_meteorology(a.output, joined, written, source, a.netcdf_deflate_level, enc ? &*enc : nullptr);
      }
      if (!appended) {
        profile::ScopedPhase combine_phase("spritzmet.combine");
        LocalMeteorology partial = items.size() > 1 ? combine(items) : items.front();
        combine_phase.stop();
        auto enc = written == 0 ? encoded_from(0) : std::nullopt;
        write_local_meteorology(a.output, partial, !a.json, a.netcdf_deflate_level, enc ? &*enc : nullptr);
      }
      // Encoded chunks are consumed once stored.
      for (std::size_t i = written; i < items_encoded.size(); ++i) items_encoded[i].reset();
      written = items.size();
      since_checkpoint = 0;
      SPRTZ_LOG_INFO("step 4/4 output: persisted completed time frame %zu/%zu to %s", batch_stop, n_frames, a.output.c_str());
    }
  }
  par.barrier();
  return 0;
}

}  // namespace sprtzpp::spritzmet
