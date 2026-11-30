// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzWRF -> SpritzMet frame workflow equivalent to the orchestration in
// ``usecases/common/wind_downscaling_cli.py``:
//   bbox -> symmetric local grid, per-frame WRF extraction, optional linear
//   vertical remapping to configured ASL heights, SpritzMet downscaling,
//   optional linear temporal downscaling, and an atomic rewrite of the
//   accumulated product after every frame (rank 0 only).
// Terrain rasters are supplied pre-resampled on the exact target grid by
// ``tools/sprtzpp_terrain_inputs.py`` (GeoTIFF/COG reading stays in Python).
#include <algorithm>
#include <numeric>
#include <cmath>

#include "sprtzpp/datetime.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/spritzmet.hpp"

namespace sprtzpp::spritzmet {

namespace {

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

void concat(Field& a, const Field& b) {
  a.data.insert(a.data.end(), b.data.begin(), b.data.end());
  a.shape[0] += b.shape[0];
}

LocalMeteorology combine(const std::vector<LocalMeteorology>& items) {
  LocalMeteorology m = items.front();
  bool all10 = true, allt = true, allrh = true;
  for (const auto& it : items) {
    all10 = all10 && it.u10m && it.v10m;
    allt = allt && it.temperature_2m_c;
    allrh = allrh && it.relative_humidity_2m;
  }
  std::vector<std::string> datetimes;
  std::string source;
  for (std::size_t i = 0; i < items.size(); ++i) {
    const auto& it = items[i];
    if (i > 0) {
      concat(m.u, it.u);
      concat(m.v, it.v);
      concat(m.precipitation_rate, it.precipitation_rate);
      if (all10) concat(*m.u10m, *it.u10m), concat(*m.v10m, *it.v10m);
      if (allt) concat(*m.temperature_2m_c, *it.temperature_2m_c);
      if (allrh) concat(*m.relative_humidity_2m, *it.relative_humidity_2m);
    }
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
  std::vector<LocalMeteorology> items;
  std::optional<LocalMeteorology> previous;
  for (std::size_t fi = 0; fi < frames.size(); ++fi) {
    SPRTZ_LOG_INFO("step 2/4 SpritzWRF: loading %s time_index=%ld", frames[fi].first.c_str(), frames[fi].second);
    spritzwrf::WRFField wrf = spritzwrf::load_near_surface_wind(frames[fi].first, frames[fi].second, a.level_index);
    with_vertical_levels(wrf, a.field_z_levels);
    if (!a.json) {
      const Json* td = wrf.metadata.find("time_datetime");
      if (!td || !td->is_string() || td->as_string().empty())
        throw DataFormatError(
            "NetCDF output requires WRF valid-time metadata from SpritzWRF. Provide a WRF file with Times, CF time units, or explicit "
            "global time attributes; Sprtz does not infer scientific datetimes from filenames.");
    }
    LocalMeteorology frame = downscale_wrf_to_local_grid(wrf, o);
    if (!par.is_root()) continue;
    if (previous && a.temporal_resolution_s) {
      auto extra = interpolate_frames(*previous, frame, *a.temporal_resolution_s);
      for (auto& e : extra) items.push_back(std::move(e));
    } else {
      items.push_back(frame);
    }
    previous = frame;
    LocalMeteorology partial = items.size() > 1 ? combine(items) : frame;
    write_local_meteorology(a.output, partial, !a.json);
    SPRTZ_LOG_INFO("step 4/4 output: persisted completed time frame %zu/%zu to %s", fi + 1, frames.size(), a.output.c_str());
  }
  par.barrier();
  return 0;
}

}  // namespace sprtzpp::spritzmet
