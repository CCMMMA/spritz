// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf_cf.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <set>
#include <sstream>

#include "sprtzpp/config.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/numerics.hpp"

namespace sprtzpp {
namespace fs = std::filesystem;

// ------------------------------------------------------------------ Field
Field Field::zeros(std::vector<std::size_t> shape, double fill) {
  Field f;
  std::size_t n = 1;
  for (auto s : shape) n *= s;
  f.shape = std::move(shape);
  f.data.assign(n, fill);
  return f;
}

namespace {
void flatten(const Json& v, std::size_t depth, std::vector<std::size_t>& shape, std::vector<double>& out) {
  if (v.is_array()) {
    const auto& a = v.as_array();
    if (shape.size() <= depth) shape.push_back(a.size());
    else if (shape[depth] != a.size()) throw DataFormatError("ragged nested list in meteorology field");
    for (const auto& item : a) flatten(item, depth + 1, shape, out);
  } else {
    out.push_back(v.is_null() ? std::nan("") : v.as_double());
  }
}
Json nest(const std::vector<std::size_t>& shape, const double* data, std::size_t dim) {
  Json arr = Json::array();
  std::size_t stride = 1;
  for (std::size_t d = dim + 1; d < shape.size(); ++d) stride *= shape[d];
  for (std::size_t i = 0; i < shape[dim]; ++i) {
    if (dim + 1 == shape.size()) arr.push_back(Json(data[i]));
    else arr.push_back(nest(shape, data + i * stride, dim + 1));
  }
  return arr;
}
}  // namespace

Field Field::from_json(const Json& value) {
  Field f;
  if (!value.is_array()) {
    f.data.push_back(value.as_double());
    return f;
  }
  flatten(value, 0, f.shape, f.data);
  return f;
}

Json Field::to_json() const {
  if (shape.empty()) return data.empty() ? Json() : Json(data[0]);
  return nest(shape, data.data(), 0);
}

// ------------------------------------------------------------ CF helpers
void annotate_local_x(NcFile& f, int var, const std::string& long_name) {
  f.att_text(var, "standard_name", "projection_x_coordinate");
  f.att_text(var, "long_name", long_name);
  f.att_text(var, "units", "m");
  f.att_text(var, "axis", "X");
}
void annotate_local_y(NcFile& f, int var, const std::string& long_name) {
  f.att_text(var, "standard_name", "projection_y_coordinate");
  f.att_text(var, "long_name", long_name);
  f.att_text(var, "units", "m");
  f.att_text(var, "axis", "Y");
}
void annotate_latitude(NcFile& f, int var) {
  f.att_text(var, "standard_name", "latitude");
  f.att_text(var, "long_name", "latitude");
  f.att_text(var, "units", "degrees_north");
}
void annotate_longitude(NcFile& f, int var) {
  f.att_text(var, "standard_name", "longitude");
  f.att_text(var, "long_name", "longitude");
  f.att_text(var, "units", "degrees_east");
}
void annotate_height(NcFile& f, int var, const std::string& long_name) {
  f.att_text(var, "standard_name", "height");
  f.att_text(var, "long_name", long_name);
  f.att_text(var, "units", "m");
  f.att_text(var, "axis", "Z");
  f.att_text(var, "positive", "up");
}
void annotate_surface_altitude(NcFile& f, int var) {
  f.att_text(var, "standard_name", "surface_altitude");
  f.att_text(var, "long_name", "surface altitude above mean sea level");
  f.att_text(var, "units", "m");
  f.att_text(var, "positive", "up");
  f.att_text(var, "coordinates", "latitude longitude");
}

std::string spatiotemporal_coordinates(const std::vector<std::string>& names) {
  auto has = [&](const char* n) { return std::find(names.begin(), names.end(), n) != names.end(); };
  std::vector<std::string> coords;
  if (has("time")) coords.push_back("time");
  if (has("z")) coords.push_back("z");
  if (has("field_z")) coords.push_back("field_z");
  if (!has("latitude") && (has("y") || has("field_y"))) coords.push_back(has("y") ? "latitude" : "field_latitude");
  if (!has("longitude") && (has("x") || has("field_x"))) coords.push_back(has("x") ? "longitude" : "field_longitude");
  std::string out;
  for (std::size_t i = 0; i < coords.size(); ++i) out += (i ? " " : "") + coords[i];
  return out;
}

std::optional<std::string> cf_time_units(const std::string& value) {
  auto dt = parse_utc_datetime(value);
  if (!dt) return std::nullopt;
  return "seconds since " + dt->cf_stamp_utc() + " UTC";
}

int write_cf_time_coordinate(NcFile& f, std::size_t ntime, const std::vector<std::string>& datetimes,
                             const std::string& long_name) {
  int t = f.def_var("time", nct::DOUBLE, {"time"});
  f.att_text(t, "standard_name", "time");
  f.att_text(t, "long_name", long_name);
  f.att_text(t, "axis", "T");
  f.att_text(t, "calendar", "proleptic_gregorian");
  std::vector<DateTime> parsed;
  for (const auto& s : datetimes)
    if (auto dt = parse_utc_datetime(s)) parsed.push_back(*dt);
  if (!parsed.empty()) {
    const DateTime base = parsed[0];
    f.att_text(t, "units", "seconds since " + base.cf_stamp_utc() + " UTC");
    std::vector<DateTime> padded(parsed.begin(), parsed.begin() + static_cast<long>(std::min(parsed.size(), ntime)));
    while (padded.size() < ntime) padded.push_back(padded.back());
    std::vector<double> values;
    std::vector<std::string> iso;
    for (const auto& d : padded) {
      values.push_back(static_cast<double>(d.utc_seconds() - base.utc_seconds()) + (d.microsecond - base.microsecond) * 1e-6);
      iso.push_back(d.iso_utc());
    }
    // Slab writes with explicit counts also fill an unlimited time dimension.
    f.put_double_slab(t, {0}, {values.size()}, values.data());
    int tdt = f.def_var("time_datetime", nct::STRING, {"time"});
    f.att_text(tdt, "long_name", "ISO-8601 UTC time");
    f.put_strings_slab(tdt, 0, iso);
  } else {
    f.att_text(t, "units", "seconds since 1970-01-01 00:00:00 UTC");
    f.att_text(t, "comment", "No absolute UTC datetime was available; value is an ordinal timestep.");
    std::vector<double> values(ntime);
    for (std::size_t i = 0; i < ntime; ++i) values[i] = static_cast<double>(i);
    f.put_double_slab(t, {0}, {values.size()}, values.data());
  }
  return t;
}

int write_relative_time_coordinate(NcFile& f, const std::vector<double>& times) {
  int t = f.def_var("time", nct::DOUBLE, {"time"});
  f.att_text(t, "standard_name", "time");
  f.att_text(t, "long_name", "model output time");
  f.att_text(t, "axis", "T");
  f.att_text(t, "calendar", "proleptic_gregorian");
  f.att_text(t, "units", "seconds since 1970-01-01 00:00:00 UTC");
  f.att_text(t, "comment", "No absolute UTC datetime was available; value is seconds since simulation start.");
  f.put_double(t, times);
  return t;
}

// ----------------------------------------------- SpritzMet station output
Json StationMeteorology::to_json() const {
  Json out = Json::object();
  out.set("component", "spritzmet");
  out.set("grid", grid);
  out.set("u", u.to_json());
  out.set("v", v.to_json());
  out.set("wind_speed", wind_speed.to_json());
  out.set("temperature", temperature.to_json());
  out.set("mixing_height", mixing_height.to_json());
  out.set("precipitation_rate", precipitation_rate.to_json());
  out.set("relative_humidity", relative_humidity.to_json());
  out.set("fmc", fmc.to_json());
  out.set("stations", stations);
  out.set("metadata", metadata);
  return out;
}

void write_cf_meteorology(const std::string& path, const StationMeteorology& meteo) {
  if (!netcdf_available()) {
    Json payload = meteo.to_json();
    Json wrapped = Json::object();
    wrapped.set("format", "cf-json-fallback");
    for (const auto& kv : payload.as_object()) wrapped.set(kv.first, kv.second);
    write_json_file(path, wrapped);
    return;
  }
  const std::size_t ny = meteo.u.shape[0], nx = meteo.u.shape[1], ntime = 1, nz = 1;
  NcFile f = NcFile::create(path);
  f.def_dim("time", ntime);
  f.def_dim("z", nz);
  f.def_dim("y", ny);
  f.def_dim("x", nx);
  f.att_text(-1, "Conventions", "CF-1.8");
  f.att_text(-1, "title", "Spritz SpritzMet meteorology");
  f.att_text(-1, "featureType", "grid");
  std::vector<std::string> time_values;
  if (const Json* v = meteo.metadata.find("valid_datetime_utc")) time_values.push_back(v->as_string());
  else if (const Json* v2 = meteo.metadata.find("simulation_start_datetime")) time_values.push_back(v2->as_string());
  else if (const Json* v3 = meteo.metadata.find("weather_start_datetime")) time_values.push_back(v3->as_string());
  write_cf_time_coordinate(f, ntime, time_values);
  int x = f.def_var("x", nct::DOUBLE, {"x"});
  int y = f.def_var("y", nct::DOUBLE, {"y"});
  annotate_local_x(f, x);
  annotate_local_y(f, y);
  double x0 = meteo.grid.contains("x0") ? meteo.grid.at("x0").as_double() : 0.0;
  double y0 = meteo.grid.contains("y0") ? meteo.grid.at("y0").as_double() : 0.0;
  double dx = meteo.grid.contains("dx") ? meteo.grid.at("dx").as_double() : 1.0;
  double dy = meteo.grid.contains("dy") ? meteo.grid.at("dy").as_double() : 1.0;
  std::vector<double> xv(nx), yv(ny);
  for (std::size_t i = 0; i < nx; ++i) xv[i] = x0 + static_cast<double>(i) * dx;
  for (std::size_t j = 0; j < ny; ++j) yv[j] = y0 + static_cast<double>(j) * dy;
  f.put_double(x, xv);
  f.put_double(y, yv);
  int z = f.def_var("z", nct::DOUBLE, {"z"});
  annotate_height(f, z, "height above ground");
  f.put_double(z, {10.0});
  const Json* clat = meteo.metadata.find("center_lat");
  const Json* clon = meteo.metadata.find("center_lon");
  if (clat && clon) {
    LocalAEQD proj(clat->as_double(), clon->as_double());
    std::vector<double> lat(ny * nx), lon(ny * nx);
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i) {
        auto ll = proj.inverse(xv[i], yv[j]);
        lon[j * nx + i] = ll.first;
        lat[j * nx + i] = ll.second;
      }
    int la = f.def_var("latitude", nct::DOUBLE, {"y", "x"}, true);
    int lo = f.def_var("longitude", nct::DOUBLE, {"y", "x"}, true);
    annotate_latitude(f, la);
    annotate_longitude(f, lo);
    f.put_double(la, lat);
    f.put_double(lo, lon);
    f.att_double(-1, "center_latitude", clat->as_double());
    f.att_double(-1, "center_longitude", clon->as_double());
  }
  std::vector<double> dir(ny * nx);
  for (std::size_t k = 0; k < ny * nx; ++k) dir[k] = num::wind_from_direction(meteo.u.data[k], meteo.v.data[k]);
  std::vector<double> speed(ny * nx);
  for (std::size_t k = 0; k < ny * nx; ++k) speed[k] = std::hypot(meteo.u.data[k], meteo.v.data[k]);
  struct Item {
    const char* name;
    const std::vector<double>* values;
    const char* standard_name;
    const char* units;
  };
  const Item items[] = {
      {"eastward_wind", &meteo.u.data, "eastward_wind", "m s-1"},
      {"northward_wind", &meteo.v.data, "northward_wind", "m s-1"},
      {"wind_speed", &speed, "wind_speed", "m s-1"},
      {"wind_from_direction", &dir, "wind_from_direction", "degree"},
      {"air_temperature", &meteo.temperature.data, "air_temperature", "K"},
      {"atmosphere_boundary_layer_thickness", &meteo.mixing_height.data, "atmosphere_boundary_layer_thickness", "m"},
      {"precipitation_rate", &meteo.precipitation_rate.data, "precipitation_rate", "mm h-1"},
      {"fmc", &meteo.fmc.data, "", "1"},
  };
  for (const auto& it : items) {
    std::string name = it.name;
    bool wind = name == "eastward_wind" || name == "northward_wind" || name == "wind_speed" || name == "wind_from_direction";
    std::vector<std::string> dims = wind ? std::vector<std::string>{"time", "z", "y", "x"} : std::vector<std::string>{"time", "y", "x"};
    int var = f.def_var(name, nct::DOUBLE, dims, true);
    if (std::string(it.standard_name).size()) f.att_text(var, "standard_name", it.standard_name);
    f.att_text(var, "units", it.units);
    f.att_text(var, "coordinates", spatiotemporal_coordinates(dims));
    if (name == "fmc") {
      f.att_text(var, "long_name", "dead fine fuel moisture content");
      f.att_float_array(var, "valid_range", {0.01f, 0.40f});
    }
    f.put_double(var, *it.values);
  }
  f.close();
}

// ------------------------------------------------------- read meteorology
namespace {
std::string lower_ext(const std::string& path) {
  std::string e = fs::path(path).extension().string();
  std::transform(e.begin(), e.end(), e.begin(), ::tolower);
  return e;
}
Field nc_field(const NcFile& f, const std::string& name) {
  Field out;
  out.shape = f.var_shape(name);
  out.data = f.get_double(name);
  return out;
}
}  // namespace

Meteo read_meteorology(const std::string& path) {
  Meteo m;
  std::string ext = lower_ext(path);
  bool nc = ext == ".nc" || ext == ".cdf" || ext == ".netcdf";
  if (!nc) {
    Json data = Json::parse_file(path);
    if (!data.is_object()) throw DataFormatError("configuration root must be a JSON object");
    auto get = [&](std::initializer_list<const char*> names, double fallback_scalar) {
      for (const char* n : names)
        if (const Json* v = data.find(n)) return Field::from_json(*v);
      Field f;
      f.shape = {1, 1};
      f.data = {fallback_scalar};
      return f;
    };
    // Same defaults as the Python dispersion readers ([[2.0]] / [[0.0]] ...).
    m.u = get({"u", "eastward_wind"}, 2.0);
    m.v = get({"v", "northward_wind"}, 0.0);
    m.temperature = get({"temperature"}, 293.15);
    m.mixing_height = get({"mixing_height"}, 1000.0);
    m.precipitation_rate = get({"precipitation_rate"}, 0.0);
    m.fmc = get({"fmc"}, 0.08);
    if (data.contains("u10m") && data.contains("v10m")) {
      m.u10m = Field::from_json(data.at("u10m"));
      m.v10m = Field::from_json(data.at("v10m"));
    }
    for (const char* axis : {"x", "y", "z", "time"}) {
      if (const Json* v = data.find(axis)) {
        Field f = Field::from_json(*v);
        if (f.ndim() == 1) {
          if (std::string(axis) == "x") m.x = f.data;
          else if (std::string(axis) == "y") m.y = f.data;
          else if (std::string(axis) == "z") m.z = f.data;
          else m.time = f.data;
        }
      }
    }
    if (const Json* v = data.find("z_reference")) m.z_reference = v->as_string();
    return m;
  }
  NcFile f = NcFile::open(path);
  auto read_var = [&](std::initializer_list<const char*> names, double fallback) {
    for (const char* n : names)
      if (f.has_var(n)) return nc_field(f, n);
    std::size_t ny = f.has_dim("y") ? f.dim_len("y") : 0, nx = f.has_dim("x") ? f.dim_len("x") : 0;
    return Field::zeros({ny, nx}, fallback);
  };
  m.u = read_var({"eastward_wind", "u"}, 0.0);
  m.v = read_var({"northward_wind", "v"}, 0.0);
  m.temperature = read_var({"air_temperature", "temperature"}, 293.15);
  m.mixing_height = read_var({"atmosphere_boundary_layer_thickness", "mixing_height"}, 1000.0);
  m.precipitation_rate = read_var({"precipitation_rate", "rainfall_rate"}, 0.0);
  m.fmc = read_var({"fmc"}, 0.08);
  if (f.has_var("U10M")) m.u10m = nc_field(f, "U10M");
  if (f.has_var("V10M")) m.v10m = nc_field(f, "V10M");
  if (f.has_var("time")) m.time = f.get_double("time");
  if (f.has_var("time_datetime")) m.time_datetime = f.get_strings("time_datetime");
  for (const char* axis : {"x", "y", "z"}) {
    if (!f.has_var(axis)) continue;
    auto values = f.get_double(axis);
    if (f.var_shape(axis).size() != 1) values.clear();
    if (std::string(axis) == "x") m.x = values;
    else if (std::string(axis) == "y") m.y = values;
    else m.z = values;
  }
  m.z_reference = f.att_string("", "spritzmet_level_meters_kind").value_or("height_above_ground");
  return m;
}

// ------------------------------------------------------ concentration rows
Json ConcRow::to_json() const {
  Json r = Json::object();
  r.set("time", time);
  if (datetime) r.set("datetime", *datetime);
  r.set("receptor", receptor);
  r.set("output_kind", output_kind);
  r.set("x", x);
  r.set("y", y);
  r.set("z", z);
  if (terrain_m) r.set("terrain_m", *terrain_m);
  if (land_cover) r.set("land_cover", *land_cover);
  r.set("concentration", concentration);
  r.set("dry_flux", dry_flux);
  r.set("wet_flux", wet_flux);
  if (latitude && longitude) {
    r.set("latitude", *latitude);
    r.set("longitude", *longitude);
  }
  return r;
}

std::string infer_format(const std::string& path, const std::string& requested) {
  if (requested != "auto") {
    std::string r = requested;
    std::transform(r.begin(), r.end(), r.begin(), ::tolower);
    return r;
  }
  std::string e = lower_ext(path);
  if (e == ".nc" || e == ".cdf" || e == ".netcdf") return "netcdf";
  if (e == ".json" || e == ".jsn") return "json";
  if (e == ".csv") return "csv";
  if (e == ".calpuff" || e == ".puff" || e == ".bin") return "calpuff";
  return "legacy";
}

namespace {
struct DenseField {
  std::vector<double> times, xs, ys, zs;
  std::string z_reference;
  std::vector<double> conc, dry, wet;
  std::optional<std::vector<double>> lat, lon, surface, land_cover;
};

std::optional<DenseField> concentration_field(const std::vector<ConcRow>& rows) {
  std::vector<const ConcRow*> selected;
  for (const auto& r : rows) {
    std::string k = r.output_kind;
    std::transform(k.begin(), k.end(), k.begin(), ::tolower);
    if (k == "field") selected.push_back(&r);
  }
  if (selected.empty())
    for (const auto& r : rows) selected.push_back(&r);
  if (selected.empty()) return std::nullopt;
  std::set<double> ts, xs, ys, zs;
  std::set<std::tuple<double, double, double, double>> keys;
  for (auto* r : selected) {
    ts.insert(r->time);
    xs.insert(r->x);
    ys.insert(r->y);
    zs.insert(r->z);
    keys.insert({r->time, r->z, r->y, r->x});
  }
  std::size_t nt = ts.size(), nx = xs.size(), ny = ys.size(), nz = zs.size();
  if (keys.size() != nt * nz * ny * nx) return std::nullopt;
  DenseField d;
  d.times.assign(ts.begin(), ts.end());
  d.xs.assign(xs.begin(), xs.end());
  d.ys.assign(ys.begin(), ys.end());
  d.zs.assign(zs.begin(), zs.end());
  // Rows carry no z_reference key in the Python suite; default applies.
  d.z_reference = "height_above_sea_level";
  auto idx = [](const std::vector<double>& axis, double v) {
    return static_cast<std::size_t>(std::lower_bound(axis.begin(), axis.end(), v) - axis.begin());
  };
  std::size_t n = nt * nz * ny * nx;
  d.conc.assign(n, std::nan(""));
  d.dry.assign(n, std::nan(""));
  d.wet.assign(n, std::nan(""));
  for (auto* r : selected) {
    std::size_t k = ((idx(d.times, r->time) * nz + idx(d.zs, r->z)) * ny + idx(d.ys, r->y)) * nx + idx(d.xs, r->x);
    d.conc[k] = r->concentration;
    d.dry[k] = r->dry_flux;
    d.wet[k] = r->wet_flux;
  }
  for (std::size_t k = 0; k < n; ++k)
    if (std::isnan(d.conc[k]) || std::isnan(d.dry[k]) || std::isnan(d.wet[k])) return std::nullopt;
  auto horizontal = [&](auto getter, bool first_has) -> std::optional<std::vector<double>> {
    if (!first_has) return std::nullopt;
    std::vector<double> values(ny * nx, std::nan(""));
    std::set<std::size_t> seen;
    for (auto* r : selected) {
      std::size_t k = idx(d.ys, r->y) * nx + idx(d.xs, r->x);
      auto v = getter(*r);
      if (seen.count(k)) continue;
      values[k] = v ? *v : std::nan("");
      seen.insert(k);
    }
    if (seen.size() != ny * nx) return std::nullopt;
    for (double v : values)
      if (!std::isfinite(v)) return std::nullopt;
    return values;
  };
  const ConcRow& first = *selected[0];
  if (first.latitude && first.longitude) {
    auto la = horizontal([](const ConcRow& r) { return r.latitude; }, true);
    auto lo = horizontal([](const ConcRow& r) { return r.longitude; }, true);
    if (la && lo) {
      d.lat = la;
      d.lon = lo;
    }
  }
  d.surface = horizontal([](const ConcRow& r) { return r.terrain_m; }, first.terrain_m.has_value());
  d.land_cover = horizontal([](const ConcRow& r) { return r.land_cover; }, first.land_cover.has_value());
  return d;
}

void write_field_axes(NcFile& f, const std::vector<double>& xs, const std::vector<double>& ys, const std::vector<double>& zs,
                      const std::string& z_reference) {
  f.att_text(-1, "spritz_concentration_field_z_reference", z_reference);
  std::string z_long = z_reference == "height_above_sea_level" ? "model grid altitude above mean sea level"
                                                               : "model grid height above local ground";
  int fx = f.def_var("field_x", nct::DOUBLE, {"field_x"}, true);
  annotate_local_x(f, fx, "model grid x coordinate");
  f.put_double(fx, xs);
  int fy = f.def_var("field_y", nct::DOUBLE, {"field_y"}, true);
  annotate_local_y(f, fy, "model grid y coordinate");
  f.put_double(fy, ys);
  int fz = f.def_var("field_z", nct::DOUBLE, {"field_z"}, true);
  if (z_reference == "height_above_sea_level") {
    f.att_text(fz, "long_name", z_long);
    f.att_text(fz, "standard_name", "altitude");
    f.att_text(fz, "units", "m");
    f.att_text(fz, "positive", "up");
    f.att_text(fz, "axis", "Z");
  } else {
    f.att_text(fz, "long_name", z_long);
    annotate_height(f, fz, z_long);
  }
  f.put_double(fz, zs);
}

void write_field_static(NcFile& f, std::size_t nx, std::size_t ny, const std::vector<double>& zs, const std::string& z_reference,
                        const std::vector<double>* lat, const std::vector<double>* lon, const std::vector<double>* surface,
                        const std::vector<double>* land_cover) {
  bool has_ll = lat && lon;
  if (has_ll) {
    int la = f.def_var("field_latitude", nct::DOUBLE, {"field_y", "field_x"}, true);
    annotate_latitude(f, la);
    f.att_text(la, "long_name", "model grid latitude");
    f.put_double(la, *lat);
    int lo = f.def_var("field_longitude", nct::DOUBLE, {"field_y", "field_x"}, true);
    annotate_longitude(f, lo);
    f.att_text(lo, "long_name", "model grid longitude");
    f.put_double(lo, *lon);
  }
  if (surface) {
    int sa = f.def_var("surface_altitude", nct::DOUBLE, {"field_y", "field_x"}, true);
    annotate_surface_altitude(f, sa);
    f.att_text(sa, "coordinates", has_ll ? "field_latitude field_longitude" : "field_y field_x");
    f.put_double(sa, *surface);
    int alt = f.def_var("field_altitude", nct::DOUBLE, {"field_z", "field_y", "field_x"}, true);
    f.att_text(alt, "standard_name", "altitude");
    f.att_text(alt, "long_name", "model grid altitude above mean sea level");
    f.att_text(alt, "units", "m");
    f.att_text(alt, "positive", "up");
    f.att_text(alt, "coordinates", has_ll ? "field_z field_latitude field_longitude" : "field_z field_y field_x");
    std::vector<double> values(zs.size() * ny * nx);
    for (std::size_t k = 0; k < zs.size(); ++k)
      for (std::size_t c = 0; c < ny * nx; ++c)
        values[k * ny * nx + c] = z_reference == "height_above_sea_level" ? zs[k] : zs[k] + (*surface)[c];
    f.put_double(alt, values);
  }
  if (land_cover) {
    int lc = f.def_var("land_cover", nct::INT, {"field_y", "field_x"}, true);
    f.att_text(lc, "long_name", "categorical land-cover class");
    f.att_text(lc, "coordinates", has_ll ? "field_latitude field_longitude" : "field_y field_x");
    std::vector<int> ints;
    for (double v : *land_cover) ints.push_back(static_cast<int>(std::nearbyint(v)));
    f.put_int(lc, ints);
  }
}

// zlib level of the dense concentration fields (Python DENSE_FIELD_COMPLEVEL).
constexpr int DENSE_FIELD_DEFLATE_LEVEL = 2;

std::vector<int> def_field_vars(NcFile& f, bool surface, bool has_ll) {
  std::vector<int> ids;
  const char* defs[3][3] = {{"concentration_field", "g m-3", "gridded mass concentration"},
                            {"dry_flux_field", "g m-2 s-1", "gridded dry deposition flux"},
                            {"wet_flux_field", "g m-2 s-1", "gridded wet deposition flux"}};
  for (auto& d : defs) {
    int v = f.def_var(d[0], nct::DOUBLE, {"time", "field_z", "field_y", "field_x"}, true, DENSE_FIELD_DEFLATE_LEVEL);
    // One chunk per (time, level) map, as Python _dense_field_chunks: each
    // streamed time step compresses its own chunks exactly once.
    f.def_chunking(v, {1, 1, std::max<std::size_t>(1, f.dim_len("field_y")), std::max<std::size_t>(1, f.dim_len("field_x"))});
    f.att_text(v, "units", d[1]);
    f.att_text(v, "long_name", d[2]);
    std::string coords = "time field_z field_y field_x";
    if (surface) coords += " field_altitude";
    if (has_ll) coords += " field_latitude field_longitude";
    f.att_text(v, "coordinates", coords);
    ids.push_back(v);
  }
  return ids;
}

std::string str_or_repr(const std::string& repr, double v) { return repr.empty() ? py_float_repr(v) : repr; }
}  // namespace

void write_cf_concentration(const std::string& path, const std::vector<ConcRow>& rows,
                            const std::map<std::string, std::string>& global_attributes) {
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  auto field = concentration_field(rows);
  if (!netcdf_available()) {
    Json payload = Json::object();
    payload.set("format", "cf-json-fallback");
    payload.set("component", "concentration");
    Json list = Json::array();
    for (const auto& r : rows) list.push_back(r.to_json());
    payload.set("rows", list);
    write_json_file(path, payload);
    return;
  }
  std::set<double> tset;
  for (const auto& r : rows) tset.insert(r.time);
  std::vector<double> times(tset.begin(), tset.end());
  if (times.empty()) times.push_back(0.0);
  std::vector<std::string> receptors;
  std::map<std::string, const ConcRow*> by_receptor;
  std::map<double, std::string> datetime_by_time;
  for (const auto& r : rows) {
    if (!by_receptor.count(r.receptor)) {
      receptors.push_back(r.receptor);
      by_receptor[r.receptor] = &r;
    }
    if (r.datetime && !r.datetime->empty() && !datetime_by_time.count(r.time)) datetime_by_time[r.time] = *r.datetime;
  }
  std::map<std::string, std::size_t> receptor_index;
  for (std::size_t i = 0; i < receptors.size(); ++i) receptor_index[receptors[i]] = i;
  NcFile f = NcFile::create(path);
  f.def_dim("time", times.size());
  f.def_dim("receptor", receptors.size());
  f.att_text(-1, "Conventions", "CF-1.8");
  bool has_field = false, has_receptors = false;
  for (const auto& r : rows) {
    std::string k = r.output_kind;
    std::transform(k.begin(), k.end(), k.begin(), ::tolower);
    if (k == "field") has_field = true;
    else has_receptors = true;
  }
  f.att_text(-1, "title", has_field && has_receptors ? "Spritz receptor and gridded concentration"
                          : has_field                ? "Spritz gridded concentration"
                                                     : "Spritz receptor concentration");
  for (const auto& [key, value] : global_attributes) f.att_text(-1, key, value);
  if (!datetime_by_time.empty()) {
    std::vector<std::string> dts;
    for (double t : times) dts.push_back(datetime_by_time.count(t) ? datetime_by_time[t] : "");
    int tv = write_cf_time_coordinate(f, times.size(), dts);
    f.att_text(tv, "long_name", "model output time");
  } else {
    write_relative_time_coordinate(f, times);
  }
  int rec = f.def_var("receptor", nct::INT, {"receptor"});
  f.att_text(rec, "long_name", "receptor index");
  std::vector<int> ridx(receptors.size());
  for (std::size_t i = 0; i < ridx.size(); ++i) ridx[i] = static_cast<int>(i);
  f.put_int(rec, ridx);
  int rid = f.def_var("receptor_id", nct::STRING, {"receptor"});
  f.att_text(rid, "long_name", "receptor identifier");
  f.put_strings(rid, receptors);
  int x = f.def_var("x", nct::DOUBLE, {"receptor"}, true);
  int y = f.def_var("y", nct::DOUBLE, {"receptor"}, true);
  int z = f.def_var("z", nct::DOUBLE, {"receptor"}, true);
  annotate_local_x(f, x);
  annotate_local_y(f, y);
  annotate_height(f, z, "receptor height above local ground");
  std::vector<double> xv, yv, zv;
  std::vector<std::string> kinds;
  for (const auto& r : receptors) {
    xv.push_back(by_receptor[r]->x);
    yv.push_back(by_receptor[r]->y);
    zv.push_back(by_receptor[r]->z);
    kinds.push_back(by_receptor[r]->output_kind);
  }
  f.put_double(x, xv);
  f.put_double(y, yv);
  f.put_double(z, zv);
  int kind = f.def_var("output_kind", nct::STRING, {"receptor"});
  f.att_text(kind, "long_name", "concentration output receptor kind");
  f.put_strings(kind, kinds);
  const char* defs[3][3] = {{"concentration", "g m-3", "mass_concentration_of_air_pollutant_in_air"},
                            {"dry_flux", "g m-2 s-1", "dry_deposition_flux"},
                            {"wet_flux", "g m-2 s-1", "wet_deposition_flux"}};
  std::map<double, std::size_t> time_index;
  for (std::size_t i = 0; i < times.size(); ++i) time_index[times[i]] = i;
  for (int d = 0; d < 3; ++d) {
    int v = f.def_var(defs[d][0], nct::DOUBLE, {"time", "receptor"}, true);
    f.att_text(v, "units", defs[d][1]);
    f.att_text(v, "long_name", defs[d][2]);
    std::vector<double> values(times.size() * receptors.size(), std::nan(""));
    for (const auto& r : rows) {
      double val = d == 0 ? r.concentration : d == 1 ? r.dry_flux : r.wet_flux;
      values[time_index[r.time] * receptors.size() + receptor_index[r.receptor]] = val;
    }
    f.put_double(v, values);
  }
  bool any_ll = std::any_of(rows.begin(), rows.end(), [](const ConcRow& r) { return r.latitude && r.longitude; });
  if (any_ll) {
    for (int which = 0; which < 2; ++which) {
      int v = f.def_var(which == 0 ? "latitude" : "longitude", nct::DOUBLE, {"receptor"}, true);
      if (which == 0) annotate_latitude(f, v);
      else annotate_longitude(f, v);
      f.att_text(v, "long_name", which == 0 ? "receptor latitude" : "receptor longitude");
      std::vector<double> values;
      for (const auto& r : receptors) {
        const ConcRow* row = by_receptor[r];
        auto val = which == 0 ? row->latitude : row->longitude;
        values.push_back(row->latitude && row->longitude && val ? *val : std::nan(""));
      }
      f.put_double(v, values);
    }
  }
  if (field) {
    f.def_dim("field_z", field->zs.size());
    f.def_dim("field_y", field->ys.size());
    f.def_dim("field_x", field->xs.size());
    write_field_axes(f, field->xs, field->ys, field->zs, field->z_reference);
    bool has_ll = field->lat && field->lon;
    write_field_static(f, field->xs.size(), field->ys.size(), field->zs, field->z_reference, has_ll ? &*field->lat : nullptr,
                       has_ll ? &*field->lon : nullptr, field->surface ? &*field->surface : nullptr,
                       field->land_cover ? &*field->land_cover : nullptr);
    auto ids = def_field_vars(f, field->surface.has_value(), has_ll);
    f.put_double(ids[0], field->conc);
    f.put_double(ids[1], field->dry);
    f.put_double(ids[2], field->wet);
  }
  f.close();
}

std::vector<ConcRow> read_cf_concentration(const std::string& path) {
  std::string ext = lower_ext(path);
  std::vector<ConcRow> rows;
  if (ext == ".json" || ext == ".jsn" || !netcdf_available()) {
    Json data = Json::parse_file(path);
    if (!data.contains("rows")) throw DataFormatError("not a concentration NetCDF/JSON file: " + path);
    for (const auto& item : data.at("rows").as_array()) {
      ConcRow r;
      r.time = item.contains("time") ? item.at("time").as_double() : 0.0;
      r.receptor = item.at("receptor").as_string();
      r.concentration = item.at("concentration").as_double();
      if (item.contains("dry_flux")) r.dry_flux = item.at("dry_flux").as_double();
      if (item.contains("wet_flux")) r.wet_flux = item.at("wet_flux").as_double();
      rows.push_back(r);
    }
    return rows;
  }
  NcFile f = NcFile::open(path);
  if (!f.has_var("concentration")) return rows;
  auto shape = f.var_shape("concentration");
  std::size_t nr = shape.back(), nt = shape.size() == 2 ? shape[0] : 1;
  auto c = f.get_double("concentration");
  std::vector<double> dry = f.has_var("dry_flux") ? f.get_double("dry_flux") : std::vector<double>(c.size(), 0.0);
  std::vector<double> wet = f.has_var("wet_flux") ? f.get_double("wet_flux") : std::vector<double>(c.size(), 0.0);
  std::vector<double> times = f.has_var("time") ? f.get_double("time") : std::vector<double>{0.0};
  std::vector<std::string> dts = f.has_var("time_datetime") ? f.get_strings("time_datetime") : std::vector<std::string>(times.size());
  auto axis = [&](const char* n) { return f.has_var(n) ? f.get_double(n) : std::vector<double>(nr, 0.0); };
  auto xs = axis("x"), ys = axis("y"), zs = axis("z");
  std::vector<std::string> ids = f.has_var("receptor_id") ? f.get_strings("receptor_id") : std::vector<std::string>{};
  if (ids.empty())
    for (std::size_t i = 0; i < nr; ++i) ids.push_back("R" + std::to_string(i));
  std::vector<std::string> kinds = f.has_var("output_kind") ? f.get_strings("output_kind") : std::vector<std::string>(nr, "receptor");
  std::vector<double> lat = f.has_var("latitude") ? f.get_double("latitude") : std::vector<double>{};
  std::vector<double> lon = f.has_var("longitude") ? f.get_double("longitude") : std::vector<double>{};
  for (std::size_t t = 0; t < std::min(nt, times.size()); ++t)
    for (std::size_t i = 0; i < nr; ++i) {
      ConcRow r;
      r.time = times[t];
      if (t < dts.size() && !dts[t].empty()) r.datetime = dts[t];
      r.receptor = ids[i];
      r.output_kind = kinds[i];
      r.x = xs[i];
      r.y = ys[i];
      r.z = zs[i];
      r.concentration = c[t * nr + i];
      r.dry_flux = dry[t * nr + i];
      r.wet_flux = wet[t * nr + i];
      if (!lat.empty() && !lon.empty() && !std::isnan(lat[i]) && !std::isnan(lon[i])) {
        r.latitude = lat[i];
        r.longitude = lon[i];
      }
      rows.push_back(r);
    }
  return rows;
}

void write_concentration_csv(const std::string& path, const std::vector<ConcRow>& rows) {
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  std::vector<std::string> fields = {"time", "datetime", "receptor", "output_kind", "x", "y", "z", "concentration", "dry_flux", "wet_flux"};
  bool ll = std::any_of(rows.begin(), rows.end(), [](const ConcRow& r) { return r.latitude && r.longitude; });
  bool terrain = std::any_of(rows.begin(), rows.end(), [](const ConcRow& r) { return r.terrain_m.has_value(); });
  bool lc = std::any_of(rows.begin(), rows.end(), [](const ConcRow& r) { return r.land_cover.has_value(); });
  if (ll) {
    fields.push_back("latitude");
    fields.push_back("longitude");
  }
  if (terrain) fields.push_back("terrain_m");
  if (lc) fields.push_back("land_cover");
  auto quote = [](const std::string& s) {
    if (s.find_first_of(",\"\r\n") == std::string::npos) return s;
    std::string q = "\"";
    for (char c : s) q += c == '"' ? std::string("\"\"") : std::string(1, c);
    return q + "\"";
  };
  std::string out;
  for (std::size_t i = 0; i < fields.size(); ++i) out += (i ? "," : "") + fields[i];
  out += "\r\n";
  for (const auto& r : rows) {
    std::vector<std::string> v = {py_float_repr(r.time), r.datetime.value_or(""), r.receptor, r.output_kind,
                                  str_or_repr(r.x_repr, r.x), str_or_repr(r.y_repr, r.y), str_or_repr(r.z_repr, r.z),
                                  py_float_repr(r.concentration), py_float_repr(r.dry_flux), py_float_repr(r.wet_flux)};
    if (ll) {
      bool both = r.latitude && r.longitude;
      v.push_back(both ? py_float_repr(*r.latitude) : "");
      v.push_back(both ? py_float_repr(*r.longitude) : "");
    }
    if (terrain) v.push_back(r.terrain_m ? py_float_repr(*r.terrain_m) : "");
    if (lc) v.push_back(r.land_cover ? py_float_repr(*r.land_cover) : "");
    for (std::size_t i = 0; i < v.size(); ++i) out += (i ? "," : "") + quote(v[i]);
    out += "\r\n";
  }
  fs::path tmp = p;
  tmp += ".tmp";
  {
    std::ofstream o(tmp, std::ios::binary);
    o << out;
  }
  fs::rename(tmp, p);
}

std::vector<ConcRow> read_concentration_csv(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw DataFormatError("concentration file not found: " + path);
  std::vector<ConcRow> rows;
  std::string line;
  std::vector<std::string> header;
  auto split = [](const std::string& s) {
    std::vector<std::string> out;
    std::string cur;
    bool q = false;
    for (std::size_t i = 0; i < s.size(); ++i) {
      char c = s[i];
      if (q) {
        if (c == '"' && i + 1 < s.size() && s[i + 1] == '"') cur += '"', ++i;
        else if (c == '"') q = false;
        else cur += c;
      } else if (c == '"') q = true;
      else if (c == ',') out.push_back(cur), cur.clear();
      else if (c != '\r') cur += c;
    }
    out.push_back(cur);
    return out;
  };
  if (!std::getline(in, line)) return rows;
  header = split(line);
  auto col = [&](const char* n) {
    auto it = std::find(header.begin(), header.end(), n);
    return it == header.end() ? -1 : static_cast<int>(it - header.begin());
  };
  int ci = col("concentration"), ri = col("receptor"), ti = col("time");
  if (ci < 0 || ri < 0) throw DataFormatError("concentration file must include receptor and concentration columns");
  while (std::getline(in, line)) {
    if (line.empty() || line == "\r") continue;
    auto v = split(line);
    ConcRow r;
    r.receptor = v[static_cast<std::size_t>(ri)];
    r.concentration = Json(v[static_cast<std::size_t>(ci)]).as_double();
    if (ti >= 0) r.time = Json(v[static_cast<std::size_t>(ti)]).as_double();
    rows.push_back(r);
  }
  return rows;
}

void write_legacy_table(const std::string& path, const std::string& title, const std::vector<ConcRow>& rows) {
  std::ofstream o(path);
  if (rows.empty()) {
    o << "! " << title << "\n! no rows\n";
    return;
  }
  o << "! " << title << "\n! time" << (rows[0].datetime ? " datetime" : "") << " receptor output_kind x y z"
    << (rows[0].terrain_m ? " terrain_m" : "") << (rows[0].land_cover ? " land_cover" : "") << " concentration dry_flux wet_flux"
    << (rows[0].latitude ? " latitude longitude" : "") << "\n";
  for (const auto& r : rows) {
    o << py_float_repr(r.time);
    if (rows[0].datetime) o << " " << r.datetime.value_or("");
    o << " " << r.receptor << " " << r.output_kind << " " << str_or_repr(r.x_repr, r.x) << " " << str_or_repr(r.y_repr, r.y)
      << " " << str_or_repr(r.z_repr, r.z);
    if (rows[0].terrain_m) o << " " << (r.terrain_m ? py_float_repr(*r.terrain_m) : "");
    if (rows[0].land_cover) o << " " << (r.land_cover ? py_float_repr(*r.land_cover) : "");
    o << " " << py_float_repr(r.concentration) << " " << py_float_repr(r.dry_flux) << " " << py_float_repr(r.wet_flux);
    if (rows[0].latitude) o << " " << (r.latitude ? py_float_repr(*r.latitude) : "") << " " << (r.longitude ? py_float_repr(*r.longitude) : "");
    o << "\n";
  }
}

// ------------------------------------------------------- dense writer
DenseConcentrationWriter::DenseConcentrationWriter(
    const std::string& path, const std::vector<double>& times, const std::vector<double>& x, const std::vector<double>& y,
    const std::vector<double>& z, const std::vector<PointTemplate>& points, const std::string& z_reference,
    const std::vector<double>* latitude, const std::vector<double>* longitude, const std::vector<double>* surface_altitude,
    const std::vector<double>* land_cover, const std::map<double, std::string>& datetimes,
    const std::map<std::string, std::string>& global_attributes)
    : path_(path), times_(times), nx_(x.size()), ny_(y.size()), nz_(z.size()), npoints_(points.size()) {
  if (!netcdf_available()) throw DataFormatError("direct dense NetCDF concentration writing requires NetCDF");
  file_ = NcFile::create(path);
  NcFile& f = file_;
  f.def_dim("time", times.size());
  if (npoints_) f.def_dim("receptor", npoints_);
  f.def_dim("field_z", nz_);
  f.def_dim("field_y", ny_);
  f.def_dim("field_x", nx_);
  f.att_text(-1, "Conventions", "CF-1.8");
  f.att_text(-1, "title", npoints_ ? "Spritz receptor and gridded concentration" : "Spritz gridded concentration");
  // Opt-in settings that change results (e.g. particle_rng_mode) are recorded
  // as global text attributes, in key order as in the Python writer.
  for (const auto& [key, value] : global_attributes) f.att_text(-1, key, value);
  if (!datetimes.empty()) {
    std::vector<std::string> dts;
    for (double t : times) dts.push_back(datetimes.count(t) ? datetimes.at(t) : "");
    int tv = write_cf_time_coordinate(f, times.size(), dts);
    f.att_text(tv, "long_name", "model output time");
  } else {
    write_relative_time_coordinate(f, times);
  }
  if (npoints_) {
    int rec = f.def_var("receptor", nct::INT, {"receptor"});
    f.att_text(rec, "long_name", "receptor index");
    std::vector<int> ridx(npoints_);
    for (std::size_t i = 0; i < npoints_; ++i) ridx[i] = static_cast<int>(i);
    f.put_int(rec, ridx);
    int rid = f.def_var("receptor_id", nct::STRING, {"receptor"});
    f.att_text(rid, "long_name", "receptor identifier");
    std::vector<std::string> ids, kinds(npoints_, "receptor");
    std::vector<double> xs, ys, zs;
    for (const auto& p : points) {
      ids.push_back(p.receptor);
      xs.push_back(p.x);
      ys.push_back(p.y);
      zs.push_back(p.z);
    }
    f.put_strings(rid, ids);
    int vx = f.def_var("x", nct::DOUBLE, {"receptor"}, true);
    annotate_local_x(f, vx);
    f.put_double(vx, xs);
    int vy = f.def_var("y", nct::DOUBLE, {"receptor"}, true);
    annotate_local_y(f, vy);
    f.put_double(vy, ys);
    int vz = f.def_var("z", nct::DOUBLE, {"receptor"}, true);
    annotate_height(f, vz, "receptor height above local ground");
    f.put_double(vz, zs);
    int kind = f.def_var("output_kind", nct::STRING, {"receptor"});
    f.att_text(kind, "long_name", "concentration output receptor kind");
    f.put_strings(kind, kinds);
    bool any_ll = std::any_of(points.begin(), points.end(), [](const PointTemplate& p) { return p.latitude && p.longitude; });
    if (any_ll) {
      for (int which = 0; which < 2; ++which) {
        int v = f.def_var(which == 0 ? "latitude" : "longitude", nct::DOUBLE, {"receptor"}, true);
        if (which == 0) annotate_latitude(f, v);
        else annotate_longitude(f, v);
        f.att_text(v, "long_name", which == 0 ? "receptor latitude" : "receptor longitude");
        std::vector<double> vals;
        for (const auto& p : points) {
          auto o = which == 0 ? p.latitude : p.longitude;
          vals.push_back(o ? *o : std::nan(""));
        }
        f.put_double(v, vals);
      }
    }
    const char* defs[3][3] = {{"concentration", "g m-3", "mass_concentration_of_air_pollutant_in_air"},
                              {"dry_flux", "g m-2 s-1", "dry_deposition_flux"},
                              {"wet_flux", "g m-2 s-1", "wet_deposition_flux"}};
    for (auto& d : defs) {
      int v = f.def_var(d[0], nct::DOUBLE, {"time", "receptor"}, true);
      f.att_text(v, "units", d[1]);
      f.att_text(v, "long_name", d[2]);
      f.put_double(v, std::vector<double>(times.size() * npoints_, std::nan("")));
    }
  }
  write_field_axes(f, x, y, z, z_reference);
  bool has_ll = latitude && longitude;
  write_field_static(f, nx_, ny_, z, z_reference, latitude, longitude, surface_altitude, land_cover);
  def_field_vars(f, surface_altitude != nullptr, has_ll);
  // Every definition and static variable is in place: hand the file to the
  // HDF5 map writer so each time step's chunks are compressed in parallel.
  if (h5direct::available() && nz_ * ny_ * nx_ > 0) {
    file_.close();
    direct_ = h5direct::MapWriter::open(path_);
    if (!direct_) file_ = NcFile::open_write(path_);
  }
}

DenseConcentrationWriter::DenseConcentrationWriter(DenseConcentrationWriter&&) noexcept = default;

DenseConcentrationWriter::~DenseConcentrationWriter() {
  try {
    close();
  } catch (...) {
  }
}

void DenseConcentrationWriter::close() {
  if (direct_) {
    bool ok = direct_->close();
    direct_.reset();
    if (!ok) throw DataFormatError("HDF5 close failed for " + path_);
  }
  file_.close();
}

std::size_t DenseConcentrationWriter::time_index(double time_value) const {
  auto it = std::find(times_.begin(), times_.end(), time_value);
  if (it == times_.end()) throw DataFormatError("time not declared in dense writer");
  return static_cast<std::size_t>(it - times_.begin());
}

bool DenseConcentrationWriter::write_receptor_slabs(std::size_t ti, const std::vector<ConcRow>& receptor_rows) {
  if (receptor_rows.empty()) return true;
  std::vector<double> c, d, w;
  for (const auto& r : receptor_rows) {
    c.push_back(r.concentration);
    d.push_back(r.dry_flux);
    w.push_back(r.wet_flux);
  }
  std::vector<std::size_t> s2 = {ti, 0}, c2 = {1, c.size()};
  return direct_->write_slab("concentration", s2, c2, c.data()) && direct_->write_slab("dry_flux", s2, c2, d.data()) &&
         direct_->write_slab("wet_flux", s2, c2, w.data());
}

std::vector<unsigned char> DenseConcentrationWriter::encode_field_map(const double* map, std::size_t n_values) {
  // Same pipeline as def_field_vars: byte shuffle, then zlib at
  // DENSE_FIELD_DEFLATE_LEVEL (the HDF5 filter order of NetCDF-4).
  return h5direct::encode_chunk(reinterpret_cast<const unsigned char*>(map), n_values * sizeof(double), sizeof(double), true,
                                DENSE_FIELD_DEFLATE_LEVEL);
}

bool DenseConcentrationWriter::write_time_encoded(double time_value, const std::vector<std::vector<unsigned char>> (&chunks)[3],
                                                  const std::vector<ConcRow>& receptor_rows) {
  if (!direct_) return false;
  const std::size_t ti = time_index(time_value);
  static const char* names[3] = {"concentration_field", "dry_flux_field", "wet_flux_field"};
  for (int v = 0; v < 3; ++v) {
    if (chunks[v].size() != nz_) return false;
    // Maps of time step ti are the flat map range [ti * nz, (ti + 1) * nz).
    if (!direct_->write_encoded(names[v], ti * nz_, chunks[v], times_.size(), true, DENSE_FIELD_DEFLATE_LEVEL)) {
      if (v == 0) return false;  // nothing written yet: the caller falls back to raw values
      throw DataFormatError("HDF5 direct chunk write failed for " + path_);
    }
  }
  if (!write_receptor_slabs(ti, receptor_rows)) throw DataFormatError("HDF5 receptor write failed for " + path_);
  // Each completed frame becomes visible and durable before progress logs.
  direct_->flush();
  return true;
}

bool DenseConcentrationWriter::write_time_direct(std::size_t ti, const std::vector<double>& conc, const std::vector<double>& dry,
                                                 const std::vector<double>& wet, const std::vector<double>& c,
                                                 const std::vector<double>& d, const std::vector<double>& w) {
  // Maps of time step ti are the flat map range [ti * nz, (ti + 1) * nz).
  const std::size_t first = ti * nz_;
  if (!direct_->write_maps("concentration_field", first, nz_, conc.data(), times_.size()) ||
      !direct_->write_maps("dry_flux_field", first, nz_, dry.data(), times_.size()) ||
      !direct_->write_maps("wet_flux_field", first, nz_, wet.data(), times_.size()))
    return false;
  if (!c.empty()) {
    std::vector<std::size_t> s2 = {ti, 0}, c2 = {1, c.size()};
    if (!direct_->write_slab("concentration", s2, c2, c.data()) || !direct_->write_slab("dry_flux", s2, c2, d.data()) ||
        !direct_->write_slab("wet_flux", s2, c2, w.data()))
      return false;
  }
  // Each completed frame becomes visible and durable before progress logs.
  direct_->flush();
  return true;
}

void DenseConcentrationWriter::write_time(double time_value, const std::vector<double>& conc, const std::vector<double>& dry,
                                          const std::vector<double>& wet, const std::vector<ConcRow>& receptor_rows) {
  const std::size_t ti = time_index(time_value);
  std::vector<double> c, d, w;
  for (const auto& r : receptor_rows) {
    c.push_back(r.concentration);
    d.push_back(r.dry_flux);
    w.push_back(r.wet_flux);
  }
  if (direct_) {
    if (write_time_direct(ti, conc, dry, wet, c, d, w)) return;
    // HDF5 refused the write: reopen with NetCDF-C and rewrite this step.
    SPRTZ_LOG_WARN("dense concentration writer: parallel chunk compression failed for %s; continuing with NetCDF-C", path_.c_str());
    direct_->close();
    direct_.reset();
    file_ = NcFile::open_write(path_);
  }
  std::vector<std::size_t> start = {ti, 0, 0, 0}, count = {1, nz_, ny_, nx_};
  file_.put_double_slab(file_.var_id("concentration_field"), start, count, conc.data());
  file_.put_double_slab(file_.var_id("dry_flux_field"), start, count, dry.data());
  file_.put_double_slab(file_.var_id("wet_flux_field"), start, count, wet.data());
  if (!receptor_rows.empty()) {
    std::vector<std::size_t> s2 = {ti, 0}, c2 = {1, receptor_rows.size()};
    file_.put_double_slab(file_.var_id("concentration"), s2, c2, c.data());
    file_.put_double_slab(file_.var_id("dry_flux"), s2, c2, d.data());
    file_.put_double_slab(file_.var_id("wet_flux"), s2, c2, w.data());
  }
  // Each completed frame becomes visible and durable before progress logs.
  file_.sync();
}

}  // namespace sprtzpp
