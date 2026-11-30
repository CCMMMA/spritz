// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/config.hpp"

#include <algorithm>
#include <cmath>
#include <fstream>
#include <map>
#include <set>
#include <sstream>

namespace sprtzpp {
namespace {

std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), ::tolower);
  return s;
}
std::string upper(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), ::toupper);
  return s;
}
std::string strip(const std::string& s) {
  std::size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

const Json* get_alias(const Json& obj, std::initializer_list<const char*> keys) {
  for (const char* k : keys)
    if (const Json* v = obj.find(k)) return v;
  return nullptr;
}

double num(const Json& obj, std::initializer_list<const char*> keys, double fallback) {
  const Json* v = get_alias(obj, keys);
  return v ? v->as_double() : fallback;
}

std::optional<double> opt_num(const Json& obj, const char* key) {
  const Json* v = obj.find(key);
  if (!v || v->is_null()) return std::nullopt;
  return v->as_double();
}

void check_keys(const Json& item, const std::set<std::string>& allowed, const std::string& cls) {
  for (const auto& kv : item.as_object())
    if (!allowed.count(kv.first))
      throw ConfigurationError(cls + ".__init__() got an unexpected keyword argument '" + kv.first + "'");
}

const std::map<std::string, std::string>& backend_aliases() {
  static const std::map<std::string, std::string> m = {
      {"gauss", "gaussian"},       {"gaussian", "gaussian"},     {"spritz", "gaussian"},
      {"particle", "particles"},   {"particles", "particles"},   {"lagrangian", "particles"},
      {"firefront", "firefront"},  {"fire", "firefront"},        {"fire+puff", "fire+puff"},
      {"firms", "firms"},          {"firms+fire", "firms+fire"}, {"firms+fire+puff", "firms+fire+puff"},
  };
  return m;
}

// Python datetime ordering, including the naive/aware TypeError.
void validate_pair(const std::optional<DateTime>& start, const std::optional<DateTime>& end, const std::string& label) {
  if (!start || !end) return;
  if (start->aware != end->aware)
    throw ConfigurationError(label + " start and end datetimes must use compatible timezone information");
  double a = start->aware ? start->utc_seconds_f() : static_cast<double>(start->local_seconds) + start->microsecond * 1e-6;
  double b = end->aware ? end->utc_seconds_f() : static_cast<double>(end->local_seconds) + end->microsecond * 1e-6;
  if (b < a) throw ConfigurationError(label + " end datetime must not be before start datetime");
}

std::vector<double> generated_levels(const Json& spec) {
  std::string preset = lower(strip(get_alias(spec, {"preset", "distribution"}) ? get_alias(spec, {"preset", "distribution"})->as_string() : "explicit"));
  long long count = get_alias(spec, {"count", "levels", "n_levels"}) ? get_alias(spec, {"count", "levels", "n_levels"})->as_int() : 0;
  if (count <= 0) return {};
  long long start_index = spec.find("start_index") ? spec.at("start_index").as_int() : 0;
  std::vector<double> out;
  if (preset == "exponential" || preset == "exp") {
    double base = num(spec, {"base_m", "scale_m"}, 10.0);
    if (base < 0) throw ConfigurationError("run.field_z_levels.base_m must be non-negative");
    for (long long i = 0; i < count; ++i) out.push_back(base * std::exp(static_cast<double>(start_index + i)));
    return out;
  }
  if (preset == "linear" || preset == "uniform") {
    double start = num(spec, {"start_m"}, 0.0);
    double spacing = num(spec, {"spacing_m", "dz_m"}, 1.0);
    if (start < 0 || spacing < 0) throw ConfigurationError("run.field_z_levels linear values must be non-negative");
    for (long long i = 0; i < count; ++i) out.push_back(start + spacing * static_cast<double>(i));
    return out;
  }
  throw ConfigurationError("run.field_z_levels.preset must be exponential or linear");
}

std::string number_repr(const Json& v) {
  if (v.is_int()) return std::to_string(v.as_int());
  if (v.is_number()) return py_float_repr(v.as_double());
  return v.as_string();
}

}  // namespace

std::vector<double> GridConfig::x() const {
  std::vector<double> v(static_cast<std::size_t>(nx));
  for (long long i = 0; i < nx; ++i) v[static_cast<std::size_t>(i)] = x0 + static_cast<double>(i) * dx;
  return v;
}
std::vector<double> GridConfig::y() const {
  std::vector<double> v(static_cast<std::size_t>(ny));
  for (long long i = 0; i < ny; ++i) v[static_cast<std::size_t>(i)] = y0 + static_cast<double>(i) * dy;
  return v;
}
Json GridConfig::to_json() const {
  Json g = Json::object();
  g.set("nx", nx);
  g.set("ny", ny);
  g.set("dx", dx);
  g.set("dy", dy);
  g.set("x0", x0);
  g.set("y0", y0);
  g.set("projection", projection);
  return g;
}

std::string normalize_backend(const std::string& value) {
  auto it = backend_aliases().find(lower(strip(value)));
  if (it == backend_aliases().end())
    throw ConfigurationError(
        "run.backend must be gaussian/gauss, particles, firefront, fire+puff, firms, firms+fire, or firms+fire+puff");
  return it->second;
}

std::string configured_backend(const Json& run, const std::optional<std::string>& override_backend) {
  if (override_backend) return normalize_backend(*override_backend);
  const Json* v = get_alias(run, {"backend", "BACKEND", "dispersion_backend", "DISPERSION_BACKEND"});
  return normalize_backend(v ? v->as_string() : "gaussian");
}

std::vector<double> parse_field_z_levels(const Json* value) {
  if (value == nullptr || value->is_null()) return {0.0};
  std::vector<double> levels;
  if (value->is_object()) {
    levels = generated_levels(*value);
    if (levels.empty()) throw ConfigurationError("run.field_z_levels.count must be positive");
    return levels;
  }
  if (value->is_string()) {
    std::stringstream ss(value->str());
    std::string part;
    while (std::getline(ss, part, ',')) {
      part = strip(part);
      if (!part.empty()) levels.push_back(Json(part).as_double());
    }
    if (levels.empty()) throw ConfigurationError("run.field_z_levels must not be empty");
  } else if (value->is_number()) {
    levels.push_back(value->as_double());
  } else if (value->is_array()) {
    try {
      for (const auto& v : value->as_array()) levels.push_back(v.as_double());
    } catch (const std::exception&) {
      throw ConfigurationError("run.field_z_levels must be a number or list of numbers");
    }
  } else {
    throw ConfigurationError("run.field_z_levels must be a number or list of numbers");
  }
  if (levels.empty()) throw ConfigurationError("run.field_z_levels must not be empty");
  for (double l : levels)
    if (l < 0) throw ConfigurationError("run.field_z_levels must be non-negative");
  return levels;
}

std::optional<DateTime> parse_datetime_value(const Json* value, const std::string& field_name) {
  if (value == nullptr || value->is_null()) return std::nullopt;
  if (value->is_string() && value->str().empty()) return std::nullopt;
  auto dt = parse_iso_datetime(strip(value->as_string()));
  if (!dt) throw ConfigurationError(field_name + " must be an ISO-8601 datetime");
  return dt;
}

std::optional<DateTime> run_datetime(const Json& run, std::initializer_list<const char*> names) {
  for (const char* name : names) {
    const Json* v = run.find(name);
    if (!v) v = run.find(upper(name));
    if (v && !v->is_null()) return parse_datetime_value(v, std::string("run.") + name);
  }
  return std::nullopt;
}

void FireConfig::validate() const {
  if (realizations <= 0) throw ConfigurationError("fire.realizations must be positive");
  if (ros_model != "wang" && ros_model != "classic") throw ConfigurationError("fire.ros_model must be wang or classic");
  if (!(moisture_default >= 0.0 && moisture_default <= 1.0)) throw ConfigurationError("fire.moisture_default must be in [0, 1]");
  if (t_max_seconds <= 0 || output_interval_seconds <= 0) throw ConfigurationError("fire durations must be positive");
  if (parallel != "auto" && parallel != "mpi" && parallel != "serial")
    throw ConfigurationError("fire.parallel must be auto, mpi, or serial");
  if (rng_mode != "numpy" && rng_mode != "parallel") throw ConfigurationError("fire.rng_mode must be numpy or parallel");
}

const Json* SuiteConfig::run_value(std::initializer_list<const char*> names) const {
  for (const char* name : names) {
    const Json* v = run.find(name);
    if (v == nullptr) v = run.find(upper(name));
    if (v != nullptr && !v->is_null()) return v;
  }
  return nullptr;
}

double SuiteConfig::run_double(std::initializer_list<const char*> names, double fallback) const {
  const Json* v = run_value(names);
  return v ? v->as_double() : fallback;
}

std::string SuiteConfig::run_text(std::initializer_list<const char*> names, const std::string& fallback) const {
  const Json* v = run_value(names);
  return v ? v->as_string() : fallback;
}

bool SuiteConfig::has_metadata_center() const {
  const Json* md = raw.find("metadata");
  return md && md->is_object() && md->contains("center_lat") && md->contains("center_lon");
}
double SuiteConfig::center_lat() const { return raw.at("metadata").at("center_lat").as_double(); }
double SuiteConfig::center_lon() const { return raw.at("metadata").at("center_lon").as_double(); }

void SuiteConfig::validate() const {
  if (grid.nx <= 0 || grid.ny <= 0) throw ConfigurationError("grid nx and ny must be positive integers");
  if (grid.dx <= 0 || grid.dy <= 0) throw ConfigurationError("grid dx and dy must be positive");
  if (fire) fire->validate();
  {
    std::set<std::string> seen;
    for (const auto& s : stations) {
      if (s.id.empty()) throw ConfigurationError("station id must not be empty");
      if (s.wind_speed < 0) throw ConfigurationError("station " + s.id + ": wind_speed must be non-negative");
      if (!(s.wind_dir >= 0 && s.wind_dir <= 360)) throw ConfigurationError("station " + s.id + ": wind_dir must be in [0, 360]");
      if (s.mixing_height <= 0) throw ConfigurationError("station " + s.id + ": mixing_height must be positive");
      if (s.precipitation_rate < 0) throw ConfigurationError("station " + s.id + ": precipitation_rate must be non-negative");
      if (!seen.insert(s.id).second) throw ConfigurationError("duplicate id: " + s.id);
    }
  }
  {
    std::set<std::string> seen;
    static const std::set<std::string> types = {"point", "area", "volume", "line", "road", "roadway", "flare", "spray"};
    static const std::set<std::string> materials = {"generic", "paper", "plastic"};
    for (const auto& s : sources) {
      const std::string& id = s.id;
      if (id.empty()) throw ConfigurationError("source id must not be empty");
      if (!types.count(lower(s.source_type))) throw ConfigurationError("source " + id + ": unsupported source_type");
      if (s.emission_rate < 0) throw ConfigurationError("source " + id + ": emission_rate must be non-negative");
      if (s.stack_height < 0) throw ConfigurationError("source " + id + ": stack_height must be non-negative");
      if (s.height_agl_m && *s.height_agl_m < 0) throw ConfigurationError("source " + id + ": height_agl_m must be non-negative");
      if (s.latitude && !(*s.latitude >= -90.0 && *s.latitude <= 90.0)) throw ConfigurationError("source " + id + ": latitude must be in [-90, 90]");
      if (s.longitude && !(*s.longitude >= -180.0 && *s.longitude <= 180.0)) throw ConfigurationError("source " + id + ": longitude must be in [-180, 180]");
      if (!materials.count(lower(s.material))) throw ConfigurationError("source " + id + ": material must be generic, paper, or plastic");
      Json sd = s.start_datetime ? Json(*s.start_datetime) : Json();
      Json ed = s.end_datetime ? Json(*s.end_datetime) : Json();
      validate_pair(parse_datetime_value(&sd, "source " + id + " start_datetime"),
                    parse_datetime_value(&ed, "source " + id + " end_datetime"), "source " + id);
      const std::pair<const char*, double> nonneg[] = {
          {"stack_diameter", s.stack_diameter}, {"width", s.width}, {"length", s.length}, {"height", s.height},
          {"heat_release", s.heat_release}, {"deposition_velocity", s.deposition_velocity},
          {"wet_scavenging", s.wet_scavenging}, {"decay_rate", s.decay_rate}, {"settling_velocity", s.settling_velocity}};
      for (const auto& kv : nonneg)
        if (kv.second < 0) throw ConfigurationError("source " + id + ": " + kv.first + " must be non-negative");
      if (!seen.insert(id).second) throw ConfigurationError("duplicate id: " + id);
    }
  }
  {
    std::set<std::string> seen;
    for (const auto& r : receptors) {
      if (r.id.empty()) throw ConfigurationError("receptor id must not be empty");
      if (r.latitude && !(*r.latitude >= -90.0 && *r.latitude <= 90.0)) throw ConfigurationError("receptor " + r.id + ": latitude must be in [-90, 90]");
      if (r.longitude && !(*r.longitude >= -180.0 && *r.longitude <= 180.0)) throw ConfigurationError("receptor " + r.id + ": longitude must be in [-180, 180]");
      if (!seen.insert(r.id).second) throw ConfigurationError("duplicate id: " + r.id);
    }
  }
  std::string stability = upper(run_value({"stability"}) ? run_value({"stability"})->as_string() : "D");
  if (stability.size() != 1 || std::string("ABCDEF").find(stability) == std::string::npos)
    throw ConfigurationError("run.stability must be one of A, B, C, D, E, F");
  if (const Json* t = run_value({"threshold"}); t && t->as_double() < 0) throw ConfigurationError("run.threshold must be non-negative");
  std::string mode = lower(run_text({"numerical_mode"}, "puff"));
  if (mode != "puff" && mode != "plume") throw ConfigurationError("run.numerical_mode must be puff or plume");
  if (run_double({"averaging_time_s"}, 3600.0) <= 0) throw ConfigurationError("run.averaging_time_s must be positive");
  if (const Json* v = run_value({"output_interval_s"}); v && v->as_double() <= 0) throw ConfigurationError("run.output_interval_s must be positive");
  if (const Json* v = run_value({"output_duration_s"}); v && v->as_double() <= 0) throw ConfigurationError("run.output_duration_s must be positive");
  if (const Json* v = run_value({"output_start_s"}); v && v->as_double() < 0) throw ConfigurationError("run.output_start_s must be non-negative");
  configured_backend(run);
  if (const Json* v = run_value({"concentration_output"})) {
    static const std::set<std::string> modes = {"receptor", "receptors", "grid", "field", "grid_field", "both"};
    if (!modes.count(lower(strip(v->as_string())))) throw ConfigurationError("run.concentration_output must be receptors, grid, or both");
  }
  parse_field_z_levels(run_value({"field_z_levels", "z_levels"}));
  if (const Json* v = run_value({"field_z_reference"})) {
    std::string ref = v->as_string();
    if (ref != "height_above_ground" && ref != "height_above_sea_level")
      throw ConfigurationError("run.field_z_reference must be height_above_ground or height_above_sea_level");
  }
  validate_pair(run_datetime(run, {"weather_start_datetime", "simulation_start_datetime"}),
                run_datetime(run, {"weather_end_datetime", "simulation_end_datetime"}), "weather simulation");
  validate_pair(run_datetime(run, {"event_start_datetime", "fire_start_datetime"}),
                run_datetime(run, {"event_end_datetime", "fire_end_datetime"}), "fire/arson event");
  validate_pair(run_datetime(run, {"firefighters_start_datetime"}), run_datetime(run, {"firefighters_end_datetime"}),
                "firefighters actions");
  if (const Json* v = run_value({"precipitation_washout_coefficient_s_per_mm_h"}); v && v->as_double() < 0)
    throw ConfigurationError("run.precipitation_washout_coefficient_s_per_mm_h must be non-negative");
  if (const Json* v = run_value({"firefighters_emission_factor"})) {
    double f = v->as_double();
    if (!(f >= 0.0 && f <= 1.0)) throw ConfigurationError("run.firefighters_emission_factor must be in [0, 1]");
  }
}

SuiteConfig from_mapping(const Json& data, bool validate) {
  if (!data.is_object()) throw DataFormatError("configuration root must be a JSON object");
  SuiteConfig cfg;
  cfg.raw = data;
  const Json& g = data.contains("grid") ? data.at("grid") : data;
  cfg.grid.nx = static_cast<long long>(num(g, {"nx", "NX"}, 10));
  cfg.grid.ny = static_cast<long long>(num(g, {"ny", "NY"}, 10));
  if (const Json* v = get_alias(g, {"nx", "NX"})) cfg.grid.nx = v->as_int();
  if (const Json* v = get_alias(g, {"ny", "NY"})) cfg.grid.ny = v->as_int();
  cfg.grid.dx = num(g, {"dx", "DX"}, 1000.0);
  cfg.grid.dy = num(g, {"dy", "DY", "dx", "DX"}, 1000.0);
  cfg.grid.x0 = num(g, {"x0", "X0"}, 0.0);
  cfg.grid.y0 = num(g, {"y0", "Y0"}, 0.0);
  if (const Json* v = get_alias(g, {"projection", "PROJECTION"})) cfg.grid.projection = v->as_string();

  static const std::set<std::string> station_keys = {"id", "x", "y", "wind_speed", "wind_dir", "temperature", "mixing_height", "precipitation_rate"};
  if (const Json* list = data.find("stations")) {
    for (const auto& item : list->as_array()) {
      check_keys(item, station_keys, "Station");
      Station s;
      s.raw = item;
      s.id = item.at("id").as_string();
      s.x = item.at("x").as_double();
      s.y = item.at("y").as_double();
      s.wind_speed = item.at("wind_speed").as_double();
      s.wind_dir = item.at("wind_dir").as_double();
      s.temperature = num(item, {"temperature"}, 293.15);
      s.mixing_height = num(item, {"mixing_height"}, 1000.0);
      s.precipitation_rate = num(item, {"precipitation_rate"}, 0.0);
      cfg.stations.push_back(s);
    }
  }
  if (const Json* list = data.find("sources")) {
    for (const auto& original : list->as_array()) {
      // Height and ground-elevation aliases (sprtz.config._source_mapping).
      Json item = original;
      for (const char* alias : {"height_agl_m", "height_on_ground_m", "release_height_m", "chimney_height_m", "stack_height_m"})
        if (item.contains(alias) && !item.contains("stack_height")) item.set("stack_height", item.at(alias));
      if (!item.contains("height_agl_m") && item.contains("stack_height")) item.set("height_agl_m", item.at("stack_height"));
      for (const char* alias : {"source_ground_height_m", "source_z_m", "ground_elevation_m"})
        if (item.contains(alias) && !item.contains("z")) item.set("z", item.at(alias));
      Source s;
      s.id = item.at("id").as_string();
      s.x = item.at("x").as_double();
      s.y = item.at("y").as_double();
      s.z = num(item, {"z"}, 0.0);
      s.latitude = opt_num(item, "latitude");
      s.longitude = opt_num(item, "longitude");
      s.emission_rate = num(item, {"emission_rate"}, 1.0);
      s.stack_height = num(item, {"stack_height"}, 10.0);
      s.height_agl_m = opt_num(item, "height_agl_m");
      s.exit_velocity = num(item, {"exit_velocity"}, 0.0);
      s.exit_temperature = num(item, {"exit_temperature"}, 293.15);
      s.stack_diameter = num(item, {"stack_diameter"}, 1.0);
      if (const Json* v = item.find("source_type")) s.source_type = v->as_string();
      if (const Json* v = item.find("material")) s.material = v->as_string();
      if (const Json* v = item.find("start_datetime"); v && !v->is_null()) s.start_datetime = v->as_string();
      if (const Json* v = item.find("end_datetime"); v && !v->is_null()) s.end_datetime = v->as_string();
      s.width = num(item, {"width"}, 0.0);
      s.length = num(item, {"length"}, 0.0);
      s.height = num(item, {"height"}, 0.0);
      s.heat_release = num(item, {"heat_release"}, 0.0);
      s.deposition_velocity = num(item, {"deposition_velocity"}, 0.0);
      s.wet_scavenging = num(item, {"wet_scavenging"}, 0.0);
      s.decay_rate = num(item, {"decay_rate"}, 0.0);
      s.settling_velocity = num(item, {"settling_velocity"}, 0.0);
      cfg.sources.push_back(s);
    }
  }
  static const std::set<std::string> receptor_keys = {"id", "x", "y", "z", "latitude", "longitude"};
  if (const Json* list = data.find("receptors")) {
    for (const auto& item : list->as_array()) {
      check_keys(item, receptor_keys, "Receptor");
      Receptor r;
      r.id = item.at("id").as_string();
      r.x = item.at("x").as_double();
      r.y = item.at("y").as_double();
      r.z = num(item, {"z"}, 0.0);
      r.x_repr = number_repr(item.at("x"));
      r.y_repr = number_repr(item.at("y"));
      r.z_repr = item.contains("z") ? number_repr(item.at("z")) : "0.0";
      r.latitude = opt_num(item, "latitude");
      r.longitude = opt_num(item, "longitude");
      cfg.receptors.push_back(r);
    }
  }
  if (const Json* lu = data.find("landuse")) cfg.landuse = *lu;
  if (const Json* run = data.find("run"); run && run->is_object()) {
    cfg.run = *run;
    for (const auto& kv : run->as_object()) cfg.run.set(lower(kv.first), kv.second);
  }
  if (const Json* fire = data.find("fire"); fire && !fire->is_null()) {
    FireConfig f;
    const Json& b = *fire;
    if (const Json* ign = b.find("ignitions")) {
      for (const auto& item : ign->as_array()) {
        FireIgnitionPoint p;
        p.lat = opt_num(item, "lat");
        p.lon = opt_num(item, "lon");
        if (const Json* t = item.find("time")) p.time = t->as_string();
        if (const Json* r = item.find("row"); r && !r->is_null()) p.row = r->as_int();
        if (const Json* c = item.find("col"); c && !c->is_null()) p.col = c->as_int();
        f.ignitions.push_back(p);
      }
    }
    f.realizations = b.contains("realizations") ? b.at("realizations").as_int() : f.realizations;
    if (const Json* v = b.find("ros_model")) f.ros_model = v->as_string();
    f.moisture_default = num(b, {"moisture_default"}, f.moisture_default);
    if (const Json* v = b.find("spotting")) f.spotting = v->as_bool();
    if (const Json* v = b.find("spotting_model")) f.spotting_model = v->as_string();
    if (const Json* sc = b.find("spotting_config")) {
      if (const Json* v = sc->find("model")) f.spotting_config.model = v->as_string();
      f.spotting_config.firebrand_radius_m = num(*sc, {"firebrand_radius_m"}, f.spotting_config.firebrand_radius_m);
      f.spotting_config.abl_height_m = num(*sc, {"abl_height_m"}, f.spotting_config.abl_height_m);
      if (const Json* v = sc->find("n_firebrands_per_cell")) f.spotting_config.n_firebrands_per_cell = v->as_int();
      f.spotting_config.intensity_threshold_kw_m = num(*sc, {"intensity_threshold_kw_m"}, f.spotting_config.intensity_threshold_kw_m);
      f.spotting_config.sigma_spotting = num(*sc, {"sigma_spotting"}, f.spotting_config.sigma_spotting);
      f.spotting_config.sigma_angular_rad = num(*sc, {"sigma_angular_rad"}, f.spotting_config.sigma_angular_rad);
      f.spotting_config.p_percentile = num(*sc, {"p_percentile"}, f.spotting_config.p_percentile);
    }
    if (const Json* v = b.find("fuel_map")) f.fuel_map = v->as_string();
    f.t_max_seconds = num(b, {"t_max_seconds"}, f.t_max_seconds);
    f.output_interval_seconds = num(b, {"output_interval_seconds"}, f.output_interval_seconds);
    if (const Json* v = b.find("seed")) f.seed = v->as_int();
    if (const Json* v = b.find("numba")) f.numba = v->as_bool();
    if (const Json* v = b.find("parallel")) f.parallel = v->as_string();
    if (const Json* v = b.find("rng_mode")) f.rng_mode = v->as_string();
    if (const Json* bu = b.find("buoyancy")) {
      if (const Json* v = bu->find("enabled")) f.buoyancy.enabled = v->as_bool();
      f.buoyancy.nc_wind_dominated = num(*bu, {"nc_wind_dominated"}, f.buoyancy.nc_wind_dominated);
      f.buoyancy.nc_plume_dominated = num(*bu, {"nc_plume_dominated"}, f.buoyancy.nc_plume_dominated);
      f.buoyancy.alpha_inflow_max = num(*bu, {"alpha_inflow_max"}, f.buoyancy.alpha_inflow_max);
      f.buoyancy.beta_updraft_max = num(*bu, {"beta_updraft_max"}, f.buoyancy.beta_updraft_max);
      if (const Json* v = bu->find("inflow_radius_cells")) f.buoyancy.inflow_radius_cells = v->as_int();
      f.buoyancy.prob_threshold = num(*bu, {"prob_threshold"}, f.buoyancy.prob_threshold);
    }
    if (const Json* gp = b.find("gpu")) {
      if (const Json* v = gp->find("backend")) f.gpu.backend = v->as_string();
      if (const Json* v = gp->find("device_id")) f.gpu.device_id = v->as_int();
      if (const Json* v = gp->find("cupy_stream")) f.gpu.cupy_stream = v->as_bool();
      if (const Json* v = gp->find("chunk_realizations")) f.gpu.chunk_realizations = v->as_int();
    }
    cfg.fire = f;
  }
  if (validate) cfg.validate();
  return cfg;
}

Json legacy_to_mapping(const std::string& path) {
  std::ifstream in(path);
  if (!in) throw ConfigurationError("configuration file not found: " + path);
  Json values = Json::object();
  std::string raw;
  while (std::getline(in, raw)) {
    std::string line = raw.substr(0, raw.find('!'));
    line = strip(line.substr(0, line.find('#')));
    if (line.empty()) continue;
    std::string key, value;
    std::size_t eq = line.find('='), colon = line.find(':');
    if (eq != std::string::npos) {
      key = line.substr(0, eq);
      value = line.substr(eq + 1);
    } else if (colon != std::string::npos) {
      key = line.substr(0, colon);
      value = line.substr(colon + 1);
    } else {
      std::size_t sp = line.find_first_of(" \t");
      if (sp == std::string::npos) continue;
      key = line.substr(0, sp);
      value = strip(line.substr(sp));
      if (value.empty()) continue;
    }
    value = strip(value);
    while (!value.empty() && (value.front() == '"' || value.front() == '\'')) value.erase(0, 1);
    while (!value.empty() && (value.back() == '"' || value.back() == '\'')) value.pop_back();
    values.set(upper(strip(key)), value);
  }
  auto get_f = [&](const char* k, double d) { return values.contains(k) ? values.at(k).as_double() : d; };
  Json data = Json::object();
  Json grid = Json::object();
  grid.set("nx", values.contains("NX") ? static_cast<long long>(values.at("NX").as_double()) : 10LL);
  grid.set("ny", values.contains("NY") ? static_cast<long long>(values.at("NY").as_double()) : 10LL);
  grid.set("dx", get_f("DX", 1000.0));
  grid.set("dy", get_f("DY", get_f("DX", 1000.0)));
  grid.set("x0", get_f("X0", 0.0));
  grid.set("y0", get_f("Y0", 0.0));
  grid.set("projection", values.contains("PROJECTION") ? values.at("PROJECTION") : Json("LOCAL"));
  data.set("grid", grid);
  auto csv_record = [&](const std::string& text, const std::vector<std::string>& names, const std::string& cls) {
    std::vector<std::string> parts;
    std::stringstream ss(text);
    std::string part;
    while (std::getline(ss, part, ',')) parts.push_back(strip(part));
    if (parts.size() > names.size()) throw ConfigurationError("too many CSV fields for " + cls + ": " + text);
    Json out = Json::object();
    for (std::size_t i = 0; i < parts.size(); ++i)
      out.set(names[i], names[i] == "id" ? Json(parts[i]) : Json(Json(parts[i]).as_double()));
    return out;
  };
  Json stations = Json::array(), sources = Json::array(), receptors = Json::array();
  if (values.contains("STATION"))
    stations.push_back(csv_record(values.at("STATION").str(), {"id", "x", "y", "wind_speed", "wind_dir", "temperature", "mixing_height", "precipitation_rate"}, "Station"));
  if (values.contains("SOURCE"))
    sources.push_back(csv_record(values.at("SOURCE").str(), {"id", "x", "y", "z", "emission_rate", "stack_height", "exit_velocity", "exit_temperature", "stack_diameter"}, "Source"));
  if (values.contains("RECEPTOR"))
    receptors.push_back(csv_record(values.at("RECEPTOR").str(), {"id", "x", "y", "z", "latitude", "longitude"}, "Receptor"));
  data.set("stations", stations);
  data.set("sources", sources);
  data.set("receptors", receptors);
  data.set("run", values);
  return data;
}

SuiteConfig load_config(const std::string& path) {
  std::ifstream probe(path);
  if (!probe) throw ConfigurationError("configuration file not found: " + path);
  std::string ext = path.size() >= 5 ? lower(path.substr(path.size() - 5)) : "";
  if (ext == ".json") return from_mapping(Json::parse_file(path));
  return from_mapping(legacy_to_mapping(path));
}

}  // namespace sprtzpp
