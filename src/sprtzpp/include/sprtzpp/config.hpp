// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Configuration model equivalent to ``sprtz.config``: the same JSON keys,
// aliases, defaults and validation messages, plus the tolerant legacy
// ``KEY = value`` control-file reader.  The original JSON document is kept
// in ``raw`` so unknown keys survive round trips.
#pragma once

#include <optional>
#include <stdexcept>
#include <string>
#include <vector>

#include "sprtzpp/datetime.hpp"
#include "sprtzpp/json.hpp"

namespace sprtzpp {

class ConfigurationError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};
class DataFormatError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

struct GridConfig {
  long long nx = 10, ny = 10;
  double dx = 1000.0, dy = 1000.0, x0 = 0.0, y0 = 0.0;
  std::string projection = "LOCAL";
  std::vector<double> x() const;
  std::vector<double> y() const;
  Json to_json() const;  // dataclasses.asdict(GridConfig)
};

struct Station {
  std::string id;
  double x = 0, y = 0, wind_speed = 0, wind_dir = 0;
  double temperature = 293.15, mixing_height = 1000.0, precipitation_rate = 0.0;
  Json raw;  // original mapping (for asdict-style JSON output)
};

struct Source {
  std::string id;
  double x = 0, y = 0, z = 0;
  std::optional<double> latitude, longitude;
  double emission_rate = 1.0, stack_height = 10.0;
  std::optional<double> height_agl_m;
  double exit_velocity = 0.0, exit_temperature = 293.15, stack_diameter = 1.0;
  std::string source_type = "point", material = "generic";
  std::optional<std::string> start_datetime, end_datetime;
  double width = 0, length = 0, height = 0, heat_release = 0, deposition_velocity = 0;
  double wet_scavenging = 0, decay_rate = 0, settling_velocity = 0;
};

struct Receptor {
  std::string id;
  double x = 0, y = 0, z = 0;
  std::optional<double> latitude, longitude;
  // Python ``str()`` of the configured numbers (CSV output fidelity).
  std::string x_repr, y_repr, z_repr;
};

struct FireIgnitionPoint {
  std::optional<double> lat, lon;
  std::string time;
  std::optional<long long> row, col;
};

struct SpottingConfig {
  std::string model = "randomfront";
  double firebrand_radius_m = 0.010, abl_height_m = 1000.0;
  long long n_firebrands_per_cell = 5;
  double intensity_threshold_kw_m = 100.0, sigma_spotting = 0.70, sigma_angular_rad = 0.785, p_percentile = 0.995;
};

struct BuoyancyConfig {
  bool enabled = false;
  double nc_wind_dominated = 2.0, nc_plume_dominated = 10.0, alpha_inflow_max = 0.35, beta_updraft_max = 0.50;
  long long inflow_radius_cells = 3;
  double prob_threshold = 0.5;
};

struct GPUConfig {
  std::string backend = "numpy";
  long long device_id = 0;
  bool cupy_stream = true;
  long long chunk_realizations = 0;
};

struct FireConfig {
  std::vector<FireIgnitionPoint> ignitions;
  long long realizations = 100;
  std::string ros_model = "wang";
  double moisture_default = 0.08;
  bool spotting = false;
  std::string spotting_model = "randomfront";
  SpottingConfig spotting_config;
  std::string fuel_map = "corine";
  double t_max_seconds = 21600.0, output_interval_seconds = 600.0;
  long long seed = 42;
  bool numba = false;
  std::string parallel = "auto";
  BuoyancyConfig buoyancy;
  GPUConfig gpu;
  // C++-only extension: "numpy" (bit-compatible sequential stream, default)
  // or "parallel" (independent per-realization streams; OpenMP/CUDA).
  std::string rng_mode = "numpy";
  void validate() const;
};

class SuiteConfig {
 public:
  GridConfig grid;
  std::vector<Station> stations;
  std::vector<Source> sources;
  std::vector<Receptor> receptors;
  Json landuse = Json::object();
  Json run = Json::object();  // original keys plus lower-case aliases
  std::optional<FireConfig> fire;
  Json raw = Json::object();

  void validate() const;
  // ``config.run.get(name, config.run.get(name.upper()))`` for each name.
  const Json* run_value(std::initializer_list<const char*> names) const;
  double run_double(std::initializer_list<const char*> names, double fallback) const;
  std::string run_text(std::initializer_list<const char*> names, const std::string& fallback) const;
  bool has_metadata_center() const;
  double center_lat() const;
  double center_lon() const;
};

std::string normalize_backend(const std::string& value);
std::string configured_backend(const Json& run, const std::optional<std::string>& override_backend = std::nullopt);
std::vector<double> parse_field_z_levels(const Json* value);
std::optional<DateTime> parse_datetime_value(const Json* value, const std::string& field_name);
std::optional<DateTime> run_datetime(const Json& run, std::initializer_list<const char*> names);

SuiteConfig from_mapping(const Json& data, bool validate = true);
SuiteConfig load_config(const std::string& path);
Json legacy_to_mapping(const std::string& path);

}  // namespace sprtzpp
