// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzMet: station inverse-distance diagnostic meteorology and the
// SpritzWRF -> SpritzMet three-dimensional dynamical downscaling chain,
// equivalent to ``sprtz.models.spritzmet``.
#pragma once

#include <optional>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/netcdf_cf.hpp"
#include "sprtzpp/parallel.hpp"
#include "sprtzpp/spritzwrf.hpp"

namespace sprtzpp::spritzmet {

// ------------------------------------------------------------ station mode
StationMeteorology build_meteorology(const SuiteConfig& config, double power, const std::string& gpu_backend);
StationMeteorology run(const SuiteConfig& config, const std::string& output, const std::string& output_format,
                       const std::string& gpu_backend);
// Dead fine fuel moisture (float32 arithmetic as in the Python suite).
float rh_t_to_fmc(float rh_pct, float temp_k);

// --------------------------------------------------------- WRF downscaling
struct StationObservation {
  std::optional<std::string> id;
  double x = 0, y = 0;
  std::optional<double> wind_speed, wind_dir, precipitation_rate;
};
std::vector<StationObservation> read_station_measurements_csv(const std::string& path, std::optional<double> center_lat,
                                                              std::optional<double> center_lon);

struct LocalMeteorology {
  std::vector<double> x, y, latitude, longitude;  // (ny, nx)
  std::size_t nx = 0, ny = 0;
  Field u, v, precipitation_rate;  // u/v (time,z,y,x), precipitation (time,y,x)
  double center_lat = 0, center_lon = 0, dx_m = 0, dy_m = 0;
  std::string source;
  std::optional<std::string> valid_datetime_utc;
  std::optional<std::vector<std::string>> valid_datetimes_utc;
  Json metadata = Json::object();
  std::optional<Field> u10m, v10m, temperature_2m_c, relative_humidity_2m;  // (time,y,x)
  std::optional<std::vector<double>> z_levels_m() const;
};

struct WindPhysics {
  bool stability = false;
  double bulk_richardson_number = 0.0;
  bool mass_consistency = false;
  long iterations = 80;
  double relaxation = 0.8;
};

struct DownscaleOptions {
  double center_lat = 0, center_lon = 0;
  long nx = 101, ny = 101;
  double dx_m = 100.0, dy_m = 100.0, power = 2.0;
  long neighbours = 8;
  std::optional<std::vector<double>> dem_elevation_m, land_cover;  // (ny, nx)
  Json terrain_input_metadata = Json::object();
  std::string downscaling_mode = "deterministic";
  std::vector<StationObservation> stations;
  std::optional<WindPhysics> physics;
  std::string gpu_backend = "numpy";
};

// Returns the full product on rank 0 (other ranks receive an empty grid).
LocalMeteorology downscale_wrf_to_local_grid(const spritzwrf::WRFField& wrf, const DownscaleOptions& options);
std::string write_local_meteorology(const std::string& path, const LocalMeteorology& met, bool prefer_netcdf);

// Use-case 01 orchestration (``usecases/common/wind_downscaling_cli.py``).
struct WindWorkflowOptions {
  std::vector<std::string> wrf_paths;
  std::string output;
  std::optional<double> center_lat, center_lon, south, north, west, east;
  long nx = 101, ny = 101;
  double dx = 100.0, dy = 100.0;
  std::optional<long> time_index, level_index;
  std::optional<std::vector<double>> field_z_levels;
  std::optional<std::string> terrain_inputs;  // NetCDF with dem_elevation_m / land_cover on the target grid
  std::string downscaling_mode = "deterministic";
  std::optional<std::string> station_measurements;
  bool advanced_physics = false;
  double bulk_richardson_number = 0.0;
  long mass_consistency_iterations = 80;
  double mass_consistency_relaxation = 0.8;
  std::optional<double> temporal_resolution_s;
  bool json = false;
  std::string gpu_backend = "numpy";
};
int run_wind_workflow(const WindWorkflowOptions& options);

}  // namespace sprtzpp::spritzmet
