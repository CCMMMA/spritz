// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzMet: station inverse-distance diagnostic meteorology and the
// SpritzWRF -> SpritzMet three-dimensional dynamical downscaling chain,
// equivalent to ``sprtz.models.spritzmet``.
#pragma once

#include <map>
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
// Map chunks of the time-dependent (y, x)-mapped product variables already
// encoded with the NetCDF filter pipeline (shuffle + deflate at the product
// deflate level), keyed by variable, maps in (time, z) row-major order.
// MPI ranks encode the frames they computed, so rank 0 only stores chunks.
using EncodedMaps = std::map<std::string, std::vector<std::vector<unsigned char>>>;
// Encode every map of the time-dependent product variables of ``met``
// (OpenMP over maps); empty when HDF5 direct writes are unavailable.
EncodedMaps encode_product_maps(const LocalMeteorology& met, int deflate_level);
// True when every time-dependent product variable of an (ny, nx) grid is
// stored one map per chunk, i.e. encode_product_maps covers all of them.
bool product_maps_chunked(std::size_t ny, std::size_t nx);
// Byte serialisation of EncodedMaps for MPI transfer.
std::string pack_encoded_maps(const EncodedMaps& maps);
EncodedMaps unpack_encoded_maps(const std::string& text);

// deflate_level: zlib level 0..9 of every NetCDF variable (0 disables it).
// ``encoded`` (optional) holds pre-encoded chunks of every frame of ``met``.
// With ``encoded`` the time-dependent fields of ``met`` may be shape-only
// (empty data, MPI frames whose maps arrived encoded); writing fails with
// DataFormatError if such a field would then need its raw values.
std::string write_local_meteorology(const std::string& path, const LocalMeteorology& met, bool prefer_netcdf, int deflate_level = 4,
                                    const EncodedMaps* encoded = nullptr);
// Append the frames of ``met`` to a product written by write_local_meteorology
// that already holds ``start`` frames; returns false (file untouched) when
// appending is not possible and the caller must rewrite the product.  The
// mapped variables are written with parallel (or pre-encoded) chunks.
bool append_local_meteorology(const std::string& path, const LocalMeteorology& met, std::size_t start, const std::string& source,
                              int deflate_level = 4, const EncodedMaps* encoded = nullptr);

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
  std::string decomposition = "auto";  // auto | frames | rows
  long checkpoint_interval = 6;         // 0: final product only
  int netcdf_deflate_level = 4;         // 0..9, 0 disables compression
};
int run_wind_workflow(const WindWorkflowOptions& options);

}  // namespace sprtzpp::spritzmet
