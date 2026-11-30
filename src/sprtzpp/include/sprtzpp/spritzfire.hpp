// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzFire: stochastic cellular-automaton wildfire spread with optional
// RandomFront-style spotting and one-way buoyancy wind correction,
// equivalent to ``sprtz.models.firefront`` / ``firefront_spotting`` /
// ``buoyancy`` / ``firefront_io`` / ``firefront_mpi``.
//
// RNG modes (``fire.rng_mode``):
//  * ``numpy`` (default): one sequential ``default_rng(seed)`` stream shared by
//    all realizations, bit-compatible with the Python suite.
//  * ``parallel``: C++-only extension. Each CA transition draws from a
//    counter-based hash of (seed, step, realization, cell, neighbour), so the
//    sweep is order-independent and runs on OpenMP threads or CUDA with
//    identical results; spotting uses one spawned stream per realization.
#pragma once

#include <cstdint>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/json.hpp"
#include "sprtzpp/rng.hpp"

namespace sprtzpp::spritzfire {

constexpr double C_WIND_WANG = 0.1783;
constexpr double C_WIND_CLASSIC = 0.045;
constexpr double C_SLOPE = 3.533;
constexpr double C_MOISTURE = -0.014;
constexpr double HEAT_OF_COMBUSTION_KJ_KG = 18000.0;

double f_wind_wang(double bearing, double wind_dir, double wind_speed);
double f_wind_classic(double bearing, double wind_dir, double wind_speed);
double f_slope(double slope_deg);
double f_moisture(double fmc);
double ros(int fuel_j, double wind_speed, double wind_dir, double bearing, double slope_deg, double fmc, bool wang);
double transition_probability(int fuel_i, int fuel_j, double bearing, double wind_dir, double wind_speed, double slope_deg,
                              double fmc, bool wang);
double transition_time(double ros_ms, double dx, bool diagonal);

struct Snapshot {
  double t;
  std::vector<float> fire_probability, intensity;  // (ny, nx)
};

struct FireResult {
  std::size_t ny = 0, nx = 0;
  std::vector<float> fire_probability, arrival_time, intensity;
  std::vector<Snapshot> snapshots;
};

class FireFront {
 public:
  FireFront(std::vector<float> dem, std::vector<std::int8_t> fuel, std::size_t ny, std::size_t nx, FireConfig cfg, double dx);
  void set_ignitions(const std::vector<std::pair<long, long>>& cells, double t0);
  FireResult run(const std::vector<float>& wind_speed, const std::vector<float>& wind_dir, const std::vector<float>* moisture,
                 double t_start, bool use_gpu);
  std::vector<float> fire_probability() const;
  std::vector<float> mean_arrival_time() const;
  const std::vector<std::uint8_t>& burning() const { return burning_; }
  const std::vector<float>& arrived() const { return arrived_; }
  long realizations() const { return R_; }

 private:
  void ca_step_numpy(const float* ws, const float* wd, const float* mst, double t, double dt);
  void ca_step_parallel(const float* ws, const float* wd, const float* mst, double t, double dt, std::uint64_t step, bool use_gpu);
  void commit_and_intensity(const std::vector<float>& ros_grid, const float* mst, double t, double dt);
  int spotting_step(const float* ws, const float* wd, double t);

  std::size_t ny_, nx_;
  long R_;
  FireConfig cfg_;
  double dx_;
  std::vector<float> dem_, slope_;
  std::vector<std::int8_t> fuel_;
  std::vector<std::uint8_t> burning_;
  std::vector<float> arrived_, pending_, intensity_;
  std::vector<Snapshot> snapshots_;
  Generator rng_;
  std::vector<Generator> spot_rngs_;
};

// Buoyancy: returns the corrected wind speed (one-way, inputs untouched).
std::vector<float> buoyancy_corrected_wind(const std::vector<float>& ws, const std::vector<float>& intensity,
                                           const std::vector<float>& fire_prob, const std::vector<float>* temp_k, std::size_t ny,
                                           std::size_t nx, const BuoyancyConfig& cfg);

// I/O (``firefront_io``).
void write_netcdf(const std::string& path, const FireResult& r, double dx, double dy, const FireConfig& cfg, const std::string& t_start);
void write_json_result(const std::string& path, const FireResult& r);
void write_csv(const std::string& path, const FireResult& r);
Json geojson_perimeters(const std::vector<Snapshot>& snaps, std::size_t ny, std::size_t nx, double threshold);

// ``workflow.run_firefront_serial`` / ``firefront_mpi.run_mpi``.
Json run_workflow(const SuiteConfig& config, const std::string& output_dir, const std::string& interchange,
                  const std::string& gpu_backend, bool allow_mpi);

}  // namespace sprtzpp::spritzfire
