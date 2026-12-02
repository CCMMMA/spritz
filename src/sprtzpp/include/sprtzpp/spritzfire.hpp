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
//  * ``parallel``: opt-in extension, implemented identically in Python. Each
//    CA transition draws from a counter-based hash of (seed, step,
//    realization, cell, neighbour), so the sweep is order-independent and runs
//    on OpenMP threads or CUDA with identical results; spotting uses one
//    spawned stream per realization.
//
// Grid orientation: row index increases northward (``y = y0 + row * dy``),
// column index eastward; neighbour k lies at bearing k * 45 degrees.
#pragma once

#include <cstdint>
#include <map>
#include <optional>
#include <string>
#include <tuple>
#include <functional>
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

// Grid georeference of the fire products (``firefront.fire_grid_info``).
struct FireGridInfo {
  double dx = 1.0, dy = 1.0, x0 = 0.0, y0 = 0.0;
  std::vector<float> lat, lon;  // (ny, nx) when georeferenced, else empty
};

// ``firefront.ignition_schedule``: (row, col, seconds from start) cells and the
// ISO-8601 UTC run start (earliest ignition time) when known.
struct IgnitionSchedule {
  std::vector<std::tuple<long, long, double>> cells;
  std::optional<std::string> origin_iso;
};
IgnitionSchedule ignition_schedule(const SuiteConfig& config);
FireGridInfo fire_grid_info(const SuiteConfig& config);

class FireFront {
 public:
  FireFront(std::vector<float> dem, std::vector<std::int8_t> fuel, std::size_t ny, std::size_t nx, FireConfig cfg, double dx);
  void set_ignitions(const std::vector<std::pair<long, long>>& cells, double t0);
  // Cells ignited at their own time (seconds from the run start).
  void schedule_ignitions(std::vector<std::tuple<long, long, double>> cells);
  FireResult run(const std::vector<float>& wind_speed, const std::vector<float>& wind_dir, const std::vector<float>* moisture,
                 double t_start, bool use_gpu);
  std::vector<float> fire_probability() const;
  std::vector<float> mean_arrival_time() const;
  const std::vector<std::uint8_t>& burning() const { return burning_; }
  const std::vector<float>& arrived() const { return arrived_; }
  long realizations() const { return R_; }
  // MPI realization split with rng_mode "parallel": local realization r is
  // global realization offset + r (counter-based draws, spotting streams).
  void set_realization_offset(long offset);
  // Collective applied to the ROS grid of a step (max over the realizations
  // of all ranks) when its intensity is first read; empty means serial.
  void set_ros_reducer(std::function<void(std::vector<float>&)> reducer) { ros_reducer_ = std::move(reducer); }
  // Number of CA steps of run() (the same time loop without the physics).
  std::size_t step_count(double t_start) const;
  // Number of ROS reductions run() performs: one per step whose intensity is
  // read (spotting steps and snapshots) plus the final result when the last
  // step was not read.  Idle MPI ranks join exactly this many reductions.
  std::size_t ros_reduction_count(double t_start) const;

 private:
  void ca_step_numpy(const float* ws, const float* wd, const float* mst, double t, double dt);
  void ca_step_parallel(const float* ws, const float* wd, const float* mst, double t, double dt, std::uint64_t step, bool use_gpu);
  // Commits pending arrivals and records the inputs of the step intensity;
  // takes ``ros_grid`` by swap (the caller's vector is left unspecified).
  void commit_and_intensity(std::vector<float>& ros_grid, const float* mst, double t, double dt);
  // Byram intensity of the last step, evaluated lazily (as in Python) because
  // only snapshots, the result and spotting read it.
  const std::vector<float>& current_intensity();
  int spotting_step(const float* ws, const float* wd, double t);
  void apply_scheduled(double t, double t_start);
  // Mark a cell burning and grow the burning bounding box.
  void ignite(std::size_t idx, float when);
  // Burning bounding box padded by ``pad`` cells: {r0, r1, c0, c1} (half-open).
  bool active_window(long pad, long& r0, long& r1, long& c0, long& c1) const;

  std::size_t ny_, nx_;
  long R_;
  FireConfig cfg_;
  double dx_;
  std::vector<float> dem_, slope_;
  std::vector<double> slope_factor_;  // f_slope per (cell, neighbour)
  std::vector<std::tuple<long, long, double>> scheduled_;
  long bb_r0_, bb_r1_, bb_c0_, bb_c1_;  // burning bounding box (inclusive), empty when r0 > r1
  std::vector<std::int8_t> fuel_;
  std::vector<std::uint8_t> burning_;
  std::vector<float> arrived_, pending_, intensity_;
  std::vector<float> intensity_ros_;    // ROS of the last step (input of intensity_)
  const float* intensity_mst_ = nullptr;  // moisture of the last step
  bool intensity_dirty_ = false;
  std::vector<Snapshot> snapshots_;
  Generator rng_;
  std::vector<Generator> spot_rngs_;
  long real_offset_ = 0;
  std::function<void(std::vector<float>&)> ros_reducer_;
};

// Buoyancy: returns the corrected wind speed (one-way, inputs untouched).
std::vector<float> buoyancy_corrected_wind(const std::vector<float>& ws, const std::vector<float>& intensity,
                                           const std::vector<float>& fire_prob, const std::vector<float>* temp_k, std::size_t ny,
                                           std::size_t nx, const BuoyancyConfig& cfg);

// I/O (``firefront_io``).
// Snapshot map chunks already compressed elsewhere (MPI ranks), keyed by
// variable ("fire_probability", "intensity"), one entry per snapshot.
using FireEncodedMaps = std::map<std::string, std::vector<std::vector<unsigned char>>>;
// zlib level of the fire_probability / intensity snapshot maps (with shuffle).
constexpr int FIRE_MAP_DEFLATE_LEVEL = 4;
void write_netcdf(const std::string& path, const FireResult& r, const FireGridInfo& grid, const FireConfig& cfg,
                  const std::optional<std::string>& t_start, const FireEncodedMaps* encoded = nullptr);
void write_json_result(const std::string& path, const FireResult& r);
void write_csv(const std::string& path, const FireResult& r);
Json geojson_perimeters(const std::vector<Snapshot>& snaps, std::size_t ny, std::size_t nx, double threshold);

// ``workflow.run_firefront_serial`` / ``firefront_mpi.run_mpi``.
Json run_workflow(const SuiteConfig& config, const std::string& output_dir, const std::string& interchange,
                  const std::string& gpu_backend, bool allow_mpi);

}  // namespace sprtzpp::spritzfire
