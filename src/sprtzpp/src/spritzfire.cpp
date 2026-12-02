// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzFire cellular-automaton spread.  The arithmetic mirrors the Python
// dtypes: grids are float32 (dem, slope, pending/arrival times, ROS grid,
// intensity), per-transition physics is evaluated in double, and comparisons
// between float32 arrays and Python floats are performed in float32 (NumPy 2
// weak-scalar promotion).  Fire constants are named at module scope.
#include "sprtzpp/spritzfire.hpp"

#include <algorithm>
#include <atomic>
#include <chrono>
#include <cmath>
#include <cstdint>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <limits>
#include <memory>
#include <thread>
#include <tuple>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/netcdf_cf.hpp"
#include "sprtzpp/parallel.hpp"
#include "sprtzpp/profile.hpp"

namespace sprtzpp::spritzfire {

namespace fs = std::filesystem;

// Fuel classes 0..6 (non-burnable, broadleaves, shrubs, grasslands,
// fire-prone conifers, agro-forestry, non-fire-prone forest).
constexpr double NOMINAL_ROS[7] = {0.000, 0.025, 0.042, 0.058, 0.075, 0.017, 0.008};
constexpr double NOMINAL_FUEL_LOAD[7] = {0.0, 4.0, 5.0, 3.0, 6.0, 2.0, 1.5};
constexpr double P_NOM[7][7] = {
    {0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00}, {0.00, 0.30, 0.35, 0.25, 0.40, 0.20, 0.15},
    {0.00, 0.40, 0.55, 0.45, 0.60, 0.35, 0.25}, {0.00, 0.35, 0.45, 0.50, 0.50, 0.30, 0.20},
    {0.00, 0.55, 0.65, 0.55, 0.75, 0.45, 0.35}, {0.00, 0.25, 0.30, 0.25, 0.35, 0.20, 0.15},
    {0.00, 0.15, 0.20, 0.15, 0.25, 0.12, 0.10}};
// Row index increases northward (``y = y0 + row * dy``); neighbour k lies at
// bearing k * 45 degrees clockwise from north.
constexpr int NEIGHBOR_DR[8] = {1, 1, 0, -1, -1, -1, 0, 1};
constexpr int NEIGHBOR_DC[8] = {0, 1, 1, 1, 0, -1, -1, -1};
constexpr bool IS_DIAGONAL[8] = {false, true, false, true, false, true, false, true};
constexpr double PI = 3.141592653589793;
const double NEIGHBOR_BEARING[8] = {0.0, PI / 4, PI / 2, 3 * PI / 4, PI, 5 * PI / 4, 3 * PI / 2, 7 * PI / 4};
constexpr double SQRT2 = 1.4142135623730951;
// RandomFront spotting constants.
constexpr double RHO_FIREBRAND = 700.0;
constexpr double RHO_AIR = 1.2;
constexpr double G_SPOT = 9.81;
constexpr double C_DRAG = 1.0;
constexpr double LOFT_COEFFICIENT = 5.963e-4;
constexpr double LOFT_EXPONENT = 0.4326;
constexpr double NORMAL_PPF_0995 = 2.5758293035489004;
// Buoyancy constants.
constexpr double C_P = 1005.0;
constexpr double T_SURFACE = 293.0;

double f_wind_wang(double b, double wd, double ws) { return std::exp(C_WIND_WANG * ws * std::cos(b - wd)); }
double f_wind_classic(double b, double wd, double ws) { return 1.0 + C_WIND_CLASSIC * ws * std::max(0.0, std::cos(b - wd)); }
double f_slope(double s) {
  double t = std::tan(s * (PI / 180.0));
  return std::max(0.1, 1.0 + C_SLOPE * (t * t));
}
double f_moisture(double fmc) { return std::exp(C_MOISTURE * fmc * 100.0); }

double ros(int fuel_j, double ws, double wd, double b, double slope, double fmc, bool wang) {
  double ros_n = NOMINAL_ROS[fuel_j];
  if (ros_n < 1e-9) return 0.0;
  double fw = wang ? f_wind_wang(b, wd, ws) : f_wind_classic(b, wd, ws);
  return std::max(1e-5, ros_n * fw * f_slope(slope) * f_moisture(fmc));
}

double transition_time(double r, double dx, bool diagonal) { return dx * (diagonal ? SQRT2 : 1.0) / std::max(r, 1e-5); }

double transition_probability(int fi, int fj, double b, double wd, double ws, double slope, double fmc, bool wang) {
  double base = P_NOM[fi][fj];
  if (base <= 0.0) return 0.0;
  double fw = wang ? f_wind_wang(b, wd, ws) : f_wind_classic(b, wd, ws);
  return std::min(1.0, base * fw * f_slope(slope) * f_moisture(fmc));
}

namespace {
float degrees_f(float rad) { return rad * static_cast<float>(180.0 / PI); }

std::uint64_t mix64(std::uint64_t z) {
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}
// Counter-based uniform draw of the "parallel" RNG mode (same in CUDA).
double counter_uniform(std::uint64_t seed, std::uint64_t step, std::uint64_t real, std::uint64_t cell, std::uint64_t k) {
  std::uint64_t h = mix64(seed + 0x9E3779B97F4A7C15ULL * (step + 1));
  h = mix64(h ^ (real * 0xD1B54A32D192ED03ULL));
  h = mix64(h ^ (cell * 8 + k));
  return static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0);
}
}  // namespace

FireFront::FireFront(std::vector<float> dem, std::vector<std::int8_t> fuel, std::size_t ny, std::size_t nx, FireConfig cfg, double dx)
    : ny_(ny), nx_(nx), R_(cfg.realizations), cfg_(std::move(cfg)), dx_(dx), dem_(std::move(dem)), fuel_(std::move(fuel)),
      rng_(static_cast<std::uint64_t>(cfg_.seed)) {
  bb_r0_ = static_cast<long>(ny);
  bb_r1_ = -1;
  bb_c0_ = static_cast<long>(nx);
  bb_c1_ = -1;
  if (dem_.size() != ny * nx || fuel_.size() != ny * nx) throw DataFormatError("dem and fuel must have same shape");
  // Slopes toward each neighbour (degrees, float32), with edge padding.
  // Every (cell, neighbour) entry is independent: rows run in parallel.
  slope_.assign(ny * nx * 8, 0.0f);
  const long long n_rows = static_cast<long long>(ny);
#pragma omp parallel for schedule(static)
  for (long long row = 0; row < n_rows; ++row)
    for (std::size_t c = 0, r = static_cast<std::size_t>(row); c < nx; ++c)
      for (int k = 0; k < 8; ++k) {
        long rr = std::min<long>(std::max<long>(static_cast<long>(r) + NEIGHBOR_DR[k], 0), static_cast<long>(ny) - 1);
        long cc = std::min<long>(std::max<long>(static_cast<long>(c) + NEIGHBOR_DC[k], 0), static_cast<long>(nx) - 1);
        float dist = static_cast<float>(dx_ * (IS_DIAGONAL[k] ? SQRT2 : 1.0));
        float rise = dem_[static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)] - dem_[r * nx + c];
        slope_[(r * nx + c) * 8 + static_cast<std::size_t>(k)] = degrees_f(std::atan2(rise, dist));
      }
  // f_slope per (cell, neighbour): the same doubles as evaluating it per draw.
  slope_factor_.resize(slope_.size());
  const long long n_slopes = static_cast<long long>(slope_.size());
#pragma omp parallel for schedule(static)
  for (long long i = 0; i < n_slopes; ++i)
    slope_factor_[static_cast<std::size_t>(i)] = f_slope(static_cast<double>(slope_[static_cast<std::size_t>(i)]));
  const std::size_t total = static_cast<std::size_t>(R_) * ny * nx;
  burning_.assign(total, 0);
  arrived_.assign(total, std::numeric_limits<float>::infinity());
  pending_.assign(total, std::numeric_limits<float>::infinity());
  intensity_.assign(ny * nx, 0.0f);
  if (cfg_.rng_mode == "parallel")
    for (long r = 0; r < R_; ++r) spot_rngs_.emplace_back(static_cast<std::uint64_t>(cfg_.seed), std::vector<std::uint32_t>{static_cast<std::uint32_t>(r)});
}

void FireFront::set_realization_offset(long offset) {
  real_offset_ = offset;
  if (cfg_.rng_mode != "parallel") return;
  spot_rngs_.clear();
  for (long r = 0; r < R_; ++r)
    spot_rngs_.emplace_back(static_cast<std::uint64_t>(cfg_.seed), std::vector<std::uint32_t>{static_cast<std::uint32_t>(offset + r)});
}

std::size_t FireFront::step_count(double t_start) const {
  const double dt_step = std::min(60.0, std::max(1.0, cfg_.t_max_seconds / 200.0));
  std::size_t n = 0;
  for (double t = t_start; t <= t_start + cfg_.t_max_seconds + 1e-9; t += dt_step) ++n;
  return n;
}

std::size_t FireFront::ros_reduction_count(double t_start) const {
  // Replays the time loop of run(): the intensity (hence the ROS reduction)
  // of a step is read by spotting and by snapshots; run() reads it once more
  // for the result, which reduces only when the last step was not read.
  const double dt_step = std::min(60.0, std::max(1.0, cfg_.t_max_seconds / 200.0));
  const bool spotting = cfg_.spotting && cfg_.spotting_config.model == "randomfront";
  std::size_t n = 0;
  bool last_read = true;
  double next_out = t_start;
  for (double t = t_start; t <= t_start + cfg_.t_max_seconds + 1e-9; t += dt_step) {
    bool read = spotting;
    if (t >= next_out - 1e-9) {
      read = true;
      next_out += cfg_.output_interval_seconds;
    }
    n += read ? 1 : 0;
    last_read = read;
  }
  return n + (last_read ? 0 : 1);
}

void FireFront::set_ignitions(const std::vector<std::pair<long, long>>& cells, double t0) {
  for (auto [r, c] : cells) {
    if (r < 0 || c < 0 || r >= static_cast<long>(ny_) || c >= static_cast<long>(nx_)) continue;
    std::size_t cell = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
    if (fuel_[cell] == 0) continue;
    for (long real = 0; real < R_; ++real) {
      burning_[static_cast<std::size_t>(real) * ny_ * nx_ + cell] = 1;
      arrived_[static_cast<std::size_t>(real) * ny_ * nx_ + cell] = static_cast<float>(t0);
    }
    ignite(cell, static_cast<float>(t0));
  }
}

void FireFront::ignite(std::size_t idx, float /*when*/) {
  const std::size_t cell = idx % (ny_ * nx_);
  const long r = static_cast<long>(cell / nx_), c = static_cast<long>(cell % nx_);
  bb_r0_ = std::min(bb_r0_, r);
  bb_r1_ = std::max(bb_r1_, r);
  bb_c0_ = std::min(bb_c0_, c);
  bb_c1_ = std::max(bb_c1_, c);
}

bool FireFront::active_window(long pad, long& r0, long& r1, long& c0, long& c1) const {
  if (bb_r0_ > bb_r1_) return false;
  r0 = std::max(bb_r0_ - pad, 0L);
  r1 = std::min(bb_r1_ + pad + 1, static_cast<long>(ny_));
  c0 = std::max(bb_c0_ - pad, 0L);
  c1 = std::min(bb_c1_ + pad + 1, static_cast<long>(nx_));
  return true;
}

void FireFront::schedule_ignitions(std::vector<std::tuple<long, long, double>> cells) {
  std::stable_sort(cells.begin(), cells.end(), [](const auto& a, const auto& b) { return std::get<2>(a) < std::get<2>(b); });
  scheduled_ = std::move(cells);
}

// ``FireFront._apply_scheduled``: ignite every scheduled cell whose time has come.
void FireFront::apply_scheduled(double t, double t_start) {
  const std::size_t plane = ny_ * nx_;
  while (!scheduled_.empty() && t_start + std::get<2>(scheduled_.front()) <= t + 1e-9) {
    auto [r, c, t_ign] = scheduled_.front();
    scheduled_.erase(scheduled_.begin());
    if (r < 0 || c < 0 || r >= static_cast<long>(ny_) || c >= static_cast<long>(nx_)) continue;
    const std::size_t cell = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
    if (fuel_[cell] == 0) continue;
    const float when = static_cast<float>(t_start + t_ign);
    for (long real = 0; real < R_; ++real) {
      const std::size_t i = static_cast<std::size_t>(real) * plane + cell;
      if (!burning_[i]) arrived_[i] = when;
      burning_[i] = 1;
    }
    ignite(cell, when);
  }
}

// Sequential stream shared across realizations (Python ``_ca_step`` order).
//
// Phase 1 (OpenMP over realizations) enumerates, inside the burning bounding
// box, every (burning source, neighbour) candidate in the reference order and
// evaluates its wind/slope/moisture factors and transition probability; these
// tests do not depend on the random stream.  Phase 2 walks the candidates
// serially in realization-major order, re-checks the only test that can
// change within a step (a target committing in this step), draws one uniform
// per tested candidate and applies accepted transitions.  The draws, doubles
// and updates are therefore identical to the single-loop reference.
void FireFront::ca_step_numpy(const float* ws, const float* wd, const float* mst, double t, double dt) {
  const std::size_t plane = ny_ * nx_;
  const bool wang = cfg_.ros_model == "wang";
  const float limit = static_cast<float>(t + dt);
  std::vector<float> ros_grid(plane, 0.0f);
  long r0, r1, c0, c1;
  if (!active_window(0, r0, r1, c0, c1)) {
    commit_and_intensity(ros_grid, mst, t, dt);
    return;
  }
  // Everything that does not depend on the random stream (probability,
  // rate of spread and candidate arrival time) is evaluated in the parallel
  // sweep; the serial pass only draws and commits.
  struct Candidate {
    std::size_t tgt;
    double p;
    float ros, arrival;
  };
  std::vector<std::vector<Candidate>> cands(static_cast<std::size_t>(R_));
  // Candidate list of one realization (reads only that realization's state).
  auto build = [&](long real) {
    const std::size_t off = static_cast<std::size_t>(real) * plane;
    auto& out = cands[static_cast<std::size_t>(real)];
    for (long r = r0; r < r1; ++r)
      for (long c = c0; c < c1; ++c) {
        const std::size_t src = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
        if (!burning_[off + src]) continue;
        const int fi = fuel_[src];
        for (int k = 0; k < 8; ++k) {
          long nr = r + NEIGHBOR_DR[k], nc = c + NEIGHBOR_DC[k];
          if (nr < 0 || nr >= static_cast<long>(ny_) || nc < 0 || nc >= static_cast<long>(nx_)) continue;
          std::size_t tgt = static_cast<std::size_t>(nr) * nx_ + static_cast<std::size_t>(nc);
          if (burning_[off + tgt]) continue;
          if (pending_[off + tgt] <= limit) continue;
          int fj = fuel_[tgt];
          if (fj == 0) continue;
          const double fw = wang ? f_wind_wang(NEIGHBOR_BEARING[k], wd[tgt], ws[tgt]) : f_wind_classic(NEIGHBOR_BEARING[k], wd[tgt], ws[tgt]);
          const double fs = slope_factor_[src * 8 + static_cast<std::size_t>(k)];
          const double fm = f_moisture(mst[tgt]);
          const double base = P_NOM[fi][fj];
          const double p = base <= 0.0 ? 0.0 : std::min(1.0, base * fw * fs * fm);
          const double rj = std::max(1e-5, NOMINAL_ROS[fj] * fw * fs * fm);
          out.push_back({tgt, p, static_cast<float>(rj), static_cast<float>(t + transition_time(rj, dx_, IS_DIAGONAL[k]))});
        }
      }
  };
  // Serial pass of one realization: one uniform per tested candidate, in
  // realization-major order (the NumPy-compatible stream).
  auto consume = [&](long real) {
    const std::size_t off = static_cast<std::size_t>(real) * plane;
    for (const Candidate& q : cands[static_cast<std::size_t>(real)]) {
      if (pending_[off + q.tgt] <= limit) continue;  // committed earlier in this step: no draw
      if (rng_.random() >= q.p) continue;
      if (q.ros > ros_grid[q.tgt]) ros_grid[q.tgt] = q.ros;
      if (q.arrival < pending_[off + q.tgt]) pending_[off + q.tgt] = q.arrival;
    }
  };
  if (Parallel::omp_threads() <= 1 || R_ < 2) {
    profile::ScopedPhase sweep_phase("fire.ca_candidates");
    for (long real = 0; real < R_; ++real) build(real);
    sweep_phase.stop();
    profile::ScopedPhase draw_phase("fire.ca_draws");
    for (long real = 0; real < R_; ++real) consume(real);
  } else {
    // Pipelined step: realizations are claimed in increasing order and
    // built in parallel, while one thread consumes them strictly in order as
    // soon as each list is ready.  A realization's list depends only on its
    // own state, and the consumer only writes realizations it has reached,
    // so lists, draws and updates equal the two-phase serial step.  The
    // consumer builds unclaimed realizations itself while it waits, so the
    // pipeline cannot stall on a smaller team.
    profile::ScopedPhase pipe_phase("fire.ca_sweep_draws");
    std::unique_ptr<std::atomic<int>[]> ready(new std::atomic<int>[static_cast<std::size_t>(R_)]);
    for (long real = 0; real < R_; ++real) ready[static_cast<std::size_t>(real)].store(0, std::memory_order_relaxed);
    std::atomic<long> next{0};
    auto produce_one = [&]() {
      const long real = next.fetch_add(1, std::memory_order_relaxed);
      if (real >= R_) return false;
      build(real);
      ready[static_cast<std::size_t>(real)].store(1, std::memory_order_release);
      return true;
    };
#pragma omp parallel
    {
#pragma omp single nowait
      for (long real = 0; real < R_; ++real) {
        while (!ready[static_cast<std::size_t>(real)].load(std::memory_order_acquire))
          if (!produce_one()) std::this_thread::yield();
        consume(real);
      }
      while (produce_one()) {
      }
    }
  }
  commit_and_intensity(ros_grid, mst, t, dt);
}

// Order-independent gather sweep (OpenMP / CUDA), "parallel" RNG mode.
void FireFront::ca_step_parallel(const float* ws, const float* wd, const float* mst, double t, double dt, std::uint64_t step,
                                 bool use_gpu) {
  const std::size_t plane = ny_ * nx_;
  const bool wang = cfg_.ros_model == "wang";
  std::vector<float> ros_grid(plane, 0.0f);
  if (use_gpu) {
    long gr0, gr1, gc0, gc1;
    if (!active_window(1, gr0, gr1, gc0, gc1)) {
      commit_and_intensity(ros_grid, mst, t, dt);
      return;
    }
    cuda::FireStepArgs a{static_cast<int>(ny_), static_cast<int>(nx_), static_cast<int>(R_), fuel_.data(), slope_.data(), ws, wd, mst,
                         burning_.data(), pending_.data(), ros_grid.data(), t, dt, dx_, wang ? 1 : 0,
                         static_cast<std::uint64_t>(cfg_.seed), step};
    // Sweep and transfer only the rows of the padded burning bounding box.
    a.row0 = static_cast<int>(gr0);
    a.row1 = static_cast<int>(gr1);
    a.real_offset = static_cast<std::uint64_t>(real_offset_);
    if (cuda::fire_ca_step(a)) {
      commit_and_intensity(ros_grid, mst, t, dt);
      return;
    }
    SPRTZ_LOG_WARN("SpritzFire: CUDA CA step failed; falling back to OpenMP");
  }
  const float limit = static_cast<float>(t + dt);
  long r0, r1, c0, c1;
  if (!active_window(1, r0, r1, c0, c1)) {
    commit_and_intensity(ros_grid, mst, t, dt);
    return;
  }
  // Only the burning bounding box padded by one cell can receive fire.
  // Pre-step burning state is read-only during the sweep and every target
  // cell is owned by one iteration, so the result does not depend on the
  // thread count.  Threads own whole window rows: each row loops over the
  // realizations and keeps the per-cell maximum ROS directly in ros_grid
  // (max is order-free), so no per-realization ROS buffer is allocated,
  // zeroed and reduced every step.
  profile::ScopedPhase sweep_phase("fire.ca_sweep");
  const long long n_rows = static_cast<long long>(r1 - r0);
  const std::uint64_t seed = static_cast<std::uint64_t>(cfg_.seed);
  const std::size_t roff = static_cast<std::size_t>(real_offset_);
#pragma omp parallel for schedule(dynamic, 2)
  for (long long rr = 0; rr < n_rows; ++rr) {
    const long nr = r0 + static_cast<long>(rr);
    for (std::size_t real = 0; real < static_cast<std::size_t>(R_); ++real) {
      const std::size_t off = real * plane;
      for (long nc = c0; nc < c1; ++nc) {
        const std::size_t tgt = static_cast<std::size_t>(nr) * nx_ + static_cast<std::size_t>(nc);
        if (burning_[off + tgt] || pending_[off + tgt] <= limit) continue;
        const int fj = fuel_[tgt];
        if (fj == 0) continue;
        float best_ros = 0.0f, pend = pending_[off + tgt];
        for (int k = 0; k < 8; ++k) {
          long r = nr - NEIGHBOR_DR[k], c = nc - NEIGHBOR_DC[k];
          if (r < 0 || r >= static_cast<long>(ny_) || c < 0 || c >= static_cast<long>(nx_)) continue;
          std::size_t src = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
          if (!burning_[off + src]) continue;
          const double fw = wang ? f_wind_wang(NEIGHBOR_BEARING[k], wd[tgt], ws[tgt]) : f_wind_classic(NEIGHBOR_BEARING[k], wd[tgt], ws[tgt]);
          const double fs = slope_factor_[src * 8 + static_cast<std::size_t>(k)], fm = f_moisture(mst[tgt]);
          const double base = P_NOM[fuel_[src]][fj];
          const double p = base <= 0.0 ? 0.0 : std::min(1.0, base * fw * fs * fm);
          if (counter_uniform(seed, step, real + roff, src, static_cast<std::uint64_t>(k)) >= p) continue;
          double rj = std::max(1e-5, NOMINAL_ROS[fj] * fw * fs * fm);
          best_ros = std::max(best_ros, static_cast<float>(rj));
          pend = std::min(pend, static_cast<float>(t + transition_time(rj, dx_, IS_DIAGONAL[k])));
        }
        pending_[off + tgt] = pend;
        ros_grid[tgt] = std::max(ros_grid[tgt], best_ros);
      }
    }
  }
  sweep_phase.stop();
  commit_and_intensity(ros_grid, mst, t, dt);
}

void FireFront::commit_and_intensity(std::vector<float>& ros_grid, const float* mst, double t, double dt) {
  profile::ScopedPhase commit_phase("fire.commit");
  const float limit = static_cast<float>(t + dt);
  const std::size_t plane = ny_ * nx_;
  // Pending arrivals exist only next to burning cells: the burning bounding
  // box padded by one cell covers every cell that can commit.
  long r0, r1, c0, c1;
  if (active_window(1, r0, r1, c0, c1)) {
    // Every element is updated independently; only the burning bounding box
    // is shared, so it is min/max-reduced over threads (order-free).
    long nr0 = bb_r0_, nr1 = bb_r1_, nc0 = bb_c0_, nc1 = bb_c1_;
#pragma omp parallel for collapse(2) schedule(static) reduction(min : nr0, nc0) reduction(max : nr1, nc1)
    for (long real = 0; real < R_; ++real)
      for (long r = r0; r < r1; ++r)
        for (long c = c0; c < c1; ++c) {
          const std::size_t i = static_cast<std::size_t>(real) * plane + static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
          if (pending_[i] <= limit && !burning_[i]) {
            burning_[i] = 1;
            arrived_[i] = std::min(arrived_[i], pending_[i]);
            nr0 = std::min(nr0, r);
            nr1 = std::max(nr1, r);
            nc0 = std::min(nc0, c);
            nc1 = std::max(nc1, c);
          }
        }
    bb_r0_ = nr0;
    bb_r1_ = nr1;
    bb_c0_ = nc0;
    bb_c1_ = nc1;
  }
  // The full-grid intensity is deferred to ``current_intensity()``: the ROS
  // grid is kept by swap and the moisture plane outlives the time loop, so
  // the lazily evaluated field is identical to an eager one.
  intensity_ros_.swap(ros_grid);
  intensity_mst_ = mst;
  intensity_dirty_ = true;
}

const std::vector<float>& FireFront::current_intensity() {
  if (!intensity_dirty_) return intensity_;
  // MPI realization split: the step ROS is the maximum over the realizations
  // of every rank (order-free, hence identical to the serial grid).  Only
  // the intensity reads it, so the reduction runs here, once per read step,
  // rather than after every CA step; every rank reads at the same steps
  // (ros_reduction_count() replays them for ranks without realizations).
  if (ros_reducer_) {
    profile::ScopedPhase reduce_phase("fire.ros_allreduce");
    ros_reducer_(intensity_ros_);
  }
  const std::size_t plane = ny_ * nx_;
  const float* mst = intensity_mst_;
  const float* ros_grid = intensity_ros_.data();
  // Byram intensity: available fuel load x heat of combustion x ROS, with
  // the moisture fraction promoted to double as in ``byram_intensity``.
#pragma omp parallel for schedule(static)
  for (std::size_t c = 0; c < plane; ++c) {
    int f = std::min(std::max<int>(fuel_[c], 0), 6);
    double available = NOMINAL_FUEL_LOAD[f] * (1.0 - static_cast<double>(mst[c]));
    intensity_[c] = static_cast<float>(available * HEAT_OF_COMBUSTION_KJ_KG * static_cast<double>(ros_grid[c]));
  }
  intensity_dirty_ = false;
  return intensity_;
}

int FireFront::spotting_step(const float* ws, const float* wd, double t) {
  const auto& sc = cfg_.spotting_config;
  const std::size_t plane = ny_ * nx_;
  const double settling = std::sqrt((4.0 / 3.0) * G_SPOT * sc.firebrand_radius_m * (RHO_FIREBRAND / RHO_AIR - 1.0) / C_DRAG);
  double ppf = NORMAL_PPF_0995;
  if (std::fabs(sc.p_percentile - 0.995) >= 1e-9) {
    // Winitzki approximation of erfinv, as in the Python fallback.
    double x = 2.0 * sc.p_percentile - 1.0, a = 0.147, s = x >= 0 ? 1.0 : -1.0, y = std::log(1.0 - x * x);
    double term = 2.0 / (PI * a) + y / 2.0;
    ppf = std::sqrt(2.0) * s * std::sqrt(std::sqrt(term * term - y / a) - term);
  }
  const float abl = static_cast<float>(sc.abl_height_m);
  int n_spot = 0;
  const std::vector<float>& intensity = current_intensity();
  std::vector<std::size_t> sources;
  std::vector<double> dists(static_cast<std::size_t>(sc.n_firebrands_per_cell)), az(dists.size());
  for (long real = 0; real < R_; ++real) {
    Generator& g = spot_rngs_.empty() ? rng_ : spot_rngs_[static_cast<std::size_t>(real)];
    const std::size_t off = static_cast<std::size_t>(real) * plane;
    sources.clear();
    for (std::size_t cell = 0; cell < plane; ++cell)
      if (burning_[off + cell]) sources.push_back(cell);
    for (std::size_t src : sources) {
      double inten = intensity[src];
      if (inten < sc.intensity_threshold_kw_m) continue;
      double h_max = std::min(LOFT_COEFFICIENT * std::pow(inten / sc.firebrand_radius_m, LOFT_EXPONENT), static_cast<double>(abl));
      if (settling < 1e-6) continue;
      double transport = h_max * std::max(0.0, static_cast<double>(ws[src])) / settling;
      if (transport < dx_) continue;
      double mu = std::log(transport) - sc.sigma_spotting * ppf;
      for (auto& d : dists) d = g.lognormal(mu, sc.sigma_spotting);
      for (auto& a : az) a = g.normal(static_cast<double>(wd[src]), sc.sigma_angular_rad);
      long r = static_cast<long>(src / nx_), c = static_cast<long>(src % nx_);
      for (std::size_t i = 0; i < dists.size(); ++i) {
        long nr = r + static_cast<long>(std::nearbyint(dists[i] * std::cos(az[i]) / dx_));
        long nc = c + static_cast<long>(std::nearbyint(dists[i] * std::sin(az[i]) / dx_));
        if (nr < 0 || nc < 0 || nr >= static_cast<long>(ny_) || nc >= static_cast<long>(nx_)) continue;
        std::size_t tgt = static_cast<std::size_t>(nr) * nx_ + static_cast<std::size_t>(nc);
        if (burning_[off + tgt] || fuel_[tgt] == 0) continue;
        burning_[off + tgt] = 1;
        arrived_[off + tgt] = static_cast<float>(t);
        ignite(tgt, static_cast<float>(t));
        ++n_spot;
      }
    }
  }
  return n_spot;
}

std::vector<float> FireFront::fire_probability() const {
  const std::size_t plane = ny_ * nx_;
  std::vector<float> out(plane, 0.0f);
  long r0, r1, c0, c1;
  if (!active_window(0, r0, r1, c0, c1)) return out;  // nothing has burned
  // Cells outside the burning bounding box are 0 in every realization. Rows
  // are independent; counts are integers, so the result is order-free.
  const std::size_t ww = static_cast<std::size_t>(c1 - c0);
#pragma omp parallel for schedule(static)
  for (long r = r0; r < r1; ++r) {
    std::vector<std::uint32_t> count(ww, 0);
    const std::size_t row = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c0);
    for (long real = 0; real < R_; ++real) {
      const std::uint8_t* b = burning_.data() + static_cast<std::size_t>(real) * plane + row;
      for (std::size_t j = 0; j < ww; ++j) count[j] += b[j];
    }
    for (std::size_t j = 0; j < ww; ++j) out[row + j] = static_cast<float>(static_cast<double>(count[j]) / static_cast<double>(R_));
  }
  return out;
}

std::vector<float> FireFront::mean_arrival_time() const {
  const std::size_t plane = ny_ * nx_;
  std::vector<float> out(plane, std::nanf(""));
  long r0, r1, c0, c1;
  if (!active_window(0, r0, r1, c0, c1)) return out;  // no arrival anywhere
  const std::size_t ww = static_cast<std::size_t>(c1 - c0);
  // Each cell still sums its realizations in ascending order (float32), as before.
#pragma omp parallel for schedule(static)
  for (long r = r0; r < r1; ++r) {
    std::vector<float> total(ww, 0.0f);
    std::vector<long long> count(ww, 0);
    const std::size_t row = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c0);
    for (long real = 0; real < R_; ++real) {
      const float* a = arrived_.data() + static_cast<std::size_t>(real) * plane + row;
      for (std::size_t j = 0; j < ww; ++j)
        if (std::isfinite(a[j])) total[j] += a[j], ++count[j];
    }
    for (std::size_t j = 0; j < ww; ++j)
      out[row + j] = count[j] > 0 ? static_cast<float>(static_cast<double>(total[j]) / static_cast<double>(count[j])) : std::nanf("");
  }
  return out;
}

FireResult FireFront::run(const std::vector<float>& ws, const std::vector<float>& wd, const std::vector<float>* moisture, double t_start,
                          bool use_gpu) {
  const std::size_t plane = ny_ * nx_;
  if (ws.size() % plane || wd.size() % plane) throw DataFormatError("meteorology arrays must match fire grid");
  std::vector<float> mst = moisture ? *moisture : std::vector<float>(plane, static_cast<float>(cfg_.moisture_default));
  if (scheduled_.empty() && std::none_of(burning_.begin(), burning_.end(), [](std::uint8_t b) { return b != 0; }))
    set_ignitions({{static_cast<long>(ny_ / 2), static_cast<long>(nx_ / 2)}}, t_start);
  const std::size_t nt_ws = ws.size() / plane, nt_m = mst.size() / plane;
  const double dt_step = std::min(60.0, std::max(1.0, cfg_.t_max_seconds / 200.0));
  double next_out = t_start, t = t_start;
  const bool spotting = cfg_.spotting && cfg_.spotting_config.model == "randomfront";
  const bool parallel_rng = cfg_.rng_mode == "parallel";
  SPRTZ_LOG_INFO("SpritzFire: running realizations=%ld grid=%zux%zu dt=%.3f s rng_mode=%s spotting=%s", R_, nx_, ny_, dt_step,
                 cfg_.rng_mode.c_str(), spotting ? "randomfront" : "off");
  std::uint64_t step = 0;
  while (t <= t_start + cfg_.t_max_seconds + 1e-9) {
    std::size_t idx = std::min(static_cast<std::size_t>((t - t_start) / std::max(cfg_.output_interval_seconds, 1.0)), nt_ws - 1);
    const float* w = ws.data() + idx * plane;
    const float* d = wd.data() + idx * plane;
    const float* m = mst.data() + std::min(idx, nt_m - 1) * plane;
    apply_scheduled(t, t_start);
    if (parallel_rng) ca_step_parallel(w, d, m, t, dt_step, step, use_gpu);
    else ca_step_numpy(w, d, m, t, dt_step);
    if (spotting) {
      profile::ScopedPhase spot_phase("fire.spotting");
      int n = spotting_step(w, d, t);
      if (n) SPRTZ_LOG_DEBUG("t=%.0f: RandomFront spotted %d new ignitions", t, n);
    }
    if (t >= next_out - 1e-9) {
      profile::ScopedPhase snap_phase("fire.snapshots");
      snapshots_.push_back({t, fire_probability(), current_intensity()});
      next_out += cfg_.output_interval_seconds;
    }
    t += dt_step;
    ++step;
  }
  FireResult res;
  res.ny = ny_;
  res.nx = nx_;
  res.fire_probability = fire_probability();
  res.arrival_time = mean_arrival_time();
  res.intensity = current_intensity();
  res.snapshots = std::move(snapshots_);  // run() is the last reader
  snapshots_.clear();
  return res;
}

// ----------------------------------------------------------------- buoyancy
std::vector<float> buoyancy_corrected_wind(const std::vector<float>& ws, const std::vector<float>& intensity,
                                           const std::vector<float>& fire_prob, const std::vector<float>* temp_k, std::size_t ny,
                                           std::size_t nx, const BuoyancyConfig& cfg) {
  const std::size_t n = ny * nx;
  std::vector<float> ncv(n, 0.0f);
  std::vector<std::uint8_t> fire(n);
  for (std::size_t i = 0; i < n; ++i) {
    fire[i] = fire_prob[i] >= static_cast<float>(cfg.prob_threshold);
    float temp = temp_k ? (*temp_k)[i] : static_cast<float>(T_SURFACE);
    float w = std::max(ws[i], 0.1f);
    // float32 arithmetic with weak Python scalars (NumPy 2 promotion).
    ncv[i] = fire[i] ? intensity[i] * 1000.0f / (static_cast<float>(1.2) * static_cast<float>(C_P) * temp * (w * w * w)) : 0.0f;
  }
  float ncmax = -std::numeric_limits<float>::infinity();
  for (float v : ncv)
    if (!std::isnan(v)) ncmax = std::max(ncmax, v);
  if (ncmax < cfg.nc_wind_dominated) return ws;
  std::vector<float> weight(n);
  float wmax = 0.0f;
  for (std::size_t i = 0; i < n; ++i) {
    weight[i] = std::min(std::max((ncv[i] - static_cast<float>(cfg.nc_wind_dominated)) /
                                      static_cast<float>(cfg.nc_plume_dominated - cfg.nc_wind_dominated),
                                  0.0f),
                         1.0f);
    wmax = std::max(wmax, weight[i]);
  }
  const long rad = static_cast<long>(cfg.inflow_radius_cells);
  auto dilate = [&](const std::vector<std::uint8_t>& m) {
    std::vector<std::uint8_t> out(n, 0);
    for (long r = 0; r < static_cast<long>(ny); ++r)
      for (long c = 0; c < static_cast<long>(nx); ++c) {
        bool any = false;
        for (long dr = -rad; dr <= rad && !any; ++dr)
          for (long dc = -rad; dc <= rad && !any; ++dc) {
            long rr = r + dr, cc = c + dc;
            if (rr >= 0 && cc >= 0 && rr < static_cast<long>(ny) && cc < static_cast<long>(nx))
              any = m[static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)] != 0;
          }
        out[static_cast<std::size_t>(r) * nx + static_cast<std::size_t>(c)] = any;
      }
    return out;
  };
  auto dil_fire = dilate(fire);
  std::vector<std::uint8_t> positive(n);
  for (std::size_t i = 0; i < n; ++i) positive[i] = weight[i] > 0.0f;
  auto dil_w = dilate(positive);
  std::vector<float> out = ws;
  for (std::size_t i = 0; i < n; ++i) {
    if (fire[i]) out[i] *= 1.0f - weight[i] * static_cast<float>(cfg.beta_updraft_max);
    else if (dil_fire[i] && dil_w[i]) out[i] *= static_cast<float>(1.0 + static_cast<double>(wmax) * cfg.alpha_inflow_max);
    out[i] = std::max(out[i], 0.0f);
  }
  return out;
}

// ----------------------------------------------------------------------- I/O
namespace {
std::vector<float> nan_grid(std::size_t n) { return std::vector<float>(n, std::nanf("")); }
// The result's snapshots, or one final snapshot kept in ``fallback`` (no
// copy of the snapshot maps when they exist).
const std::vector<Snapshot>& snaps_or_final(const FireResult& r, std::vector<Snapshot>& fallback) {
  if (!r.snapshots.empty()) return r.snapshots;
  fallback = {Snapshot{0.0, r.fire_probability, r.intensity}};
  return fallback;
}
Json float_grid_json(const std::vector<float>& v, std::size_t ny, std::size_t nx) {
  Json rows = Json::array();
  for (std::size_t r = 0; r < ny; ++r) {
    Json row = Json::array();
    for (std::size_t c = 0; c < nx; ++c) {
      double x = v[r * nx + c];
      row.push_back(std::isfinite(x) ? Json(x) : Json());
    }
    rows.push_back(row);
  }
  return rows;
}
std::string now_iso_utc() {
  auto now = std::chrono::system_clock::now();
  auto us = std::chrono::duration_cast<std::chrono::microseconds>(now.time_since_epoch()).count();
  DateTime d;
  d.local_seconds = us / 1000000;
  d.microsecond = static_cast<int>(us % 1000000);
  d.aware = true;
  return d.isoformat();
}
}  // namespace

// Largest (y, x) float32 map stored as one chunk (Python MAX_MAP_CHUNK_BYTES).
constexpr std::size_t kMaxFireMapChunkBytes = 256ULL * 1024ULL * 1024ULL;

void write_netcdf(const std::string& path, const FireResult& r, const FireGridInfo& grid, const FireConfig& cfg,
                  const std::optional<std::string>& t_start, const FireEncodedMaps* encoded) {
  const double dx = grid.dx, dy = grid.dy;
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  std::vector<Snapshot> final_snapshot;
  const std::vector<Snapshot>& snaps = snaps_or_final(r, final_snapshot);
  const std::size_t nt = snaps.size(), ny = r.ny, nx = r.nx;
  std::string tmp = path + ".tmp";
  std::vector<float> prob, inten;
  bool defer = false;
  {
    NcFile f = NcFile::create(tmp);
    f.def_dim("time", nt);
    f.def_dim("y", ny);
    f.def_dim("x", nx);
    f.att_text(-1, "Conventions", "CF-1.8");
    f.att_text(-1, "title", "SpritzFire stochastic wildfire spread");
    f.att_text(-1, "institution", "CCMMMA");
    f.att_text(-1, "source", "Sprtz firefront module");
    f.att_text(-1, "references", "Trucchia et al. (2020) doi:10.3390/fire3030026");
    f.att_int64(-1, "realizations", cfg.realizations);
    f.att_text(-1, "ros_model", cfg.ros_model);
    f.att_int64(-1, "seed", cfg.seed);
    // The default ("numpy") stream is bit-compatible with the Python product and
    // adds no attribute; the opt-in counter-based stream is recorded explicitly.
    if (cfg.rng_mode != "numpy") f.att_text(-1, "rng_mode", cfg.rng_mode);
    f.att_text(-1, "history", now_iso_utc() + ": sprtzfire run");
    int tv = f.def_var("time", nct::DOUBLE, {"time"});
    f.att_text(tv, "standard_name", "time");
    f.att_text(tv, "axis", "T");
    f.att_text(tv, "calendar", "proleptic_gregorian");
    std::optional<std::string> units = t_start ? cf_time_units(*t_start) : std::nullopt;
    if (units) {
      f.att_text(tv, "units", *units);
    } else {
      f.att_text(tv, "units", "seconds since 1970-01-01 00:00:00 UTC");
      f.att_text(tv, "comment", "No absolute UTC datetime was available; value is seconds since simulation start.");
    }
    std::vector<double> times;
    for (const auto& s : snaps) times.push_back(s.t);
    f.put_double(tv, times);
    int xv = f.def_var("x", nct::FLOAT, {"x"});
    int yv = f.def_var("y", nct::FLOAT, {"y"});
    f.att_text(xv, "standard_name", "projection_x_coordinate");
    f.att_text(yv, "standard_name", "projection_y_coordinate");
    f.att_text(xv, "units", "m");
    f.att_text(yv, "units", "m");
    f.att_text(xv, "axis", "X");
    f.att_text(yv, "axis", "Y");
    std::vector<double> xs(nx), ys(ny);
    for (std::size_t i = 0; i < nx; ++i) xs[i] = static_cast<double>(static_cast<float>(grid.x0 + static_cast<double>(i) * dx));
    for (std::size_t j = 0; j < ny; ++j) ys[j] = static_cast<double>(static_cast<float>(grid.y0 + static_cast<double>(j) * dy));
    f.put_double(xv, xs);
    f.put_double(yv, ys);
    auto nan2 = nan_grid(ny * nx);
    for (auto [name, units, stdname] : {std::tuple<const char*, const char*, const char*>{"lat", "degrees_north", "latitude"},
                                        std::tuple<const char*, const char*, const char*>{"lon", "degrees_east", "longitude"}}) {
      int v = f.def_var(name, nct::FLOAT, {"y", "x"}, true);
      f.att_text(v, "units", units);
      f.att_text(v, "standard_name", stdname);
      const std::vector<float>& values = std::string(name) == "lat" ? grid.lat : grid.lon;
      f.put_float(v, values.size() == ny * nx ? values : nan2);
    }
    // Snapshots are concatenated with one parallel copy per snapshot.
    const std::size_t map = ny * nx;
    prob.resize(nt * map);
    inten.resize(nt * map);
    const long long n_snaps = static_cast<long long>(nt);
#pragma omp parallel for schedule(static)
    for (long long k = 0; k < n_snaps; ++k) {
      const auto& s = snaps[static_cast<std::size_t>(k)];
      std::copy(s.fire_probability.begin(), s.fire_probability.end(), prob.begin() + static_cast<long>(static_cast<std::size_t>(k) * map));
      std::copy(s.intensity.begin(), s.intensity.end(), inten.begin() + static_cast<long>(static_cast<std::size_t>(k) * map));
    }
    // One (y, x) map per chunk (Python firefront_io map_chunks): snapshots
    // compress independently, in parallel when HDF5 direct writes exist.
    const bool map_chunks = nt > 0 && ny * nx * sizeof(float) <= kMaxFireMapChunkBytes;
    defer = map_chunks && h5direct::available();
    int fp = f.def_var("fire_probability", nct::FLOAT, {"time", "y", "x"}, true, FIRE_MAP_DEFLATE_LEVEL);
    if (map_chunks) f.def_chunking(fp, {1, std::max<std::size_t>(ny, 1), std::max<std::size_t>(nx, 1)});
    f.att_text(fp, "units", "1");
    f.att_text(fp, "long_name", "probability of fire arrival (ensemble fraction)");
    if (!defer) f.put_float(fp, prob);
    int av = f.def_var("arrival_time", nct::FLOAT, {"y", "x"}, true);
    f.att_text(av, "units", "s");
    f.att_text(av, "long_name", "ensemble mean fire arrival time");
    f.put_float(av, r.arrival_time);
    int iv = f.def_var("intensity", nct::FLOAT, {"time", "y", "x"}, true, FIRE_MAP_DEFLATE_LEVEL);
    if (map_chunks) f.def_chunking(iv, {1, std::max<std::size_t>(ny, 1), std::max<std::size_t>(nx, 1)});
    f.att_text(iv, "units", "kW m-1");
    f.att_text(iv, "long_name", "Byram fireline intensity");
    if (!defer) f.put_float(iv, inten);
    f.close();
  }
  if (defer) {
    profile::ScopedPhase chunk_phase("fire.write_chunks");
    bool ok = false;
    if (auto w = h5direct::MapWriter::open(tmp)) {
      // Chunks compressed on the MPI ranks are stored as they are; any
      // variable without them (or with another pipeline) is encoded here.
      auto store = [&](const char* name, const std::vector<float>& values) {
        if (encoded) {
          auto e = encoded->find(name);
          if (e != encoded->end() && e->second.size() == nt &&
              w->write_encoded(name, 0, e->second, nt, true, FIRE_MAP_DEFLATE_LEVEL, sizeof(float)))
            return true;
        }
        return w->write_maps(name, 0, nt, values.data(), nt);
      };
      ok = store("fire_probability", prob) && store("intensity", inten) && w->close();
    }
    if (!ok) {
      SPRTZ_LOG_WARN("SpritzFire: parallel chunk compression unavailable; writing snapshots with NetCDF-C");
      NcFile f = NcFile::open_write(tmp);
      f.put_float(f.var_id("fire_probability"), prob);
      f.put_float(f.var_id("intensity"), inten);
      f.close();
    }
  }
  fs::rename(tmp, path);
}

namespace {
// MPI products without a rank-0 compression bottleneck.
// Step 1: rank 0 decides (NetCDF interchange, HDF5 direct chunk writes,
//         map-sized chunks) and broadcasts the number of snapshots nt.
// Step 2: the 2 nt snapshot maps (m = 2 k + v, v = 0 fire_probability,
//         1 intensity) are dealt cyclically (owner = m % size); rank 0 sends
//         each owner the float32 values of its maps.
// Step 3: every rank encodes its maps with the variables' filter pipeline
//         (byte shuffle + deflate FIRE_MAP_DEFLATE_LEVEL) and rank 0
//         collects the chunks.  The stored bytes equal those of a serial
//         write; rank 0 still holds the raw maps for any fallback.
void distribute_fire_map_encoding(const FireResult* root_result, bool netcdf, FireEncodedMaps& encoded) {
  auto& par = Parallel::instance();
  const int size = par.size(), rank = par.rank();
  std::vector<Snapshot> fallback;
  const std::vector<Snapshot>* snaps = root_result ? &snaps_or_final(*root_result, fallback) : nullptr;
  std::vector<double> info(3, 0.0);
  if (root_result) {
    const std::size_t cells = root_result->ny * root_result->nx;
    const bool ok = netcdf && h5direct::available() && !snaps->empty() && cells > 0 && cells * sizeof(float) <= kMaxFireMapChunkBytes;
    info = {ok ? 1.0 : 0.0, static_cast<double>(snaps->size()), static_cast<double>(cells)};
  }
  par.bcast(info);
  if (info[0] == 0.0) return;
  profile::ScopedPhase phase("fire.encode_chunks");
  const std::size_t nt = static_cast<std::size_t>(info[1]), cells = static_cast<std::size_t>(info[2]), n_maps = 2 * nt;
  const std::size_t bytes = cells * sizeof(float);
  constexpr int TAG = 7102;
  auto map_of = [&](std::size_t m) -> const std::vector<float>& {
    const Snapshot& s = (*snaps)[m / 2];
    return m % 2 == 0 ? s.fire_probability : s.intensity;
  };
  std::vector<std::size_t> mine;
  for (std::size_t m = static_cast<std::size_t>(rank); m < n_maps; m += static_cast<std::size_t>(size)) mine.push_back(m);
  std::vector<std::string> raw(mine.size());
  if (par.is_root()) {
    for (std::size_t m = 0; m < n_maps; ++m) {
      const int owner = static_cast<int>(m % static_cast<std::size_t>(size));
      if (owner == 0) continue;
      const std::vector<float>& v = map_of(m);
      if (v.size() != cells) throw DataFormatError("SpritzFire snapshot map has an unexpected size");
      par.send(std::string(reinterpret_cast<const char*>(v.data()), bytes), owner, TAG);
    }
  } else {
    for (auto& text : raw) par.recv(text, 0, TAG);
  }
  std::vector<std::vector<unsigned char>> chunks(mine.size());
  const long long n_mine = static_cast<long long>(mine.size());
#pragma omp parallel for schedule(dynamic, 1)
  for (long long jl = 0; jl < n_mine; ++jl) {
    const std::size_t j = static_cast<std::size_t>(jl);
    const unsigned char* data = par.is_root() ? reinterpret_cast<const unsigned char*>(map_of(mine[j]).data())
                                              : reinterpret_cast<const unsigned char*>(raw[j].data());
    chunks[j] = h5direct::encode_chunk(data, bytes, sizeof(float), true, FIRE_MAP_DEFLATE_LEVEL);
  }
  // Packed payload: per map, its index and byte count (uint64), then bytes.
  std::string packed;
  auto put = [&packed](std::uint64_t v) { packed.append(reinterpret_cast<const char*>(&v), sizeof(v)); };
  for (std::size_t j = 0; j < mine.size(); ++j) {
    put(mine[j]);
    put(chunks[j].size());
    packed.append(reinterpret_cast<const char*>(chunks[j].data()), chunks[j].size());
  }
  if (!par.is_root()) {
    par.send(packed, 0, TAG);
    return;
  }
  auto& prob = encoded["fire_probability"];
  auto& inten = encoded["intensity"];
  prob.assign(nt, {});
  inten.assign(nt, {});
  auto unpack = [&](const std::string& text) {
    std::size_t at = 0;
    auto get = [&]() {
      std::uint64_t v = 0;
      if (at + sizeof(v) > text.size()) throw DataFormatError("truncated SpritzFire chunk payload");
      std::memcpy(&v, text.data() + at, sizeof(v));
      at += sizeof(v);
      return static_cast<std::size_t>(v);
    };
    while (at < text.size()) {
      const std::size_t m = get(), n = get();
      if (m >= n_maps || at + n > text.size()) throw DataFormatError("corrupt SpritzFire chunk payload");
      auto& dst = (m % 2 == 0 ? prob : inten)[m / 2];
      dst.assign(text.begin() + static_cast<long>(at), text.begin() + static_cast<long>(at + n));
      at += n;
    }
  };
  unpack(packed);
  for (int q = 1; q < size; ++q) {
    std::string text;
    par.recv(text, q, TAG);
    unpack(text);
  }
  // A failed encoding (empty chunk) makes rank 0 encode everything itself.
  for (const auto* v : {&prob, &inten})
    for (const auto& c : *v)
      if (c.empty()) {
        encoded.clear();
        return;
      }
}
}  // namespace

void write_json_result(const std::string& path, const FireResult& r) {
  Json j = Json::object();
  j.set("component", "firefront");
  j.set("fire_probability", float_grid_json(r.fire_probability, r.ny, r.nx));
  j.set("arrival_time", float_grid_json(r.arrival_time, r.ny, r.nx));
  j.set("intensity", float_grid_json(r.intensity, r.ny, r.nx));
  Json snaps = Json::array();
  for (const auto& s : r.snapshots) {
    Json o = Json::object();
    o.set("t", s.t);
    o.set("fire_probability", float_grid_json(s.fire_probability, r.ny, r.nx));
    o.set("intensity", float_grid_json(s.intensity, r.ny, r.nx));
    snaps.push_back(o);
  }
  j.set("snapshots", snaps);
  write_json_file(path, j);
}

void write_csv(const std::string& path, const FireResult& r) {
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  std::string tmp = path + ".tmp";
  {
    std::ofstream out(tmp, std::ios::binary);
    out << "row,col,fire_probability,arrival_time\r\n";
    // Rows are formatted in parallel blocks and written in row order, so
    // the file is byte-identical to a serial write.
    const long long n_rows = static_cast<long long>(r.ny);
    const long long block = 64;
    for (long long b0 = 0; b0 < n_rows; b0 += block * 16) {
      const long long b1 = std::min(n_rows, b0 + block * 16);
      std::vector<std::string> text(static_cast<std::size_t>((b1 - b0 + block - 1) / block));
#pragma omp parallel for schedule(dynamic, 1)
      for (long long q = 0; q < static_cast<long long>(text.size()); ++q) {
        std::string& t = text[static_cast<std::size_t>(q)];
        for (long long rl = b0 + q * block; rl < std::min(b1, b0 + (q + 1) * block); ++rl) {
          const std::size_t row = static_cast<std::size_t>(rl);
          for (std::size_t col = 0; col < r.nx; ++col) {
            t += std::to_string(row);
            t += ',';
            t += std::to_string(col);
            t += ',';
            t += py_float_repr(r.fire_probability[row * r.nx + col]);
            t += ',';
            t += py_float_repr(r.arrival_time[row * r.nx + col]);
            t += "\r\n";
          }
        }
      }
      for (const auto& t : text) out << t;
    }
  }
  fs::rename(tmp, path);
}

Json geojson_perimeters(const std::vector<Snapshot>& snaps, std::size_t ny, std::size_t nx, double threshold) {
  Json features = Json::array();
  for (const auto& s : snaps) {
    long r0 = static_cast<long>(ny), r1 = -1, c0 = static_cast<long>(nx), c1 = -1;
    for (std::size_t r = 0; r < ny; ++r)
      for (std::size_t c = 0; c < nx; ++c)
        if (static_cast<double>(s.fire_probability[r * nx + c]) >= threshold) {
          r0 = std::min(r0, static_cast<long>(r));
          r1 = std::max(r1, static_cast<long>(r));
          c0 = std::min(c0, static_cast<long>(c));
          c1 = std::max(c1, static_cast<long>(c));
        }
    if (r1 < 0) continue;
    ++r1;
    ++c1;
    auto pt = [](long x, long y) {
      Json a = Json::array();
      a.push_back(Json(static_cast<long long>(x)));
      a.push_back(Json(static_cast<long long>(y)));
      return a;
    };
    Json ring = Json::array();
    ring.push_back(pt(c0, r0));
    ring.push_back(pt(c1, r0));
    ring.push_back(pt(c1, r1));
    ring.push_back(pt(c0, r1));
    ring.push_back(pt(c0, r0));
    Json coords = Json::array();
    coords.push_back(ring);
    Json geom = Json::object();
    geom.set("type", "Polygon");
    geom.set("coordinates", coords);
    Json props = Json::object();
    props.set("t", s.t);
    props.set("threshold", threshold);
    Json feat = Json::object();
    feat.set("type", "Feature");
    feat.set("properties", props);
    feat.set("geometry", geom);
    features.push_back(feat);
  }
  Json fc = Json::object();
  fc.set("type", "FeatureCollection");
  fc.set("features", features);
  return fc;
}

IgnitionSchedule ignition_schedule(const SuiteConfig& config) {
  // ``firefront.ignition_schedule``: row/col cells, lat/lon points projected on
  // the local azimuthal-equidistant grid of metadata.center_lat/lon, times
  // relative to the earliest ignition (the run start); outside points skipped.
  IgnitionSchedule out;
  if (!config.fire || config.fire->ignitions.empty()) return out;
  const auto& points = config.fire->ignitions;
  std::vector<std::optional<DateTime>> times;
  std::optional<DateTime> origin;
  for (const auto& p : points) {
    std::optional<DateTime> t = p.time.empty() ? std::nullopt : parse_utc_datetime(p.time);
    if (t && (!origin || t->utc_seconds_f() < origin->utc_seconds_f())) origin = t;
    times.push_back(t);
  }
  std::optional<LocalAEQD> proj;
  for (std::size_t i = 0; i < points.size(); ++i) {
    const auto& p = points[i];
    long row, col;
    if (p.row && p.col) {
      row = static_cast<long>(*p.row);
      col = static_cast<long>(*p.col);
    } else if (p.lat && p.lon) {
      if (!proj) {
        if (!config.has_metadata_center())
          throw ConfigurationError("fire.ignitions with lat/lon need metadata.center_lat/center_lon to locate grid cells");
        proj.emplace(config.center_lat(), config.center_lon());
      }
      auto [x, y] = proj->forward(*p.lon, *p.lat);
      col = static_cast<long>(std::nearbyint((x - config.grid.x0) / config.grid.dx));
      row = static_cast<long>(std::nearbyint((y - config.grid.y0) / config.grid.dy));
    } else {
      SPRTZ_LOG_WARN("SpritzFire: ignition without row/col or lat/lon ignored");
      continue;
    }
    if (row < 0 || col < 0 || row >= config.grid.ny || col >= config.grid.nx) {
      SPRTZ_LOG_WARN("SpritzFire: ignition at row=%ld col=%ld is outside the %lldx%lld grid; skipped", row, col,
                     static_cast<long long>(config.grid.nx), static_cast<long long>(config.grid.ny));
      continue;
    }
    double offset = (times[i] && origin) ? times[i]->utc_seconds_f() - origin->utc_seconds_f() : 0.0;
    out.cells.emplace_back(row, col, offset);
  }
  if (origin) out.origin_iso = origin->iso_utc();
  return out;
}

FireGridInfo fire_grid_info(const SuiteConfig& config) {
  FireGridInfo g;
  g.dx = config.grid.dx;
  g.dy = config.grid.dy;
  g.x0 = config.grid.x0;
  g.y0 = config.grid.y0;
  if (config.has_metadata_center()) {
    LocalAEQD proj(config.center_lat(), config.center_lon());
    const std::size_t ny = static_cast<std::size_t>(config.grid.ny), nx = static_cast<std::size_t>(config.grid.nx);
    g.lat.resize(ny * nx);
    g.lon.resize(ny * nx);
    // Cells are independent (const projection): rows run in parallel.
    const long long n_rows = static_cast<long long>(ny);
#pragma omp parallel for schedule(static)
    for (long long row = 0; row < n_rows; ++row)
      for (std::size_t c = 0, r = static_cast<std::size_t>(row); c < nx; ++c) {
        auto [lon, lat] = proj.inverse(g.x0 + static_cast<double>(c) * g.dx, g.y0 + static_cast<double>(r) * g.dy);
        g.lat[r * nx + c] = static_cast<float>(lat);
        g.lon[r * nx + c] = static_cast<float>(lon);
      }
  }
  return g;
}

Json run_workflow(const SuiteConfig& config, const std::string& output_dir, const std::string& interchange,
                  const std::string& gpu_backend, bool allow_mpi) {
  auto& par = Parallel::instance();
  FireConfig fire = config.fire ? *config.fire : FireConfig();
  if (!gpu_backend.empty()) fire.gpu.backend = gpu_backend;
  fire.validate();
  const std::size_t ny = static_cast<std::size_t>(config.grid.ny), nx = static_cast<std::size_t>(config.grid.nx);
  fs::path out(output_dir);
  if (par.is_root()) fs::create_directories(out);
  par.barrier();
  GPUContext gpu = select_gpu(fire.gpu.backend == "numpy" ? "numpy" : fire.gpu.backend, par.rank(), static_cast<int>(fire.gpu.device_id));
  bool use_gpu = gpu.enabled() && fire.rng_mode == "parallel";
  if (gpu.enabled() && !use_gpu)
    SPRTZ_LOG_INFO("SpritzFire: CUDA CA sweep requires fire.rng_mode=parallel; using the NumPy-compatible CPU stream");
  auto run_val = [&](const char* key, double fb) {
    const Json* v = config.run.find(key);
    return v && !v->is_null() ? v->as_double() : fb;
  };
  Json result = Json::object();
  result.set("backend", "firefront");
  if (std::fabs(config.grid.dy - config.grid.dx) > 1e-9)
    SPRTZ_LOG_WARN("SpritzFire assumes square cells; using dx=%g m for dy=%g m", config.grid.dx, config.grid.dy);
  const double cell_dx = config.grid.dx;
  const IgnitionSchedule schedule = ignition_schedule(config);
  const FireGridInfo grid_info = fire_grid_info(config);
  std::vector<float> ws(ny * nx, static_cast<float>(run_val("default_fire_wind_speed", 4.0)));
  std::vector<float> wd(ny * nx, static_cast<float>(run_val("default_fire_wind_dir_rad", 1.5707963267948966)));
  fs::path fire_path = out / (interchange == "netcdf" ? "firefront.nc" : "firefront.json");
  auto write_products = [&](const FireResult& r, const FireEncodedMaps* encoded = nullptr) {
    profile::ScopedPhase write_phase("fire.write_products");
    {
      profile::ScopedPhase p1(interchange == "netcdf" ? "fire.write_netcdf" : "fire.write_json");
      if (interchange == "netcdf") write_netcdf(fire_path.string(), r, grid_info, fire, schedule.origin_iso, encoded);
      else write_json_result(fire_path.string(), r);
    }
    {
      profile::ScopedPhase p2("fire.write_csv");
      write_csv((out / "firefront.csv").string(), r);
    }
    profile::ScopedPhase p3("fire.write_geojson");
    write_json_file((out / "fire_perimeter.geojson").string(), geojson_perimeters(r.snapshots, ny, nx, 0.5));
  };
  if (allow_mpi && par.size() > 1 && fire.parallel != "serial") {
    // firefront_mpi.run_mpi.  rng_mode "numpy": ceil-chunk realization split
    // with seed + rank (statistically, not bitwise, equivalent to serial).
    // rng_mode "parallel": every draw is keyed by the global realization
    // index, so balanced blocks keep the configured seed, the per-step ROS
    // grid (the only coupling between realizations: intensity, spotting) is
    // max-reduced over ranks, and snapshot probabilities are combined from
    // integer counts, which makes the products bit-identical to serial.
    // Configured wind; rank 0 writes.
    const bool exact = fire.rng_mode == "parallel";
    const long total = fire.realizations, size = par.size(), rank = par.rank();
    long start, end;
    if (exact) {
      const long base = total / size, rem = total % size;
      start = rank * base + std::min(rank, rem);
      end = start + base + (rank < rem ? 1 : 0);
    } else {
      const long chunk = (total + size - 1) / size;
      start = rank * chunk;
      end = std::min(total, start + chunk);
    }
    const long local_n = std::max(0L, end - start);
    FireConfig local = fire;
    local.realizations = std::max(local_n, 1L);
    if (!exact) local.seed = fire.seed + rank;
    SPRTZ_LOG_INFO("SpritzFire: MPI rank %ld realizations [%ld, %ld) seed=%lld%s", rank, start, end, local.seed,
                   exact ? " (global realization streams)" : "");
    FireFront front(std::vector<float>(ny * nx, 0.0f), std::vector<std::int8_t>(ny * nx, 3), ny, nx, local, cell_dx);
    if (!schedule.cells.empty()) front.schedule_ignitions(schedule.cells);
    const std::size_t cells = ny * nx, nranks = static_cast<std::size_t>(size);
    // Max-reduce only the rows that are non-zero on some rank (the union of
    // the burning windows); the row range itself is max-reduced first.
    auto reduce_ros = [&par, ny, nx](std::vector<float>& ros) {
      long long b[2] = {-static_cast<long long>(ny), -1};  // {-first row, last row}
      for (std::size_t r = 0; r < ny; ++r) {
        const float* row = ros.data() + r * nx;
        if (std::any_of(row, row + nx, [](float v) { return v != 0.0f; })) {
          if (b[1] < 0) b[0] = -static_cast<long long>(r);
          b[1] = static_cast<long long>(r);
        }
      }
      par.allreduce_max(b, 2);
      if (b[1] >= -b[0]) {
        const std::size_t r0 = static_cast<std::size_t>(-b[0]), r1 = static_cast<std::size_t>(b[1]) + 1;
        par.allreduce_max(ros.data() + r0 * nx, (r1 - r0) * nx);
      }
    };
    if (exact) {
      front.set_realization_offset(start);
      front.set_ros_reducer(reduce_ros);
    }
    FireResult local_result;
    if (exact && local_n == 0) {
      // More ranks than realizations: take part in every ROS reduction.
      // The reduction is in place, so the buffer is cleared before each one.
      std::vector<float> zeros(cells, 0.0f);
      for (std::size_t s = front.ros_reduction_count(0.0); s > 0; --s) {
        std::fill(zeros.begin(), zeros.end(), 0.0f);
        reduce_ros(zeros);
      }
    }
    if (local_n > 0) local_result = front.run(ws, wd, nullptr, 0.0, use_gpu);
    // Each rank ships only the bounding box of its burning cells (burning is
    // monotone, so the final box covers every snapshot): outside it burning,
    // snapshot probability and finite arrivals are all zero/absent.
    // Payload: [local_n, r0, r1, c0, c1, n_snap, times..., burning, arrived,
    // snapshot probabilities], each block row-major over the window.
    std::vector<double> payload;
    {
      long r0 = 0, r1 = 0, c0 = 0, c1 = 0;
      if (local_n > 0) {
        const auto& b = front.burning();
        long lo_r = static_cast<long>(ny), hi_r = -1, lo_c = static_cast<long>(nx), hi_c = -1;
        for (std::size_t i = 0; i < static_cast<std::size_t>(local_n) * cells; ++i)
          if (b[i]) {
            const long rr = static_cast<long>((i % cells) / nx), cc = static_cast<long>(i % nx);
            lo_r = std::min(lo_r, rr), hi_r = std::max(hi_r, rr), lo_c = std::min(lo_c, cc), hi_c = std::max(hi_c, cc);
          }
        if (hi_r >= 0) r0 = lo_r, r1 = hi_r + 1, c0 = lo_c, c1 = hi_c + 1;
      }
      const std::size_t n_snap = local_n > 0 ? local_result.snapshots.size() : 0;
      payload = {static_cast<double>(local_n), static_cast<double>(r0), static_cast<double>(r1), static_cast<double>(c0),
                 static_cast<double>(c1), static_cast<double>(n_snap)};
      for (std::size_t k = 0; k < n_snap; ++k) payload.push_back(local_result.snapshots[k].t);
      auto window = [&](const auto& plane_values, std::size_t base) {
        for (long rr = r0; rr < r1; ++rr)
          for (long cc = c0; cc < c1; ++cc)
            payload.push_back(static_cast<double>(plane_values[base + static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)]));
      };
      for (long q = 0; q < local_n; ++q) window(front.burning(), static_cast<std::size_t>(q) * cells);
      for (long q = 0; q < local_n; ++q) window(front.arrived(), static_cast<std::size_t>(q) * cells);
      if (exact) {
        // Integer burning counts (probability x local realizations, exact).
        for (std::size_t k = 0; k < n_snap; ++k) {
          const auto& pk = local_result.snapshots[k].fire_probability;
          for (long rr = r0; rr < r1; ++rr)
            for (long cc = c0; cc < c1; ++cc)
              payload.push_back(std::nearbyint(static_cast<double>(pk[static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)]) *
                                               static_cast<double>(local_n)));
        }
      } else {
        for (std::size_t k = 0; k < n_snap; ++k) window(local_result.snapshots[k].fire_probability, 0);
      }
    }
    constexpr int FIRE_MPI_TAG = 7101;
    FireResult root_result;
    if (!par.is_root()) par.send(payload, 0, FIRE_MPI_TAG);
    if (par.is_root()) {
      std::vector<std::vector<double>> parts(nranks);
      parts[0] = std::move(payload);
      for (std::size_t q = 1; q < nranks; ++q) par.recv(parts[q], static_cast<int>(q), FIRE_MPI_TAG);
      struct Part {
        long n, r0, r1, c0, c1;
        std::size_t n_snap, wsize;
        const double *times, *burn, *arr, *probs;
      };
      std::vector<Part> meta(nranks);
      for (std::size_t q = 0; q < nranks; ++q) {
        const double* p = parts[q].data();
        Part m{static_cast<long>(p[0]), static_cast<long>(p[1]), static_cast<long>(p[2]), static_cast<long>(p[3]), static_cast<long>(p[4]),
               static_cast<std::size_t>(p[5]), 0, nullptr, nullptr, nullptr, nullptr};
        m.wsize = static_cast<std::size_t>((m.r1 - m.r0) * (m.c1 - m.c0));
        m.times = p + 6;
        m.burn = m.times + m.n_snap;
        m.arr = m.burn + static_cast<std::size_t>(m.n) * m.wsize;
        m.probs = m.arr + static_cast<std::size_t>(m.n) * m.wsize;
        meta[q] = m;
      }
      FireResult r;
      r.ny = ny;
      r.nx = nx;
      r.intensity = local_result.intensity;  // deterministic: identical on every rank
      // Ensemble statistics in global realization order (rank order, then the
      // rank's realizations), exactly as the serial per-cell loops.
      std::vector<double> count(cells, 0.0);
      std::vector<float> tot(cells, 0.0f);
      std::vector<long long> finite(cells, 0);
      for (const Part& m : meta)
        for (long q = 0; q < m.n; ++q)
          for (long rr = m.r0; rr < m.r1; ++rr)
            for (long cc = m.c0; cc < m.c1; ++cc) {
              const std::size_t w = static_cast<std::size_t>(q) * m.wsize + static_cast<std::size_t>((rr - m.r0) * (m.c1 - m.c0) + (cc - m.c0));
              const std::size_t c = static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc);
              count[c] += m.burn[w];
              const float a = static_cast<float>(m.arr[w]);
              if (std::isfinite(a)) tot[c] += a, ++finite[c];
            }
      r.fire_probability.assign(cells, 0.0f);
      r.arrival_time.assign(cells, 0.0f);
      for (std::size_t c = 0; c < cells; ++c) {
        r.fire_probability[c] = static_cast<float>(count[c] / static_cast<double>(total));
        r.arrival_time[c] = finite[c] ? static_cast<float>(static_cast<double>(tot[c]) / static_cast<double>(finite[c])) : std::nanf("");
      }
      // combine_snapshots: identical times on all contributing ranks, else rank 0 only.
      bool same_times = true;
      for (std::size_t q = 1; q < nranks; ++q) {
        if (meta[q].n <= 0) continue;
        if (meta[q].n_snap != local_result.snapshots.size()) same_times = false;
        for (std::size_t k = 0; same_times && k < local_result.snapshots.size(); ++k)
          if (meta[q].times[k] != meta[0].times[k]) same_times = false;
      }
      if (!same_times) {
        SPRTZ_LOG_WARN("SpritzFire MPI: snapshot times differ between ranks; using rank 0 snapshots only");
        r.snapshots = local_result.snapshots;
      } else {
        for (std::size_t k = 0; k < local_result.snapshots.size(); ++k) {
          Snapshot snap;
          snap.t = local_result.snapshots[k].t;
          snap.intensity = local_result.snapshots[k].intensity;
          // Realization-weighted mean in rank order (counts in exact mode);
          // ranks contribute exact zeros outside their window.
          std::vector<double> weighted(cells, 0.0);
          for (const Part& m : meta) {
            if (m.n <= 0) continue;
            const double* pk = m.probs + k * m.wsize;
            for (long rr = m.r0; rr < m.r1; ++rr)
              for (long cc = m.c0; cc < m.c1; ++cc)
                weighted[static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)] +=
                    (exact ? 1.0 : static_cast<double>(m.n)) * pk[static_cast<std::size_t>((rr - m.r0) * (m.c1 - m.c0) + (cc - m.c0))];
          }
          snap.fire_probability.assign(cells, 0.0f);
          for (std::size_t c = 0; c < cells; ++c) snap.fire_probability[c] = static_cast<float>(weighted[c] / static_cast<double>(total));
          r.snapshots.push_back(std::move(snap));
        }
      }
      fs::create_directories(out);
      root_result = std::move(r);
    }
    // Snapshot maps are compressed by all ranks (distribute_fire_map_encoding)
    // before rank 0 writes the products.
    FireEncodedMaps encoded;
    distribute_fire_map_encoding(par.is_root() ? &root_result : nullptr, interchange == "netcdf", encoded);
    if (par.is_root()) write_products(root_result, encoded.empty() ? nullptr : &encoded);
    par.barrier();
    result.set("firefront", fire_path.string());
    result.set("fire_perimeter", (out / "fire_perimeter.geojson").string());
    result.set("parallel", "mpi");
    return result;
  }
  profile::ScopedPhase setup_phase("fire.setup");
  FireFront front(std::vector<float>(ny * nx, 0.0f), std::vector<std::int8_t>(ny * nx, 3), ny, nx, fire, cell_dx);
  if (!schedule.cells.empty()) front.schedule_ignitions(schedule.cells);
  setup_phase.stop();
  profile::ScopedPhase run_phase("fire.run");
  FireResult r = front.run(ws, wd, nullptr, 0.0, use_gpu);
  run_phase.stop();
  if (par.is_root()) write_products(r);
  par.barrier();
  result.set("firefront", fire_path.string());
  result.set("fire_perimeter", (out / "fire_perimeter.geojson").string());
  return result;
}

}  // namespace sprtzpp::spritzfire
