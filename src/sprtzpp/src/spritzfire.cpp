// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzFire cellular-automaton spread.  The arithmetic mirrors the Python
// dtypes: grids are float32 (dem, slope, pending/arrival times, ROS grid,
// intensity), per-transition physics is evaluated in double, and comparisons
// between float32 arrays and Python floats are performed in float32 (NumPy 2
// weak-scalar promotion).  Fire constants are named at module scope.
#include "sprtzpp/spritzfire.hpp"

#include <algorithm>
#include <chrono>
#include <tuple>
#include <cmath>
#include <filesystem>
#include <fstream>
#include <limits>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/parallel.hpp"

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
constexpr int NEIGHBOR_DR[8] = {-1, -1, 0, 1, 1, 1, 0, -1};
constexpr int NEIGHBOR_DC[8] = {0, 1, 1, 1, 0, -1, -1, -1};
constexpr bool IS_DIAGONAL[8] = {false, true, false, true, false, true, false, true};
constexpr double PI = 3.141592653589793;
const double NEIGHBOR_BEARING[8] = {0.0, PI / 4, PI / 2, 3 * PI / 4, PI, 5 * PI / 4, 3 * PI / 2, 7 * PI / 4};
constexpr double SQRT2 = 1.4142135623730951;
// Fixed demo-domain cell size used by the Python FireFront (``cfg_dx``).
constexpr double FIRE_DEFAULT_DX_M = 100.0;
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
  if (dem_.size() != ny * nx || fuel_.size() != ny * nx) throw DataFormatError("dem and fuel must have same shape");
  // Slopes toward each neighbour (degrees, float32), with edge padding.
  slope_.assign(ny * nx * 8, 0.0f);
  for (std::size_t r = 0; r < ny; ++r)
    for (std::size_t c = 0; c < nx; ++c)
      for (int k = 0; k < 8; ++k) {
        long rr = std::min<long>(std::max<long>(static_cast<long>(r) + NEIGHBOR_DR[k], 0), static_cast<long>(ny) - 1);
        long cc = std::min<long>(std::max<long>(static_cast<long>(c) + NEIGHBOR_DC[k], 0), static_cast<long>(nx) - 1);
        float dist = static_cast<float>(dx_ * (IS_DIAGONAL[k] ? SQRT2 : 1.0));
        float rise = dem_[static_cast<std::size_t>(rr) * nx + static_cast<std::size_t>(cc)] - dem_[r * nx + c];
        slope_[(r * nx + c) * 8 + static_cast<std::size_t>(k)] = degrees_f(std::atan2(rise, dist));
      }
  const std::size_t total = static_cast<std::size_t>(R_) * ny * nx;
  burning_.assign(total, 0);
  arrived_.assign(total, std::numeric_limits<float>::infinity());
  pending_.assign(total, std::numeric_limits<float>::infinity());
  intensity_.assign(ny * nx, 0.0f);
  if (cfg_.rng_mode == "parallel")
    for (long r = 0; r < R_; ++r) spot_rngs_.emplace_back(static_cast<std::uint64_t>(cfg_.seed), std::vector<std::uint32_t>{static_cast<std::uint32_t>(r)});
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
  }
}

// Sequential sweep sharing one stream across realizations (Python order).
void FireFront::ca_step_numpy(const float* ws, const float* wd, const float* mst, double t, double dt) {
  const std::size_t plane = ny_ * nx_;
  const bool wang = cfg_.ros_model == "wang";
  const float limit = static_cast<float>(t + dt);
  std::vector<float> ros_grid(plane, 0.0f);
  std::vector<std::size_t> sources;
  for (long real = 0; real < R_; ++real) {
    const std::size_t off = static_cast<std::size_t>(real) * plane;
    sources.clear();
    for (std::size_t cell = 0; cell < plane; ++cell)
      if (burning_[off + cell]) sources.push_back(cell);
    for (std::size_t src : sources) {
      const long r = static_cast<long>(src / nx_), c = static_cast<long>(src % nx_);
      const int fi = fuel_[src];
      for (int k = 0; k < 8; ++k) {
        long nr = r + NEIGHBOR_DR[k], nc = c + NEIGHBOR_DC[k];
        if (nr < 0 || nr >= static_cast<long>(ny_) || nc < 0 || nc >= static_cast<long>(nx_)) continue;
        std::size_t tgt = static_cast<std::size_t>(nr) * nx_ + static_cast<std::size_t>(nc);
        if (burning_[off + tgt]) continue;
        if (pending_[off + tgt] <= limit) continue;
        int fj = fuel_[tgt];
        if (fj == 0) continue;
        double sl = slope_[src * 8 + static_cast<std::size_t>(k)];
        double p = transition_probability(fi, fj, NEIGHBOR_BEARING[k], wd[tgt], ws[tgt], sl, mst[tgt], wang);
        if (rng_.random() >= p) continue;
        double rj = ros(fj, ws[tgt], wd[tgt], NEIGHBOR_BEARING[k], sl, mst[tgt], wang);
        if (static_cast<float>(rj) > ros_grid[tgt]) ros_grid[tgt] = static_cast<float>(rj);
        float cand = static_cast<float>(t + transition_time(rj, dx_, IS_DIAGONAL[k]));
        if (cand < pending_[off + tgt]) pending_[off + tgt] = cand;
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
    cuda::FireStepArgs a{static_cast<int>(ny_), static_cast<int>(nx_), static_cast<int>(R_), fuel_.data(), slope_.data(), ws, wd, mst,
                         burning_.data(), pending_.data(), ros_grid.data(), t, dt, dx_, wang ? 1 : 0,
                         static_cast<std::uint64_t>(cfg_.seed), step};
    if (cuda::fire_ca_step(a)) {
      commit_and_intensity(ros_grid, mst, t, dt);
      return;
    }
    SPRTZ_LOG_WARN("SpritzFire: CUDA CA step failed; falling back to OpenMP");
  }
  const float limit = static_cast<float>(t + dt);
  std::vector<float> ros_real(static_cast<std::size_t>(R_) * plane, 0.0f);
  const long long total = static_cast<long long>(R_) * static_cast<long long>(plane);
  // Pre-step burning state is read-only during the sweep; every target cell
  // is owned by one iteration, so the result is thread-count independent.
#pragma omp parallel for schedule(static)
  for (long long q = 0; q < total; ++q) {
    std::size_t real = static_cast<std::size_t>(q) / plane, tgt = static_cast<std::size_t>(q) % plane;
    std::size_t off = real * plane;
    if (burning_[off + tgt] || pending_[off + tgt] <= limit) continue;
    int fj = fuel_[tgt];
    if (fj == 0) continue;
    long nr = static_cast<long>(tgt / nx_), nc = static_cast<long>(tgt % nx_);
    float best_ros = 0.0f, pend = pending_[off + tgt];
    for (int k = 0; k < 8; ++k) {
      long r = nr - NEIGHBOR_DR[k], c = nc - NEIGHBOR_DC[k];
      if (r < 0 || r >= static_cast<long>(ny_) || c < 0 || c >= static_cast<long>(nx_)) continue;
      std::size_t src = static_cast<std::size_t>(r) * nx_ + static_cast<std::size_t>(c);
      if (!burning_[off + src]) continue;
      double sl = slope_[src * 8 + static_cast<std::size_t>(k)];
      double p = transition_probability(fuel_[src], fj, NEIGHBOR_BEARING[k], wd[tgt], ws[tgt], sl, mst[tgt], wang);
      if (counter_uniform(static_cast<std::uint64_t>(cfg_.seed), step, real, src, static_cast<std::uint64_t>(k)) >= p) continue;
      double rj = ros(fj, ws[tgt], wd[tgt], NEIGHBOR_BEARING[k], sl, mst[tgt], wang);
      best_ros = std::max(best_ros, static_cast<float>(rj));
      pend = std::min(pend, static_cast<float>(t + transition_time(rj, dx_, IS_DIAGONAL[k])));
    }
    pending_[off + tgt] = pend;
    ros_real[off + tgt] = best_ros;
  }
  for (std::size_t real = 0; real < static_cast<std::size_t>(R_); ++real)
    for (std::size_t c = 0; c < plane; ++c) ros_grid[c] = std::max(ros_grid[c], ros_real[real * plane + c]);
  commit_and_intensity(ros_grid, mst, t, dt);
}

void FireFront::commit_and_intensity(const std::vector<float>& ros_grid, const float* mst, double t, double dt) {
  const float limit = static_cast<float>(t + dt);
  for (std::size_t i = 0; i < burning_.size(); ++i)
    if (pending_[i] <= limit && !burning_[i]) {
      burning_[i] = 1;
      arrived_[i] = std::min(arrived_[i], pending_[i]);
    }
  // Byram intensity: available fuel load x heat of combustion x ROS.
  for (std::size_t c = 0; c < ny_ * nx_; ++c) {
    int f = std::min(std::max<int>(fuel_[c], 0), 6);
    double available = NOMINAL_FUEL_LOAD[f] * static_cast<double>(1.0f - mst[c]);
    intensity_[c] = static_cast<float>(available * HEAT_OF_COMBUSTION_KJ_KG * static_cast<double>(ros_grid[c]));
  }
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
  std::vector<std::size_t> sources;
  std::vector<double> dists(static_cast<std::size_t>(sc.n_firebrands_per_cell)), az(dists.size());
  for (long real = 0; real < R_; ++real) {
    Generator& g = spot_rngs_.empty() ? rng_ : spot_rngs_[static_cast<std::size_t>(real)];
    const std::size_t off = static_cast<std::size_t>(real) * plane;
    sources.clear();
    for (std::size_t cell = 0; cell < plane; ++cell)
      if (burning_[off + cell]) sources.push_back(cell);
    for (std::size_t src : sources) {
      double inten = intensity_[src];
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
        long nr = r + static_cast<long>(std::nearbyint(-dists[i] * std::cos(az[i]) / dx_));
        long nc = c + static_cast<long>(std::nearbyint(dists[i] * std::sin(az[i]) / dx_));
        if (nr < 0 || nc < 0 || nr >= static_cast<long>(ny_) || nc >= static_cast<long>(nx_)) continue;
        std::size_t tgt = static_cast<std::size_t>(nr) * nx_ + static_cast<std::size_t>(nc);
        if (burning_[off + tgt] || fuel_[tgt] == 0) continue;
        burning_[off + tgt] = 1;
        arrived_[off + tgt] = static_cast<float>(t);
        ++n_spot;
      }
    }
  }
  return n_spot;
}

std::vector<float> FireFront::fire_probability() const {
  const std::size_t plane = ny_ * nx_;
  std::vector<float> out(plane);
  for (std::size_t c = 0; c < plane; ++c) {
    double count = 0;
    for (long r = 0; r < R_; ++r) count += burning_[static_cast<std::size_t>(r) * plane + c];
    out[c] = static_cast<float>(count / static_cast<double>(R_));
  }
  return out;
}

std::vector<float> FireFront::mean_arrival_time() const {
  const std::size_t plane = ny_ * nx_;
  std::vector<float> out(plane);
  for (std::size_t c = 0; c < plane; ++c) {
    float total = 0.0f;
    long long count = 0;
    for (long r = 0; r < R_; ++r) {
      float a = arrived_[static_cast<std::size_t>(r) * plane + c];
      if (std::isfinite(a)) total += a, ++count;
    }
    out[c] = count > 0 ? static_cast<float>(static_cast<double>(total) / static_cast<double>(count)) : std::nanf("");
  }
  return out;
}

FireResult FireFront::run(const std::vector<float>& ws, const std::vector<float>& wd, const std::vector<float>* moisture, double t_start,
                          bool use_gpu) {
  const std::size_t plane = ny_ * nx_;
  if (ws.size() % plane || wd.size() % plane) throw DataFormatError("meteorology arrays must match fire grid");
  std::vector<float> mst = moisture ? *moisture : std::vector<float>(plane, static_cast<float>(cfg_.moisture_default));
  if (std::none_of(burning_.begin(), burning_.end(), [](std::uint8_t b) { return b != 0; }))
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
    if (parallel_rng) ca_step_parallel(w, d, m, t, dt_step, step, use_gpu);
    else ca_step_numpy(w, d, m, t, dt_step);
    if (spotting) {
      int n = spotting_step(w, d, t);
      if (n) SPRTZ_LOG_DEBUG("t=%.0f: RandomFront spotted %d new ignitions", t, n);
    }
    if (t >= next_out - 1e-9) {
      snapshots_.push_back({t, fire_probability(), intensity_});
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
  res.intensity = intensity_;
  res.snapshots = snapshots_;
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
std::vector<Snapshot> snaps_or_final(const FireResult& r) {
  if (!r.snapshots.empty()) return r.snapshots;
  return {Snapshot{0.0, r.fire_probability, r.intensity}};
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

void write_netcdf(const std::string& path, const FireResult& r, double dx, double dy, const FireConfig& cfg, const std::string& t_start) {
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  auto snaps = snaps_or_final(r);
  const std::size_t nt = snaps.size(), ny = r.ny, nx = r.nx;
  std::string tmp = path + ".tmp";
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
    f.att_text(tv, "units", "seconds since " + t_start);
    std::vector<double> times;
    for (const auto& s : snaps) times.push_back(s.t);
    f.put_double(tv, times);
    int xv = f.def_var("x", nct::FLOAT, {"x"});
    int yv = f.def_var("y", nct::FLOAT, {"y"});
    f.att_text(xv, "standard_name", "projection_x_coordinate");
    f.att_text(yv, "standard_name", "projection_y_coordinate");
    f.att_text(xv, "units", "m");
    f.att_text(yv, "units", "m");
    std::vector<double> xs(nx), ys(ny);
    for (std::size_t i = 0; i < nx; ++i) xs[i] = static_cast<double>(static_cast<float>(i) * static_cast<float>(dx));
    for (std::size_t j = 0; j < ny; ++j) ys[j] = static_cast<double>(static_cast<float>(j) * static_cast<float>(dy));
    f.put_double(xv, xs);
    f.put_double(yv, ys);
    auto nan2 = nan_grid(ny * nx);
    for (auto [name, units, stdname] : {std::tuple<const char*, const char*, const char*>{"lat", "degrees_north", "latitude"},
                                        std::tuple<const char*, const char*, const char*>{"lon", "degrees_east", "longitude"}}) {
      int v = f.def_var(name, nct::FLOAT, {"y", "x"}, true);
      f.att_text(v, "units", units);
      f.att_text(v, "standard_name", stdname);
      f.put_float(v, nan2);
    }
    std::vector<float> prob, inten;
    for (const auto& s : snaps) {
      prob.insert(prob.end(), s.fire_probability.begin(), s.fire_probability.end());
      inten.insert(inten.end(), s.intensity.begin(), s.intensity.end());
    }
    int fp = f.def_var("fire_probability", nct::FLOAT, {"time", "y", "x"}, true);
    f.att_text(fp, "units", "1");
    f.att_text(fp, "long_name", "probability of fire arrival (ensemble fraction)");
    f.put_float(fp, prob);
    int av = f.def_var("arrival_time", nct::FLOAT, {"y", "x"}, true);
    f.att_text(av, "units", "s");
    f.att_text(av, "long_name", "ensemble mean fire arrival time");
    f.put_float(av, r.arrival_time);
    int iv = f.def_var("intensity", nct::FLOAT, {"time", "y", "x"}, true);
    f.att_text(iv, "units", "kW m-1");
    f.att_text(iv, "long_name", "Byram fireline intensity");
    f.put_float(iv, inten);
    f.close();
  }
  fs::rename(tmp, path);
}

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
    for (std::size_t row = 0; row < r.ny; ++row)
      for (std::size_t col = 0; col < r.nx; ++col)
        out << row << ',' << col << ',' << py_float_repr(r.fire_probability[row * r.nx + col]) << ','
            << py_float_repr(r.arrival_time[row * r.nx + col]) << "\r\n";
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
  std::vector<float> ws(ny * nx, static_cast<float>(run_val("default_fire_wind_speed", 4.0)));
  std::vector<float> wd(ny * nx, static_cast<float>(run_val("default_fire_wind_dir_rad", 1.5707963267948966)));
  fs::path fire_path = out / (interchange == "netcdf" ? "firefront.nc" : "firefront.json");
  auto write_products = [&](const FireResult& r) {
    if (interchange == "netcdf") write_netcdf(fire_path.string(), r, config.grid.dx, config.grid.dy, fire, "simulation start");
    else write_json_result(fire_path.string(), r);
    write_csv((out / "firefront.csv").string(), r);
    write_json_file((out / "fire_perimeter.geojson").string(), geojson_perimeters(r.snapshots, ny, nx, 0.5));
  };
  if (allow_mpi && par.size() > 1 && fire.parallel != "serial") {
    // firefront_mpi.run_mpi: ceil-chunk realization split with seed + rank
    // (statistically, not bitwise, equivalent to serial), configured wind,
    // rank-0 intensity and realization-weighted snapshots; rank 0 writes.
    const long total = fire.realizations, size = par.size(), rank = par.rank();
    const long chunk = (total + size - 1) / size, start = rank * chunk, end = std::min(total, start + chunk);
    const long local_n = std::max(0L, end - start);
    FireConfig local = fire;
    local.realizations = std::max(local_n, 1L);
    local.seed = fire.seed + rank;
    SPRTZ_LOG_INFO("SpritzFire: MPI rank %ld realizations [%ld, %ld) seed=%lld", rank, start, end, local.seed);
    FireFront front(std::vector<float>(ny * nx, 0.0f), std::vector<std::int8_t>(ny * nx, 3), ny, nx, local, FIRE_DEFAULT_DX_M);
    const std::size_t cells = ny * nx, nranks = static_cast<std::size_t>(size), me = static_cast<std::size_t>(rank);
    std::vector<double> burn(static_cast<std::size_t>(total) * cells, 0.0), arr(burn.size(), 0.0);
    FireResult local_result;
    if (local_n > 0) {
      local_result = front.run(ws, wd, nullptr, 0.0, use_gpu);
      for (std::size_t i = 0; i < static_cast<std::size_t>(local_n) * cells; ++i) {
        burn[static_cast<std::size_t>(start) * cells + i] = front.burning()[i];
        arr[static_cast<std::size_t>(start) * cells + i] = front.arrived()[i];
      }
    }
    par.allreduce_sum(burn);
    par.allreduce_sum(arr);
    // Snapshot exchange: one slot per rank (count, times, probabilities), so
    // rank 0 can sum in rank order like the Python reduction.
    std::vector<double> n_slots(nranks, 0.0), count_slots(nranks, 0.0);
    n_slots[me] = static_cast<double>(local_n);
    count_slots[me] = local_n > 0 ? static_cast<double>(local_result.snapshots.size()) : 0.0;
    par.allreduce_sum(n_slots);
    par.allreduce_sum(count_slots);
    std::size_t n_snap = 0;
    for (std::size_t r = 0; r < nranks; ++r) n_snap = std::max(n_snap, static_cast<std::size_t>(count_slots[r]));
    std::vector<double> times(nranks * n_snap, 0.0), probs(nranks * n_snap * cells, 0.0);
    if (local_n > 0)
      for (std::size_t k = 0; k < local_result.snapshots.size(); ++k) {
        times[me * n_snap + k] = local_result.snapshots[k].t;
        for (std::size_t c = 0; c < cells; ++c) probs[(me * n_snap + k) * cells + c] = local_result.snapshots[k].fire_probability[c];
      }
    par.allreduce_sum(times);
    par.allreduce_sum(probs);
    if (par.is_root()) {
      FireResult r;
      r.ny = ny;
      r.nx = nx;
      r.fire_probability.assign(cells, 0.0f);
      r.arrival_time.assign(cells, 0.0f);
      r.intensity = local_result.intensity;  // deterministic: identical on every rank
      for (std::size_t c = 0; c < cells; ++c) {
        double count = 0;
        float tot = 0.0f;
        long long finite = 0;
        for (long q = 0; q < total; ++q) {
          count += burn[static_cast<std::size_t>(q) * cells + c];
          float a = static_cast<float>(arr[static_cast<std::size_t>(q) * cells + c]);
          if (std::isfinite(a)) tot += a, ++finite;
        }
        r.fire_probability[c] = static_cast<float>(count / static_cast<double>(total));
        r.arrival_time[c] = finite ? static_cast<float>(static_cast<double>(tot) / static_cast<double>(finite)) : std::nanf("");
      }
      // combine_snapshots: identical times on all contributing ranks, else rank 0 only.
      bool same_times = true;
      for (std::size_t q = 1; q < nranks; ++q) {
        if (n_slots[q] <= 0) continue;
        if (static_cast<std::size_t>(count_slots[q]) != local_result.snapshots.size()) same_times = false;
        for (std::size_t k = 0; same_times && k < local_result.snapshots.size(); ++k)
          if (times[q * n_snap + k] != times[k]) same_times = false;
      }
      if (!same_times) {
        SPRTZ_LOG_WARN("SpritzFire MPI: snapshot times differ between ranks; using rank 0 snapshots only");
        r.snapshots = local_result.snapshots;
      } else {
        for (std::size_t k = 0; k < local_result.snapshots.size(); ++k) {
          Snapshot snap;
          snap.t = local_result.snapshots[k].t;
          snap.intensity = local_result.snapshots[k].intensity;
          snap.fire_probability.assign(cells, 0.0f);
          for (std::size_t c = 0; c < cells; ++c) {
            double weighted = 0.0;
            for (std::size_t q = 0; q < nranks; ++q) {
              if (n_slots[q] <= 0) continue;
              weighted += n_slots[q] * probs[(q * n_snap + k) * cells + c];
            }
            snap.fire_probability[c] = static_cast<float>(weighted / static_cast<double>(total));
          }
          r.snapshots.push_back(std::move(snap));
        }
      }
      fs::create_directories(out);
      write_products(r);
    }
    par.barrier();
    result.set("firefront", fire_path.string());
    result.set("fire_perimeter", (out / "fire_perimeter.geojson").string());
    result.set("parallel", "mpi");
    return result;
  }
  FireFront front(std::vector<float>(ny * nx, 0.0f), std::vector<std::int8_t>(ny * nx, 3), ny, nx, fire, FIRE_DEFAULT_DX_M);
  FireResult r = front.run(ws, wd, nullptr, 0.0, use_gpu);
  if (par.is_root()) write_products(r);
  par.barrier();
  result.set("firefront", fire_path.string());
  result.set("fire_perimeter", (out / "fire_perimeter.geojson").string());
  return result;
}

}  // namespace sprtzpp::spritzfire
