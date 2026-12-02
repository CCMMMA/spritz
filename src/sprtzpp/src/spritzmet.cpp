// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzMet station and WRF downscaling.  The deterministic adjustment chain
// follows ``sprtz.models.spritzmet.downscale_wrf_to_local_grid`` step by step:
//   1. inverse-distance interpolation (k nearest WRF nodes in local AEQD
//      metres, one reusable plan for every field);
//   2. DEM/land-cover wind and precipitation adjustment;
//   3. the same adjustment for diagnostic U10M/V10M;
//   4. 2 m temperature lapse-rate correction and RH recomputation;
//   5. optional built-in ``ai`` / ``diffusion`` refinements;
//   6. weather-station residual improvement;
//   7. optional stability and mass-consistency wind operators;
//   8. log-law vertical profile constraint, 10 m anchoring and below-ground
//      masking of above-sea-level levels.
// MPI ranks share the interpolation (row decomposition, the dominant cost);
// the grid-wide adjustments then run once on rank 0 on the gathered grid so
// serial and MPI products are identical.
#include "sprtzpp/spritzmet.hpp"
#include "sprtzpp/profile.hpp"
#include "sprtzpp/h5direct.hpp"

#include <algorithm>
#include <functional>
#include <cmath>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <map>
#include <memory>
#include <mutex>
#include <numeric>
#include <set>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/physics.hpp"

namespace sprtzpp::spritzmet {

namespace fs = std::filesystem;

// Named empirical coefficients (identical to the Python module constants).
constexpr double DIAGNOSTIC_WIND_10M_REFERENCE_M = 10.0;
constexpr double DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M = 1.0e-6;
constexpr double DEFAULT_ROUGHNESS_M = 0.10;
constexpr double REFERENCE_ROUGHNESS_M = 0.10;
constexpr double MIN_ROUGHNESS_M = 1.0e-4;
constexpr double ROUGHNESS_WIND_EXPONENT = 0.08;
constexpr double ELEVATION_WIND_SCALE_M = 10000.0;
constexpr double UPSLOPE_WIND_FACTOR = 0.35;
constexpr double OROGRAPHIC_PRECIP_SCALE_M = 3000.0;
constexpr double OROGRAPHIC_UPSLOPE_FACTOR = 0.25;
constexpr double LAND_PRECIP_FACTOR = 0.03;
constexpr double TEMPERATURE_LAPSE_RATE_C_PER_M = 0.0065;
constexpr double WIND_PROFILE_MIN_AGL_M = 0.5;
constexpr double WIND_PROFILE_REFERENCE_AGL_M = 10.0;
constexpr double WIND_PROFILE_MAX_FACTOR = 3.0;
constexpr double WIND_PROFILE_MIN_FACTOR = 0.15;
constexpr double WIND_PROFILE_MODEL_BLEND = 0.35;
constexpr double AI_DETAIL_GAIN = 0.18;
constexpr double AI_TERRAIN_GAIN = 0.06;
constexpr double AI_MAX_RELATIVE_ADJUSTMENT = 0.20;
constexpr int DIFFUSION_STEPS = 18;
constexpr double DIFFUSION_RATE = 0.12;
constexpr double DIFFUSION_TERRAIN_EDGE_SCALE = 0.35;
constexpr double DIFFUSION_DETAIL_REINJECTION = 0.08;
const std::set<int> WATER_LAND_COVER_CLASSES = {80, 200, 511, 512, 521, 522, 523};
const std::map<int, double> LAND_COVER_ROUGHNESS_M = {
    {10, 0.30},   {20, 0.10},   {30, 0.05},   {40, 0.08},   {50, 1.00},   {60, 0.03},   {70, 0.02},   {80, 0.0002},
    {90, 0.20},   {100, 0.02},  {111, 1.20},  {112, 0.80},  {121, 0.60},  {122, 0.50},  {123, 0.40},  {124, 0.50},
    {131, 0.03},  {132, 0.03},  {133, 0.05},  {141, 0.15},  {142, 0.15},  {211, 0.08},  {212, 0.08},  {213, 0.08},
    {221, 0.25},  {222, 0.25},  {223, 0.25},  {231, 0.05},  {241, 0.15},  {242, 0.15},  {243, 0.15},  {244, 0.20},
    {311, 1.20},  {312, 1.00},  {313, 1.10},  {321, 0.05},  {322, 0.20},  {323, 0.10},  {324, 0.30},  {331, 0.03},
    {332, 0.02},  {333, 0.02},  {334, 0.02},  {335, 0.02},  {411, 0.20},  {412, 0.15},  {421, 0.10},  {422, 0.10},
    {423, 0.10},  {511, 0.0002}, {512, 0.0002}, {521, 0.0002}, {522, 0.0002}, {523, 0.0002}};

namespace {
std::string lower(std::string s) {
  std::transform(s.begin(), s.end(), s.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return s;
}
std::string strip(const std::string& s) {
  auto b = s.find_first_not_of(" \t\r\n");
  if (b == std::string::npos) return "";
  return s.substr(b, s.find_last_not_of(" \t\r\n") - b + 1);
}
double clip(double v, double lo, double hi) { return std::isnan(v) ? v : std::min(std::max(v, lo), hi); }
double nanmax_all(const std::vector<double>& v) { return num::nanmax(v); }
double nanmin_all(const std::vector<double>& v) { return num::nanmin(v); }
}  // namespace

// ================================================================ stations
float rh_t_to_fmc(float rh, float temp) {
  // NumPy 2 weak-scalar semantics: every literal is evaluated as float32.
  const float tc = temp - 273.15f;
  float fmc;
  if (rh < 10.0f) fmc = 0.03229f + 0.281073f * rh - 0.000578f * rh * tc;
  else if (rh < 50.0f) fmc = 2.22749f + 0.160107f * rh - 0.014780f * tc;
  else fmc = 21.0606f + 0.005565f * (rh * rh) - 0.000350f * rh * tc - 0.483199f * rh;
  float out = fmc / 100.0f;
  return std::min(std::max(out, 0.01f), 0.40f);
}

StationMeteorology build_meteorology(const SuiteConfig& config, double power, const std::string& gpu_backend) {
  config.validate();
  if (power <= 0) throw ConfigurationError("downscaling power must be positive");
  auto& par = Parallel::instance();
  std::string gpu_mode = gpu_backend.empty() ? config.run_text({"gpu_backend"}, "numpy") : gpu_backend;
  GPUContext gpu = select_gpu(gpu_mode, par.rank());
  SPRTZ_LOG_INFO("SpritzMet: building diagnostic meteorology grid=%lldx%lld stations=%zu parallel=%s gpu=%s", config.grid.nx,
                 config.grid.ny, config.stations.size(), par.enabled() ? "mpi" : "serial", gpu.backend.c_str());
  auto gx = config.grid.x(), gy = config.grid.y();
  const std::size_t nx = gx.size(), ny = gy.size();
  Range rows = par.partition(ny);
  std::vector<double> u(ny * nx, 0.0), v(u.size(), 0.0), temp(u.size(), 0.0), mixh(u.size(), 0.0), precip(u.size(), 0.0);
  auto run_d = [&](const char* key, double fb) {
    const Json* j = config.run.find(key);
    return j ? j->as_double() : fb;
  };
  const double default_precip = run_d("default_precipitation_rate", 0.0);
  if (config.stations.empty()) {
    SPRTZ_LOG_INFO("SpritzMet: no stations supplied; using configured default fields");
    std::fill(u.begin(), u.end(), run_d("default_u", 2.0));
    std::fill(v.begin(), v.end(), run_d("default_v", 0.0));
    std::fill(temp.begin(), temp.end(), run_d("default_temperature", 293.15));
    std::fill(mixh.begin(), mixh.end(), run_d("default_mixing_height", 1000.0));
    std::fill(precip.begin(), precip.end(), default_precip);
  } else {
    SPRTZ_LOG_INFO("SpritzMet: applying inverse-distance station downscaling");
    std::vector<double> su(config.stations.size()), sv(config.stations.size());
    for (std::size_t s = 0; s < config.stations.size(); ++s)
      physics::wind_components(config.stations[s].wind_speed, config.stations[s].wind_dir, su[s], sv[s]);
    const long long n_local = static_cast<long long>(rows.size() * nx);
#pragma omp parallel for schedule(static)
    for (long long q = 0; q < n_local; ++q) {
      std::size_t k = rows.start * nx + static_cast<std::size_t>(q);
      double x = gx[k % nx], y = gy[k / nx];
      double au = 0, av = 0, at = 0, am = 0, ap = 0, aw = 0;
      for (std::size_t s = 0; s < config.stations.size(); ++s) {
        const Station& st = config.stations[s];
        double dist = std::hypot(x - st.x, y - st.y);
        double w = 1.0 / std::pow(std::max(dist, 1.0), power);
        au += w * su[s];
        av += w * sv[s];
        at += w * st.temperature;
        am += w * st.mixing_height;
        ap += w * st.precipitation_rate;
        aw += w;
      }
      double safe = std::max(aw, 1.0e-30);
      u[k] = aw > 0 ? au / safe : 0.0;
      v[k] = aw > 0 ? av / safe : 0.0;
      temp[k] = aw > 0 ? at / safe : 293.15;
      mixh[k] = aw > 0 ? am / safe : 1000.0;
      precip[k] = aw > 0 ? ap / safe : default_precip;
    }
    if (par.size() > 1)
      for (auto* field : {&u, &v, &temp, &mixh, &precip}) par.allgather_rows(*field, ny, nx, rows);
  }
  StationMeteorology m;
  m.grid = config.grid.to_json();
  auto make = [&](const std::vector<double>& d) {
    Field f;
    f.shape = {ny, nx};
    f.data = d;
    return f;
  };
  m.u = make(u);
  m.v = make(v);
  std::vector<double> speed(u.size());
  for (std::size_t i = 0; i < u.size(); ++i) speed[i] = std::hypot(u[i], v[i]);
  m.wind_speed = make(speed);
  m.temperature = make(temp);
  m.mixing_height = make(mixh);
  m.precipitation_rate = make(precip);
  double rh = run_d("default_relative_humidity", 50.0);
  std::vector<double> rhv(u.size(), rh), fmc(u.size());
  for (std::size_t i = 0; i < u.size(); ++i)
    fmc[i] = static_cast<double>(rh_t_to_fmc(static_cast<float>(rh), static_cast<float>(temp[i])));
  m.relative_humidity = make(rhv);
  m.fmc = make(fmc);
  for (const auto& st : config.stations) {
    Json s = Json::object();
    s.set("id", st.id);
    s.set("x", st.x);
    s.set("y", st.y);
    s.set("wind_speed", st.wind_speed);
    s.set("wind_dir", st.wind_dir);
    s.set("temperature", st.temperature);
    s.set("mixing_height", st.mixing_height);
    s.set("precipitation_rate", st.precipitation_rate);
    m.stations.push_back(s);
  }
  m.metadata.set("kernel", "inverse-distance diagnostic");
  m.metadata.set("schema_version", "1.1");
  m.metadata.set("parallel", par.enabled() ? "mpi-domain" : "serial");
  m.metadata.set("gpu_backend", gpu.backend);
  m.metadata.set("gpu_device_id", gpu.enabled() ? Json(static_cast<long long>(gpu.device_id)) : Json());
  if (const Json* md = config.raw.find("metadata"))
    if (md->is_object())
      for (const auto& kv : md->as_object())
        if (kv.first == "center_lat" || kv.first == "center_lon") m.metadata.set(kv.first, kv.second);
  SPRTZ_LOG_INFO("SpritzMet: diagnostic field ready wind_speed=%.3f..%.3f m/s precipitation=%.3f..%.3f mm/h", nanmin_all(speed),
                 nanmax_all(speed), nanmin_all(precip), nanmax_all(precip));
  return m;
}

StationMeteorology run(const SuiteConfig& config, const std::string& output, const std::string& output_format,
                       const std::string& gpu_backend) {
  auto& par = Parallel::instance();
  SPRTZ_LOG_INFO("SpritzMet: starting run output=%s format=%s", output.c_str(), output_format.c_str());
  StationMeteorology m = build_meteorology(config, 2.0, gpu_backend);
  std::string fmt = infer_format(output, output_format);
  if (par.is_root()) {
    SPRTZ_LOG_INFO("SpritzMet: writing %s meteorology to %s", fmt.c_str(), output.c_str());
    fs::path p(output);
    if (p.has_parent_path()) fs::create_directories(p.parent_path());
    if (fmt == "netcdf") write_cf_meteorology(output, m);
    else write_json_file(output, m.to_json());
  }
  par.barrier();
  SPRTZ_LOG_INFO("SpritzMet: run complete");
  return m;
}

// ======================================================= station residuals
std::vector<StationObservation> read_station_measurements_csv(const std::string& path, std::optional<double> center_lat,
                                                              std::optional<double> center_lon) {
  std::ifstream in(path);
  if (!in) throw DataFormatError("station measurement CSV not found: " + path);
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
  std::string line;
  if (!std::getline(in, line)) throw DataFormatError("station measurement CSV " + path + " must include a header row");
  auto header = split(line);
  for (auto& h : header) h = lower(strip(h));
  std::vector<StationObservation> out;
  std::optional<LocalAEQD> proj;
  int row_number = 1;
  while (std::getline(in, line)) {
    ++row_number;
    if (strip(line).empty()) continue;
    auto values = split(line);
    auto get = [&](std::initializer_list<const char*> names) -> std::optional<std::string> {
      for (const char* n : names)
        for (std::size_t i = 0; i < header.size() && i < values.size(); ++i)
          if (header[i] == n && !strip(values[i]).empty()) return strip(values[i]);
      return std::nullopt;
    };
    auto getf = [&](std::initializer_list<const char*> names) -> std::optional<double> {
      auto s = get(names);
      if (!s) return std::nullopt;
      return Json(*s).as_double();
    };
    StationObservation st;
    auto x = getf({"x", "x_m", "local_x", "local_x_m"}), y = getf({"y", "y_m", "local_y", "local_y_m"});
    if (!x || !y) {
      auto lat = getf({"latitude", "lat"}), lon = getf({"longitude", "lon", "lng"});
      if (!lat || !lon)
        throw DataFormatError("station measurement row " + std::to_string(row_number) + " must provide x/y or latitude/longitude");
      if (!center_lat || !center_lon) throw DataFormatError("center_lat and center_lon are required for station latitude/longitude CSV rows");
      if (!proj) proj.emplace(*center_lat, *center_lon);
      auto xy = proj->forward(*lon, *lat);
      x = xy.first;
      y = xy.second;
    }
    st.x = *x;
    st.y = *y;
    st.id = get({"id", "station_id", "name"});
    st.wind_speed = getf({"wind_speed", "wind_speed_m_s", "speed", "speed_m_s"});
    st.wind_dir = getf({"wind_dir", "wind_direction", "wind_from_direction", "direction_deg"});
    st.precipitation_rate = getf({"precipitation_rate", "precip_rate", "rain_rate", "rain_mm_h"});
    if (!st.wind_speed && !st.wind_dir && !st.precipitation_rate)
      throw DataFormatError("station measurement row " + std::to_string(row_number) +
                            " must include wind_speed/wind_dir or precipitation_rate");
    if (st.wind_speed.has_value() != st.wind_dir.has_value())
      throw DataFormatError("station measurement row " + std::to_string(row_number) + " must provide wind_speed and wind_dir together");
    out.push_back(st);
  }
  if (out.empty()) throw DataFormatError("station measurement CSV " + path + " does not contain any data rows");
  return out;
}

// ============================================================ local grid
std::optional<std::vector<double>> LocalMeteorology::z_levels_m() const {
  const Json* lv = metadata.find("level_meters");
  if (!lv || !lv->is_array()) return std::nullopt;
  std::vector<double> levels;
  for (const auto& v : lv->as_array()) levels.push_back(v.as_double());
  if (u.ndim() != 4 || levels.size() != u.shape[1]) return std::nullopt;
  return levels;
}

namespace {

// ---------------------------------------------------------------- IDW plan
struct IdwPlan {
  std::size_t k = 0, n_dst = 0;
  std::vector<std::int64_t> nearest, exact;
  std::vector<double> weights;
};

IdwPlan build_idw_plan(const std::vector<double>& sx, const std::vector<double>& sy, const std::vector<double>& dx,
                       const std::vector<double>& dy, double power, std::size_t k) {
  if (power <= 0) throw DataFormatError("power must be positive");
  if (k == 0) throw DataFormatError("k must be positive");
  const std::size_t ns = sx.size(), nd = dx.size();
  if (ns == 0 || nd == 0) throw DataFormatError("source and destination point arrays must not be empty");
  IdwPlan plan;
  plan.k = std::min(k, ns);
  plan.n_dst = nd;
  plan.nearest.assign(nd * plan.k, 0);
  plan.weights.assign(nd * plan.k, 0.0);
  plan.exact.assign(nd, -1);
  // Uniform-bin spatial index: an exact k-nearest search with the same
  // (squared distance, source index) ordering for every destination.
  double xmin = *std::min_element(sx.begin(), sx.end()), xmax = *std::max_element(sx.begin(), sx.end());
  double ymin = *std::min_element(sy.begin(), sy.end()), ymax = *std::max_element(sy.begin(), sy.end());
  double area = std::max((xmax - xmin) * (ymax - ymin), 1.0);
  double cs = std::max(std::sqrt(area / static_cast<double>(ns)) * 2.0, 1e-6);
  long bx = std::max(1L, static_cast<long>(std::ceil((xmax - xmin) / cs)) + 1);
  long by = std::max(1L, static_cast<long>(std::ceil((ymax - ymin) / cs)) + 1);
  std::vector<std::vector<std::size_t>> bins(static_cast<std::size_t>(bx * by));
  for (std::size_t i = 0; i < ns; ++i) {
    long cx = static_cast<long>((sx[i] - xmin) / cs), cy = static_cast<long>((sy[i] - ymin) / cs);
    bins[static_cast<std::size_t>(std::min(cy, by - 1) * bx + std::min(cx, bx - 1))].push_back(i);
  }
  const std::size_t kk = plan.k;
  const long long ndl = static_cast<long long>(nd);
#pragma omp parallel for schedule(dynamic, 64)
  for (long long dd = 0; dd < ndl; ++dd) {
    std::size_t d = static_cast<std::size_t>(dd);
    std::vector<std::pair<double, std::size_t>> best;  // sorted (d2, index), size <= kk
    auto consider = [&](std::size_t i) {
      double ex = sx[i] - dx[d], ey = sy[i] - dy[d];
      double d2 = ex * ex + ey * ey;
      std::pair<double, std::size_t> cand{d2, i};
      if (best.size() < kk) best.insert(std::upper_bound(best.begin(), best.end(), cand), cand);
      else if (cand < best.back()) {
        best.pop_back();
        best.insert(std::upper_bound(best.begin(), best.end(), cand), cand);
      }
    };
    bool inside = dx[d] >= xmin && dx[d] <= xmax && dy[d] >= ymin && dy[d] <= ymax;
    if (!inside) {
      for (std::size_t i = 0; i < ns; ++i) consider(i);
    } else {
      long cx = std::min(static_cast<long>((dx[d] - xmin) / cs), bx - 1), cy = std::min(static_cast<long>((dy[d] - ymin) / cs), by - 1);
      long max_ring = std::max(bx, by);
      for (long r = 0; r <= max_ring; ++r) {
        for (long j = cy - r; j <= cy + r; ++j)
          for (long i = cx - r; i <= cx + r; ++i) {
            if (std::max(std::labs(j - cy), std::labs(i - cx)) != r) continue;
            if (i < 0 || j < 0 || i >= bx || j >= by) continue;
            for (std::size_t s : bins[static_cast<std::size_t>(j * bx + i)]) consider(s);
          }
        double bound = static_cast<double>(r) * cs;
        if (best.size() == kk && bound * bound > best.back().first) break;
      }
    }
    // weights = 1 / max(d2, 1e-20) ** (power / 2), normalised (NumPy order).
    double w[64];
    for (std::size_t j = 0; j < kk; ++j) {
      plan.nearest[d * kk + j] = static_cast<std::int64_t>(best[j].second);
      w[j] = 1.0 / std::pow(std::max(best[j].first, 1.0e-20), power / 2.0);
    }
    double total = num::pairwise_sum(w, kk);
    for (std::size_t j = 0; j < kk; ++j) plan.weights[d * kk + j] = w[j] / total;
    for (std::size_t j = 0; j < kk; ++j)
      if (best[j].first == 0.0) {
        plan.exact[d] = static_cast<std::int64_t>(best[j].second);
        break;
      }
  }
  return plan;
}

// Plans depend only on geometry: hourly WRF frames on the same target grid
// reuse them (as the Python _IDW_PLAN_CACHE does).  Keys compare the exact
// projected coordinates, so a hit returns the plan a rebuild would produce.
struct IdwPlanKey {
  std::vector<double> sx, sy, dx, dy;
  double power = 0.0;
  std::size_t k = 0;
  bool operator==(const IdwPlanKey& o) const {
    return power == o.power && k == o.k && sx == o.sx && sy == o.sy && dx == o.dx && dy == o.dy;
  }
};
constexpr std::size_t kIdwPlanCacheSize = 8;

std::shared_ptr<const IdwPlan> cached_idw_plan(const std::vector<double>& sx, const std::vector<double>& sy,
                                               const std::vector<double>& dx, const std::vector<double>& dy, double power,
                                               std::size_t k) {
  static std::mutex mutex;
  static std::vector<std::pair<IdwPlanKey, std::shared_ptr<const IdwPlan>>> cache;
  IdwPlanKey key{sx, sy, dx, dy, power, k};
  {
    std::lock_guard<std::mutex> lock(mutex);
    for (std::size_t i = 0; i < cache.size(); ++i)
      if (cache[i].first == key) {
        auto hit = cache[i];
        cache.erase(cache.begin() + static_cast<long>(i));
        cache.push_back(hit);
        SPRTZ_LOG_DEBUG("SpritzMet: reusing cached IDW neighbour plan");
        return hit.second;
      }
  }
  auto plan = std::make_shared<const IdwPlan>(build_idw_plan(sx, sy, dx, dy, power, k));
  std::lock_guard<std::mutex> lock(mutex);
  cache.emplace_back(std::move(key), plan);
  if (cache.size() > kIdwPlanCacheSize) cache.erase(cache.begin());
  return plan;
}

// out = sum_k w * src[nearest], or src[exact] for coincident nodes.
void apply_idw(const IdwPlan& plan, const double* src, std::size_t n_src, double* out, bool use_gpu) {
  if (use_gpu && cuda::idw_apply(src, n_src, plan.nearest.data(), plan.weights.data(), plan.exact.data(), plan.n_dst, plan.k, out, 1))
    return;
  const long long nd = static_cast<long long>(plan.n_dst);
#pragma omp parallel for schedule(static)
  for (long long dd = 0; dd < nd; ++dd) {
    std::size_t d = static_cast<std::size_t>(dd);
    if (plan.exact[d] >= 0) {
      out[d] = src[plan.exact[d]];
      continue;
    }
    double prod[64];
    for (std::size_t j = 0; j < plan.k; ++j) prod[j] = plan.weights[d * plan.k + j] * src[plan.nearest[d * plan.k + j]];
    out[d] = num::pairwise_sum(prod, plan.k);
  }
}

// Downscale every (leading) slice of a WRF field onto the local rows, then
// gather the rows on rank 0.  Result shape: leading + (ny, nx).
Field downscale_stack(const Field& src, std::size_t src_plane, const IdwPlan& plan, Range rows, std::size_t ny, std::size_t nx,
                      bool use_gpu, const char* name) {
  auto& par = Parallel::instance();
  if (src.data.size() % src_plane != 0) throw DataFormatError(std::string("WRF field ") + name + " does not match the WRF grid");
  std::size_t n_slices = src.data.size() / src_plane;
  Field out;
  out.shape.assign(src.shape.begin(), src.shape.end() - 2);
  out.shape.push_back(ny);
  out.shape.push_back(nx);
  out.data.assign(n_slices * ny * nx, 0.0);
  SPRTZ_LOG_INFO("SpritzMet: downscaling %s slices=%zu", name, n_slices);
  for (std::size_t s = 0; s < n_slices; ++s) {
    double* dst = out.data.data() + s * ny * nx;
    apply_idw(plan, src.data.data() + s * src_plane, src_plane, dst + rows.start * nx, use_gpu);
    if (par.size() > 1) {
      std::vector<double> slice(dst, dst + ny * nx);
      par.gather_rows(slice, ny, nx, rows);
      std::copy(slice.begin(), slice.end(), dst);
    }
  }
  return out;
}

// ------------------------------------------------------------ shape helpers
Field as_wind_4d(Field f) {
  if (f.ndim() == 2) f.shape = {1, 1, f.shape[0], f.shape[1]};
  else if (f.ndim() == 3) f.shape = {f.shape[0], 1, f.shape[1], f.shape[2]};
  else if (f.ndim() != 4) throw DataFormatError("wind must be shaped as y,x; time,y,x; or time,z,y,x");
  return f;
}

Field as_surface_3d(Field f, std::size_t nt, std::size_t ny, std::size_t nx, const char* name) {
  if (f.ndim() == 2) {
    Field o;
    o.shape = {nt, ny, nx};
    for (std::size_t t = 0; t < nt; ++t) o.data.insert(o.data.end(), f.data.begin(), f.data.end());
    f = o;
  }
  if (f.ndim() != 3) throw DataFormatError(std::string(name) + " must be shaped as y,x or time,y,x");
  if (f.shape[1] != ny || f.shape[2] != nx) throw DataFormatError(std::string(name) + " grid shape must match wind grid shape");
  if (f.shape[0] == 1 && nt != 1) {
    Field o;
    o.shape = {nt, ny, nx};
    for (std::size_t t = 0; t < nt; ++t) o.data.insert(o.data.end(), f.data.begin(), f.data.end());
    f = o;
  }
  if (f.shape[0] != nt) throw DataFormatError(std::string(name) + " time dimension must match wind time dimension");
  return f;
}

std::vector<double> roughness_from(const std::optional<std::vector<double>>& lc, std::size_t n) {
  std::vector<double> r(n, REFERENCE_ROUGHNESS_M);
  if (!lc) return r;
  for (std::size_t i = 0; i < n; ++i) {
    int cls = static_cast<int>(std::nearbyint((*lc)[i]));
    auto it = LAND_COVER_ROUGHNESS_M.find(cls);
    r[i] = it == LAND_COVER_ROUGHNESS_M.end() ? DEFAULT_ROUGHNESS_M : it->second;
  }
  return r;
}

void require_finite(const std::vector<double>& v, std::size_t n, const char* name) {
  if (v.size() != n) throw DataFormatError(std::string(name) + " shape must match local grid shape");
  for (double x : v)
    if (!std::isfinite(x)) throw DataFormatError(std::string(name) + " must contain only finite values");
}

// _diagnostic_wind_adjustment over every (leading) slice of a field.
void diagnostic_wind_adjustment(Field& u, Field& v, const std::vector<double>& elevation, const std::vector<double>& roughness,
                                std::size_t ny, std::size_t nx, double dx, double dy, Json& meta, const std::string& prefix) {
  std::vector<double> gy, gx;
  num::gradient2d(elevation.data(), ny, nx, dy, dx, gy, gx);
  const std::size_t plane = ny * nx;
  std::vector<double> slope(plane), base_factor(plane);
  double emean = num::nanmean(elevation);
  for (std::size_t c = 0; c < plane; ++c) {
    slope[c] = std::hypot(gx[c], gy[c]);
    double rf = clip(std::pow(REFERENCE_ROUGHNESS_M / std::max(roughness[c], MIN_ROUGHNESS_M), ROUGHNESS_WIND_EXPONENT), 0.80, 1.20);
    double ef = clip(1.0 + (elevation[c] - emean) / ELEVATION_WIND_SCALE_M, 0.90, 1.10);
    base_factor[c] = rf * ef;
  }
  std::vector<double> total_factor(u.data.size());
  for (std::size_t k = 0; k < u.data.size(); ++k) {
    std::size_t c = k % plane;
    double uu = u.data[k], vv = v.data[k];
    double speed = std::hypot(uu, vv);
    double up = speed > 0.0 ? (uu * gx[c] + vv * gy[c]) / std::max(speed, 1.0e-9) : 0.0;
    double tf = clip(1.0 + UPSLOPE_WIND_FACTOR * up, 0.75, 1.25);
    u.data[k] = uu * base_factor[c] * tf;
    v.data[k] = vv * base_factor[c] * tf;
    total_factor[k] = base_factor[c] * tf;
  }
  meta.set(prefix + "max_slope_m_per_m", num::nanmax(slope));
  meta.set(prefix + "max_wind_factor", num::nanmax(total_factor));
  meta.set(prefix + "min_wind_factor", num::nanmin(total_factor));
}

void diagnostic_precipitation_adjustment(Field& p3, const Field& u4, const Field& v4, const std::vector<double>& elevation,
                                         const std::vector<double>& roughness, std::size_t ny, std::size_t nx, double dx, double dy,
                                         Json& meta) {
  std::vector<double> gy, gx;
  num::gradient2d(elevation.data(), ny, nx, dy, dx, gy, gx);
  const std::size_t plane = ny * nx, nz = u4.shape[1];
  double emean = num::nanmean(elevation);
  std::vector<double> factors(p3.data.size());
  for (std::size_t t = 0; t < p3.shape[0]; ++t)
    for (std::size_t c = 0; c < plane; ++c) {
      double uu = u4.data[(t * nz) * plane + c], vv = v4.data[(t * nz) * plane + c];  // first level
      double ws = std::hypot(uu, vv);
      double up = ws > 0.0 ? (uu * gx[c] + vv * gy[c]) / std::max(ws, 1.0e-9) : 0.0;
      double relief = clip(1.0 + (elevation[c] - emean) / OROGRAPHIC_PRECIP_SCALE_M, 0.75, 1.50);
      double upf = clip(1.0 + OROGRAPHIC_UPSLOPE_FACTOR * std::max(up, 0.0), 1.0, 1.30);
      double land = clip(1.0 + LAND_PRECIP_FACTOR * std::log1p(roughness[c] / REFERENCE_ROUGHNESS_M), 0.95, 1.15);
      double f = relief * upf * land;
      std::size_t k = t * plane + c;
      factors[k] = f;
      double val = p3.data[k] * f;
      p3.data[k] = std::isnan(val) ? val : std::max(val, 0.0);
    }
  meta.set("max_precipitation_factor", num::nanmax(factors));
  meta.set("min_precipitation_factor", num::nanmin(factors));
}

double es_pa(double tc) { return 611.2 * std::exp((17.67 * tc) / std::max(tc + 243.5, 1.0e-6)); }

// ------------------------------------------------------ ai / diffusion
std::vector<double> standardized(const std::vector<double>& a) {
  double spread = num::nanstd(a);
  std::vector<double> out(a.size(), 0.0);
  if (spread <= 1.0e-12) return out;
  double m = num::nanmean(a);
  for (std::size_t i = 0; i < a.size(); ++i) out[i] = (a[i] - m) / spread;
  return out;
}

std::vector<double> neighbor_mean(const double* f, std::size_t ny, std::size_t nx) {
  std::vector<double> out(ny * nx);
  for (std::size_t j = 0; j < ny; ++j)
    for (std::size_t i = 0; i < nx; ++i) {
      std::size_t jm = j == 0 ? 0 : j - 1, jp = j + 1 == ny ? j : j + 1, im = i == 0 ? 0 : i - 1, ip = i + 1 == nx ? i : i + 1;
      out[j * nx + i] = (f[jm * nx + i] + f[jp * nx + i] + f[j * nx + im] + f[j * nx + ip] + 4.0 * f[j * nx + i]) / 8.0;
    }
  return out;
}

std::vector<double> bounded_update(const double* base, std::vector<double> proposal, std::size_t n, double max_relative) {
  std::vector<double> original(base, base + n);
  double om = num::nanmean(original);
  double um = num::nanmean(proposal);
  for (auto& v : proposal) v = v - um + om;
  double limit = std::max(std::max(std::fabs(om), num::nanstd(original)), 1.0);
  for (std::size_t i = 0; i < n; ++i) {
    double lo = original[i] - max_relative * limit, hi = original[i] + max_relative * limit;
    proposal[i] = std::isnan(proposal[i]) ? proposal[i] : std::min(std::max(proposal[i], lo), hi);
  }
  return proposal;
}

std::vector<double> terrain_feature(std::size_t ny, std::size_t nx, const std::optional<std::vector<double>>& dem,
                                    const std::optional<std::vector<double>>& lc) {
  const std::size_t n = ny * nx;
  std::vector<double> feature(n, 0.0);
  if (dem) {
    std::vector<double> gy, gx, mag(n);
    num::gradient2d(dem->data(), ny, nx, 1.0, 1.0, gy, gx);
    for (std::size_t i = 0; i < n; ++i) mag[i] = std::hypot(gx[i], gy[i]);
    auto se = standardized(*dem), sm = standardized(mag);
    for (std::size_t i = 0; i < n; ++i) feature[i] += 0.7 * se[i] + 0.3 * sm[i];
  }
  if (lc) {
    auto r = roughness_from(lc, n);
    for (auto& v : r) v = std::log(std::max(v, MIN_ROUGHNESS_M));
    auto sr = standardized(r);
    for (std::size_t i = 0; i < n; ++i) feature[i] += 0.4 * sr[i];
  }
  if (std::all_of(feature.begin(), feature.end(), [](double v) { return v == 0.0; })) {
    std::vector<double> xx(n), yy(n);
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i) {
        xx[j * nx + i] = static_cast<double>(i);
        yy[j * nx + i] = static_cast<double>(j);
      }
    double mx = num::mean(xx), my = num::mean(yy);
    for (std::size_t i = 0; i < n; ++i) feature[i] = (xx[i] - mx) * (yy[i] - my);
    feature = standardized(feature);
  }
  return standardized(feature);
}

void ai_downscaling(Field& u4, Field& v4, Field& p3, const std::optional<std::vector<double>>& dem,
                    const std::optional<std::vector<double>>& lc, Json& meta) {
  const std::size_t ny = u4.shape[2], nx = u4.shape[3], plane = ny * nx;
  auto feature = terrain_feature(ny, nx, dem, lc);
  Field uu = u4, vv = v4;
  for (std::size_t s = 0; s < u4.data.size() / plane; ++s) {
    std::vector<double> speed(plane);
    for (std::size_t c = 0; c < plane; ++c) speed[c] = std::hypot(u4.data[s * plane + c], v4.data[s * plane + c]);
    double scale = std::max(num::nanstd(speed), 0.05);
    for (int which = 0; which < 2; ++which) {
      const double* base = (which == 0 ? u4 : v4).data.data() + s * plane;
      auto nm = neighbor_mean(base, ny, nx);
      std::vector<double> proposal(plane);
      for (std::size_t c = 0; c < plane; ++c) {
        double detail = base[c] - nm[c];
        proposal[c] = base[c] + AI_DETAIL_GAIN * detail + AI_TERRAIN_GAIN * scale * feature[c];
      }
      auto upd = bounded_update(base, proposal, plane, AI_MAX_RELATIVE_ADJUSTMENT);
      std::copy(upd.begin(), upd.end(), (which == 0 ? uu : vv).data.begin() + static_cast<long>(s * plane));
    }
  }
  Field pp = p3;
  for (std::size_t s = 0; s < p3.data.size() / plane; ++s) {
    const double* base = p3.data.data() + s * plane;
    auto nm = neighbor_mean(base, ny, nx);
    std::vector<double> b(base, base + plane);
    double scale = std::max(num::nanstd(b), 0.02);
    std::vector<double> proposal(plane);
    for (std::size_t c = 0; c < plane; ++c) proposal[c] = base[c] + AI_DETAIL_GAIN * (base[c] - nm[c]) + AI_TERRAIN_GAIN * scale * feature[c];
    auto upd = bounded_update(base, proposal, plane, AI_MAX_RELATIVE_ADJUSTMENT);
    for (std::size_t c = 0; c < plane; ++c) pp.data[s * plane + c] = std::isnan(upd[c]) ? upd[c] : std::max(upd[c], 0.0);
  }
  u4 = uu;
  v4 = vv;
  p3 = pp;
  meta.set("model_status", "applied_builtin");
  meta.set("model_family", "clean_room_feature_residual_ai");
  meta.set("model_training_data", "none_runtime_deterministic_features");
}

std::vector<double> diffuse_2d(const double* base, std::size_t ny, std::size_t nx, const std::vector<double>& edge) {
  const std::size_t n = ny * nx;
  std::vector<double> smoothed(base, base + n), conductance(n);
  for (std::size_t i = 0; i < n; ++i) conductance[i] = std::exp(-DIFFUSION_TERRAIN_EDGE_SCALE * std::fabs(edge[i]));
  for (int step = 0; step < DIFFUSION_STEPS; ++step) {
    std::vector<double> next(n);
    for (std::size_t j = 0; j < ny; ++j)
      for (std::size_t i = 0; i < nx; ++i) {
        std::size_t jm = j == 0 ? 0 : j - 1, jp = j + 1 == ny ? j : j + 1, im = i == 0 ? 0 : i - 1, ip = i + 1 == nx ? i : i + 1;
        const double* s = smoothed.data();
        double lap = s[jm * nx + i] + s[jp * nx + i] + s[j * nx + im] + s[j * nx + ip] - 4.0 * s[j * nx + i];
        next[j * nx + i] = s[j * nx + i] + DIFFUSION_RATE * conductance[j * nx + i] * lap;
      }
    smoothed.swap(next);
  }
  auto nm = neighbor_mean(base, ny, nx);
  std::vector<double> proposal(n);
  for (std::size_t i = 0; i < n; ++i) proposal[i] = smoothed[i] + DIFFUSION_DETAIL_REINJECTION * (base[i] - nm[i]);
  return bounded_update(base, proposal, n, 0.15);
}

void diffusion_downscaling(Field& u4, Field& v4, Field& p3, const std::optional<std::vector<double>>& dem,
                           const std::optional<std::vector<double>>& lc, Json& meta) {
  const std::size_t ny = u4.shape[2], nx = u4.shape[3], plane = ny * nx;
  auto edge = terrain_feature(ny, nx, dem, lc);
  for (Field* f : {&u4, &v4})
    for (std::size_t s = 0; s < f->data.size() / plane; ++s) {
      auto out = diffuse_2d(f->data.data() + s * plane, ny, nx, edge);
      std::copy(out.begin(), out.end(), f->data.begin() + static_cast<long>(s * plane));
    }
  for (std::size_t s = 0; s < p3.data.size() / plane; ++s) {
    auto out = diffuse_2d(p3.data.data() + s * plane, ny, nx, edge);
    for (std::size_t c = 0; c < plane; ++c) p3.data[s * plane + c] = std::isnan(out[c]) ? out[c] : std::max(out[c], 0.0);
  }
  meta.set("model_status", "applied_builtin");
  meta.set("model_family", "clean_room_anisotropic_diffusion");
  meta.set("diffusion_steps", static_cast<long long>(DIFFUSION_STEPS));
}

// ------------------------------------------------------ physics operators
void gradient_axis(const double* f, std::size_t ny, std::size_t nx, double h, bool along_x, double* out) {
  for (std::size_t j = 0; j < ny; ++j)
    for (std::size_t i = 0; i < nx; ++i) {
      std::size_t k = j * nx + i;
      if (along_x) {
        if (nx < 2) out[k] = 0.0;
        else if (i == 0) out[k] = (f[k + 1] - f[k]) / h;
        else if (i == nx - 1) out[k] = (f[k] - f[k - 1]) / h;
        else out[k] = (f[k + 1] - f[k - 1]) / (2.0 * h);
      } else {
        if (ny < 2) out[k] = 0.0;
        else if (j == 0) out[k] = (f[k + nx] - f[k]) / h;
        else if (j == ny - 1) out[k] = (f[k] - f[k - nx]) / h;
        else out[k] = (f[k + nx] - f[k - nx]) / (2.0 * h);
      }
    }
}

// Horizontal divergence of every (y, x) slice; slices are independent, so
// the OpenMP split over slices does not change any value.
std::vector<double> divergence(const Field& u, const Field& v, double dx, double dy) {
  const std::size_t ny = u.shape[u.ndim() - 2], nx = u.shape.back(), plane = ny * nx;
  std::vector<double> out(u.data.size());
  const long long ns = static_cast<long long>(u.data.size() / plane);
#pragma omp parallel
  {
    std::vector<double> a(plane), b(plane);
#pragma omp for schedule(static)
    for (long long sl = 0; sl < ns; ++sl) {
      const std::size_t s = static_cast<std::size_t>(sl);
      gradient_axis(u.data.data() + s * plane, ny, nx, dx, true, a.data());
      gradient_axis(v.data.data() + s * plane, ny, nx, dy, false, b.data());
      for (std::size_t c = 0; c < plane; ++c) out[s * plane + c] = a[c] + b[c];
    }
  }
  return out;
}

double rms(const std::vector<double>& d) {
  std::vector<double> sq(d.size());
  for (std::size_t i = 0; i < d.size(); ++i) sq[i] = d[i] * d[i];
  return std::sqrt(num::nanmean(sq));
}

void apply_wind_operators(Field& u, Field& v, double dx, double dy, const WindPhysics& p, Json& meta) {
  meta.set("physics_wind_operators_enabled", true);
  if (p.stability) {
    double ri = clip(p.bulk_richardson_number, -1.0, 1.0);
    double factor = clip(1.0 - 0.20 * ri, 0.8, 1.2);
    for (auto& x : u.data) x = x * factor;
    for (auto& x : v.data) x = x * factor;
    meta.set("stability_correction", "bounded_bulk_richardson");
  }
  if (p.mass_consistency) {
    if (dx <= 0.0 || dy <= 0.0 || p.iterations < 0 || !(p.relaxation > 0.0 && p.relaxation <= 1.0))
      throw DataFormatError("spacing, iterations, and relaxation must be positive and bounded");
    const std::size_t ny = u.shape[u.ndim() - 2], nx = u.shape.back(), plane = ny * nx;
    auto before = divergence(u, v, dx, dy);
    std::vector<double> phi(before.size(), 0.0);
    const double dx2 = dx * dx, dy2 = dy * dy, den = 2.0 / dx2 + 2.0 / dy2, r = p.relaxation;
    // Jacobi relaxation of the potential.  The stencil couples cells of one
    // (y, x) slice only, so every slice runs all its iterations while its
    // planes stay in cache (temporal blocking) instead of streaming the whole
    // 3-D field through memory once per iteration.  The per-cell arithmetic
    // and its order are unchanged, so results are bit-identical.
    const long long ns = static_cast<long long>(before.size() / plane);
#pragma omp parallel
    {
      std::vector<double> cur(plane), nxt(plane);
#pragma omp for schedule(dynamic, 1)
      for (long long sl = 0; sl < ns; ++sl) {
        const std::size_t s = static_cast<std::size_t>(sl);
        const double* b = before.data() + s * plane;
        std::fill(cur.begin(), cur.end(), 0.0);
        for (long it = 0; it < p.iterations; ++it) {
          const double* ph = cur.data();
          for (std::size_t j = 0; j < ny; ++j) {
            const std::size_t jm = j == 0 ? 0 : j - 1, jp = j + 1 == ny ? j : j + 1;
            for (std::size_t i = 0; i < nx; ++i) {
              const std::size_t im = i == 0 ? 0 : i - 1, ip = i + 1 == nx ? i : i + 1, k = j * nx + i;
              double est = ((ph[j * nx + ip] + ph[j * nx + im]) / dx2 + (ph[jp * nx + i] + ph[jm * nx + i]) / dy2 - b[k]) / den;
              nxt[k] = (1.0 - r) * ph[k] + r * est;
            }
          }
          cur.swap(nxt);
        }
        std::copy(cur.begin(), cur.end(), phi.begin() + static_cast<long>(s * plane));
      }
    }
    // Subtract the potential gradient slice by slice (independent slices).
    const long long n_slices = static_cast<long long>(before.size() / plane);
#pragma omp parallel
    {
      std::vector<double> gx(plane), gy(plane);
#pragma omp for schedule(static)
      for (long long sl = 0; sl < n_slices; ++sl) {
        const std::size_t s = static_cast<std::size_t>(sl);
        gradient_axis(phi.data() + s * plane, ny, nx, dx, true, gx.data());
        gradient_axis(phi.data() + s * plane, ny, nx, dy, false, gy.data());
        for (std::size_t c = 0; c < plane; ++c) {
          u.data[s * plane + c] = u.data[s * plane + c] - gx[c];
          v.data[s * plane + c] = v.data[s * plane + c] - gy[c];
        }
      }
    }
    auto after = divergence(u, v, dx, dy);
    meta.set("mass_consistency_iterations", static_cast<long long>(p.iterations));
    meta.set("mass_consistency_divergence_rms_before_s-1", rms(before));
    meta.set("mass_consistency_divergence_rms_after_s-1", rms(after));
  }
}

}  // namespace

// ===================================================== WRF downscaling chain
LocalMeteorology downscale_wrf_to_local_grid(const spritzwrf::WRFField& wrf, const DownscaleOptions& o) {
  std::string mode = lower(o.downscaling_mode);
  std::replace(mode.begin(), mode.end(), '_', '-');
  if (mode == "ai-based") mode = "ai";
  if (mode == "diffusion-model") mode = "diffusion";
  if (mode != "deterministic" && mode != "ai" && mode != "diffusion")
    throw DataFormatError("downscaling_mode must be one of: deterministic, ai, diffusion");
  if (o.nx < 2 || o.ny < 2) throw DataFormatError("nx and ny must be at least 2");
  if (o.dx_m <= 0 || o.dy_m <= 0) throw DataFormatError("dx_m and dy_m must be positive");
  auto& par = Parallel::instance();
  GPUContext gpu = select_gpu(o.gpu_backend, par.rank());
  const std::size_t nx = static_cast<std::size_t>(o.nx), ny = static_cast<std::size_t>(o.ny), plane = nx * ny;
  SPRTZ_LOG_INFO("SpritzMet: downscaling WRF source=%s mode=%s target_grid=%zux%zu spacing=%.3fx%.3f m parallel=%s",
                 wrf.source_path.c_str(), mode.c_str(), nx, ny, o.dx_m, o.dy_m, par.enabled() ? "mpi" : "serial");
  // Local AEQD grid centred on (center_lat, center_lon).
  LocalMeteorology met;
  met.nx = nx;
  met.ny = ny;
  met.x.resize(plane);
  met.y.resize(plane);
  met.latitude.resize(plane);
  met.longitude.resize(plane);
  LocalAEQD proj(o.center_lat, o.center_lon);
  profile::ScopedPhase grid_phase("spritzmet.target_grid");
  for (std::size_t j = 0; j < ny; ++j)
    for (std::size_t i = 0; i < nx; ++i) {
      std::size_t k = j * nx + i;
      met.x[k] = (static_cast<double>(i) - static_cast<double>(nx - 1) / 2.0) * o.dx_m;
      met.y[k] = (static_cast<double>(j) - static_cast<double>(ny - 1) / 2.0) * o.dy_m;
      auto ll = proj.inverse(met.x[k], met.y[k]);
      met.longitude[k] = ll.first;
      met.latitude[k] = ll.second;
    }
  grid_phase.stop();
  SPRTZ_LOG_INFO("SpritzMet: local latitude/longitude grid ready");
  profile::ScopedPhase idw_phase("spritzmet.idw");
  // Step 1: one reusable IDW plan in projected metres for this rank's rows.
  Range rows = par.partition(ny);
  const std::size_t src_plane = wrf.latitude.data.size();
  if (wrf.longitude.data.size() != src_plane) throw DataFormatError("source latitude/longitude shape mismatch");
  std::vector<double> sx(src_plane), sy(src_plane);
  for (std::size_t i = 0; i < src_plane; ++i) {
    auto xy = proj.forward(wrf.longitude.data[i], wrf.latitude.data[i]);
    sx[i] = xy.first;
    sy[i] = xy.second;
  }
  std::vector<double> dxs(met.x.begin() + static_cast<long>(rows.start * nx), met.x.begin() + static_cast<long>(rows.stop * nx));
  std::vector<double> dys(met.y.begin() + static_cast<long>(rows.start * nx), met.y.begin() + static_cast<long>(rows.stop * nx));
  std::shared_ptr<const IdwPlan> plan_ptr = cached_idw_plan(sx, sy, dxs, dys, o.power, static_cast<std::size_t>(o.neighbours));
  const IdwPlan& plan = *plan_ptr;
  const bool use_gpu = gpu.enabled();
  Field u = downscale_stack(wrf.u, src_plane, plan, rows, ny, nx, use_gpu, "eastward_wind");
  Field v = downscale_stack(wrf.v, src_plane, plan, rows, ny, nx, use_gpu, "northward_wind");
  Field precip;
  if (!wrf.precipitation_rate) {
    std::size_t nt = (u.ndim() == 4 || u.ndim() == 3) ? u.shape[0] : 1;
    precip = Field::zeros({nt, ny, nx});
  } else {
    precip = downscale_stack(*wrf.precipitation_rate, src_plane, plan, rows, ny, nx, use_gpu, "precipitation_rate");
  }
  std::optional<Field> u10m, v10m, t2, rh2;
  if (wrf.u10m && wrf.v10m) {
    u10m = downscale_stack(*wrf.u10m, src_plane, plan, rows, ny, nx, use_gpu, "U10M");
    v10m = downscale_stack(*wrf.v10m, src_plane, plan, rows, ny, nx, use_gpu, "V10M");
  }
  if (wrf.temperature_2m_c) t2 = downscale_stack(*wrf.temperature_2m_c, src_plane, plan, rows, ny, nx, use_gpu, "temperature_2m_c");
  if (wrf.relative_humidity_2m)
    rh2 = downscale_stack(*wrf.relative_humidity_2m, src_plane, plan, rows, ny, nx, use_gpu, "relative_humidity_2m");
  idw_phase.stop();
  if (!par.is_root()) {
    par.barrier();
    return met;
  }
  profile::ScopedPhase post_phase("spritzmet.surface_thermo");

  const auto& dem = o.dem_elevation_m;
  const auto& lc = o.land_cover;
  if (dem) require_finite(*dem, plane, "dem_elevation_m");
  if (lc) require_finite(*lc, plane, "land_cover");
  // Step 2: terrain/roughness wind and precipitation adjustment.
  Json surface_meta = Json::object();
  surface_meta.set("terrain_downscaling", false);
  u = as_wind_4d(u);
  v = as_wind_4d(v);
  const std::size_t nt = u.shape[0];
  if (precip.ndim() == 2) precip.shape = {1, ny, nx};
  std::vector<double> elevation = dem ? *dem : std::vector<double>(plane, 0.0);
  std::vector<double> roughness = roughness_from(lc, plane);
  if (dem || lc) {
    SPRTZ_LOG_INFO("SpritzMet: applying terrain-aware deterministic downscaling dem=%s land_cover=%s grid=%zux%zu",
                   dem ? "True" : "False", lc ? "True" : "False", nx, ny);
    Json wind_meta = Json::object(), precip_meta = Json::object();
    diagnostic_wind_adjustment(u, v, elevation, roughness, ny, nx, o.dx_m, o.dy_m, wind_meta, "");
    diagnostic_precipitation_adjustment(precip, u, v, elevation, roughness, ny, nx, o.dx_m, o.dy_m, precip_meta);
    surface_meta.set("terrain_downscaling", true);
    surface_meta.set("downscaling_algorithm", "clean_room_calmet_style_diagnostic");
    surface_meta.set("uses_dem_elevation_m", dem.has_value());
    surface_meta.set("uses_land_cover", lc.has_value());
    surface_meta.set("roughness_source", lc ? "land_cover_lookup" : "uniform_reference");
    for (const auto& kv : wind_meta.as_object()) surface_meta.set(kv.first, kv.second);
    for (const auto& kv : precip_meta.as_object()) surface_meta.set(kv.first, kv.second);
  } else {
    SPRTZ_LOG_INFO("SpritzMet: terrain-aware downscaling disabled");
  }
  // Step 3: diagnostic 10 m wind adjustment.
  Json diag10_meta = Json::object();
  if (u10m && v10m && (dem || lc)) diagnostic_wind_adjustment(*u10m, *v10m, elevation, roughness, ny, nx, o.dx_m, o.dy_m, diag10_meta, "diagnostic_10m_");
  // Step 4: 2 m temperature lapse rate and humidity.
  Json thermo_meta = Json::object();
  thermo_meta.set("temperature_2m_downscaling", t2.has_value());
  thermo_meta.set("relative_humidity_2m_downscaling", rh2.has_value());
  if (t2) {
    if (rh2)
      for (auto& x : rh2->data) x = clip(x, 0.0, 1.0);
    if (!dem) {
      thermo_meta.set("temperature_2m_uses_dem_elevation_m", false);
    } else {
      double emean = num::nanmean(*dem);
      std::vector<double> correction(plane);
      double max_abs = 0.0;
      bool any = false;
      for (std::size_t c = 0; c < plane; ++c) {
        correction[c] = -TEMPERATURE_LAPSE_RATE_C_PER_M * ((*dem)[c] - emean);
        if (!std::isnan(correction[c])) max_abs = any ? std::max(max_abs, std::fabs(correction[c])) : std::fabs(correction[c]), any = true;
      }
      Field corrected = *t2;
      for (std::size_t k = 0; k < corrected.data.size(); ++k) corrected.data[k] = t2->data[k] + correction[k % plane];
      thermo_meta.set("temperature_2m_uses_dem_elevation_m", true);
      thermo_meta.set("temperature_2m_lapse_rate_c_per_m", TEMPERATURE_LAPSE_RATE_C_PER_M);
      thermo_meta.set("temperature_2m_max_abs_dem_correction_c", max_abs);
      if (rh2) {
        for (std::size_t k = 0; k < rh2->data.size(); ++k) {
          double e = rh2->data[k] * es_pa(t2->data[k]);
          rh2->data[k] = clip(e / std::max(es_pa(corrected.data[k]), 1.0e-12), 0.0, 1.0);
        }
        thermo_meta.set("relative_humidity_2m_adjusted_for_temperature_lapse", true);
      }
      t2 = corrected;
    }
  }
  // Step 5: optional built-in model refinement.
  Json optional_meta = Json::object();
  optional_meta.set("downscaling_mode", mode);
  precip = as_surface_3d(precip, nt, ny, nx, "precipitation_rate");
  if (mode == "deterministic") {
    SPRTZ_LOG_INFO("SpritzMet: optional model downscaling disabled; using deterministic mode");
  } else {
    optional_meta.set("model_supplied", false);
    SPRTZ_LOG_INFO("SpritzMet: applying built-in %s downscaling model", mode.c_str());
    if (mode == "ai") ai_downscaling(u, v, precip, dem, lc, optional_meta);
    else diffusion_downscaling(u, v, precip, dem, lc, optional_meta);
  }
  // Step 6: weather-station residual improvement.
  Json station_meta = Json::object();
  if (o.stations.empty()) {
    SPRTZ_LOG_INFO("SpritzMet: station measurement improvement disabled");
    station_meta.set("station_measurement_improvement", false);
  } else {
    SPRTZ_LOG_INFO("SpritzMet: applying station measurement improvement stations=%zu", o.stations.size());
    std::vector<double> cu(plane, 0.0), cv(plane, 0.0), cp(plane, 0.0), wu(plane, 0.0), wv(plane, 0.0), wp(plane, 0.0), dist(plane);
    for (const auto& st : o.stations) {
      for (std::size_t c = 0; c < plane; ++c) dist[c] = std::hypot(met.x[c] - st.x, met.y[c] - st.y);
      std::size_t nearest = static_cast<std::size_t>(std::min_element(dist.begin(), dist.end()) - dist.begin());
      if (st.wind_speed && st.wind_dir) {
        double su, sv;
        physics::wind_components(*st.wind_speed, *st.wind_dir, su, sv);
        double du = su - u.data[nearest], dv = sv - v.data[nearest];
        for (std::size_t c = 0; c < plane; ++c) {
          double w = 1.0 / std::pow(std::max(dist[c], 1.0), o.power);
          cu[c] += w * du;
          cv[c] += w * dv;
          wu[c] += w;
          wv[c] += w;
        }
      }
      if (st.precipitation_rate) {
        double dp = *st.precipitation_rate - precip.data[nearest];
        for (std::size_t c = 0; c < plane; ++c) {
          double w = 1.0 / std::pow(std::max(dist[c], 1.0), o.power);
          cp[c] += w * dp;
          wp[c] += w;
        }
      }
    }
    for (std::size_t k = 0; k < u.data.size(); ++k) {
      std::size_t c = k % plane;
      u.data[k] = u.data[k] + (wu[c] > 0 ? cu[c] / wu[c] : 0.0);
      v.data[k] = v.data[k] + (wv[c] > 0 ? cv[c] / wv[c] : 0.0);
    }
    for (std::size_t k = 0; k < precip.data.size(); ++k) {
      std::size_t c = k % plane;
      double val = precip.data[k] + (wp[c] > 0 ? cp[c] / wp[c] : 0.0);
      precip.data[k] = std::isnan(val) ? val : std::max(val, 0.0);
    }
    station_meta.set("station_measurement_improvement", true);
    station_meta.set("station_measurement_count", static_cast<long long>(o.stations.size()));
  }
  // Step 7: optional physics operators.
  Json physics_meta = Json::object();
  physics_meta.set("physics_operators_enabled", false);
  post_phase.stop();
  if (o.physics && (o.physics->stability || o.physics->mass_consistency)) {
    profile::ScopedPhase physics_phase("spritzmet.wind_operators");
    apply_wind_operators(u, v, o.dx_m, o.dy_m, *o.physics, physics_meta);
    physics_meta.set("physics_operators_enabled", true);
  }
  if (u10m && v10m) {
    u10m = as_surface_3d(*u10m, nt, ny, nx, "u10m");
    v10m = as_surface_3d(*v10m, nt, ny, nx, "v10m");
  }
  if (t2) t2 = as_surface_3d(*t2, nt, ny, nx, "temperature_2m_c");
  if (rh2) rh2 = as_surface_3d(*rh2, nt, ny, nx, "relative_humidity_2m");
  const std::size_t nz = u.shape[1];
  std::optional<std::vector<double>> levels;
  if (const Json* lv = wrf.metadata.find("level_meters"); lv && lv->is_array() && !lv->as_array().empty()) {
    if (lv->as_array().size() != nz)
      throw DataFormatError("level_meters contains " + std::to_string(lv->as_array().size()) + " heights, but downscaled wind has " +
                            std::to_string(nz) + " vertical levels");
    levels = std::vector<double>();
    for (const auto& x : lv->as_array()) levels->push_back(x.as_double());
  }
  std::string level_kind = wrf.metadata.contains("level_meters_kind") ? wrf.metadata.at("level_meters_kind").as_string() : "height_above_ground";
  // Step 8a: log-law profile constraint.
  profile::ScopedPhase vertical_phase("spritzmet.vertical_profile");
  Json profile_meta = Json::object();
  if (!levels) {
    profile_meta.set("vertical_wind_profile_constraint", false);
  } else {
    std::vector<double> agl(nz * plane);
    for (std::size_t k = 0; k < nz; ++k)
      for (std::size_t c = 0; c < plane; ++c)
        agl[k * plane + c] = (level_kind == "height_above_sea_level" && dem) ? (*levels)[k] - (*dem)[c] : (*levels)[k];
    long long constrained = 0;
    for (double a : agl) constrained += a > 0.0;
    if (constrained == 0) {
      profile_meta.set("vertical_wind_profile_constraint", true);
      profile_meta.set("vertical_wind_profile_constrained_cell_count", 0LL);
    } else {
      std::vector<double> factor(nz * plane);
      for (std::size_t k = 0; k < nz; ++k)
        for (std::size_t c = 0; c < plane; ++c) {
          double z0 = clip(roughness[c], MIN_ROUGHNESS_M, 2.0);
          double a = agl[k * plane + c];
          double profile = std::log((std::max(a, WIND_PROFILE_MIN_AGL_M) + z0) / z0);
          double ref = std::log((WIND_PROFILE_REFERENCE_AGL_M + z0) / z0);
          double f = ref > 0.0 ? profile / std::max(ref, 1.0e-9) : 1.0;
          f = clip(f, WIND_PROFILE_MIN_FACTOR, WIND_PROFILE_MAX_FACTOR);
          factor[k * plane + c] = a > 0.0 ? f : std::nan("");
        }
      std::vector<double> ref_u(nt * plane), ref_v(nt * plane);
      if (u10m && v10m) {
        ref_u = u10m->data;
        ref_v = v10m->data;
      } else {
        for (std::size_t c = 0; c < plane; ++c) {
          long first = -1;
          for (std::size_t k = 0; k < nz; ++k)
            if (agl[k * plane + c] > 0.0) {
              first = static_cast<long>(k);
              break;
            }
          for (std::size_t t = 0; t < nt; ++t) {
            ref_u[t * plane + c] = first < 0 ? std::nan("") : u.data[(t * nz + static_cast<std::size_t>(first)) * plane + c];
            ref_v[t * plane + c] = first < 0 ? std::nan("") : v.data[(t * nz + static_cast<std::size_t>(first)) * plane + c];
          }
        }
      }
      for (std::size_t t = 0; t < nt; ++t)
        for (std::size_t k = 0; k < nz; ++k)
          for (std::size_t c = 0; c < plane; ++c) {
            if (!(agl[k * plane + c] > 0.0)) continue;
            std::size_t q = (t * nz + k) * plane + c;
            double cu = ref_u[t * plane + c] * factor[k * plane + c], cv = ref_v[t * plane + c] * factor[k * plane + c];
            u.data[q] = (1.0 - WIND_PROFILE_MODEL_BLEND) * cu + WIND_PROFILE_MODEL_BLEND * u.data[q];
            v.data[q] = (1.0 - WIND_PROFILE_MODEL_BLEND) * cv + WIND_PROFILE_MODEL_BLEND * v.data[q];
          }
      profile_meta.set("vertical_wind_profile_constraint", true);
      profile_meta.set("vertical_wind_profile_method", "neutral_log_law_roughness_blended_with_model_profile");
      profile_meta.set("vertical_wind_profile_reference", u10m && v10m ? "diagnostic_10m_wind" : "first_above_ground_model_level");
      profile_meta.set("vertical_wind_profile_uses_dem_elevation_m", dem.has_value());
      profile_meta.set("vertical_wind_profile_uses_land_cover", lc.has_value());
      profile_meta.set("vertical_wind_profile_model_blend", WIND_PROFILE_MODEL_BLEND);
      profile_meta.set("vertical_wind_profile_min_factor", WIND_PROFILE_MIN_FACTOR);
      profile_meta.set("vertical_wind_profile_max_factor", WIND_PROFILE_MAX_FACTOR);
      profile_meta.set("vertical_wind_profile_constrained_cell_count", constrained);
    }
  }
  // Step 8b: anchor the 10 m reference level to U10M/V10M.
  Json anchor_meta = Json::object();
  {
    std::optional<std::vector<double>> ref_h;
    std::vector<unsigned char> mask;
    std::string domain = "not_applied", assumption = "requires height_above_ground levels, DEM elevation, or water land-cover cells";
    std::optional<std::vector<unsigned char>> water;
    if (lc) {
      water = std::vector<unsigned char>(plane);
      for (std::size_t c = 0; c < plane; ++c) (*water)[c] = WATER_LAND_COVER_CLASSES.count(static_cast<int>(std::nearbyint((*lc)[c]))) > 0;
    }
    bool any_water = water && std::any_of(water->begin(), water->end(), [](unsigned char w) { return w != 0; });
    if (level_kind == "height_above_ground") {
      ref_h = std::vector<double>(plane, DIAGNOSTIC_WIND_10M_REFERENCE_M);
      mask.assign(plane, 1);
      domain = "all_cells_height_above_ground";
      assumption = "U10M/V10M represents 10 m above local ground";
    } else if (dem) {
      ref_h = std::vector<double>(plane);
      for (std::size_t c = 0; c < plane; ++c) (*ref_h)[c] = (*dem)[c] + DIAGNOSTIC_WIND_10M_REFERENCE_M;
      mask.assign(plane, 1);
      if (any_water) {
        bool any_land = std::any_of(water->begin(), water->end(), [](unsigned char w) { return w == 0; });
        for (std::size_t c = 0; c < plane; ++c)
          if ((*water)[c]) (*ref_h)[c] = DIAGNOSTIC_WIND_10M_REFERENCE_M;
        domain = any_land ? "water_10m_asl_land_dem_plus_10m_asl" : "water_land_cover_cells_10m_asl";
        assumption =
            "U10M/V10M represents 10 m above local ground; water land-cover cells use 10 m above mean sea level, land cells use DEM "
            "elevation plus 10 m";
      } else {
        domain = "all_cells_dem_plus_10m_asl";
        assumption = "U10M/V10M represents 10 m above local ground; ASL reference height is DEM elevation plus 10 m";
      }
    } else if (water) {
      ref_h = std::vector<double>(plane, DIAGNOSTIC_WIND_10M_REFERENCE_M);
      mask = *water;
      domain = "water_land_cover_cells_only";
      assumption = "sea_surface_height_approximately_mean_sea_level";
    }
    bool any_mask = std::any_of(mask.begin(), mask.end(), [](unsigned char m) { return m != 0; });
    if (u10m && v10m && levels && ref_h && any_mask) {
      const auto& L = *levels;
      for (std::size_t k = 1; k < L.size(); ++k)
        if (!(L[k] - L[k - 1] > 0.0)) throw DataFormatError("level_meters must be strictly increasing for 10 m diagnostic anchoring");
      std::set<long long> exact_levels;
      long long bracketing = 0, nearest_cells = 0, anchored = 0;
      std::vector<unsigned char> remaining = mask;
      auto U = [&](std::size_t t, std::size_t k, std::size_t c) -> double& { return u.data[(t * nz + k) * plane + c]; };
      auto V = [&](std::size_t t, std::size_t k, std::size_t c) -> double& { return v.data[(t * nz + k) * plane + c]; };
      for (std::size_t k = 0; k < nz; ++k) {
        bool any = false;
        for (std::size_t c = 0; c < plane; ++c)
          if (remaining[c] && std::fabs((*ref_h)[c] - L[k]) <= DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M) {
            any = true;
            for (std::size_t t = 0; t < nt; ++t) {
              U(t, k, c) = u10m->data[t * plane + c];
              V(t, k, c) = v10m->data[t * plane + c];
            }
            ++anchored;
            remaining[c] = 0;
          }
        if (any) exact_levels.insert(static_cast<long long>(k));
      }
      for (std::size_t c = 0; c < plane; ++c) {
        if (!remaining[c]) continue;
        double h = (*ref_h)[c];
        if (!std::isfinite(h)) continue;
        long exact = -1;
        for (std::size_t k = 0; k < nz; ++k)
          if (std::fabs(L[k] - h) <= DIAGNOSTIC_WIND_10M_LEVEL_TOLERANCE_M) {
            exact = static_cast<long>(k);
            break;
          }
        if (exact >= 0) {
          for (std::size_t t = 0; t < nt; ++t) {
            U(t, static_cast<std::size_t>(exact), c) = u10m->data[t * plane + c];
            V(t, static_cast<std::size_t>(exact), c) = v10m->data[t * plane + c];
          }
          exact_levels.insert(exact);
          ++anchored;
          continue;
        }
        if (h <= L.front() || h >= L.back()) {
          std::size_t k = h <= L.front() ? 0 : nz - 1;
          for (std::size_t t = 0; t < nt; ++t) {
            double cu = U(t, k, c), cv = V(t, k, c);
            U(t, k, c) += u10m->data[t * plane + c] - cu;
            V(t, k, c) += v10m->data[t * plane + c] - cv;
          }
          ++nearest_cells;
          ++anchored;
          continue;
        }
        std::size_t upper = static_cast<std::size_t>(std::upper_bound(L.begin(), L.end(), h) - L.begin()), lower = upper - 1;
        double frac = (h - L[lower]) / (L[upper] - L[lower]);
        for (std::size_t t = 0; t < nt; ++t) {
          double cu = U(t, lower, c) + frac * (U(t, upper, c) - U(t, lower, c));
          double cv = V(t, lower, c) + frac * (V(t, upper, c) - V(t, lower, c));
          double du = u10m->data[t * plane + c] - cu, dv = v10m->data[t * plane + c] - cv;
          U(t, lower, c) += du;
          U(t, upper, c) += du;
          V(t, lower, c) += dv;
          V(t, upper, c) += dv;
        }
        ++bracketing;
        ++anchored;
      }
      anchor_meta.set("vertical_level_10m_reference", "U10M/V10M");
      anchor_meta.set("vertical_level_10m_reference_height_m", DIAGNOSTIC_WIND_10M_REFERENCE_M);
      anchor_meta.set("vertical_level_10m_reference_domain", domain);
      anchor_meta.set("vertical_level_10m_reference_cell_count", anchored);
      std::vector<long long> ex(exact_levels.begin(), exact_levels.end());
      anchor_meta.set("vertical_level_10m_reference_exact_level_indexes", Json(Json::Array(ex.begin(), ex.end())));
      anchor_meta.set("vertical_level_10m_reference_bracketing_cell_count", bracketing);
      anchor_meta.set("vertical_level_10m_reference_nearest_level_cell_count", nearest_cells);
      anchor_meta.set("vertical_level_10m_reference_method", "exact_or_bracketing_level_bias_correction");
      anchor_meta.set("vertical_level_10m_reference_assumption", assumption);
    }
  }
  // Step 8c: mask above-sea-level wind levels below the DEM.
  Json below_meta = Json::object();
  if (level_kind != "height_above_sea_level" || !levels || !dem) {
    below_meta.set("below_ground_wind_mask", false);
  } else {
    long long count = 0;
    for (std::size_t k = 0; k < nz; ++k)
      for (std::size_t c = 0; c < plane; ++c)
        if ((*levels)[k] < (*dem)[c]) {
          ++count;
          for (std::size_t t = 0; t < nt; ++t) {
            u.data[(t * nz + k) * plane + c] = std::nan("");
            v.data[(t * nz + k) * plane + c] = std::nan("");
          }
        }
    below_meta.set("below_ground_wind_mask", true);
    if (count == 0) {
      below_meta.set("below_ground_wind_masked_cell_count", 0LL);
    } else {
      below_meta.set("below_ground_wind_mask_level_reference", "height_above_sea_level");
      below_meta.set("below_ground_wind_masked_cell_count", count);
      below_meta.set("below_ground_wind_mask_rule", "mask levels where DEM elevation is greater than z");
    }
  }
  vertical_phase.stop();
  // Metadata in the Python merge order.
  Json meta = Json::object();
  for (const Json* part : {&surface_meta, &optional_meta, &station_meta, &profile_meta, &anchor_meta, &below_meta, &diag10_meta,
                           &thermo_meta, &physics_meta})
    for (const auto& kv : part->as_object()) meta.set(kv.first, kv.second);
  meta.set("wind_dimensions", "time,z,y,x");
  meta.set("precipitation_dimensions", "time,y,x");
  meta.set("spatial_interpolation", "inverse_distance_weighting");
  meta.set("spatial_interpolation_coordinates", "local_projected_meters");
  meta.set("spatial_interpolation_plan_reused", true);
  meta.set("spatial_interpolation_neighbours", static_cast<long long>(std::min<std::size_t>(static_cast<std::size_t>(o.neighbours), src_plane)));
  meta.set("spatial_interpolation_power", o.power);
  if (u10m && v10m) meta.set("diagnostic_10m_wind_dimensions", "time,y,x");
  if (t2) meta.set("temperature_2m_dimensions", "time,y,x");
  if (rh2) {
    meta.set("relative_humidity_2m_dimensions", "time,y,x");
    meta.set("relative_humidity_2m_units", "1");
  }
  meta.set("parallel", par.enabled() ? "mpi-domain" : "serial");
  meta.set("parallel_row_start", 0LL);
  meta.set("parallel_row_stop", static_cast<long long>(ny));
  if (levels) {
    meta.set("level_meters", Json(*levels));
    meta.set("level_meters_kind", level_kind);
    meta.set("level_meters_source", wrf.metadata.contains("level_meters_source") ? wrf.metadata.at("level_meters_source") : Json("spritzwrf"));
    for (const char* key : {"vertical_level_remapping", "vertical_level_extrapolation"})
      if (const Json* val = wrf.metadata.find(key)) meta.set(key, *val);
  }
  for (const auto& kv : o.terrain_input_metadata.as_object()) meta.set(kv.first, kv.second);
  SPRTZ_LOG_INFO("SpritzMet: downscaling complete wind_shape=(%zu, %zu, %zu, %zu) precipitation_shape=(%zu, %zu, %zu)", nt, nz, ny, nx,
                 precip.shape[0], ny, nx);
  met.u = std::move(u);
  met.v = std::move(v);
  met.precipitation_rate = std::move(precip);
  met.u10m = u10m;
  met.v10m = v10m;
  met.temperature_2m_c = t2;
  met.relative_humidity_2m = rh2;
  met.center_lat = o.center_lat;
  met.center_lon = o.center_lon;
  met.dx_m = o.dx_m;
  met.dy_m = o.dy_m;
  met.source = wrf.source_path;
  met.metadata = meta;
  if (const Json* td = wrf.metadata.find("time_datetime")) {
    std::string s = td->as_string();
    if (!s.empty()) met.valid_datetime_utc = s;
  }
  if (const Json* tds = wrf.metadata.find("time_datetimes"); tds && tds->is_array()) {
    met.valid_datetimes_utc = std::vector<std::string>();
    for (const auto& s : tds->as_array()) met.valid_datetimes_utc->push_back(s.as_string());
  }
  par.barrier();
  return met;
}

// ================================================================ writer
namespace {
Json attribute_value(const Json& value) {
  if (value.is_bool()) return Json(value.as_bool() ? "true" : "false");
  if (value.is_int() || value.type() == Json::Type::Double || value.is_string()) return value;
  if (value.is_array()) {
    bool all_int = std::all_of(value.as_array().begin(), value.as_array().end(), [](const Json& j) { return j.is_int(); });
    if (all_int) {
      std::vector<long long> ints;
      for (const auto& j : value.as_array()) ints.push_back(j.as_int());
      return Json(py_int_list_repr(ints));
    }
    std::vector<double> d;
    bool numeric = true;
    for (const auto& j : value.as_array()) {
      if (!j.is_number()) numeric = false;
      else d.push_back(j.as_double());
    }
    if (numeric) return Json(py_list_repr(d));
    std::string s = "[";
    for (std::size_t i = 0; i < value.as_array().size(); ++i) s += (i ? ", '" : "'") + value.as_array()[i].as_string() + "'";
    return Json(s + "]");
  }
  if (value.is_null()) return Json("None");
  return Json(value.as_string());
}

// Element-wise diagnostics: every element is independent, so the OpenMP
// split does not change any value.
std::vector<double> wind_speed(const Field& u, const Field& v) {
  std::vector<double> s(u.data.size());
  const long long n = static_cast<long long>(s.size());
#pragma omp parallel for schedule(static)
  for (long long i = 0; i < n; ++i) s[static_cast<std::size_t>(i)] = std::hypot(u.data[static_cast<std::size_t>(i)], v.data[static_cast<std::size_t>(i)]);
  return s;
}
std::vector<double> wind_dir(const Field& u, const Field& v) {
  std::vector<double> s(u.data.size());
  const long long n = static_cast<long long>(s.size());
#pragma omp parallel for schedule(static)
  for (long long i = 0; i < n; ++i)
    s[static_cast<std::size_t>(i)] = num::wind_from_direction(u.data[static_cast<std::size_t>(i)], v.data[static_cast<std::size_t>(i)]);
  return s;
}

Json to_payload(const LocalMeteorology& met) {
  auto td = met.valid_datetime_utc ? iso_utc(*met.valid_datetime_utc) : std::nullopt;
  std::vector<std::string> tds;
  if (met.valid_datetimes_utc)
    for (const auto& s : *met.valid_datetimes_utc)
      if (auto p = iso_utc(s)) tds.push_back(*p);
  if (tds.empty() && td) tds.push_back(*td);
  auto field2 = [&](const std::vector<double>& d) {
    Field f;
    f.shape = {met.ny, met.nx};
    f.data = d;
    return f.to_json();
  };
  Json p = Json::object();
  p.set("component", "spritzmet.local_meteorology");
  p.set("center_lat", met.center_lat);
  p.set("center_lon", met.center_lon);
  p.set("x", field2(met.x));
  p.set("y", field2(met.y));
  p.set("latitude", field2(met.latitude));
  p.set("longitude", field2(met.longitude));
  if (auto z = met.z_levels_m()) p.set("z", Json(*z));
  else {
    Json zz = Json::array();
    for (std::size_t k = 0; k < met.u.shape[1]; ++k) zz.push_back(Json(static_cast<long long>(k)));
    p.set("z", zz);
  }
  p.set("u", met.u.to_json());
  p.set("v", met.v.to_json());
  Field ws = met.u, wd = met.u;
  ws.data = wind_speed(met.u, met.v);
  wd.data = wind_dir(met.u, met.v);
  p.set("wind_speed", ws.to_json());
  p.set("wind_from_direction", wd.to_json());
  p.set("precipitation_rate", met.precipitation_rate.to_json());
  p.set("dx_m", met.dx_m);
  p.set("dy_m", met.dy_m);
  p.set("source", met.source);
  if (!tds.empty()) {
    Json t = Json::array();
    for (std::size_t i = 0; i < tds.size(); ++i) t.push_back(Json(static_cast<long long>(i)));
    p.set("time", t);
    p.set("time_units", cf_time_units(tds[0]).value_or(""));
    p.set("time_datetime", Json(tds));
  }
  Json md = Json::object();
  md.set("spritzwrf_to_spritzmet", true);
  md.set("downscaling", "inverse-distance weighting on WRF latitude/longitude nodes");
  md.set("schema_version", "1.2");
  for (const auto& kv : met.metadata.as_object()) md.set(kv.first, kv.second);
  if (td) md.set("valid_datetime_utc", *td);
  if (!tds.empty()) md.set("valid_datetimes_utc", Json(tds));
  p.set("metadata", md);
  if (met.u10m && met.v10m) {
    p.set("U10M", met.u10m->to_json());
    p.set("V10M", met.v10m->to_json());
    Field a = *met.u10m, b = *met.u10m;
    a.data = wind_speed(*met.u10m, *met.v10m);
    b.data = wind_dir(*met.u10m, *met.v10m);
    p.set("wind_speed_10m", a.to_json());
    p.set("wind_from_direction_10m", b.to_json());
  }
  if (met.temperature_2m_c) p.set("temperature_2m_c", met.temperature_2m_c->to_json());
  if (met.relative_humidity_2m) p.set("relative_humidity_2m", met.relative_humidity_2m->to_json());
  return p;
}
}  // namespace

namespace {
// Variables of the SpritzMet NetCDF-CF product (Python _local_meteorology_variables).
// Items either own derived values or refer to the LocalMeteorology arrays,
// which outlive the write; large fields are therefore never copied.
struct MetItem {
  std::string name;
  mutable std::vector<double> owned;
  std::vector<std::string> dims;
  std::string units, long_name;
  const std::vector<double>* ref = nullptr;
  // Derived fields (wind speed and direction, clipped humidity) are computed
  // on first use only: when their map chunks arrive already encoded from the
  // MPI ranks, rank 0 never needs their values.  Not thread-safe: call
  // values() once before sharing an item with an OpenMP team.
  std::function<std::vector<double>()> derive;
  mutable bool derived = false;
  const std::vector<double>& values() const {
    if (ref) return *ref;
    if (derive && !derived) {
      owned = derive();
      derived = true;
    }
    return owned;
  }
};

std::vector<MetItem> meteorology_items(const LocalMeteorology& met) {
  const std::size_t ny = met.ny, nx = met.nx;
  std::vector<double> xs(met.x.begin(), met.x.begin() + static_cast<long>(nx)), ys(ny);
  for (std::size_t j = 0; j < ny; ++j) ys[j] = met.y[j * nx];
  std::vector<MetItem> items = {
      {"x", xs, {"x"}, "m", "local projection x coordinate"},
      {"y", ys, {"y"}, "m", "local projection y coordinate"},
      {"latitude", {}, {"y", "x"}, "degrees_north", "latitude", &met.latitude},
      {"longitude", {}, {"y", "x"}, "degrees_east", "longitude", &met.longitude},
      {"eastward_wind", {}, {"time", "z", "y", "x"}, "m s-1", "eastward wind", &met.u.data},
      {"northward_wind", {}, {"time", "z", "y", "x"}, "m s-1", "northward wind", &met.v.data},
      {"precipitation_rate", {}, {"time", "y", "x"}, "mm h-1", "precipitation rate", &met.precipitation_rate.data},
      {"wind_speed", {}, {"time", "z", "y", "x"}, "m s-1", "wind speed", nullptr, [&met] { return wind_speed(met.u, met.v); }},
      {"wind_from_direction", {}, {"time", "z", "y", "x"}, "degree", "wind direction from which blowing", nullptr,
       [&met] { return wind_dir(met.u, met.v); }},
  };
  if (met.u10m && met.v10m) {
    items.push_back({"U10M", {}, {"time", "y", "x"}, "m s-1", "diagnostic 10 m eastward wind", &met.u10m->data});
    items.push_back({"V10M", {}, {"time", "y", "x"}, "m s-1", "diagnostic 10 m northward wind", &met.v10m->data});
    items.push_back({"wind_speed_10m", {}, {"time", "y", "x"}, "m s-1", "diagnostic 10 m wind speed", nullptr,
                     [&met] { return wind_speed(*met.u10m, *met.v10m); }});
    items.push_back({"wind_from_direction_10m", {}, {"time", "y", "x"}, "degree", "diagnostic 10 m wind direction from which blowing",
                     nullptr, [&met] { return wind_dir(*met.u10m, *met.v10m); }});
  }
  if (met.temperature_2m_c)
    items.push_back({"temperature_2m_c", {}, {"time", "y", "x"}, "degree_Celsius", "2 m air temperature", &met.temperature_2m_c->data});
  if (met.relative_humidity_2m) {
    items.push_back({"relative_humidity_2m", {}, {"time", "y", "x"}, "1", "2 m relative humidity rate", nullptr, [&met] {
                       std::vector<double> rh = met.relative_humidity_2m->data;
                       for (auto& x : rh) x = clip(x, 0.0, 1.0);
                       return rh;
                     }});
  }
  return items;
}

// Write one item; time-dimensioned items use explicit slab counts because
// ``time`` is unlimited (nc_put_var would write zero records).
void put_item(NcFile& f, int var, const MetItem& it, std::size_t start, std::size_t nt, std::size_t nz, std::size_t ny, std::size_t nx) {
  if (it.dims.front() != "time") {
    f.put_double(var, it.values());
    return;
  }
  std::vector<std::size_t> st(it.dims.size(), 0), count;
  st[0] = start;
  for (const auto& d : it.dims) count.push_back(d == "time" ? nt : d == "z" ? nz : d == "y" ? ny : nx);
  f.put_double_slab(var, st, count, it.values().data());
}
}  // namespace

// Largest (y, x) map stored as one HDF5 chunk (Python MAX_MAP_CHUNK_BYTES).
constexpr std::size_t kMaxMapChunkBytes = 256ULL * 1024ULL * 1024ULL;

// True when ``it`` is stored with one chunk per (y, x) map (Python map_chunks).
bool map_chunked_item(const MetItem& it, std::size_t ny, std::size_t nx) {
  const std::size_t nd = it.dims.size();
  return nd >= 3 && it.dims[nd - 2] == "y" && it.dims[nd - 1] == "x" && ny * nx * 8 <= kMaxMapChunkBytes;
}

bool product_maps_chunked(std::size_t ny, std::size_t nx) { return ny * nx * 8 <= kMaxMapChunkBytes; }

// Raw values of a time-dependent item, which shape-only MPI frames lack.
const std::vector<double>& raw_values(const MetItem& it, std::size_t expected) {
  const std::vector<double>& v = it.values();
  if (v.size() != expected)
    throw DataFormatError("SpritzMet: raw values of " + it.name +
                          " are not on rank 0 (its MPI-encoded chunks could not be stored); rerun with --decomposition rows");
  return v;
}

// Filter pipeline of the product variables (NcFile::def_var: shuffle + deflate).
bool product_shuffle(int deflate_level) { return deflate_level > 0; }
int product_level(int deflate_level) { return deflate_level > 0 ? deflate_level : -1; }

// Store the time-dependent mapped items with parallel (or pre-encoded) chunk
// writes on a closed file; returns how many items were written.
std::size_t write_mapped_items(const std::string& path, const std::vector<const MetItem*>& deferred, std::size_t start, std::size_t nt,
                               std::size_t nz, std::size_t map_values, int deflate_level, const EncodedMaps* encoded) {
  std::size_t done = 0;
  auto w = h5direct::MapWriter::open(path);
  if (!w) return 0;
  for (; done < deferred.size(); ++done) {
    const MetItem& it = *deferred[done];
    const std::size_t per_frame = it.dims.size() == 4 ? nz : 1, maps = nt * per_frame;
    bool ok = false;
    if (encoded) {
      auto e = encoded->find(it.name);
      if (e != encoded->end() && e->second.size() == maps)
        ok = w->write_encoded(it.name, start * per_frame, e->second, start + nt, product_shuffle(deflate_level), product_level(deflate_level));
    }
    if (!ok) ok = w->write_maps(it.name, start * per_frame, maps, raw_values(it, maps * map_values).data(), start + nt);
    if (!ok) break;
  }
  if (!w->close()) return 0;
  return done;
}

EncodedMaps encode_product_maps(const LocalMeteorology& met, int deflate_level) {
  EncodedMaps out;
  if (!h5direct::available() || met.u.shape.empty()) return out;
  const std::size_t nt = met.u.shape[0], nz = met.u.shape[1], ny = met.ny, nx = met.nx;
  // Step 1: the (item, map) work list of the time-dependent mapped items.
  std::vector<MetItem> items = meteorology_items(met);
  std::vector<std::pair<const MetItem*, std::size_t>> work;
  for (const auto& it : items) {
    if (it.dims.front() != "time" || !map_chunked_item(it, ny, nx)) continue;
    const std::size_t maps = nt * (it.dims.size() == 4 ? nz : 1);
    it.values();  // derive lazily computed fields before the parallel loop
    out[it.name].resize(maps);
    for (std::size_t m = 0; m < maps; ++m) work.emplace_back(&it, m);
  }
  // Step 2: encode every map exactly as the HDF5 shuffle + deflate filters.
  const std::size_t map_bytes = ny * nx * sizeof(double);
  const bool shuffle = product_shuffle(deflate_level);
  const int level = product_level(deflate_level);
  std::vector<std::vector<unsigned char>> encoded(work.size());
  const long long n_work = static_cast<long long>(work.size());
#pragma omp parallel for schedule(dynamic, 1)
  for (long long j = 0; j < n_work; ++j) {
    const auto& [it, m] = work[static_cast<std::size_t>(j)];
    const auto* raw = reinterpret_cast<const unsigned char*>(it->values().data() + m * ny * nx);
    encoded[static_cast<std::size_t>(j)] = h5direct::encode_chunk(raw, map_bytes, sizeof(double), shuffle, level);
  }
  for (std::size_t j = 0; j < work.size(); ++j) out[work[j].first->name][work[j].second] = std::move(encoded[j]);
  return out;
}

std::string pack_encoded_maps(const EncodedMaps& maps) {
  std::string s;
  auto put = [&s](std::uint64_t v) { s.append(reinterpret_cast<const char*>(&v), sizeof(v)); };
  put(maps.size());
  for (const auto& [name, chunks] : maps) {
    put(name.size());
    s += name;
    put(chunks.size());
    for (const auto& c : chunks) {
      put(c.size());
      s.append(reinterpret_cast<const char*>(c.data()), c.size());
    }
  }
  return s;
}

EncodedMaps unpack_encoded_maps(const std::string& s) {
  EncodedMaps out;
  std::size_t at = 0;
  auto get = [&]() {
    std::uint64_t v = 0;
    if (at + sizeof(v) > s.size()) throw DataFormatError("truncated encoded map payload");
    std::memcpy(&v, s.data() + at, sizeof(v));
    at += sizeof(v);
    return static_cast<std::size_t>(v);
  };
  const std::size_t n = get();
  for (std::size_t i = 0; i < n; ++i) {
    const std::size_t len = get();
    std::string name = s.substr(at, len);
    at += len;
    auto& chunks = out[name];
    chunks.resize(get());
    for (auto& c : chunks) {
      const std::size_t bytes = get();
      if (at + bytes > s.size()) throw DataFormatError("truncated encoded map payload");
      c.assign(s.begin() + static_cast<long>(at), s.begin() + static_cast<long>(at + bytes));
      at += bytes;
    }
  }
  return out;
}

std::string write_local_meteorology(const std::string& path, const LocalMeteorology& met, bool prefer_netcdf, int deflate_level,
                                    const EncodedMaps* encoded) {
  if (deflate_level < 0 || deflate_level > 9)
    throw ConfigurationError("netcdf deflate level must be an integer in 0..9 (0 disables compression)");
  fs::path out(path);
  if (out.has_parent_path()) fs::create_directories(out.parent_path());
  if (!(prefer_netcdf && netcdf_available())) {
    SPRTZ_LOG_INFO("SpritzMet: writing JSON local meteorology path=%s", path.c_str());
    write_json_file(path, to_payload(met));
    return "json";
  }
  const std::size_t nt = met.u.shape[0], nz = met.u.shape[1], ny = met.ny, nx = met.nx;
  SPRTZ_LOG_INFO("SpritzMet: writing NetCDF-CF local meteorology path=%s wind_shape=(%zu, %zu, %zu, %zu)", path.c_str(), nt, nz, ny, nx);
  // Shape-only fields (maps already encoded on the MPI ranks) carry no data.
  const bool shape_only = encoded && met.u.data.empty();
  if (!shape_only && met.precipitation_rate.data.size() != nt * ny * nx)
    throw DataFormatError("precipitation_rate shape must match wind time/y/x");
  // Write to a temporary file and rename so readers never see a partial frame set.
  std::string tmp = path + ".tmp";
  std::vector<MetItem> items;
  std::vector<const MetItem*> deferred;
  {
    NcFile f = NcFile::create(tmp);
    // Unlimited time so checkpoints can append frames (append_local_meteorology).
    f.def_dim("time", NcFile::kUnlimited);
    f.def_dim("z", nz);
    f.def_dim("y", ny);
    f.def_dim("x", nx);
    f.att_text(-1, "Conventions", "CF-1.8");
    f.att_text(-1, "title", "Spritz SpritzMet high-resolution meteorology field");
    f.att_text(-1, "history", "Created by SpritzWRF -> SpritzMet use case pipeline");
    f.att_text(-1, "source", met.source);
    f.att_double(-1, "center_latitude", met.center_lat);
    f.att_double(-1, "center_longitude", met.center_lon);
    for (const auto& kv : met.metadata.as_object()) {
      Json v = attribute_value(kv.second);
      std::string name = "spritzmet_" + kv.first;
      if (v.is_int()) f.att_int64(-1, name, v.as_int());
      else if (v.type() == Json::Type::Double) f.att_double(-1, name, v.as_double());
      else f.att_text(-1, name, v.as_string());
    }
    std::vector<std::string> tds;
    if (met.valid_datetimes_utc)
      for (const auto& s : *met.valid_datetimes_utc)
        if (auto p = iso_utc(s)) tds.push_back(*p);
    if (tds.empty() && met.valid_datetime_utc) {
      std::string parsed = iso_utc(*met.valid_datetime_utc).value_or(*met.valid_datetime_utc);
      f.att_text(-1, "valid_datetime_utc", parsed);
      tds.push_back(parsed);
    }
    write_cf_time_coordinate(f, nt, tds);
    int z = f.def_var("z", nct::DOUBLE, {"z"});
    auto levels = met.z_levels_m();
    if (!levels) {
      f.att_text(z, "long_name", "vertical level index");
      f.att_text(z, "units", "1");
      std::vector<double> idx(nz);
      for (std::size_t k = 0; k < nz; ++k) idx[k] = static_cast<double>(k);
      f.put_double(z, idx);
    } else {
      std::string kind = met.metadata.contains("level_meters_kind") ? met.metadata.at("level_meters_kind").as_string() : "height_above_ground";
      bool asl = kind == "height_above_sea_level";
      f.att_text(z, "standard_name", asl ? "altitude" : "height");
      f.att_text(z, "long_name", asl ? "height above mean sea level" : "height above local ground");
      f.att_text(z, "units", "m");
      f.put_double(z, *levels);
    }
    f.att_text(z, "axis", "Z");
    f.att_text(z, "positive", "up");
    items = meteorology_items(met);
    // Map-chunked time series are written after NetCDF-C has closed the file,
    // with their chunks compressed in parallel (h5direct); NetCDF-C writes
    // everything else, and every deferred item when HDF5 is unavailable.
    const bool direct = h5direct::available();
    for (const auto& it : items) {
      int var = f.def_var(it.name, nct::DOUBLE, it.dims, deflate_level > 0, std::max(deflate_level, 1));
      // One chunk per (y, x) map, as Python map_chunks.
      const std::size_t nd = it.dims.size();
      bool map_chunked = false;
      if (map_chunked_item(it, ny, nx)) {
        std::vector<std::size_t> chunks(nd, 1);
        chunks[nd - 2] = std::max<std::size_t>(ny, 1);
        chunks[nd - 1] = std::max<std::size_t>(nx, 1);
        f.def_chunking(var, chunks);
        map_chunked = true;
      }
      f.att_text(var, "long_name", it.long_name);
      if (it.name == "x") annotate_local_x(f, var, it.long_name);
      else if (it.name == "y") annotate_local_y(f, var, it.long_name);
      else if (it.name == "latitude") annotate_latitude(f, var);
      else if (it.name == "longitude") annotate_longitude(f, var);
      else {
        f.att_text(var, "units", it.units);
        f.att_text(var, "coordinates", spatiotemporal_coordinates(it.dims));
      }
      if (direct && map_chunked && it.dims.front() == "time") deferred.push_back(&it);
      else put_item(f, var, it, 0, nt, nz, ny, nx);
    }
    f.close();
  }
  if (!deferred.empty()) {
    profile::ScopedPhase direct_phase("spritzmet.write_chunks");
    const std::size_t done = write_mapped_items(tmp, deferred, 0, nt, nz, ny * nx, deflate_level, encoded);
    if (done < deferred.size()) {
      // HDF5 refused a dataset: NetCDF-C writes the remaining items.
      SPRTZ_LOG_WARN("SpritzMet: parallel chunk compression unavailable for %s; writing with NetCDF-C",
                     deferred[done]->name.c_str());
      NcFile f = NcFile::open_write(tmp);
      for (std::size_t k = done; k < deferred.size(); ++k) {
        const std::size_t maps = nt * (deferred[k]->dims.size() == 4 ? nz : 1);
        raw_values(*deferred[k], maps * ny * nx);
        put_item(f, f.var_id(deferred[k]->name), *deferred[k], 0, nt, nz, ny, nx);
      }
      f.close();
    }
  }
  fs::rename(tmp, path);
  return "NetCDF-CF";
}

bool append_local_meteorology(const std::string& path, const LocalMeteorology& met, std::size_t start, const std::string& source,
                              int deflate_level, const EncodedMaps* encoded) {
  if (!netcdf_available() || !fs::exists(path)) return false;
  const std::size_t nt = met.u.shape[0], nz = met.u.shape[1], ny = met.ny, nx = met.nx;
  std::vector<MetItem> items = meteorology_items(met);
  items.erase(std::remove_if(items.begin(), items.end(), [](const MetItem& it) { return it.dims.front() != "time"; }), items.end());
  std::vector<DateTime> datetimes;
  bool all_parsed = true;
  if (met.valid_datetimes_utc)
    for (const auto& s : *met.valid_datetimes_utc) {
      auto iso = iso_utc(s);
      auto dt = iso ? parse_utc_datetime(*iso) : std::nullopt;
      if (dt) datetimes.push_back(*dt);
      else all_parsed = false;
    }
  NcFile f = NcFile::open_write(path);
  // Step 1: validate before modifying (same rules as Python).
  if (!f.has_dim("time") || !f.dim_unlimited("time") || f.dim_len("time") != start) return false;
  if (f.dim_len("z") != nz || f.dim_len("y") != ny || f.dim_len("x") != nx) return false;
  std::vector<std::string> file_fields, wanted;
  for (const auto& name : f.var_names()) {
    auto dims = f.var_dims(name);
    if (!dims.empty() && dims.front() == "time" && name != "time" && name != "time_datetime") file_fields.push_back(name);
  }
  for (const auto& it : items) wanted.push_back(it.name);
  std::sort(file_fields.begin(), file_fields.end());
  std::sort(wanted.begin(), wanted.end());
  if (file_fields != wanted || f.has_att("", "valid_datetime_utc")) return false;
  const bool has_datetimes = f.has_var("time_datetime");
  const bool tail_has = met.valid_datetimes_utc && !met.valid_datetimes_utc->empty();
  if (has_datetimes != tail_has || (tail_has && (!all_parsed || datetimes.size() != nt))) return false;
  // Step 2: time coordinate relative to the first stored datetime.
  const int t = f.var_id("time");
  std::vector<double> values;
  if (has_datetimes) {
    auto first = f.get_strings("time_datetime");
    auto base = first.empty() ? std::nullopt : parse_utc_datetime(first.front());
    if (!base) return false;
    std::vector<std::string> iso;
    for (const auto& d : datetimes) {
      values.push_back(static_cast<double>(d.utc_seconds() - base->utc_seconds()) + (d.microsecond - base->microsecond) * 1e-6);
      iso.push_back(d.iso_utc());
    }
    f.put_double_slab(t, {start}, {nt}, values.data());
    f.put_strings_slab(f.var_id("time_datetime"), start, iso);
  } else {
    for (std::size_t i = 0; i < nt; ++i) values.push_back(static_cast<double>(start + i));
    f.put_double_slab(t, {start}, {nt}, values.data());
  }
  // Step 3: data slabs and the cumulative source attribute.  Mapped items
  // are stored after NetCDF-C closes the file, with their chunks encoded in
  // parallel (or on the MPI ranks that computed the frames).
  std::vector<const MetItem*> deferred;
  const bool direct = h5direct::available();
  for (const auto& it : items) {
    if (direct && map_chunked_item(it, ny, nx)) deferred.push_back(&it);
    else put_item(f, f.var_id(it.name), it, start, nt, nz, ny, nx);
  }
  f.att_text(-1, "source", source);
  f.close();
  if (!deferred.empty()) {
    profile::ScopedPhase direct_phase("spritzmet.append_chunks");
    const std::size_t done = write_mapped_items(path, deferred, start, nt, nz, ny * nx, deflate_level, encoded);
    if (done < deferred.size()) {
      SPRTZ_LOG_WARN("SpritzMet: parallel chunk compression unavailable for %s; appending with NetCDF-C", deferred[done]->name.c_str());
      NcFile g = NcFile::open_write(path);
      for (std::size_t k = done; k < deferred.size(); ++k) {
        const std::size_t maps = nt * (deferred[k]->dims.size() == 4 ? nz : 1);
        raw_values(*deferred[k], maps * ny * nx);
        put_item(g, g.var_id(deferred[k]->name), *deferred[k], start, nt, nz, ny, nx);
      }
      g.close();
    }
  }
  SPRTZ_LOG_INFO("SpritzMet: appended %zu time frame(s) to %s (now %zu)", nt, path.c_str(), start + nt);
  return true;
}

}  // namespace sprtzpp::spritzmet
