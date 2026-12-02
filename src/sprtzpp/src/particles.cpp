// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Lagrangian particle screening model equivalent to
// ``sprtz.models.particles``.  Random draws use the bit-compatible NumPy
// ``default_rng`` stream with the same per-source seeds and the same draw
// order, so particle clouds match the Python suite.  Sources are split across
// MPI ranks (as in Python); per-particle advection is threaded with OpenMP.
//
// RNG modes (``run.particle_rng_mode``):
//  * ``numpy`` (default): one sequential ``default_rng(seed_i)`` stream per
//    source and output time; drawing it is serial.
//  * ``parallel``: opt-in. Particles are cut into fixed blocks of
//    ``run.particle_rng_block_size`` (default 4096) and block b draws from
//    ``default_rng(SeedSequence(seed_i, spawn_key=(b,)))``.  The blocks do
//    not depend on the thread count, so each block is drawn and advected by
//    one thread and results are identical for any team size and to Python.
#include "sprtzpp/particles.hpp"
#include "sprtzpp/profile.hpp"

#include <algorithm>
#include <cmath>
#include <memory>
#include <optional>
#include <set>

#include "sprtzpp/log.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/physics.hpp"
#include "sprtzpp/rng.hpp"

namespace sprtzpp::particles {

using spritz::TerrainFields;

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

std::string run_text(const SuiteConfig& c, std::initializer_list<const char*> names, const std::string& fallback) {
  const Json* v = c.run_value(names);
  return v ? lower(strip(v->as_string())) : fallback;
}

// _apply_vertical_boundary for a ground at 0 m.
void vertical_boundary(double& z, double& mass, double ground, double top_m, bool absorb, bool open_top) {
  double top = std::max(top_m, ground + 1.0);
  bool below = z < ground;
  if (absorb) {
    if (below) {
      mass = 0.0;
      z = ground;
    }
  } else if (below) {
    z = 2.0 * ground - z;
  }
  bool above = z > top;
  if (open_top) {
    if (above) {
      mass = 0.0;
      z = top;
    }
  } else {
    if (above) z = 2.0 * top - z;
    z = std::min(std::max(z, ground), top);
  }
}

// np.histogram2d bin lookup: searchsorted(edges, v, side="right") - 1 with the
// rightmost edge included in the last bin; -1 when outside.
// True when ``id`` is the identifier spritz::grid_receptors gives a field
// cell: "G<iy>_<ix>" for one level, "G<iz>_<iy>_<ix>" otherwise (decimal,
// no sign or leading zeros, indices inside the grid).
bool is_grid_receptor_id(const std::string& id, std::size_t nz, std::size_t ny, std::size_t nx) {
  if (id.size() < 2 || id[0] != 'G') return false;
  std::vector<std::size_t> parts;
  std::size_t pos = 1;
  while (true) {
    std::size_t end = id.find('_', pos);
    std::string part = id.substr(pos, end == std::string::npos ? std::string::npos : end - pos);
    if (part.empty() || part.size() > 18 || (part.size() > 1 && part[0] == '0')) return false;
    for (char ch : part)
      if (ch < '0' || ch > '9') return false;
    parts.push_back(static_cast<std::size_t>(std::stoull(part)));
    if (end == std::string::npos) break;
    pos = end + 1;
  }
  if (nz == 1) return parts.size() == 2 && parts[0] < ny && parts[1] < nx;
  return parts.size() == 3 && parts[0] < nz && parts[1] < ny && parts[2] < nx;
}

// Fixed particle block of the "parallel" RNG mode (one spawned stream per block).
constexpr long long DEFAULT_PARTICLE_RNG_BLOCK = 4096;

long bin_index(const std::vector<double>& edges, double v) {
  const std::size_t n = edges.size();
  if (!(v >= edges.front() && v <= edges.back())) return -1;
  if (v == edges.back()) return static_cast<long>(n) - 2;
  return static_cast<long>(std::upper_bound(edges.begin(), edges.end(), v) - edges.begin()) - 1;
}
}  // namespace

std::vector<ConcRow> run(const SuiteConfig& config, const std::string& meteo_path, const std::string& output,
                         const std::string& output_format, const RunOptions& options) {
  profile::ScopedPhase setup_phase("particles.setup");
  auto& par = Parallel::instance();
  config.validate();
  TerrainFields terrain = spritz::terrain_fields_for_grid(options.terrain_input, config);
  Meteo meteo = read_meteorology(meteo_path);
  std::string fmt = infer_format(output, output_format);
  std::string mode = spritz::concentration_output_mode(config);
  // Dense fields are accumulated on every rank (each rank owns a subset of
  // sources) and summed on rank 0, which alone opens the writer; MPI runs thus
  // keep the serial product layout (as simulate_particles in Python).
  const bool dense = fmt == "netcdf" && (mode == "grid" || mode == "both");

  // ------------------------------------------------------------- settings
  long long n_particles = options.n_particles ? *options.n_particles : config.run_value({"particles"}) ? config.run_value({"particles"})->as_int() : 2000;
  if (n_particles <= 0) throw DataFormatError("n_particles must be positive");
  long long base_seed;
  if (options.seed) base_seed = *options.seed;
  else if (const Json* s = config.run.find("particle_random_seed")) base_seed = s->as_int();
  else if (const Json* s2 = config.run_value({"seed"})) base_seed = s2->as_int();
  else base_seed = 42;
  double duration = config.run_double({"particle_duration_s"}, 3600.0);
  const Json* steps_v = config.run_value({"particle_advection_steps"});
  long long advection_steps = std::max<long long>(1, steps_v ? steps_v->as_int() : 8);
  double sigma_h = config.run.contains("particle_sigma_h") ? config.run.at("particle_sigma_h").as_double() : 250.0;
  double sigma_z = config.run.contains("particle_sigma_z") ? config.run.at("particle_sigma_z").as_double() : 80.0;
  if (run_text(config, {"particle_diffusion_model"}, "constant") != "constant")
    throw DataFormatError("run.particle_diffusion_model currently supports constant");
  double legacy_k = sigma_h * sigma_h / std::max(2.0 * duration, 1.0);
  double kx = std::max(config.run_double({"particle_kx_m2_s", "particle_k_m2_s"}, legacy_k), 0.0);
  double ky = std::max(config.run_double({"particle_ky_m2_s", "particle_k_m2_s"}, legacy_k), 0.0);
  double kz = std::max(config.run_double({"particle_kz_m2_s"}, 1.0), 0.0);
  std::string ground_policy = run_text(config, {"particle_vertical_boundary"}, "reflect");
  std::string top_policy = run_text(config, {"particle_top_boundary"}, "reflect");
  if (ground_policy != "reflect" && ground_policy != "absorb_deposit")
    throw DataFormatError("run.particle_vertical_boundary must be reflect or absorb_deposit");
  if (top_policy != "reflect" && top_policy != "open") throw DataFormatError("run.particle_top_boundary must be reflect or open");
  const bool absorb = ground_policy == "absorb_deposit", open_top = top_policy == "open";
  double top_m = config.run_double({"particle_top_m", "model_top_m"}, 1000.0);
  double receptor_radius = config.run.contains("particle_receptor_radius") ? config.run.at("particle_receptor_radius").as_double() : 400.0;
  double washout = spritz::precipitation_washout_rate(config, meteo);
  double ambient = num::nanmean(meteo.temperature.data);
  bool downwash = spritz::py_bool(config.run.find("stack_tip_downwash"), true);
  const std::string rng_mode = run_text(config, {"particle_rng_mode"}, "numpy");
  if (rng_mode != "numpy" && rng_mode != "parallel") throw DataFormatError("run.particle_rng_mode must be numpy or parallel");
  const bool parallel_rng = rng_mode == "parallel";
  const Json* block_v = config.run_value({"particle_rng_block_size"});
  const long long rng_block = block_v ? block_v->as_int() : DEFAULT_PARTICLE_RNG_BLOCK;
  if (rng_block <= 0) throw DataFormatError("run.particle_rng_block_size must be positive");
  SPRTZ_LOG_INFO("Spritz particles: rng_mode=%s%s", rng_mode.c_str(),
                 parallel_rng ? (" block_size=" + std::to_string(rng_block)).c_str() : "");

  auto levels = spritz::field_z_levels(config);
  auto gx = config.grid.x(), gy = config.grid.y();
  const std::size_t nx = gx.size(), ny = gy.size(), nz = levels.size();
  const bool has_field = mode == "grid" || mode == "both";
  std::vector<Receptor> receptors, point_receptors;
  std::vector<char> is_field;  // per entry of ``receptors``
  if (dense) {
    // Dense fields never need per-cell receptor objects: the point
    // receptors are the configured receptors that are not grid-cell ids
    // (model_receptors returns only grid cells in "grid" mode).
    if (mode == "both")
      for (const auto& r : config.receptors)
        if (!is_grid_receptor_id(r.id, nz, ny, nx)) point_receptors.push_back(r);
    receptors = point_receptors;
    is_field.assign(receptors.size(), 0);
  } else {
    receptors = spritz::model_receptors(config);
    std::set<std::string> field_ids;
    if (has_field)
      for (const auto& r : spritz::grid_receptors(config, &levels)) field_ids.insert(r.id);
    for (const auto& r : receptors) {
      is_field.push_back(field_ids.count(r.id) > 0);
      if (!is_field.back()) point_receptors.push_back(r);
    }
  }
  std::map<std::string, std::size_t> receptor_index;
  for (std::size_t i = 0; i < receptors.size(); ++i) receptor_index[receptors[i].id] = i;

  std::vector<double> terrain_m = terrain.terrain_m ? *terrain.terrain_m : std::vector<double>(ny * nx, 0.0);
  spritz::WindSampler wind(meteo, config.grid.dx, config.grid.dy);
  std::vector<double> x_edges = {gx[0] - 0.5 * config.grid.dx}, y_edges = {gy[0] - 0.5 * config.grid.dy};
  for (std::size_t i = 0; i + 1 < nx; ++i) x_edges.push_back(0.5 * (gx[i] + gx[i + 1]));
  for (std::size_t j = 0; j + 1 < ny; ++j) y_edges.push_back(0.5 * (gy[j] + gy[j + 1]));
  x_edges.push_back(gx[nx - 1] + 0.5 * config.grid.dx);
  y_edges.push_back(gy[ny - 1] + 0.5 * config.grid.dy);
  double total_emission = 0.0;
  for (const auto& s : config.sources) total_emission += s.emission_rate;
  if (total_emission == 0.0) total_emission = 1.0;
  // MPI work split.  NumPy streams: each rank owns whole sources and the
  // rank partials are summed on rank 0.  Parallel streams: blocks draw from
  // their own spawned streams, so each rank advects a contiguous range of the
  // blocks of every source; the tally is then distributed so that every sum
  // keeps the serial particle order (bit-identical for any number of ranks).
  const bool block_split = parallel_rng && par.size() > 1;
  Range local_sources = block_split ? Range{0, config.sources.size()} : par.partition(config.sources.size());
  auto times = spritz::output_times(config);

  // Opt-in RNG settings change results: record them in NetCDF products.
  const std::map<std::string, std::string> rng_attributes =
      parallel_rng ? std::map<std::string, std::string>{{"particle_rng_mode", rng_mode}, {"particle_rng_block_size", std::to_string(rng_block)}}
                   : std::map<std::string, std::string>{};
  std::optional<DenseConcentrationWriter> writer;
  if (dense && par.is_root()) {
    std::vector<double> lat, lon;
    spritz::field_lat_lon(config, lat, lon);
    bool ll = !lat.empty();
    writer.emplace(output, times, gx, gy, levels, spritz::point_templates(point_receptors),
                   spritz::concentration_field_z_reference(config, meteo), ll ? &lat : nullptr, ll ? &lon : nullptr,
                   terrain.terrain_m ? &*terrain.terrain_m : nullptr, terrain.land_cover ? &*terrain.land_cover : nullptr,
                   spritz::output_datetimes(config, times),
                   rng_attributes);
  }
  // Exact block split with a direct-chunk dense writer on rank 0: grid level
  // k is owned by rank k % size, which accumulates the level's cells over
  // the sources and compresses its maps; rank 0 only stores the chunks.
  const bool encoded_output = block_split && dense && spritz::broadcast_encoded_writes(writer ? &*writer : nullptr);
  auto level_owner = [&](std::size_t k) { return static_cast<int>(k % static_cast<std::size_t>(par.size())); };
  const double output_interval = config.run.contains("output_interval_s") ? config.run.at("output_interval_s").as_double() : duration;
  std::vector<ConcRow> rows;
  // Dense field buffers are reused across output times (the writer is
  // synchronous) and zeroed by the team, instead of being reallocated and
  // zero-filled on one thread at every output.
  std::vector<double> field_c, field_d, field_w;
  if (dense) {
    field_c.resize(nz * ny * nx);
    field_d.resize(field_c.size());
    field_w.resize(field_c.size());
  }
  setup_phase.stop();

  for (std::size_t ti = 0; ti < times.size(); ++ti) {
    const double t = times[ti];
    auto sdt = spritz::sample_datetime(config, t);
    double ff = spritz::firefighters_emission_factor(config, sdt);
    std::vector<double> local_values(receptors.size() * 3, 0.0);
    if (dense) {
      const long long n_field = static_cast<long long>(field_c.size());
      const std::size_t map_n = ny * nx;
#pragma omp parallel for schedule(static)
      for (long long q = 0; q < n_field; ++q) {
        const std::size_t i = static_cast<std::size_t>(q);
        // With encoded output a rank only ever touches the levels it owns.
        if (encoded_output && level_owner(i / map_n) != par.rank()) continue;
        field_c[i] = 0.0;
        field_d[i] = 0.0;
        field_w[i] = 0.0;
      }
    }
    double window = std::min(duration, std::max(t, 0.0));
    if (window <= 0.0) window = std::min(duration, output_interval);

    for (std::size_t si = local_sources.start; si < local_sources.stop; ++si) {
      const Source& src = config.sources[si];
      if (!spritz::source_active(config, src, sdt)) continue;
      double ground = spritz::source_ground_altitude_m(src, terrain, config);
      double release = spritz::source_release_height_agl_m(src);
      long long seed_i = base_seed + static_cast<long long>(si) * 1000003 + static_cast<long long>(std::nearbyint(t * 10.0));
      const std::size_t count =
          static_cast<std::size_t>(std::max<long long>(1, static_cast<long long>(std::nearbyint(static_cast<double>(n_particles) * src.emission_rate / total_emission))));
      const std::size_t block = parallel_rng ? static_cast<std::size_t>(rng_block) : count;
      const std::size_t n_blocks = (count + block - 1) / block;
      // Particles [first, first + n) of this source live on this rank: all of
      // them, or (block split) the rank's contiguous range of blocks.
      const Range owned = block_split ? par.partition(n_blocks) : Range{0, n_blocks};
      const std::size_t first = std::min(count, owned.start * block), n = std::min(count, owned.stop * block) - first;
      std::vector<double> travel(n), px(n, src.x), py(n, src.y), pz(n);
      profile::ScopedPhase release_phase("particles.release");
      const bool spread = src.width > 0 || src.length > 0;
      // Draw order of one stream: travel, initial z, optional x/y spread,
      // each over the particles of the stream (local indices [lo, hi)).
      auto initial_draws = [&](Generator& g, std::size_t lo, std::size_t hi) {
        for (std::size_t i = lo; i < hi; ++i) travel[i] = g.uniform(0.0, window);
        for (std::size_t i = lo; i < hi; ++i) pz[i] = ground + release + g.normal(0.0, sigma_z);
        if (spread) {
          for (std::size_t i = lo; i < hi; ++i) px[i] += g.uniform(-0.5 * src.length, 0.5 * src.length);
          for (std::size_t i = lo; i < hi; ++i) py[i] += g.uniform(-0.5 * src.width, 0.5 * src.width);
        }
      };
      std::optional<Generator> rng;
      std::vector<std::unique_ptr<Generator>> block_rngs;
      if (parallel_rng) {
        // Step 1 (parallel mode): one spawned stream per fixed block, keyed
        // by the global block index, seeded and drawn by the owning thread.
        block_rngs.resize(owned.size());
        const long long nb = static_cast<long long>(owned.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (long long bb = 0; bb < nb; ++bb) {
          const std::size_t j = static_cast<std::size_t>(bb), b = owned.start + j;
          block_rngs[j] = std::make_unique<Generator>(static_cast<std::uint64_t>(seed_i), std::vector<std::uint32_t>{static_cast<std::uint32_t>(b)});
          initial_draws(*block_rngs[j], b * block - first, std::min(count, (b + 1) * block) - first);
        }
      } else {
        rng.emplace(static_cast<std::uint64_t>(seed_i));
        initial_draws(*rng, 0, count);
      }
      if (lower(src.source_type) == "flare")
        for (auto& v : pz) v += std::pow(std::max(src.heat_release, 0.0), 1.0 / 3.0) * 0.01;
      std::vector<double> release_time(n), step_dt(n);
      const long long n_rel = static_cast<long long>(n);
#pragma omp parallel for schedule(static)
      for (long long ii = 0; ii < n_rel; ++ii) {
        const std::size_t i = static_cast<std::size_t>(ii);
        release_time[i] = std::max(t - travel[i], 0.0);
        step_dt[i] = travel[i] / static_cast<double>(advection_steps);
      }
      // Plume rise for each particle age (_particle_effective_release_heights).
      double pu, pv, plume_speed;
      wind.vector(src.x, src.y, std::max(ground + release, 0.0), std::max(t, 0.0), pu, pv, plume_speed);
      {
        double u = std::max(plume_speed, 0.1);
        double diameter = std::max(src.stack_diameter, 0.1);
        double delta_t = std::max(src.exit_temperature - ambient, 0.0);
        double buoyancy = physics::GRAVITY * src.exit_velocity * (diameter * diameter) * delta_t / (4.0 * std::max(ambient, 1.0));
        if (src.heat_release > 0.0) buoyancy += 8.8e-6 * src.heat_release;
        double momentum = std::max(src.exit_velocity, 0.0) * diameter / u;
        double penalty = downwash ? physics::stack_tip_downwash(release, diameter, src.exit_velocity, u) : 0.0;
#pragma omp parallel for schedule(static)
        for (long long ii = 0; ii < n_rel; ++ii) {
          const std::size_t i = static_cast<std::size_t>(ii);
          double dist = std::max(plume_speed * std::max(travel[i], 1.0), 1.0);
          double x = std::max(dist, 1.0);
          double buoyant = buoyancy > 0.0 ? 1.6 * std::pow(buoyancy, 1.0 / 3.0) * std::pow(x, 2.0 / 3.0) / u : 0.0;
          double rise = std::max(buoyant, 3.0 * momentum);
          double h = std::max(ground + release + rise - penalty, 0.0);
          pz[i] += h - (ground + release);
        }
      }
      release_phase.stop();
      std::vector<double> bweights(n, 1.0);
      profile::ScopedPhase advect_phase("particles.advect");
      // One advection step of particle i with displacements (rx, ry, rz):
      // the particle samples the wind at its pre-step position, then moves.
      auto advect = [&](std::size_t i, long long step, double rx, double ry, double rz) {
        double ct = release_time[i] + (static_cast<double>(step) + 0.5) * step_dt[i];
        double ui, vi;
        wind.sample(px[i], py[i], pz[i], ct, ui, vi);
        px[i] = px[i] + ui * step_dt[i] + rx;
        py[i] = py[i] + vi * step_dt[i] + ry;
        pz[i] = pz[i] + rz;
        if (src.settling_velocity > 0.0) pz[i] = pz[i] - src.settling_velocity * step_dt[i];
        double mass = 1.0;
        vertical_boundary(pz[i], mass, 0.0, top_m, absorb, open_top);
        bweights[i] *= mass;
      };
      if (parallel_rng) {
        // Parallel mode: a block's particles never interact with other
        // blocks, so each thread draws and advects whole blocks through all
        // steps (dx, dy, dz of the block per step, in that order).
        const long long nb = static_cast<long long>(owned.size());
#pragma omp parallel
        {
          std::vector<double> r(3 * block);
#pragma omp for schedule(dynamic, 1)
          for (long long bb = 0; bb < nb; ++bb) {
            const std::size_t j = static_cast<std::size_t>(bb), b = owned.start + j;
            const std::size_t lo = b * block - first, hi = std::min(count, (b + 1) * block) - first, m = hi - lo;
            Generator& g = *block_rngs[j];
            for (long long step = 0; step < advection_steps; ++step) {
              for (std::size_t i = 0; i < m; ++i) r[i] = g.normal(0.0, std::sqrt(2.0 * kx * step_dt[lo + i]));
              for (std::size_t i = 0; i < m; ++i) r[m + i] = g.normal(0.0, std::sqrt(2.0 * ky * step_dt[lo + i]));
              for (std::size_t i = 0; i < m; ++i) r[2 * m + i] = g.normal(0.0, std::sqrt(2.0 * kz * step_dt[lo + i]));
              for (std::size_t i = 0; i < m; ++i) advect(lo + i, step, r[i], r[m + i], r[2 * m + i]);
            }
          }
        }
      } else {
      std::vector<double> rnd(3 * count), rnd_next(3 * count);
      // Sequential RNG (bit-compatible stream): dx, dy, dz arrays in turn,
      // one step after the other.  The draws do not depend on the particle
      // positions, so the stream for step s + 1 is drawn by one thread while
      // the others advect step s; the draw order, and hence every value, is
      // that of the serial loop.
      auto draw_step = [&](std::vector<double>& out) {
        for (std::size_t i = 0; i < count; ++i) out[i] = rng->normal(0.0, std::sqrt(2.0 * kx * step_dt[i]));
        for (std::size_t i = 0; i < count; ++i) out[count + i] = rng->normal(0.0, std::sqrt(2.0 * ky * step_dt[i]));
        for (std::size_t i = 0; i < count; ++i) out[2 * count + i] = rng->normal(0.0, std::sqrt(2.0 * kz * step_dt[i]));
      };
      draw_step(rnd);
      const long long n_count = static_cast<long long>(count);
      for (long long step = 0; step < advection_steps; ++step) {
        const bool prefetch = step + 1 < advection_steps;
#pragma omp parallel
        {
#pragma omp single nowait
          if (prefetch) draw_step(rnd_next);
          // Each particle samples the wind at its pre-step position, then
          // moves; particles are independent, so the split is free.
#pragma omp for schedule(dynamic, 2048)
          for (long long ii = 0; ii < n_count; ++ii) {
            std::size_t i = static_cast<std::size_t>(ii);
            advect(i, step, rnd[i], rnd[count + i], rnd[2 * count + i]);
          }
        }
        if (prefetch) rnd.swap(rnd_next);
      }
      }
      advect_phase.stop();
      profile::ScopedPhase tally_phase("particles.tally");
      double loss = std::max(src.decay_rate, 0.0) + std::max(src.wet_scavenging, 0.0) + washout;
      loss += std::max(src.deposition_velocity + src.settling_velocity, 0.0) / std::max(sigma_z * 10.0, 1.0);
      std::vector<double> weights(n);
      const long long n_w = static_cast<long long>(n);
#pragma omp parallel for schedule(static)
      for (long long ii = 0; ii < n_w; ++ii) {
        const std::size_t i = static_cast<std::size_t>(ii);
        weights[i] = std::exp(-loss * travel[i]) * bweights[i];
        vertical_boundary(pz[i], weights[i], 0.0, top_m, absorb, open_top);
      }
      const double particle_mass = src.emission_rate * window / static_cast<double>(count);
      const double point_volume = std::max(physics::PI * (receptor_radius * receptor_radius) * std::max(sigma_z, 1.0), 1.0);
      const double wet_rate = std::max(src.wet_scavenging, 0.0) + washout;
      const double dep_rate = std::max(src.deposition_velocity, 0.0);
      const double r2 = receptor_radius * receptor_radius;
      const double cell_volume = std::max(config.grid.dx * config.grid.dy * std::max(sigma_z, 1.0), 1.0);
      const double sz = std::max(sigma_z, 1.0);
      // Point receptors: the weights of the particles inside the receptor
      // radius, in particle order (summed pairwise as np.sum).
      auto point_hits = [&](const Receptor& rec, std::vector<double>& hits) {
        for (std::size_t i = 0; i < n; ++i) {
          double dz = (pz[i] - rec.z) * 0.2;
          double d2 = (px[i] - rec.x) * (px[i] - rec.x) + (py[i] - rec.y) * (py[i] - rec.y) + dz * dz;
          if (d2 <= r2) hits.push_back(weights[i]);
        }
      };
      auto add_point = [&](std::size_t j, double value) {
        auto it = receptor_index.find(point_receptors[j].id);
        if (it == receptor_index.end()) return;
        local_values[it->second * 3] += value;
        local_values[it->second * 3 + 1] += value * dep_rate;
        local_values[it->second * 3 + 2] += value * wet_rate;
      };
      // Concentration of cell c = (iy, ix) at level k from its particle mass.
      auto cell_conc = [&](std::size_t k, std::size_t c, double mass) {
        double conc = mass * particle_mass / cell_volume * ff;
        if (!(levels[k] >= terrain_m[c])) conc = 0.0;
        return conc;
      };
      // Accumulate one cell of this source into the outputs (serial order).
      auto add_cell = [&](std::size_t k, std::size_t c, double conc) {
        if (dense) {
          std::size_t q = k * ny * nx + c;
          field_c[q] += conc;
          field_d[q] += conc * dep_rate;
          field_w[q] += conc * wet_rate;
        } else {
          std::size_t iy = c / nx, ix = c % nx;
          std::string id = nz == 1 ? "G" + std::to_string(iy) + "_" + std::to_string(ix)
                                   : "G" + std::to_string(k) + "_" + std::to_string(iy) + "_" + std::to_string(ix);
          std::size_t r = receptor_index.at(id);
          local_values[r * 3] += conc;
          local_values[r * 3 + 1] += conc * dep_rate;
          local_values[r * 3 + 2] += conc * wet_rate;
        }
      };
      std::vector<long> bx(has_field ? n : 0), by(has_field ? n : 0);
      if (has_field) {
#pragma omp parallel for schedule(static)
        for (long long ii = 0; ii < n_w; ++ii) {
          const std::size_t i = static_cast<std::size_t>(ii);
          bx[i] = bin_index(x_edges, px[i]);
          by[i] = bin_index(y_edges, py[i]);
        }
      }
      if (!block_split) {
        // Point receptors are evaluated in parallel and accumulated in order.
        std::vector<double> point_value(point_receptors.size(), 0.0);
        const long long n_points = static_cast<long long>(point_receptors.size());
#pragma omp parallel for schedule(dynamic, 1)
        for (long long jj = 0; jj < n_points; ++jj) {
          std::vector<double> hits;
          point_hits(point_receptors[static_cast<std::size_t>(jj)], hits);
          point_value[static_cast<std::size_t>(jj)] = num::pairwise_sum(hits.data(), hits.size()) * particle_mass / point_volume * ff;
        }
        for (std::size_t j = 0; j < point_receptors.size(); ++j) add_point(j, point_value[j]);
        if (has_field) {
          // Dense fields: every level owns its slice of the field arrays and
          // sums its particles in order, so levels run in parallel.
          const long long n_levels = static_cast<long long>(nz);
#pragma omp parallel for schedule(dynamic, 1) if (dense)
          for (long long kk = 0; kk < n_levels; ++kk) {
            const std::size_t k = static_cast<std::size_t>(kk);
            std::vector<double> mass_grid(ny * nx, 0.0);
            for (std::size_t i = 0; i < n; ++i) {
              if (bx[i] < 0 || by[i] < 0) continue;
              double a = (pz[i] - levels[k]) / sz;
              mass_grid[static_cast<std::size_t>(by[i]) * nx + static_cast<std::size_t>(bx[i])] += weights[i] * std::exp(-0.5 * (a * a));
            }
            for (std::size_t c = 0; c < ny * nx; ++c) add_cell(k, c, cell_conc(k, c, mass_grid[c]));
          }
        }
        continue;
      }
      // ---------------------------------------------------- block split
      // Rank 0 receives exactly the values a serial run computes; every
      // per-cell and per-receptor sum keeps the serial particle order
      // (ranks hold consecutive blocks, so rank order is particle order).
      //
      // Step A: point receptors.  Each rank lists its hits per receptor; rank
      // 0 concatenates the lists in rank order and sums them as in serial.
      profile::ScopedPhase points_phase("particles.tally_points");
      if (!point_receptors.empty()) {
        std::vector<double> pack(point_receptors.size(), 0.0);
        for (std::size_t j = 0; j < point_receptors.size(); ++j) {
          std::vector<double> hits;
          point_hits(point_receptors[j], hits);
          pack[j] = static_cast<double>(hits.size());
          pack.insert(pack.end(), hits.begin(), hits.end());
        }
        std::vector<std::size_t> sizes;
        std::vector<double> all = par.gather_concat(pack, &sizes);
        if (par.is_root()) {
          const std::size_t np = point_receptors.size();
          std::vector<std::vector<double>> hits(np);
          std::size_t at = 0;
          for (std::size_t rk = 0; rk < sizes.size(); ++rk) {
            const double* head = all.data() + at;
            std::size_t h = at + np;
            for (std::size_t j = 0; j < np; ++j) {
              const std::size_t m = static_cast<std::size_t>(head[j]);
              hits[j].insert(hits[j].end(), all.begin() + static_cast<long>(h), all.begin() + static_cast<long>(h + m));
              h += m;
            }
            at += sizes[rk];
          }
          for (std::size_t j = 0; j < np; ++j)
            add_point(j, num::pairwise_sum(hits[j].data(), hits[j].size()) * particle_mass / point_volume * ff);
        }
      }
      points_phase.stop();
      if (!has_field) continue;
      profile::ScopedPhase route_phase("particles.tally_route");
      // Step B: load-balanced tally units.  Unit u = iy * nz + k (one grid
      // row at one level) costs as many kernel evaluations as row iy holds
      // particles, so the units are cut into contiguous rank ranges of equal
      // cost from the global per-row particle counts.
      std::vector<double> row_n(ny, 0.0);
      for (std::size_t i = 0; i < n; ++i)
        if (bx[i] >= 0 && by[i] >= 0) row_n[static_cast<std::size_t>(by[i])] += 1.0;
      par.allreduce_sum(row_n);
      double total_w = 0.0;
      for (double v : row_n) total_w += v * static_cast<double>(nz);
      if (total_w == 0.0) continue;  // no particle inside the grid
      const int size = par.size(), me = par.rank();
      std::vector<double> row_before(ny + 1, 0.0);  // cost of the units before row iy
      for (std::size_t iy = 0; iy < ny; ++iy) row_before[iy + 1] = row_before[iy] + row_n[iy] * static_cast<double>(nz);
      auto owner = [&](std::size_t iy, std::size_t k) {
        const double before = row_before[iy] + static_cast<double>(k) * row_n[iy];
        return std::min(size - 1, static_cast<int>(std::floor(before * static_cast<double>(size) / total_w)));
      };
      // Step C: route each in-grid particle (bx, by, z, weight) to every rank
      // that owns a unit of its row, keeping particle order per destination.
      std::vector<std::vector<double>> out(static_cast<std::size_t>(size));
      for (std::size_t i = 0; i < n; ++i) {
        if (bx[i] < 0 || by[i] < 0) continue;
        const std::size_t iy = static_cast<std::size_t>(by[i]);
        for (int dest = owner(iy, 0), last = owner(iy, nz - 1); dest <= last; ++dest) {
          auto& o = out[static_cast<std::size_t>(dest)];
          o.insert(o.end(), {static_cast<double>(bx[i]), static_cast<double>(by[i]), pz[i], weights[i]});
        }
      }
      std::vector<double> send;
      std::vector<std::size_t> send_counts(static_cast<std::size_t>(size));
      for (int d = 0; d < size; ++d) {
        send_counts[static_cast<std::size_t>(d)] = out[static_cast<std::size_t>(d)].size();
        send.insert(send.end(), out[static_cast<std::size_t>(d)].begin(), out[static_cast<std::size_t>(d)].end());
        std::vector<double>().swap(out[static_cast<std::size_t>(d)]);
      }
      const std::vector<double> recv = par.alltoallv(send, send_counts);
      std::vector<double>().swap(send);
      route_phase.stop();
      profile::ScopedPhase units_phase("particles.tally_units");
      // Step D: tally the owned units with particles; each unit sums its row's
      // particles in global order, exactly as the serial level loop.
      std::vector<std::vector<std::size_t>> by_row(ny);
      for (std::size_t q = 0; q < recv.size(); q += 4) by_row[static_cast<std::size_t>(recv[q + 1])].push_back(q);
      std::vector<std::size_t> units;
      for (std::size_t iy = 0; iy < ny; ++iy) {
        if (by_row[iy].empty()) continue;
        for (std::size_t k = 0; k < nz; ++k)
          if (owner(iy, k) == me) units.push_back(iy * nz + k);
      }
      std::vector<double> result(units.size() * (nx + 1));
      const long long n_units = static_cast<long long>(units.size());
#pragma omp parallel for schedule(dynamic, 1)
      for (long long uu = 0; uu < n_units; ++uu) {
        const std::size_t u = units[static_cast<std::size_t>(uu)], iy = u / nz, k = u % nz;
        double* row = result.data() + static_cast<std::size_t>(uu) * (nx + 1);
        row[0] = static_cast<double>(u);
        double* mass = row + 1;
        std::fill(mass, mass + nx, 0.0);
        for (std::size_t q : by_row[iy]) {
          double a = (recv[q + 2] - levels[k]) / sz;
          mass[static_cast<std::size_t>(recv[q])] += recv[q + 3] * std::exp(-0.5 * (a * a));
        }
        for (std::size_t ix = 0; ix < nx; ++ix) mass[ix] = cell_conc(k, iy * nx + ix, mass[ix]);
      }
      units_phase.stop();
      profile::ScopedPhase cells_phase("particles.tally_cells");
      // Step E: the unit rows are added by rank 0, or with encoded output by
      // the owner of their level; cells without particles contribute exact
      // zeros and are skipped.  Every cell is added once per source, in
      // source order, so the sums equal the serial ones.
      if (encoded_output) {
        std::vector<std::size_t> row_counts(static_cast<std::size_t>(size), 0);
        for (std::size_t uu = 0; uu < units.size(); ++uu) row_counts[static_cast<std::size_t>(level_owner(units[uu] % nz))] += nx + 1;
        std::vector<std::size_t> at(static_cast<std::size_t>(size) + 1, 0);
        for (int d = 0; d < size; ++d) at[static_cast<std::size_t>(d) + 1] = at[static_cast<std::size_t>(d)] + row_counts[static_cast<std::size_t>(d)];
        std::vector<double> routed(result.size());
        for (std::size_t uu = 0; uu < units.size(); ++uu) {
          auto& pos = at[static_cast<std::size_t>(level_owner(units[uu] % nz))];
          std::copy(result.begin() + static_cast<long>(uu * (nx + 1)), result.begin() + static_cast<long>((uu + 1) * (nx + 1)),
                    routed.begin() + static_cast<long>(pos));
          pos += nx + 1;
        }
        std::vector<double>().swap(result);
        const std::vector<double> mine_rows = par.alltoallv(routed, row_counts);
        for (std::size_t q = 0; q < mine_rows.size(); q += nx + 1) {
          const std::size_t u = static_cast<std::size_t>(mine_rows[q]), iy = u / nz, k = u % nz;
          for (std::size_t ix = 0; ix < nx; ++ix) add_cell(k, iy * nx + ix, mine_rows[q + 1 + ix]);
        }
        continue;
      }
      const std::vector<double> all = par.gather_concat(result);
      if (par.is_root())
        for (std::size_t q = 0; q < all.size(); q += nx + 1) {
          const std::size_t u = static_cast<std::size_t>(all[q]), iy = u / nz, k = u % nz;
          for (std::size_t ix = 0; ix < nx; ++ix) add_cell(k, iy * nx + ix, all[q + 1 + ix]);
        }
    }
    profile::ScopedPhase output_phase("particles.output");
    // Sum rank partials (0.0 + rank0 + rank1 + ...), as the Python allgather.
    std::vector<double> totals(local_values.size(), 0.0);
    if (par.size() > 1 && !block_split) {
      std::vector<double> all(local_values.size() * static_cast<std::size_t>(par.size()), 0.0);
      std::copy(local_values.begin(), local_values.end(), all.begin() + static_cast<long>(local_values.size() * static_cast<std::size_t>(par.rank())));
      par.allreduce_sum(all);
      for (int r = 0; r < par.size(); ++r)
        for (std::size_t i = 0; i < totals.size(); ++i) totals[i] += all[static_cast<std::size_t>(r) * totals.size() + i];
    } else {
      for (std::size_t i = 0; i < totals.size(); ++i) totals[i] = 0.0 + local_values[i];
    }
    if (dense && par.size() > 1 && !block_split) {
      // Rank partials summed on rank 0 in rank order (0.0 + rank0 + rank1 + ...).
      const std::size_t n = field_c.size();
      const std::size_t nranks = static_cast<std::size_t>(par.size());
      const Range mine{static_cast<std::size_t>(par.rank()), static_cast<std::size_t>(par.rank()) + 1};
      for (std::vector<double>* field : {&field_c, &field_d, &field_w}) {
        std::vector<double> all(n * nranks, 0.0);
        std::copy(field->begin(), field->end(), all.begin() + static_cast<long>(n * mine.start));
        par.gather_rows(all, nranks, n, mine);
        if (par.is_root()) {
          std::fill(field->begin(), field->end(), 0.0);
          for (std::size_t r = 0; r < nranks; ++r)
            for (std::size_t i = 0; i < n; ++i) (*field)[i] += all[r * n + i];
        }
      }
    }
    std::vector<ConcRow> time_rows;
    for (std::size_t i = 0; i < receptors.size(); ++i) {
      ConcRow r = spritz::receptor_row(receptors[i], t, sdt, is_field[i] != 0, terrain, config);
      r.concentration = 0.0 + totals[i * 3];
      r.dry_flux = 0.0 + totals[i * 3 + 1];
      r.wet_flux = 0.0 + totals[i * 3 + 2];
      time_rows.push_back(r);
    }
    rows.insert(rows.end(), time_rows.begin(), time_rows.end());
    if (encoded_output) {
      // Owners compress their levels' maps; rank 0 stores the chunks.
      std::vector<std::pair<std::size_t, const double*>> owned_maps;
      for (std::size_t k = 0; k < nz; ++k) {
        if (level_owner(k) != par.rank()) continue;
        owned_maps.emplace_back(3 * k, field_c.data() + k * ny * nx);
        owned_maps.emplace_back(3 * k + 1, field_d.data() + k * ny * nx);
        owned_maps.emplace_back(3 * k + 2, field_w.data() + k * ny * nx);
      }
      std::vector<std::vector<unsigned char>> chunks[3];
      spritz::encode_and_gather_field_maps(owned_maps, ny * nx, nz, chunks);
      if (writer && !writer->write_time_encoded(t, chunks, time_rows))
        throw DataFormatError("dense concentration writer refused MPI-encoded chunks for " + output);
    } else if (writer) {
      writer->write_time(t, field_c, field_d, field_w, time_rows);
    }
    if (par.is_root()) SPRTZ_LOG_INFO("Spritz particles: concentration output interval reached index=%zu output_time_s=%.0f", ti + 1, t);
  }
  profile::ScopedPhase close_phase("particles.write_close");
  if (writer) writer->close();
  if (par.is_root() && !dense)
    spritz::write_concentration(output, rows, output_format, "Spritz particle concentration and deposition table", rng_attributes);
  par.barrier();
  return rows;
}

}  // namespace sprtzpp::particles
