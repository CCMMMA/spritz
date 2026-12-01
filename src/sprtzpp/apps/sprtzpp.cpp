// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Command-line driver.  Subcommands and options mirror the Python console
// scripts (``sprtz run``, ``spritzmet``, ``spritz``, ``sprtz-particles``,
// ``sprtzfire``, ``spritzpost``, ``spritzwrf``) and the use-case-01 WRF
// downscaling CLI, so batch scripts can switch implementation by changing
// only the executable name.
#include <cstdlib>
#include <filesystem>
#include <iostream>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
#include "sprtzpp/parallel.hpp"
#include "sprtzpp/particles.hpp"
#include "sprtzpp/profile.hpp"
#include "sprtzpp/spritz.hpp"
#include "sprtzpp/spritzfire.hpp"
#include "sprtzpp/spritzmet.hpp"
#include "sprtzpp/spritzpost.hpp"
#include "sprtzpp/spritzwrf.hpp"

using namespace sprtzpp;
namespace fs = std::filesystem;

#ifndef SPRTZPP_VERSION
#define SPRTZPP_VERSION "0.0.0"
#endif

namespace {

// Minimal argparse-like option store: --key value, --flag, positionals.
struct Args {
  std::map<std::string, std::string> opts;
  std::set<std::string> flags;
  std::vector<std::string> positional;
  std::optional<std::string> get(const std::string& k) const {
    auto it = opts.find(k);
    if (it == opts.end()) return std::nullopt;
    return it->second;
  }
  std::string get_or(const std::string& k, const std::string& fb) const { return get(k).value_or(fb); }
  std::optional<double> num(const std::string& k) const {
    auto v = get(k);
    if (!v) return std::nullopt;
    return std::stod(*v);
  }
  std::optional<long> integer(const std::string& k) const {
    auto v = get(k);
    if (!v) return std::nullopt;
    return std::stol(*v);
  }
  bool flag(const std::string& k) const { return flags.count(k) > 0; }
};

Args parse(int argc, char** argv, int first, const std::set<std::string>& flag_names) {
  Args a;
  for (int i = first; i < argc; ++i) {
    std::string s = argv[i];
    if (s.rfind("--", 0) == 0) {
      std::string key = s.substr(2);
      auto eq = key.find('=');
      if (eq != std::string::npos) {
        a.opts[key.substr(0, eq)] = key.substr(eq + 1);
      } else if (flag_names.count(key)) {
        a.flags.insert(key);
      } else if (key.rfind("no-", 0) == 0 && flag_names.count(key.substr(3))) {
        a.flags.erase(key.substr(3));
        a.opts["no-" + key.substr(3)] = "1";
      } else {
        if (i + 1 >= argc) throw ConfigurationError("option --" + key + " expects a value");
        a.opts[key] = argv[++i];
      }
    } else {
      a.positional.push_back(s);
    }
  }
  return a;
}

const char* USAGE =
    "usage: sprtzpp [--verbose] <command> [options]\n"
    "\n"
    "Commands (options mirror the Python console scripts):\n"
    "  run <config> --output-dir DIR [--backend B] [--interchange netcdf|json] [--parallel serial|auto|mpi]\n"
    "      [--gpu-backend numpy|auto|cuda] [--terrain-input GEO.nc] [--output-interval S]\n"
    "  validate <config>\n"
    "  doctor [--require-netcdf] [--require-mpi] [--require-cuda]\n"
    "  spritzwrf --input WRF.nc --output describe.json\n"
    "  spritzmet --config C --output meteo.nc [--format auto|netcdf|json] [--parallel P] [--gpu-backend G]\n"
    "  spritzmet-wrf [--config usecase.json] (--wrf F | --wrf-list F1,F2,...) --output OUT.nc\n"
    "      [--center-lat/--center-lon/--nx/--ny | --south/--north/--west/--east] [--dx M] [--dy M]\n"
    "      [--time-index I] [--level-index I] [--field-z-levels z1,z2,...] [--terrain-inputs T.nc]\n"
    "      [--downscaling-mode deterministic|ai|diffusion] [--station-measurements S.csv]\n"
    "      [--advanced-physics] [--bulk-richardson-number R] [--mass-consistency-iterations N]\n"
    "      [--mass-consistency-relaxation W] [--temporal-resolution-s S] [--json]\n"
    "      [--decomposition auto|frames|rows] [--checkpoint-interval N] [--netcdf-deflate-level 0-9]\n"
    "  spritz --config C --meteo M --output O [--format F] [--backend gaussian|particles] [--seed N]\n"
    "  particles --config C --meteo M --output O [--format F] [--seed N]\n"
    "  spritzfire --config C --output-dir DIR [--interchange netcdf|json] [--parallel P] [--gpu-backend G]\n"
    "  spritzpost --input CONC --output post.json [--threshold T] [--rank N] [--average-window W]\n"
    "      [--average-kind running|block]\n"
    "\n"
    "Common: --verbose, --threads N (OpenMP threads per rank), --gpu-device ID.\n";

SuiteConfig load_with_overrides(const std::string& path, const std::optional<double>& output_interval,
                                const std::optional<std::string>& gpu_backend) {
  SuiteConfig cfg = load_config(path);
  if (!output_interval && !gpu_backend) return cfg;
  Json raw = cfg.raw;
  Json run = raw.contains("run") && raw.at("run").is_object() ? raw.at("run") : Json::object();
  if (output_interval) run.set("output_interval_s", *output_interval);
  if (gpu_backend) run.set("gpu_backend", *gpu_backend);
  raw.set("run", run);
  SuiteConfig out = from_mapping(raw);
  if (gpu_backend && out.fire) out.fire->gpu.backend = *gpu_backend;
  return out;
}

std::vector<double> parse_levels(const std::string& text) {
  std::vector<double> out;
  std::string cur;
  for (char c : text + ",") {
    if (c == ',' || c == ';') {
      auto b = cur.find_first_not_of(" \t"), e = cur.find_last_not_of(" \t");
      if (b != std::string::npos) out.push_back(std::stod(cur.substr(b, e - b + 1)));
      cur.clear();
    } else {
      cur += c;
    }
  }
  if (out.empty()) throw ConfigurationError("vertical levels must be a comma-separated list of positive heights above sea level");
  return out;
}

// SpritzMet -> Spritz/particles -> SpritzPost (workflow.run_workflow).
Json run_dispersion(const Args& a, const SuiteConfig& cfg, const std::string& backend, const fs::path& out, bool use_netcdf) {
  auto& par = Parallel::instance();
  fs::path meteo = out / (use_netcdf ? "meteo.nc" : "meteo.json");
  fs::path conc = out / (use_netcdf ? "concentration.nc" : "concentration.csv");
  fs::path post = out / "post.json";
  if (auto mi = a.get("meteo-input")) {
    if (!fs::exists(*mi)) throw ConfigurationError("meteorology input not found: " + *mi);
    if (par.is_root() && fs::weakly_canonical(*mi) != fs::weakly_canonical(meteo))
      fs::copy_file(*mi, meteo, fs::copy_options::overwrite_existing);
    par.barrier();
  } else {
    profile::ScopedPhase met_phase("run.spritzmet");
    spritzmet::run(cfg, meteo.string(), use_netcdf ? "netcdf" : "json", a.get_or("gpu-backend", ""));
  }
  std::vector<ConcRow> rows;
  if (backend == "particles") {
    particles::RunOptions o;
    o.terrain_input = a.get("terrain-input");
    o.gpu_backend = a.get_or("gpu-backend", "");
    rows = particles::run(cfg, meteo.string(), conc.string(), use_netcdf ? "netcdf" : "csv", o);
  } else if (backend == "gaussian") {
    spritz::RunOptions o;
    o.terrain_input = a.get("terrain-input");
    o.gpu_backend = a.get_or("gpu-backend", "");
    if (auto d = a.integer("gpu-device")) o.gpu_device = static_cast<int>(*d);
    rows = spritz::run(cfg, meteo.string(), conc.string(), use_netcdf ? "netcdf" : "csv", o);
  } else {
    throw ConfigurationError("backend must be gaussian or particles");
  }
  if (par.is_root()) {
    profile::ScopedPhase post_phase("run.spritzpost");
    std::optional<double> threshold;
    if (const Json* t = cfg.run_value({"threshold"}); t && !t->is_null()) threshold = t->as_double();
    spritzpost::run(conc.string(), post.string(), threshold);
  }
  par.barrier();
  std::set<std::string> receptors;
  for (const auto& r : rows) receptors.insert(r.receptor);
  Json result = Json::object();
  result.set("meteo", meteo.string());
  result.set("concentration", conc.string());
  result.set("post", post.string());
  result.set("n_receptors", static_cast<long long>(receptors.size()));
  result.set("n_output_rows", static_cast<long long>(rows.size()));
  result.set("interchange", use_netcdf ? "netcdf" : "json");
  result.set("backend", backend);
  result.set("parallel", par.enabled() ? "mpi" : "serial");
  result.set("mpi_size", static_cast<long long>(par.size()));
  result.set("omp_threads", static_cast<long long>(Parallel::omp_threads()));
  return result;
}

int cmd_run(const Args& a) {
  if (a.positional.empty()) throw ConfigurationError("run requires a configuration path");
  auto& par = Parallel::instance();
  par.configure(a.get_or("parallel", "serial"));
  const std::string out_dir = a.get_or("output-dir", "output"), interchange = a.get_or("interchange", "netcdf");
  if (interchange != "netcdf" && interchange != "json") throw ConfigurationError("--interchange must be json or netcdf");
  if (par.is_root()) fs::create_directories(out_dir);
  par.barrier();
  SuiteConfig cfg = load_with_overrides(a.positional[0], a.num("output-interval"), a.get("gpu-backend"));
  std::string backend = configured_backend(cfg.run, a.get("backend"));
  const bool use_netcdf = interchange == "netcdf";
  fs::path out(out_dir);
  Json result;
  if (backend == "firefront" || backend == "fire+puff" || backend.rfind("firms", 0) == 0) {
    if (backend.rfind("firms", 0) == 0)
      throw ConfigurationError("FIRMS hotspot download is only available in the Python suite (sprtzfire --firms); "
                               "pass the FIRMS-derived configuration to sprtzpp with backend firefront");
    result = spritzfire::run_workflow(cfg, out_dir, interchange, a.get_or("gpu-backend", ""), true);
    if (backend == "fire+puff") {
      // The smoke run reuses the same configuration with the Gaussian backend.
      Json raw = cfg.raw;
      Json run = raw.contains("run") && raw.at("run").is_object() ? raw.at("run") : Json::object();
      run.set("backend", "gaussian");
      raw.set("run", run);
      Json puff = run_dispersion(a, from_mapping(raw), "gaussian", out, use_netcdf);
      result.set("puff", puff.at("concentration"));
    }
  } else {
    result = run_dispersion(a, cfg, backend, out, use_netcdf);
  }
  if (par.is_root())
    for (const auto& kv : result.as_object())
      SPRTZ_LOG_INFO("%s: %s", kv.first.c_str(), kv.second.is_string() ? kv.second.as_string().c_str() : kv.second.dump().c_str());
  return 0;
}

int cmd_doctor(const Args& a) {
  bool ok = true;
  auto line = [](const char* name, bool good, const std::string& detail) {
    SPRTZ_LOG_INFO("%-8s %-4s %s", name, good ? "ok" : "--", detail.c_str());
  };
  line("version", true, SPRTZPP_VERSION);
  line("netcdf", netcdf_available(), netcdf_available() ? netcdf_library_version() : "not compiled in");
  line("mpi", Parallel::have_mpi(), Parallel::have_mpi() ? "compiled in" : "not compiled in");
  line("openmp", Parallel::have_openmp(), "threads=" + std::to_string(Parallel::omp_threads()));
  // Parallel compression of NetCDF-4 map chunks (HDF5 direct chunk writes).
  line("hdf5", h5direct::available(), h5direct::available() ? h5direct::library_version() + " direct chunk writes" : "not compiled in");
  int ndev = cuda::device_count();
  line("cuda", have_cuda_build() && ndev > 0, have_cuda_build() ? ("devices=" + std::to_string(ndev)) : "not compiled in");
  if (a.flag("require-netcdf") && !netcdf_available()) ok = false;
  if (a.flag("require-mpi") && !Parallel::have_mpi()) ok = false;
  if (a.flag("require-cuda") && ndev == 0) ok = false;
  SPRTZ_LOG_INFO("doctor: %s", ok ? "ok" : "missing required capabilities");
  return ok ? 0 : 1;
}

int cmd_spritzmet_wrf(const Args& a) {
  auto& par = Parallel::instance();
  par.configure(a.get_or("parallel", "serial"));
  spritzmet::WindWorkflowOptions o;
  // Shared config.json defaults (run/domain/terrain/spritzmet sections), CLI wins.
  Json defaults = Json::object();
  if (auto c = a.get("config")) {
    Json cfg = Json::parse_file(*c);
    for (const char* section : {"run", "domain", "terrain", "spritzmet"})
      if (const Json* s = cfg.find(section); s && s->is_object())
        for (const auto& kv : s->as_object()) defaults.set(kv.first, kv.second);
  }
  auto pick = [&](const std::string& cli, const char* key) -> std::optional<Json> {
    if (auto v = a.get(cli)) return Json(*v);
    if (const Json* d = defaults.find(key); d && !d->is_null()) return *d;
    return std::nullopt;
  };
  auto pick_num = [&](const std::string& cli, const char* key) -> std::optional<double> {
    auto v = pick(cli, key);
    if (!v) return std::nullopt;
    return v->is_string() ? std::stod(v->as_string()) : v->as_double();
  };
  auto pick_bool = [&](const std::string& cli, const char* key) {
    if (a.flag(cli)) return true;
    if (a.get("no-" + cli)) return false;
    const Json* d = defaults.find(key);
    return d && d->is_bool() && d->as_bool();
  };
  if (auto w = a.get("wrf")) o.wrf_paths.push_back(*w);
  if (auto wl = a.get("wrf-list")) {
    std::string cur;
    for (char ch : *wl + ",") {
      if (ch == ',') {
        if (!cur.empty()) o.wrf_paths.push_back(cur);
        cur.clear();
      } else {
        cur += ch;
      }
    }
  }
  if (auto date = pick("date", "date")) {
    // --date YYYYMMDDZhhmm --hours N over local files in --download-dir.
    auto start = parse_compact_utc(date->as_string());
    if (!start) throw ConfigurationError("--date must use YYYYMMDDZhhmm");
    long hours = static_cast<long>(pick_num("hours", "hours").value_or(1));
    std::string dir = pick("download-dir", "download_dir").value_or(Json("data/wrf")).as_string();
    for (long h = 0; h < hours; ++h) {
      DateTime t = start->plus_seconds(3600.0 * static_cast<double>(h));
      std::string iso = t.iso_utc();  // YYYY-MM-DDThh:mm:ssZ
      std::string name = "wrf5_d03_" + iso.substr(0, 4) + iso.substr(5, 2) + iso.substr(8, 2) + "Z" + iso.substr(11, 2) + iso.substr(14, 2) + ".nc";
      fs::path p1 = fs::path(dir) / name, p2 = fs::path(dir) / "d03" / name;
      if (fs::exists(p1)) o.wrf_paths.push_back(p1.string());
      else if (fs::exists(p2)) o.wrf_paths.push_back(p2.string());
      else throw ConfigurationError("WRF file " + name + " not found under " + dir + "; download it with the Python use case or tools/meteouniparthenope-wrf-download.py");
    }
  }
  auto output = pick("output", "output");
  if (!output) throw ConfigurationError("--output is required unless provided by --config");
  o.output = output->as_string();
  o.center_lat = pick_num("center-lat", "center_lat");
  o.center_lon = pick_num("center-lon", "center_lon");
  o.south = pick_num("south", "south");
  o.north = pick_num("north", "north");
  o.west = pick_num("west", "west");
  o.east = pick_num("east", "east");
  o.nx = static_cast<long>(pick_num("nx", "nx").value_or(101));
  o.ny = static_cast<long>(pick_num("ny", "ny").value_or(101));
  o.dx = pick_num("dx", "dx").value_or(100.0);
  o.dy = pick_num("dy", "dy").value_or(100.0);
  if (auto v = pick_num("time-index", "time_index")) o.time_index = static_cast<long>(*v);
  if (auto v = pick_num("level-index", "level_index")) o.level_index = static_cast<long>(*v);
  if (auto v = pick("field-z-levels", "field_z_levels")) {
    if (v->is_array()) {
      std::vector<double> levels;
      for (const auto& x : v->as_array()) levels.push_back(x.as_double());
      o.field_z_levels = levels;
    } else {
      o.field_z_levels = parse_levels(v->as_string());
    }
  }
  if (auto v = a.get("terrain-inputs")) o.terrain_inputs = *v;
  if (auto v = pick("downscaling-mode", "downscaling_mode")) o.downscaling_mode = v->as_string();
  if (auto v = pick("station-measurements", "station_measurements")) o.station_measurements = v->as_string();
  o.advanced_physics = pick_bool("advanced-physics", "advanced_physics");
  o.bulk_richardson_number = pick_num("bulk-richardson-number", "bulk_richardson_number").value_or(0.0);
  o.mass_consistency_iterations = static_cast<long>(pick_num("mass-consistency-iterations", "mass_consistency_iterations").value_or(80));
  o.mass_consistency_relaxation = pick_num("mass-consistency-relaxation", "mass_consistency_relaxation").value_or(0.8);
  o.temporal_resolution_s = pick_num("temporal-resolution-s", "temporal_resolution_s");
  o.json = pick_bool("json", "json");
  o.gpu_backend = a.get_or("gpu-backend", "numpy");
  if (auto v = pick("decomposition", "decomposition")) o.decomposition = v->as_string();
  o.checkpoint_interval = static_cast<long>(pick_num("checkpoint-interval", "checkpoint_interval").value_or(6));
  o.netcdf_deflate_level = static_cast<int>(pick_num("netcdf-deflate-level", "netcdf_deflate_level").value_or(4));
  return spritzmet::run_wind_workflow(o);
}

int dispatch(const std::string& cmd, const Args& a) {
  auto& par = Parallel::instance();
  if (cmd == "run") return cmd_run(a);
  if (cmd == "validate") {
    if (a.positional.empty()) throw ConfigurationError("validate requires a configuration path");
    SuiteConfig cfg = load_config(a.positional[0]);
    SPRTZ_LOG_INFO("valid: grid=%lldx%lld sources=%zu receptors=%zu", cfg.grid.nx, cfg.grid.ny, cfg.sources.size(), cfg.receptors.size());
    return 0;
  }
  if (cmd == "doctor") return cmd_doctor(a);
  if (cmd == "spritzwrf") {
    auto in = a.get("input"), out = a.get("output");
    if (!in || !out) throw ConfigurationError("spritzwrf requires --input and --output");
    write_json_file(*out, spritzwrf::describe_wrf_input(*in));
    return 0;
  }
  if (cmd == "spritzmet") {
    par.configure(a.get_or("parallel", "serial"));
    auto c = a.get("config"), out = a.get("output");
    if (!c || !out) throw ConfigurationError("spritzmet requires --config and --output");
    spritzmet::run(load_config(*c), *out, a.get_or("format", "auto"), a.get_or("gpu-backend", ""));
    return 0;
  }
  if (cmd == "spritzmet-wrf") return cmd_spritzmet_wrf(a);
  if (cmd == "spritz" || cmd == "particles") {
    par.configure(a.get_or("parallel", "serial"));
    auto c = a.get("config"), meteo = a.get("meteo"), out = a.get("output");
    if (!c || !meteo || !out) throw ConfigurationError(cmd + " requires --config, --meteo and --output");
    SuiteConfig cfg = load_with_overrides(*c, a.num("output-interval"), a.get("gpu-backend"));
    std::string backend = cmd == "particles" ? "particles" : configured_backend(cfg.run, a.get("backend"));
    if (backend == "particles") {
      particles::RunOptions o;
      o.terrain_input = a.get("terrain-input");
      if (auto s = a.integer("seed")) o.seed = *s;
      o.gpu_backend = a.get_or("gpu-backend", "");
      particles::run(cfg, *meteo, *out, a.get_or("format", "auto"), o);
    } else if (backend == "gaussian") {
      spritz::RunOptions o;
      o.terrain_input = a.get("terrain-input");
      o.gpu_backend = a.get_or("gpu-backend", "");
      if (auto d = a.integer("gpu-device")) o.gpu_device = static_cast<int>(*d);
      spritz::run(cfg, *meteo, *out, a.get_or("format", "auto"), o);
    } else {
      throw ConfigurationError("spritz supports the gaussian and particles backends; use spritzfire for fire spread");
    }
    return 0;
  }
  if (cmd == "spritzfire") {
    par.configure(a.get_or("parallel", "serial"));
    auto c = a.get("config"), out = a.get("output-dir");
    if (!c || !out) throw ConfigurationError("spritzfire requires --config and --output-dir");
    if (a.flag("firms")) throw ConfigurationError("FIRMS hotspot download is only available in the Python suite");
    SuiteConfig cfg = load_with_overrides(*c, std::nullopt, a.get("gpu-backend"));
    Json r = spritzfire::run_workflow(cfg, *out, a.get_or("interchange", "netcdf"), a.get_or("gpu-backend", ""), true);
    if (par.is_root()) SPRTZ_LOG_INFO("%s", r.dump().c_str());
    return 0;
  }
  if (cmd == "spritzpost") {
    auto in = a.get("input"), out = a.get("output");
    if (!in || !out) throw ConfigurationError("spritzpost requires --input and --output");
    std::optional<long> window;
    if (auto w = a.integer("average-window")) window = *w;
    spritzpost::run(*in, *out, a.num("threshold"), a.integer("rank").value_or(1), window, a.get_or("average-kind", "running"));
    return 0;
  }
  std::cerr << USAGE;
  return 2;
}

}  // namespace

int main(int argc, char** argv) {
  Parallel::init(&argc, &argv);
  int code = 0;
  try {
    int i = 1;
    bool verbose = false;
    while (i < argc && std::string(argv[i]).rfind("--", 0) == 0) {
      std::string s = argv[i];
      if (s == "--verbose") verbose = true;
      else if (s == "--help" || s == "-h") {
        std::cout << USAGE;
        Parallel::finalize();
        return 0;
      } else if (s == "--version") {
        std::cout << "sprtzpp " << SPRTZPP_VERSION << "\n";
        Parallel::finalize();
        return 0;
      }
      ++i;
    }
    if (i >= argc) {
      std::cerr << USAGE;
      Parallel::finalize();
      return 2;
    }
    std::string cmd = argv[i];
    Args a = parse(argc, argv, i + 1, {"verbose", "json", "advanced-physics", "require-netcdf", "require-mpi", "require-cuda",
                                       "require-viz", "firms", "allow-synthetic"});
    log::configure(verbose || a.flag("verbose"));
    if (auto t = a.integer("threads")) Parallel::set_omp_threads(static_cast<int>(*t));
    {
      profile::ScopedPhase total("total " + cmd);
      code = dispatch(cmd, a);
    }
    profile::report();
  } catch (const std::exception& e) {
    SPRTZ_LOG_ERROR("%s", e.what());
    code = 2;
    // Peers of a multi-rank job may be blocked in a collective: abort them.
    Parallel::abort(code);
  }
  Parallel::finalize();
  return code;
}
