// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Spritz Gaussian puff/plume dispersion equivalent to
// ``sprtz.models.spritz``, plus the helpers shared with the particle model
// (receptor sets, output times, wind sampling, terrain sampling).
#pragma once

#include <functional>
#include <map>
#include <optional>
#include <set>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/netcdf_cf.hpp"
#include "sprtzpp/parallel.hpp"

namespace sprtzpp::spritz {

// Python bool(value) of a JSON value; ``fallback`` when absent.
bool py_bool(const Json* value, bool fallback);
bool truthy(const Json* value);

struct TerrainFields {
  std::optional<std::vector<double>> terrain_m;   // (ny, nx)
  std::optional<std::vector<double>> land_cover;  // (ny, nx)
  bool empty() const { return !terrain_m && !land_cover; }
};

TerrainFields terrain_fields_for_grid(const std::optional<std::string>& path, const SuiteConfig& config);
void terrain_row_fields_for_receptor(const TerrainFields& t, const SuiteConfig& config, const std::string& id, ConcRow& row);
double source_ground_altitude_m(const Source& src, const TerrainFields& t, const SuiteConfig& config);
double source_release_height_agl_m(const Source& src);

// np.interp equivalent (xp increasing).
double np_interp(double x, const std::vector<double>& xp, const std::vector<double>& fp);

class WindSampler {
 public:
  WindSampler(const Meteo& meteo, double grid_dx, double grid_dy);
  void sample(double x, double y, double z, double t, double& u, double& v) const;
  // (u, v, max(hypot(u, v), 0.1))
  void vector(double x, double y, double z, double t, double& u, double& v, double& speed) const;

 private:
  std::vector<double> u_, v_;
  std::size_t nt_ = 1, nz_ = 1, ny_ = 1, nx_ = 1;
  std::vector<double> x_axis_, y_axis_, z_axis_, t_axis_;
};

std::string concentration_output_mode(const SuiteConfig& config);
std::vector<double> field_z_levels(const SuiteConfig& config);
std::vector<double> output_times(const SuiteConfig& config);
std::optional<DateTime> sample_datetime(const SuiteConfig& config, double t);
bool source_active(const SuiteConfig& config, const Source& src, const std::optional<DateTime>& when);
double firefighters_emission_factor(const SuiteConfig& config, const std::optional<DateTime>& when);
double precipitation_washout_rate(const SuiteConfig& config, const Meteo& meteo);
std::string concentration_field_z_reference(const SuiteConfig& config, const Meteo& meteo);
std::vector<Receptor> grid_receptors(const SuiteConfig& config, const std::vector<double>* z_levels);
std::vector<Receptor> model_receptors(const SuiteConfig& config);
void field_lat_lon(const SuiteConfig& config, std::vector<double>& lat, std::vector<double>& lon);  // empty when no center
std::vector<PointTemplate> point_templates(const std::vector<Receptor>& receptors);
std::map<double, std::string> output_datetimes(const SuiteConfig& config, const std::vector<double>& times);
ConcRow receptor_row(const Receptor& rec, double time, const std::optional<DateTime>& dt, bool field, const TerrainFields& t,
                     const SuiteConfig& config);

void write_concentration(const std::string& path, const std::vector<ConcRow>& rows, const std::string& format,
                         const std::string& title, const std::map<std::string, std::string>& global_attributes = {});

struct RunOptions {
  std::optional<std::string> terrain_input;
  std::string gpu_backend;  // empty -> run.gpu_backend
  int gpu_device = -1;
};

// MPI dense NetCDF output without a rank-0 compression bottleneck.
// True on every rank when rank 0's dense writer stores pre-encoded chunks
// (collective; ``writer`` is only non-null on rank 0).
bool broadcast_encoded_writes(const DenseConcentrationWriter* writer);
// Encode the field maps this rank owns with the dense variables' filter
// pipeline and concatenate them on rank 0 as ``chunks[v][k]`` (collective).
// ``maps`` lists (m, data) with map index m = 3 k + v (v = 0 concentration,
// 1 dry flux, 2 wet flux) and ``map_values`` values per map; every map index
// must be owned by exactly one rank.  Other ranks receive nothing.
void encode_and_gather_field_maps(const std::vector<std::pair<std::size_t, const double*>>& maps, std::size_t map_values,
                                  std::size_t nz, std::vector<std::vector<unsigned char>> (&chunks)[3]);

std::vector<ConcRow> run(const SuiteConfig& config, const std::string& meteo_path, const std::string& output,
                         const std::string& output_format, const RunOptions& options);

}  // namespace sprtzpp::spritz
