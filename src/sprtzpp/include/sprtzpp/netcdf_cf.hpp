// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// NetCDF-CF interchange products shared with ``sprtz.io.netcdf_cf``: the
// SpritzMet meteorology schema, the Spritz receptor/grid concentration
// schema (row-based and streamed dense writers) and their JSON fallbacks.
// Variable names, dimensions, attributes and fill conventions follow the
// Python writers exactly so either implementation can read the other's files.
#pragma once

#include <map>
#include <memory>
#include <optional>
#include <string>
#include <vector>

#include "sprtzpp/datetime.hpp"
#include "sprtzpp/json.hpp"
#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/netcdf.hpp"

namespace sprtzpp {

struct Field {
  std::vector<std::size_t> shape;
  std::vector<double> data;
  std::size_t ndim() const { return shape.size(); }
  std::size_t size() const { return data.size(); }
  static Field zeros(std::vector<std::size_t> shape, double fill = 0.0);
  static Field from_json(const Json& value);  // nested lists -> shape + data
  Json to_json() const;                       // nested lists (tolist())
  double& at2(std::size_t j, std::size_t i) { return data[j * shape[1] + i]; }
};

// CF helpers ---------------------------------------------------------------
void annotate_local_x(NcFile& f, int var, const std::string& long_name = "local projection x coordinate");
void annotate_local_y(NcFile& f, int var, const std::string& long_name = "local projection y coordinate");
void annotate_latitude(NcFile& f, int var);
void annotate_longitude(NcFile& f, int var);
void annotate_height(NcFile& f, int var, const std::string& long_name = "height above local ground");
void annotate_surface_altitude(NcFile& f, int var);
std::string spatiotemporal_coordinates(const std::vector<std::string>& dims);
// write_cf_time_coordinate: absolute UTC units when datetimes parse.
int write_cf_time_coordinate(NcFile& f, std::size_t ntime, const std::vector<std::string>& datetimes,
                             const std::string& long_name = "time");
int write_relative_time_coordinate(NcFile& f, const std::vector<double>& times);
std::optional<std::string> cf_time_units(const std::string& value);

// SpritzMet station meteorology (build_meteorology payload) ---------------
struct StationMeteorology {
  Json grid;  // asdict(GridConfig)
  Field u, v, wind_speed, temperature, mixing_height, precipitation_rate, relative_humidity, fmc;  // (ny, nx)
  Json stations = Json::array();
  Json metadata = Json::object();
  Json to_json() const;  // Python dict layout (component, grid, u, ...)
};
void write_cf_meteorology(const std::string& path, const StationMeteorology& meteo);

// Meteorology as consumed by the dispersion models (read_cf_meteorology) --
struct Meteo {
  Field u, v, temperature, mixing_height, precipitation_rate, fmc;
  std::optional<Field> u10m, v10m;
  std::optional<std::vector<double>> x, y, z, time;
  std::optional<std::string> z_reference;
  std::vector<std::string> time_datetime;
};
Meteo read_meteorology(const std::string& path);

// Concentration rows -------------------------------------------------------
struct ConcRow {
  double time = 0.0;
  std::optional<std::string> datetime;
  std::string receptor;
  std::string output_kind = "receptor";
  double x = 0, y = 0, z = 0;
  std::string x_repr, y_repr, z_repr;  // Python str() for CSV; empty -> repr(float)
  std::optional<double> terrain_m, land_cover;
  double concentration = 0, dry_flux = 0, wet_flux = 0;
  std::optional<double> latitude, longitude;
  Json to_json() const;
};

void write_cf_concentration(const std::string& path, const std::vector<ConcRow>& rows,
                            const std::map<std::string, std::string>& global_attributes = {});
std::vector<ConcRow> read_cf_concentration(const std::string& path);
void write_concentration_csv(const std::string& path, const std::vector<ConcRow>& rows);
std::vector<ConcRow> read_concentration_csv(const std::string& path);
std::string infer_format(const std::string& path, const std::string& requested = "auto");
void write_legacy_table(const std::string& path, const std::string& title, const std::vector<ConcRow>& rows);

struct PointTemplate {
  std::string receptor;
  double x = 0, y = 0, z = 0;
  std::optional<double> latitude, longitude;
};

// Streamed dense concentration writer (DenseConcentrationWriter).
class DenseConcentrationWriter {
 public:
  DenseConcentrationWriter(const std::string& path, const std::vector<double>& times, const std::vector<double>& x,
                           const std::vector<double>& y, const std::vector<double>& z,
                           const std::vector<PointTemplate>& points, const std::string& z_reference,
                           const std::vector<double>* latitude, const std::vector<double>* longitude,
                           const std::vector<double>* surface_altitude, const std::vector<double>* land_cover,
                           const std::map<double, std::string>& datetimes,
                           const std::map<std::string, std::string>& global_attributes = {});
  // Fields are (nz, ny, nx) maps; their chunks are compressed in parallel
  // (h5direct) when HDF5 is available, otherwise by NetCDF-C.
  void write_time(double time_value, const std::vector<double>& conc, const std::vector<double>& dry,
                  const std::vector<double>& wet, const std::vector<ConcRow>& receptor_rows);
  // Encode one (ny, nx) float64 field map exactly as the dense field
  // variables' filter pipeline (byte shuffle + deflate) stores it.  MPI ranks
  // use it to compress the maps they own before sending them to rank 0.
  static std::vector<unsigned char> encode_field_map(const double* map, std::size_t n_values);
  // Store time step ``time_value`` from field maps that are already encoded
  // with encode_field_map: ``chunks[v][k]`` is level k of concentration_field
  // (v = 0), dry_flux_field (1) and wet_flux_field (2).  Returns false, with
  // nothing written, when direct chunk writes are unavailable; the caller
  // then sends raw values to write_time.
  bool write_time_encoded(double time_value, const std::vector<std::vector<unsigned char>> (&chunks)[3],
                          const std::vector<ConcRow>& receptor_rows);
  void close();
  // True when write_time compresses chunks with the OpenMP team itself.
  bool parallel_compression() const { return direct_ != nullptr; }
  ~DenseConcentrationWriter();
  DenseConcentrationWriter(DenseConcentrationWriter&&) noexcept;
  DenseConcentrationWriter(const DenseConcentrationWriter&) = delete;
  DenseConcentrationWriter& operator=(const DenseConcentrationWriter&) = delete;

 private:
  std::size_t time_index(double time_value) const;
  bool write_receptor_slabs(std::size_t ti, const std::vector<ConcRow>& receptor_rows);
  bool write_time_direct(std::size_t ti, const std::vector<double>& conc, const std::vector<double>& dry,
                         const std::vector<double>& wet, const std::vector<double>& c, const std::vector<double>& d,
                         const std::vector<double>& w);
  std::string path_;
  NcFile file_;
  std::unique_ptr<h5direct::MapWriter> direct_;
  std::vector<double> times_;
  std::size_t nx_, ny_, nz_, npoints_;
};

}  // namespace sprtzpp
