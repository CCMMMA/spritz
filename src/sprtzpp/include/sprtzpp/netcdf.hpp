// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Thin RAII layer over the NetCDF-C API that reproduces the on-disk choices
// of netCDF4-python as used by the Python suite: NETCDF4/HDF5 format,
// ``zlib=True`` -> deflate level 4 with shuffle, Python ``str`` variables ->
// NC_STRING, Python ``int`` attributes -> NC_INT64, ``float`` -> NC_DOUBLE.
#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <mutex>
#include <optional>
#include <string>
#include <vector>

namespace sprtzpp {

bool netcdf_available();
std::string netcdf_library_version();

// Process-wide lock serialising NetCDF-C (and HDF5) calls: neither library
// is thread-safe in its default build.  Every NcFile method holds it, so
// NcFile objects may be used from several OpenMP threads; only the library
// calls are serialised, not the work done with their results.
std::recursive_mutex& netcdf_mutex();

class NcFile {
 public:
  NcFile() = default;
  ~NcFile();
  NcFile(const NcFile&) = delete;
  NcFile& operator=(const NcFile&) = delete;

  static NcFile create(const std::string& path);
  static NcFile open(const std::string& path);
  // Open an existing file for appending (NC_WRITE).
  static NcFile open_write(const std::string& path);
  // Length argument of def_dim for an unlimited (record) dimension.
  static constexpr std::size_t kUnlimited = 0;
  NcFile(NcFile&& other) noexcept;
  NcFile& operator=(NcFile&& other) noexcept;
  void close();
  void sync();
  const std::string& path() const { return path_; }

  // ------------------------------------------------------------- writing
  int def_dim(const std::string& name, std::size_t len);
  int def_var(const std::string& name, int nc_type, const std::vector<std::string>& dims, bool zlib = false, int deflate_level = 4);
  void def_chunking(int varid, const std::vector<std::size_t>& chunks);
  int var_id(const std::string& name) const;  // -1 when missing
  void att_text(int varid, const std::string& name, const std::string& value);
  void att_double(int varid, const std::string& name, double value);
  void att_int64(int varid, const std::string& name, long long value);
  void att_float_array(int varid, const std::string& name, const std::vector<float>& values);
  void put_double(int varid, const std::vector<double>& values);
  void put_float(int varid, const std::vector<float>& values);
  void put_int(int varid, const std::vector<int>& values);
  void put_strings(int varid, const std::vector<std::string>& values);
  // Write a contiguous hyperslab starting at ``start`` with ``count``.
  void put_double_slab(int varid, const std::vector<std::size_t>& start, const std::vector<std::size_t>& count, const double* data);
  void put_strings_slab(int varid, std::size_t start, const std::vector<std::string>& values);  // 1-D NC_STRING

  // ------------------------------------------------------------- reading
  bool has_var(const std::string& name) const { return var_id(name) >= 0; }
  bool has_dim(const std::string& name) const;
  bool dim_unlimited(const std::string& name) const;
  std::size_t dim_len(const std::string& name) const;
  std::vector<std::string> var_names() const;
  std::vector<std::string> dim_names() const;
  std::vector<std::string> var_dims(const std::string& name) const;
  std::vector<std::size_t> var_shape(const std::string& name) const;
  int var_type(const std::string& name) const;
  // Values as float64 with netCDF4-python auto scale (scale_factor/add_offset).
  std::vector<double> get_double(const std::string& name) const;
  std::vector<std::string> get_strings(const std::string& name) const;  // NC_STRING or char arrays (last dim)
  bool has_att(const std::string& var, const std::string& name) const;  // var "" = global
  std::optional<std::string> att_string(const std::string& var, const std::string& name) const;  // Python str(getattr)
  std::vector<std::string> att_names(const std::string& var) const;
  // Read the listed numeric variables (missing names are ignored) with HDF5
  // direct chunk reads, decode their chunks with the OpenMP team and keep the
  // values for get_double, which then returns them without touching the
  // library (once per variable: the decoded buffer is moved out, and a
  // second read uses NetCDF-C).  The values equal those of nc_get_var_double.  Variables that
  // cannot be read this way (other filters, unallocated chunks, builds
  // without HDF5) are left to the ordinary path.  Returns the number of
  // variables cached.
  std::size_t prefetch(const std::vector<std::string>& names);

 private:
  std::shared_ptr<std::map<std::string, std::vector<double>>> cache_;
  [[maybe_unused]] int ncid_ = -1;
  std::string path_;
  [[maybe_unused]] bool writable_ = false;
  int varid_or_global(const std::string& var) const;
};

// NetCDF type constants re-exported to avoid including netcdf.h in headers.
namespace nct {
extern const int DOUBLE, FLOAT, INT, INT64, STRING, BYTE, CHAR;
}

}  // namespace sprtzpp
