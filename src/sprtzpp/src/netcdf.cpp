// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/netcdf.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <stdexcept>

#include "sprtzpp/config.hpp"
#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/json.hpp"

#ifdef SPRTZPP_HAVE_NETCDF
#include <netcdf.h>
#endif

namespace sprtzpp {

std::recursive_mutex& netcdf_mutex() {
  static std::recursive_mutex m;
  return m;
}

#ifdef SPRTZPP_HAVE_NETCDF
namespace nct {
const int DOUBLE = NC_DOUBLE, FLOAT = NC_FLOAT, INT = NC_INT, INT64 = NC_INT64, STRING = NC_STRING, BYTE = NC_BYTE,
          CHAR = NC_CHAR;
}
namespace {
void check(int status, const std::string& what) {
  if (status != NC_NOERR) throw DataFormatError("NetCDF error (" + what + "): " + nc_strerror(status));
}
}  // namespace

bool netcdf_available() { return true; }
std::string netcdf_library_version() { return nc_inq_libvers(); }

NcFile::~NcFile() {
  try {
    close();
  } catch (...) {
  }
}

NcFile::NcFile(NcFile&& other) noexcept
    : cache_(std::move(other.cache_)), ncid_(other.ncid_), path_(std::move(other.path_)), writable_(other.writable_) {
  other.ncid_ = -1;
}

NcFile& NcFile::operator=(NcFile&& other) noexcept {
  if (this != &other) {
    try {
      close();
    } catch (...) {
    }
    ncid_ = other.ncid_;
    cache_ = std::move(other.cache_);
    path_ = std::move(other.path_);
    writable_ = other.writable_;
    other.ncid_ = -1;
  }
  return *this;
}

NcFile NcFile::create(const std::string& path) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  namespace fs = std::filesystem;
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  NcFile f;
  check(nc_create(path.c_str(), NC_NETCDF4 | NC_CLOBBER, &f.ncid_), "create " + path);
  f.path_ = path;
  f.writable_ = true;
  return f;
}

NcFile NcFile::open(const std::string& path) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  NcFile f;
  check(nc_open(path.c_str(), NC_NOWRITE, &f.ncid_), "open " + path);
  f.path_ = path;
  return f;
}

NcFile NcFile::open_write(const std::string& path) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  NcFile f;
  check(nc_open(path.c_str(), NC_WRITE, &f.ncid_), "open " + path);
  f.path_ = path;
  f.writable_ = true;
  return f;
}

void NcFile::close() {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  cache_.reset();
  if (ncid_ >= 0) {
    int id = ncid_;
    ncid_ = -1;
    check(nc_close(id), "close " + path_);
  }
}

void NcFile::sync() {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  if (ncid_ >= 0 && writable_) check(nc_sync(ncid_), "sync");
}

int NcFile::def_dim(const std::string& name, std::size_t len) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id;
  check(nc_def_dim(ncid_, name.c_str(), len, &id), "def_dim " + name);
  return id;
}

int NcFile::def_var(const std::string& name, int nc_type, const std::vector<std::string>& dims, bool zlib, int deflate_level) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  std::vector<int> ids;
  for (const auto& d : dims) {
    int id;
    check(nc_inq_dimid(ncid_, d.c_str(), &id), "dim " + d);
    ids.push_back(id);
  }
  int varid;
  check(nc_def_var(ncid_, name.c_str(), nc_type, static_cast<int>(ids.size()), ids.data(), &varid), "def_var " + name);
  if (zlib && nc_type != NC_STRING) check(nc_def_var_deflate(ncid_, varid, 1, 1, deflate_level), "deflate " + name);
  return varid;
}

void NcFile::def_chunking(int varid, const std::vector<std::size_t>& chunks) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_def_var_chunking(ncid_, varid, NC_CHUNKED, chunks.data()), "def_var_chunking");
}

int NcFile::var_id(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id;
  if (nc_inq_varid(ncid_, name.c_str(), &id) != NC_NOERR) return -1;
  return id;
}

void NcFile::att_text(int varid, const std::string& name, const std::string& value) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_att_text(ncid_, varid, name.c_str(), value.size(), value.c_str()), "att " + name);
}
void NcFile::att_double(int varid, const std::string& name, double value) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_att_double(ncid_, varid, name.c_str(), NC_DOUBLE, 1, &value), "att " + name);
}
void NcFile::att_int64(int varid, const std::string& name, long long value) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_att_longlong(ncid_, varid, name.c_str(), NC_INT64, 1, &value), "att " + name);
}
void NcFile::att_float_array(int varid, const std::string& name, const std::vector<float>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_att_float(ncid_, varid, name.c_str(), NC_FLOAT, values.size(), values.data()), "att " + name);
}
void NcFile::put_double(int varid, const std::vector<double>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_var_double(ncid_, varid, values.data()), "put_var");
}
void NcFile::put_float(int varid, const std::vector<float>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_var_float(ncid_, varid, values.data()), "put_var");
}
void NcFile::put_int(int varid, const std::vector<int>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_var_int(ncid_, varid, values.data()), "put_var");
}
void NcFile::put_strings(int varid, const std::vector<std::string>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  std::vector<const char*> ptrs;
  for (const auto& s : values) ptrs.push_back(s.c_str());
  check(nc_put_var_string(ncid_, varid, ptrs.data()), "put_var_string");
}
void NcFile::put_double_slab(int varid, const std::vector<std::size_t>& start, const std::vector<std::size_t>& count,
                             const double* data) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  check(nc_put_vara_double(ncid_, varid, start.data(), count.data(), data), "put_vara");
}
void NcFile::put_strings_slab(int varid, std::size_t start, const std::vector<std::string>& values) {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  std::vector<const char*> ptrs;
  for (const auto& s : values) ptrs.push_back(s.c_str());
  const std::size_t count = values.size();
  check(nc_put_vara_string(ncid_, varid, &start, &count, ptrs.data()), "put_vara_string");
}

bool NcFile::dim_unlimited(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id;
  check(nc_inq_dimid(ncid_, name.c_str(), &id), "dim " + name);
  int n = 0;
  check(nc_inq_unlimdims(ncid_, &n, nullptr), "unlimdims");
  std::vector<int> ids(static_cast<std::size_t>(n));
  if (n > 0) check(nc_inq_unlimdims(ncid_, &n, ids.data()), "unlimdims");
  return std::find(ids.begin(), ids.end(), id) != ids.end();
}

bool NcFile::has_dim(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id;
  return nc_inq_dimid(ncid_, name.c_str(), &id) == NC_NOERR;
}

std::size_t NcFile::dim_len(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id;
  check(nc_inq_dimid(ncid_, name.c_str(), &id), "dim " + name);
  std::size_t len;
  check(nc_inq_dimlen(ncid_, id, &len), "dimlen " + name);
  return len;
}

std::vector<std::string> NcFile::var_names() const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int n;
  check(nc_inq_nvars(ncid_, &n), "nvars");
  std::vector<std::string> out;
  for (int i = 0; i < n; ++i) {
    char name[NC_MAX_NAME + 1];
    check(nc_inq_varname(ncid_, i, name), "varname");
    out.emplace_back(name);
  }
  return out;
}

std::vector<std::string> NcFile::dim_names() const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int n;
  check(nc_inq_ndims(ncid_, &n), "ndims");
  std::vector<int> ids(static_cast<std::size_t>(n));
  check(nc_inq_dimids(ncid_, &n, ids.data(), 0), "dimids");
  std::vector<std::string> out;
  for (int id : ids) {
    char name[NC_MAX_NAME + 1];
    check(nc_inq_dimname(ncid_, id, name), "dimname");
    out.emplace_back(name);
  }
  return out;
}

std::vector<std::string> NcFile::var_dims(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id = var_id(name);
  if (id < 0) throw DataFormatError("missing NetCDF variable " + name);
  int nd;
  check(nc_inq_varndims(ncid_, id, &nd), "ndims " + name);
  std::vector<int> dimids(static_cast<std::size_t>(nd));
  check(nc_inq_vardimid(ncid_, id, dimids.data()), "dimids " + name);
  std::vector<std::string> out;
  for (int d : dimids) {
    char dn[NC_MAX_NAME + 1];
    check(nc_inq_dimname(ncid_, d, dn), "dimname");
    out.emplace_back(dn);
  }
  return out;
}

std::vector<std::size_t> NcFile::var_shape(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  std::vector<std::size_t> shape;
  for (const auto& d : var_dims(name)) shape.push_back(dim_len(d));
  return shape;
}

int NcFile::var_type(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id = var_id(name);
  nc_type t;
  check(nc_inq_vartype(ncid_, id, &t), "vartype " + name);
  return t;
}

std::vector<double> NcFile::get_double(const std::string& name) const {
  std::vector<double> out;
  double scale = 1.0, offset = 0.0;
  bool scaled = false;
  bool cached = false;
  {
    std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
    int id = var_id(name);
    if (id < 0) throw DataFormatError("missing NetCDF variable " + name);
    if (nc_get_att_double(ncid_, id, "scale_factor", &scale) == NC_NOERR) scaled = true;
    if (nc_get_att_double(ncid_, id, "add_offset", &offset) == NC_NOERR) scaled = true;
    cached = cache_ && cache_->count(name) > 0;
    if (!cached) {
      std::size_t n = 1;
      for (auto s : var_shape(name)) n *= s;
      out.resize(n);
      if (n) check(nc_get_var_double(ncid_, id, out.data()), "get_var " + name);
    }
  }
  // Prefetched values (decoded in parallel by prefetch) are handed over
  // without a copy: the buffer leaves the cache, so a later read of the same
  // variable takes the ordinary NetCDF-C path (same values).
  if (cached) {
    auto node = cache_->extract(name);
    out = std::move(node.mapped());
  }
  if (scaled)
    for (auto& v : out) v = v * scale + offset;
  return out;
}

std::size_t NcFile::prefetch(const std::vector<std::string>& names) {
  // Step 1: keep the numeric variables present in the file that are worth
  // decoding in parallel (at least one 2-D map); small ones stay on the
  // ordinary path.
  constexpr std::size_t kMinPrefetchElements = 4096;
  std::vector<std::string> wanted;
  {
    std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
    if (ncid_ < 0 || writable_ || !h5direct::available()) return 0;
    int format = 0;
    if (nc_inq_format(ncid_, &format) != NC_NOERR || (format != NC_FORMAT_NETCDF4 && format != NC_FORMAT_NETCDF4_CLASSIC)) return 0;
    for (const auto& n : names) {
      if (var_id(n) < 0 || (cache_ && cache_->count(n))) continue;
      if (std::find(wanted.begin(), wanted.end(), n) != wanted.end()) continue;
      const int t = var_type(n);
      if (t == NC_CHAR || t == NC_STRING) continue;
      auto shape = var_shape(n);
      std::size_t count = 1;
      for (auto d : shape) count *= d;
      if (shape.size() >= 2 && count >= kMinPrefetchElements) wanted.push_back(n);
    }
  }
  if (wanted.empty()) return 0;
  // Step 2: raw chunks are read under the lock, decoded by the OpenMP team.
  auto values = h5direct::read_variables(path_, wanted, netcdf_mutex());
  if (!cache_) cache_ = std::make_shared<std::map<std::string, std::vector<double>>>();
  std::size_t n = 0;
  for (auto& [name, data] : values) {
    (*cache_)[name] = std::move(data);
    ++n;
  }
  return n;
}

std::vector<std::string> NcFile::get_strings(const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int id = var_id(name);
  if (id < 0) throw DataFormatError("missing NetCDF variable " + name);
  auto shape = var_shape(name);
  nc_type t;
  check(nc_inq_vartype(ncid_, id, &t), "vartype");
  std::vector<std::string> out;
  if (t == NC_STRING) {
    std::size_t n = 1;
    for (auto s : shape) n *= s;
    std::vector<char*> ptrs(n, nullptr);
    if (n) check(nc_get_var_string(ncid_, id, ptrs.data()), "get_var_string " + name);
    for (auto* p : ptrs) out.emplace_back(p ? p : "");
    if (n) nc_free_string(n, ptrs.data());
    return out;
  }
  if (t == NC_CHAR) {
    std::size_t width = shape.empty() ? 1 : shape.back();
    std::size_t n = 1;
    for (std::size_t i = 0; i + 1 < shape.size(); ++i) n *= shape[i];
    std::vector<char> buf(n * width);
    if (!buf.empty()) check(nc_get_var_text(ncid_, id, buf.data()), "get_var_text " + name);
    for (std::size_t i = 0; i < n; ++i) {
      std::string s(buf.data() + i * width, width);
      s = s.substr(0, s.find('\0'));
      out.push_back(s);
    }
    return out;
  }
  throw DataFormatError("variable " + name + " is not a string variable");
}

int NcFile::varid_or_global(const std::string& var) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  if (var.empty()) return NC_GLOBAL;
  int id = var_id(var);
  if (id < 0) throw DataFormatError("missing NetCDF variable " + var);
  return id;
}

bool NcFile::has_att(const std::string& var, const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int vid = var.empty() ? NC_GLOBAL : var_id(var);
  if (vid < 0 && !var.empty()) return false;
  int attid;
  return nc_inq_attid(ncid_, vid, name.c_str(), &attid) == NC_NOERR;
}

std::optional<std::string> NcFile::att_string(const std::string& var, const std::string& name) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  if (!has_att(var, name)) return std::nullopt;
  int vid = varid_or_global(var);
  nc_type t;
  std::size_t len;
  check(nc_inq_att(ncid_, vid, name.c_str(), &t, &len), "inq_att " + name);
  if (t == NC_CHAR) {
    std::string s(len, '\0');
    if (len) check(nc_get_att_text(ncid_, vid, name.c_str(), &s[0]), "att " + name);
    return s.substr(0, s.find('\0'));
  }
  if (t == NC_STRING) {
    std::vector<char*> p(len, nullptr);
    check(nc_get_att_string(ncid_, vid, name.c_str(), p.data()), "att " + name);
    std::string s = len ? (p[0] ? p[0] : "") : "";
    nc_free_string(len, p.data());
    return s;
  }
  std::vector<double> v(len);
  check(nc_get_att_double(ncid_, vid, name.c_str(), v.data()), "att " + name);
  bool integral = t != NC_FLOAT && t != NC_DOUBLE;
  auto one = [&](double x) {
    if (integral) return std::to_string(static_cast<long long>(x));
    if (t == NC_FLOAT) return py_float_repr(static_cast<double>(static_cast<float>(x)));
    return py_float_repr(x);
  };
  if (len == 1) return one(v[0]);
  std::string s = "[";
  for (std::size_t i = 0; i < len; ++i) s += (i ? " " : "") + one(v[i]);
  return s + "]";
}

std::vector<std::string> NcFile::att_names(const std::string& var) const {
  std::lock_guard<std::recursive_mutex> nc_lock(netcdf_mutex());
  int vid = varid_or_global(var);
  int n;
  if (vid == NC_GLOBAL) check(nc_inq_natts(ncid_, &n), "natts");
  else check(nc_inq_varnatts(ncid_, vid, &n), "varnatts");
  std::vector<std::string> out;
  for (int i = 0; i < n; ++i) {
    char name[NC_MAX_NAME + 1];
    check(nc_inq_attname(ncid_, vid, i, name), "attname");
    out.emplace_back(name);
  }
  return out;
}

#else  // ---------------------------------------------------------------- no NetCDF
namespace nct {
const int DOUBLE = 6, FLOAT = 5, INT = 4, INT64 = 10, STRING = 12, BYTE = 1, CHAR = 2;
}
bool netcdf_available() { return false; }
std::string netcdf_library_version() { return "unavailable"; }
NcFile::~NcFile() = default;
NcFile::NcFile(NcFile&&) noexcept {}
NcFile& NcFile::operator=(NcFile&&) noexcept { return *this; }
[[noreturn]] static void no_nc() { throw DataFormatError("sprtzpp was built without NetCDF support"); }
NcFile NcFile::create(const std::string&) { no_nc(); }
NcFile NcFile::open(const std::string&) { no_nc(); }
NcFile NcFile::open_write(const std::string&) { no_nc(); }
void NcFile::put_strings_slab(int, std::size_t, const std::vector<std::string>&) { no_nc(); }
bool NcFile::dim_unlimited(const std::string&) const { return false; }
void NcFile::close() {}
void NcFile::sync() {}
int NcFile::def_dim(const std::string&, std::size_t) { no_nc(); }
int NcFile::def_var(const std::string&, int, const std::vector<std::string>&, bool, int) { no_nc(); }
int NcFile::var_id(const std::string&) const { return -1; }
void NcFile::att_text(int, const std::string&, const std::string&) { no_nc(); }
void NcFile::att_double(int, const std::string&, double) { no_nc(); }
void NcFile::att_int64(int, const std::string&, long long) { no_nc(); }
void NcFile::att_float_array(int, const std::string&, const std::vector<float>&) { no_nc(); }
void NcFile::put_double(int, const std::vector<double>&) { no_nc(); }
void NcFile::put_float(int, const std::vector<float>&) { no_nc(); }
void NcFile::put_int(int, const std::vector<int>&) { no_nc(); }
void NcFile::put_strings(int, const std::vector<std::string>&) { no_nc(); }
void NcFile::put_double_slab(int, const std::vector<std::size_t>&, const std::vector<std::size_t>&, const double*) { no_nc(); }
bool NcFile::has_dim(const std::string&) const { return false; }
std::size_t NcFile::dim_len(const std::string&) const { no_nc(); }
void NcFile::def_chunking(int, const std::vector<std::size_t>&) { no_nc(); }
std::vector<std::string> NcFile::var_names() const { return {}; }
std::vector<std::string> NcFile::dim_names() const { return {}; }
std::vector<std::string> NcFile::var_dims(const std::string&) const { no_nc(); }
std::vector<std::size_t> NcFile::var_shape(const std::string&) const { no_nc(); }
int NcFile::var_type(const std::string&) const { no_nc(); }
std::vector<double> NcFile::get_double(const std::string&) const { no_nc(); }
std::size_t NcFile::prefetch(const std::vector<std::string>&) { return 0; }
std::vector<std::string> NcFile::get_strings(const std::string&) const { no_nc(); }
bool NcFile::has_att(const std::string&, const std::string&) const { return false; }
std::optional<std::string> NcFile::att_string(const std::string&, const std::string&) const { return std::nullopt; }
std::vector<std::string> NcFile::att_names(const std::string&) const { return {}; }
int NcFile::varid_or_global(const std::string&) const { no_nc(); }
#endif

}  // namespace sprtzpp
