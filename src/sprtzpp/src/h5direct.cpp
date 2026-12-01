// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/h5direct.hpp"

#include <algorithm>
#include <cstring>

#include "sprtzpp/log.hpp"

#if defined(SPRTZPP_HAVE_HDF5_DIRECT)
#include <hdf5.h>
#include <zlib.h>
#endif

#if defined(_OPENMP)
#include <omp.h>
#endif

namespace sprtzpp::h5direct {

// ------------------------------------------------------------ chunk codec
std::vector<unsigned char> encode_chunk(const unsigned char* raw, std::size_t n_bytes, std::size_t element_size, bool shuffle,
                                        int level) {
  // Step 1: byte shuffle (HDF5 H5Z_FILTER_SHUFFLE): byte j of element i moves
  // to position j * n_elements + i; trailing bytes of a partial element are
  // copied unchanged.  Elements of one byte, or a single element, are left
  // as they are, as in the HDF5 filter.
  std::vector<unsigned char> shuffled;
  const unsigned char* src = raw;
  const std::size_t n_elem = element_size ? n_bytes / element_size : 0;
  if (shuffle && element_size > 1 && n_elem > 1) {
    shuffled.resize(n_bytes);
    for (std::size_t j = 0; j < element_size; ++j) {
      unsigned char* dst = shuffled.data() + j * n_elem;
      const unsigned char* s = raw + j;
      for (std::size_t i = 0; i < n_elem; ++i) dst[i] = s[i * element_size];
    }
    const std::size_t tail = n_elem * element_size;
    if (tail < n_bytes) std::memcpy(shuffled.data() + tail, raw + tail, n_bytes - tail);
    src = shuffled.data();
  }
  if (level < 0) return shuffled.empty() ? std::vector<unsigned char>(raw, raw + n_bytes) : shuffled;
#if defined(SPRTZPP_HAVE_HDF5_DIRECT)
  // Step 2: zlib stream at the dataset's deflate level, as the HDF5 deflate
  // filter (one compress2 call over the whole chunk).
  uLongf out_len = compressBound(static_cast<uLong>(n_bytes));
  std::vector<unsigned char> out(out_len);
  if (compress2(out.data(), &out_len, src, static_cast<uLong>(n_bytes), level) != Z_OK) return {};
  out.resize(out_len);
  return out;
#else
  (void)src;
  return {};
#endif
}

#if defined(SPRTZPP_HAVE_HDF5_DIRECT)

namespace {
// Silence the HDF5 error stack for the lifetime of the guard: failures are
// reported through return values and the caller's fallback path.
class QuietHdf5 {
 public:
  QuietHdf5() {
    H5Eget_auto2(H5E_DEFAULT, &func_, &data_);
    H5Eset_auto2(H5E_DEFAULT, nullptr, nullptr);
  }
  ~QuietHdf5() { H5Eset_auto2(H5E_DEFAULT, func_, data_); }

 private:
  H5E_auto2_t func_ = nullptr;
  void* data_ = nullptr;
};

// RAII closer for HDF5 identifiers.
struct Id {
  hid_t id = H5I_INVALID_HID;
  herr_t (*closer)(hid_t) = nullptr;
  Id(hid_t i, herr_t (*c)(hid_t)) : id(i), closer(c) {}
  ~Id() {
    if (id >= 0 && closer) closer(id);
  }
  Id(const Id&) = delete;
  Id& operator=(const Id&) = delete;
  explicit operator bool() const { return id >= 0; }
};

// Largest batch of raw map bytes encoded at once (bounds peak memory).
constexpr std::size_t kMaxBatchBytes = 512ULL * 1024ULL * 1024ULL;

int max_threads() {
#if defined(_OPENMP)
  return omp_get_max_threads();
#else
  return 1;
#endif
}
}  // namespace

struct MapWriter::Impl {
  hid_t file = H5I_INVALID_HID;

  template <typename T>
  bool write_maps(const std::string& var, std::size_t first, std::size_t n_maps, const T* data, std::size_t extent0, hid_t mem_type) {
    QuietHdf5 quiet;
    Id dset(H5Dopen2(file, var.c_str(), H5P_DEFAULT), H5Dclose);
    if (!dset) return false;
    // Step 1: dataset shape; grow an unlimited leading dimension if asked.
    std::vector<hsize_t> dims, maxdims;
    {
      Id space(H5Dget_space(dset.id), H5Sclose);
      if (!space) return false;
      const int rank = H5Sget_simple_extent_ndims(space.id);
      if (rank < 2) return false;
      dims.resize(static_cast<std::size_t>(rank));
      maxdims.resize(dims.size());
      H5Sget_simple_extent_dims(space.id, dims.data(), maxdims.data());
    }
    const std::size_t rank = dims.size();
    if (rank > 2 && extent0 > dims[0]) {
      if (maxdims[0] != H5S_UNLIMITED && maxdims[0] < extent0) return false;
      dims[0] = extent0;
      if (H5Dset_extent(dset.id, dims.data()) < 0) return false;
    }
    const std::size_t ny = dims[rank - 2], nx = dims[rank - 1], map_elems = ny * nx;
    std::size_t total_maps = 1;
    for (std::size_t d = 0; d + 2 < rank; ++d) total_maps *= dims[d];
    if (first + n_maps > total_maps) return false;
    // Step 2: can the chunks be encoded here?  Chunked layout, one (y, x)
    // map per chunk, native element type and a [shuffle] + [deflate]
    // pipeline; anything else uses the HDF5 pipeline itself.
    Id dcpl(H5Dget_create_plist(dset.id), H5Pclose);
    Id ftype(H5Dget_type(dset.id), H5Tclose);
    bool direct = dcpl && ftype && H5Pget_layout(dcpl.id) == H5D_CHUNKED && H5Tequal(ftype.id, mem_type) > 0;
    bool shuffle = false;
    int level = -1;
    if (direct) {
      std::vector<hsize_t> cdims(rank);
      if (H5Pget_chunk(dcpl.id, static_cast<int>(rank), cdims.data()) != static_cast<int>(rank)) direct = false;
      for (std::size_t d = 0; direct && d + 2 < rank; ++d) direct = cdims[d] == 1;
      if (direct) direct = cdims[rank - 2] == ny && cdims[rank - 1] == nx;
      const int nf = direct ? H5Pget_nfilters(dcpl.id) : 0;
      for (int i = 0; direct && i < nf; ++i) {
        unsigned flags = 0, cd[8] = {0}, filter_config = 0;
        std::size_t n_cd = 8;
        char name[64];
        H5Z_filter_t fid = H5Pget_filter2(dcpl.id, static_cast<unsigned>(i), &flags, &n_cd, cd, sizeof(name), name, &filter_config);
        if (fid == H5Z_FILTER_SHUFFLE && i == 0) shuffle = true;
        else if (fid == H5Z_FILTER_DEFLATE && level < 0) level = n_cd > 0 ? static_cast<int>(cd[0]) : 6;
        else direct = false;
      }
    }
#if !H5_VERSION_GE(1, 10, 3)
    direct = false;  // H5Dwrite_chunk appeared in HDF5 1.10.3
#endif
    std::vector<hsize_t> offset(rank, 0);
    auto locate = [&](std::size_t m) {
      // Row-major unravel of the flat map index over the leading dimensions.
      for (std::size_t d = rank - 2; d-- > 0;) {
        offset[d] = m % dims[d];
        m /= dims[d];
      }
      offset[rank - 2] = offset[rank - 1] = 0;
    };
    const std::size_t map_bytes = map_elems * sizeof(T);
    if (!direct) {
      // Fallback: one hyperslab per map through the HDF5 filter pipeline.
      Id fspace(H5Dget_space(dset.id), H5Sclose);
      hsize_t mdims[2] = {ny, nx};
      Id mspace(H5Screate_simple(2, mdims, nullptr), H5Sclose);
      std::vector<hsize_t> count(rank, 1);
      count[rank - 2] = ny;
      count[rank - 1] = nx;
      for (std::size_t j = 0; j < n_maps; ++j) {
        locate(first + j);
        if (H5Sselect_hyperslab(fspace.id, H5S_SELECT_SET, offset.data(), nullptr, count.data(), nullptr) < 0) return false;
        if (H5Dwrite(dset.id, mem_type, mspace.id, fspace.id, H5P_DEFAULT, data + j * map_elems) < 0) return false;
      }
      return true;
    }
    // Step 3: encode batches of chunks in parallel, then store them in map
    // order with direct chunk writes (no filter pass inside HDF5).
    const std::size_t batch =
        std::max<std::size_t>(1, std::min<std::size_t>(std::max<std::size_t>(4 * static_cast<std::size_t>(max_threads()), 16),
                                                        kMaxBatchBytes / std::max<std::size_t>(map_bytes, 1)));
    std::vector<std::vector<unsigned char>> encoded;
    for (std::size_t b = 0; b < n_maps; b += batch) {
      const std::size_t nb = std::min(batch, n_maps - b);
      encoded.assign(nb, {});
      const long long nbl = static_cast<long long>(nb);
#pragma omp parallel for schedule(dynamic, 1)
      for (long long j = 0; j < nbl; ++j) {
        const auto* raw = reinterpret_cast<const unsigned char*>(data + (b + static_cast<std::size_t>(j)) * map_elems);
        encoded[static_cast<std::size_t>(j)] = encode_chunk(raw, map_bytes, sizeof(T), shuffle, level);
      }
      for (std::size_t j = 0; j < nb; ++j) {
        if (encoded[j].empty() && map_bytes > 0) return false;
        locate(first + b + j);
#if H5_VERSION_GE(1, 10, 3)
        if (H5Dwrite_chunk(dset.id, H5P_DEFAULT, 0, offset.data(), encoded[j].size(), encoded[j].data()) < 0) return false;
#endif
      }
    }
    return true;
  }
};

bool available() { return true; }

std::string library_version() {
  unsigned maj = 0, min = 0, rel = 0;
  H5get_libversion(&maj, &min, &rel);
  return std::to_string(maj) + "." + std::to_string(min) + "." + std::to_string(rel);
}

std::unique_ptr<MapWriter> MapWriter::open(const std::string& path) {
  QuietHdf5 quiet;
  hid_t f = H5Fopen(path.c_str(), H5F_ACC_RDWR, H5P_DEFAULT);
  if (f < 0) {
    SPRTZ_LOG_DEBUG("h5direct: cannot open %s with HDF5; using NetCDF-C writes", path.c_str());
    return nullptr;
  }
  std::unique_ptr<MapWriter> w(new MapWriter());
  w->impl_ = std::make_unique<Impl>();
  w->impl_->file = f;
  return w;
}

MapWriter::~MapWriter() { close(); }

bool MapWriter::write_maps(const std::string& var, std::size_t first_map, std::size_t n_maps, const double* data, std::size_t extent0) {
  return impl_ && impl_->file >= 0 && impl_->write_maps(var, first_map, n_maps, data, extent0, H5T_NATIVE_DOUBLE);
}

bool MapWriter::write_maps(const std::string& var, std::size_t first_map, std::size_t n_maps, const float* data, std::size_t extent0) {
  return impl_ && impl_->file >= 0 && impl_->write_maps(var, first_map, n_maps, data, extent0, H5T_NATIVE_FLOAT);
}

bool MapWriter::write_slab(const std::string& var, const std::vector<std::size_t>& start, const std::vector<std::size_t>& count,
                           const double* data) {
  if (!impl_ || impl_->file < 0 || start.size() != count.size() || start.empty()) return false;
  QuietHdf5 quiet;
  Id dset(H5Dopen2(impl_->file, var.c_str(), H5P_DEFAULT), H5Dclose);
  if (!dset) return false;
  Id fspace(H5Dget_space(dset.id), H5Sclose);
  if (!fspace || H5Sget_simple_extent_ndims(fspace.id) != static_cast<int>(start.size())) return false;
  std::vector<hsize_t> st(start.begin(), start.end()), ct(count.begin(), count.end());
  if (H5Sselect_hyperslab(fspace.id, H5S_SELECT_SET, st.data(), nullptr, ct.data(), nullptr) < 0) return false;
  Id mspace(H5Screate_simple(static_cast<int>(ct.size()), ct.data(), nullptr), H5Sclose);
  return H5Dwrite(dset.id, H5T_NATIVE_DOUBLE, mspace.id, fspace.id, H5P_DEFAULT, data) >= 0;
}

void MapWriter::flush() {
  if (impl_ && impl_->file >= 0) H5Fflush(impl_->file, H5F_SCOPE_GLOBAL);
}

bool MapWriter::close() {
  if (!impl_ || impl_->file < 0) return true;
  QuietHdf5 quiet;
  herr_t rc = H5Fclose(impl_->file);
  impl_->file = H5I_INVALID_HID;
  return rc >= 0;
}

#else  // ------------------------------------------- built without HDF5

struct MapWriter::Impl {};
bool available() { return false; }
std::string library_version() { return ""; }
std::unique_ptr<MapWriter> MapWriter::open(const std::string&) { return nullptr; }
MapWriter::~MapWriter() = default;
bool MapWriter::write_maps(const std::string&, std::size_t, std::size_t, const double*, std::size_t) { return false; }
bool MapWriter::write_maps(const std::string&, std::size_t, std::size_t, const float*, std::size_t) { return false; }
bool MapWriter::write_slab(const std::string&, const std::vector<std::size_t>&, const std::vector<std::size_t>&, const double*) {
  return false;
}
void MapWriter::flush() {}
bool MapWriter::close() { return true; }

#endif

}  // namespace sprtzpp::h5direct
