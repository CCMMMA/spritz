// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/h5direct.hpp"

#include <algorithm>
#include <atomic>
#include <cstdint>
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

std::vector<unsigned char> decode_chunk(const unsigned char* stored, std::size_t stored_bytes, std::size_t n_bytes,
                                        std::size_t element_size, bool shuffle, bool deflate) {
  // Step 1: zlib inflate (HDF5 deflate filter) into the decoded chunk size.
  std::vector<unsigned char> plain;
  if (deflate) {
#if defined(SPRTZPP_HAVE_HDF5_DIRECT)
    plain.resize(n_bytes);
    uLongf out_len = static_cast<uLongf>(n_bytes);
    if (uncompress(plain.data(), &out_len, stored, static_cast<uLong>(stored_bytes)) != Z_OK || out_len != n_bytes) return {};
#else
    return {};
#endif
  } else {
    if (stored_bytes != n_bytes) return {};
    plain.assign(stored, stored + stored_bytes);
  }
  // Step 2: undo the byte shuffle (byte j of element i was stored at
  // j * n_elements + i; a trailing partial element is unchanged).
  const std::size_t n_elem = element_size ? n_bytes / element_size : 0;
  if (!shuffle || element_size <= 1 || n_elem <= 1) return plain;
  std::vector<unsigned char> out(n_bytes);
  for (std::size_t j = 0; j < element_size; ++j) {
    const unsigned char* src = plain.data() + j * n_elem;
    unsigned char* dst = out.data() + j;
    for (std::size_t i = 0; i < n_elem; ++i) dst[i * element_size] = src[i];
  }
  const std::size_t tail = n_elem * element_size;
  if (tail < n_bytes) std::memcpy(out.data() + tail, plain.data() + tail, n_bytes - tail);
  return out;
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

  // ``pre`` (optional): chunks already encoded by encode_chunk with
  // (pre_shuffle, pre_level); they are stored as they are when the dataset
  // pipeline is exactly that one, otherwise nothing is written (false).
  template <typename T>
  bool write_maps(const std::string& var, std::size_t first, std::size_t n_maps, const T* data, std::size_t extent0, hid_t mem_type,
                  const std::vector<std::vector<unsigned char>>* pre = nullptr, bool pre_shuffle = false, int pre_level = -1) {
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
    if (pre) {
      // Pre-encoded chunks (e.g. compressed on other MPI ranks): only valid
      // for the identical filter pipeline.
      if (!direct || shuffle != pre_shuffle || level != pre_level || pre->size() != n_maps) return false;
      for (std::size_t j = 0; j < n_maps; ++j) {
        if ((*pre)[j].empty() && map_bytes > 0) return false;
        locate(first + j);
#if H5_VERSION_GE(1, 10, 3)
        if (H5Dwrite_chunk(dset.id, H5P_DEFAULT, 0, offset.data(), (*pre)[j].size(), (*pre)[j].data()) < 0) return false;
#endif
      }
      return true;
    }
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

namespace {
// Element kinds converted to float64 by the chunk reader.
enum class Kind { F32, F64, I8, U8, I16, U16, I32, U32, I64, U64 };

// One dataset fetched in step 1.
struct RawVar {
  std::string name;
  Kind kind = Kind::F32;
  std::size_t esize = 4;
  bool shuffle = false, deflate = false;
  std::vector<hsize_t> dims, cdims;
  std::vector<std::vector<hsize_t>> offsets;          // per chunk
  std::vector<std::vector<unsigned char>> stored;     // per chunk, compressed
  std::vector<double> values;                          // row-major output
  std::atomic<bool> failed{false};
};

// Element kind of an HDF5 datatype in native byte order, or false.
bool kind_of(hid_t type, Kind& kind, std::size_t& esize) {
  const H5T_class_t cls = H5Tget_class(type);
  esize = H5Tget_size(type);
  const H5T_order_t native = H5Tget_order(H5T_NATIVE_INT);
  if (H5Tget_order(type) != native && esize > 1) return false;
  if (cls == H5T_FLOAT) {
    if (H5Tequal(type, H5T_NATIVE_FLOAT) > 0) kind = Kind::F32;
    else if (H5Tequal(type, H5T_NATIVE_DOUBLE) > 0) kind = Kind::F64;
    else return false;
    return true;
  }
  if (cls != H5T_INTEGER) return false;
  const bool sign = H5Tget_sign(type) == H5T_SGN_2;
  switch (esize) {
    case 1: kind = sign ? Kind::I8 : Kind::U8; return true;
    case 2: kind = sign ? Kind::I16 : Kind::U16; return true;
    case 4: kind = sign ? Kind::I32 : Kind::U32; return true;
    case 8: kind = sign ? Kind::I64 : Kind::U64; return true;
    default: return false;
  }
}

// Step 1 for one dataset: metadata checks and raw chunk bytes.
bool fetch(hid_t file, RawVar& v) {
  Id dset(H5Dopen2(file, v.name.c_str(), H5P_DEFAULT), H5Dclose);
  if (!dset) return false;
  Id type(H5Dget_type(dset.id), H5Tclose);
  Id space(H5Dget_space(dset.id), H5Sclose);
  Id dcpl(H5Dget_create_plist(dset.id), H5Pclose);
  if (!type || !space || !dcpl || !kind_of(type.id, v.kind, v.esize)) return false;
  if (H5Pget_layout(dcpl.id) != H5D_CHUNKED) return false;
  const int rank = H5Sget_simple_extent_ndims(space.id);
  if (rank < 1) return false;
  v.dims.resize(static_cast<std::size_t>(rank));
  v.cdims.resize(v.dims.size());
  H5Sget_simple_extent_dims(space.id, v.dims.data(), nullptr);
  if (H5Pget_chunk(dcpl.id, rank, v.cdims.data()) != rank) return false;
  // Filter pipeline: optional shuffle first, then optional deflate.
  const int nf = H5Pget_nfilters(dcpl.id);
  for (int i = 0; i < nf; ++i) {
    unsigned flags = 0, cd[8] = {0}, filter_config = 0;
    std::size_t n_cd = 8;
    char fname[64];
    H5Z_filter_t fid = H5Pget_filter2(dcpl.id, static_cast<unsigned>(i), &flags, &n_cd, cd, sizeof(fname), fname, &filter_config);
    if (fid == H5Z_FILTER_SHUFFLE && i == 0 && !v.deflate) v.shuffle = true;
    else if (fid == H5Z_FILTER_DEFLATE && !v.deflate) v.deflate = true;
    else return false;
  }
  std::size_t total = 1, n_chunks = 1;
  for (std::size_t d = 0; d < v.dims.size(); ++d) {
    if (v.cdims[d] == 0) return false;
    total *= v.dims[d];
    n_chunks *= (v.dims[d] + v.cdims[d] - 1) / v.cdims[d];
  }
  if (total == 0) return false;
  // Every chunk of the grid, in row-major chunk order.
  std::vector<hsize_t> off(v.dims.size(), 0);
  v.offsets.reserve(n_chunks);
  v.stored.reserve(n_chunks);
  for (std::size_t c = 0; c < n_chunks; ++c) {
    std::size_t rem = c;
    for (std::size_t d = v.dims.size(); d-- > 0;) {
      const std::size_t nd = (v.dims[d] + v.cdims[d] - 1) / v.cdims[d];
      off[d] = (rem % nd) * v.cdims[d];
      rem /= nd;
    }
    hsize_t nbytes = 0;
    if (H5Dget_chunk_storage_size(dset.id, off.data(), &nbytes) < 0 || nbytes == 0) return false;  // unallocated: fill values
    std::vector<unsigned char> buf(static_cast<std::size_t>(nbytes));
    uint32_t mask = 0;
#if defined(H5Dread_chunk_vers) && H5Dread_chunk_vers >= 2
    // HDF5 2.x: the buffer size is passed and checked by the library.
    std::size_t buf_size = buf.size();
    if (H5Dread_chunk2(dset.id, H5P_DEFAULT, off.data(), &mask, buf.data(), &buf_size) < 0 || mask != 0 || buf_size != buf.size())
      return false;
#elif H5_VERSION_GE(1, 10, 3)
    if (H5Dread_chunk(dset.id, H5P_DEFAULT, off.data(), &mask, buf.data()) < 0 || mask != 0) return false;
#else
    return false;
#endif
    v.offsets.push_back(off);
    v.stored.push_back(std::move(buf));
  }
  v.values.assign(total, 0.0);
  return true;
}

// Convert ``n`` elements starting at chunk element ``e0`` to float64.  With
// the shuffle filter, byte j of element e sits at plane j (offset
// j * n_elem + e): the planes are read as sequential streams and each element
// is reassembled in place, which fuses unshuffling and conversion.
template <typename T>
void convert_row(const unsigned char* plain, std::size_t n_elem, bool shuffle, std::size_t e0, std::size_t n, double* out) {
  constexpr std::size_t B = sizeof(T);
  if (!shuffle || B == 1 || n_elem <= 1) {
    for (std::size_t i = 0; i < n; ++i) {
      T v;
      std::memcpy(&v, plain + (e0 + i) * B, B);
      out[i] = static_cast<double>(v);
    }
    return;
  }
  const unsigned char* planes[B];
  for (std::size_t j = 0; j < B; ++j) planes[j] = plain + j * n_elem + e0;
  for (std::size_t i = 0; i < n; ++i) {
    unsigned char b[B];
    for (std::size_t j = 0; j < B; ++j) b[j] = planes[j][i];
    T v;
    std::memcpy(&v, b, B);
    out[i] = static_cast<double>(v);
  }
}

void convert(Kind k, const unsigned char* plain, std::size_t n_elem, bool shuffle, std::size_t e0, std::size_t n, double* out) {
  switch (k) {
    case Kind::F32: return convert_row<float>(plain, n_elem, shuffle, e0, n, out);
    case Kind::F64: return convert_row<double>(plain, n_elem, shuffle, e0, n, out);
    case Kind::I8: return convert_row<std::int8_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::U8: return convert_row<std::uint8_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::I16: return convert_row<std::int16_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::U16: return convert_row<std::uint16_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::I32: return convert_row<std::int32_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::U32: return convert_row<std::uint32_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::I64: return convert_row<std::int64_t>(plain, n_elem, shuffle, e0, n, out);
    case Kind::U64: return convert_row<std::uint64_t>(plain, n_elem, shuffle, e0, n, out);
  }
}

// Step 2 for one chunk: inflate, then unshuffle, convert and scatter the
// in-bounds part row by row.
void decode_into(RawVar& v, std::size_t c) {
  const std::size_t rank = v.dims.size();
  std::size_t chunk_elems = 1;
  for (auto d : v.cdims) chunk_elems *= d;
  const std::size_t n_bytes = chunk_elems * v.esize;
  // A trailing partial element never occurs (n_bytes is a multiple of the
  // element size), so the shuffled planes cover every byte.
  auto plain = decode_chunk(v.stored[c].data(), v.stored[c].size(), n_bytes, v.esize, false, v.deflate);
  if (plain.size() != n_bytes) {
    v.failed = true;
    return;
  }
  const auto& off = v.offsets[c];
  std::vector<std::size_t> ext(rank);
  for (std::size_t d = 0; d < rank; ++d) ext[d] = static_cast<std::size_t>(std::min<hsize_t>(v.cdims[d], v.dims[d] - off[d]));
  // Walk the rows (last dimension) of the in-bounds part of the chunk.
  std::size_t rows = 1;
  for (std::size_t d = 0; d + 1 < rank; ++d) rows *= ext[d];
  std::vector<std::size_t> idx(rank, 0);
  for (std::size_t r = 0; r < rows; ++r) {
    std::size_t rem = r;
    for (std::size_t d = rank - 1; d-- > 0;) {
      idx[d] = rem % ext[d];
      rem /= ext[d];
    }
    std::size_t src = 0, dst = 0;
    for (std::size_t d = 0; d + 1 < rank; ++d) {
      src = src * v.cdims[d] + idx[d];
      dst = dst * v.dims[d] + (off[d] + idx[d]);
    }
    src = src * v.cdims[rank - 1];
    dst = dst * v.dims[rank - 1] + off[rank - 1];
    convert(v.kind, plain.data(), chunk_elems, v.shuffle, src, ext[rank - 1], v.values.data() + dst);
  }
  std::vector<unsigned char>().swap(v.stored[c]);  // release the compressed bytes
}
}  // namespace

std::map<std::string, std::vector<double>> read_variables(const std::string& path, const std::vector<std::string>& names,
                                                          std::recursive_mutex& library_lock) {
  std::vector<std::unique_ptr<RawVar>> vars;
  {
    // Step 1: serial HDF5 access under the library lock.
    std::lock_guard<std::recursive_mutex> lock(library_lock);
    QuietHdf5 quiet;
    Id file(H5Fopen(path.c_str(), H5F_ACC_RDONLY, H5P_DEFAULT), H5Fclose);
    if (!file) {
      SPRTZ_LOG_DEBUG("h5direct: cannot open %s with HDF5; reading through NetCDF-C", path.c_str());
      return {};
    }
    for (const auto& n : names) {
      auto v = std::make_unique<RawVar>();
      v->name = n;
      if (fetch(file.id, *v)) vars.push_back(std::move(v));
      else SPRTZ_LOG_DEBUG("h5direct: %s:%s is read through NetCDF-C (layout, type or filters not supported)", path.c_str(), n.c_str());
    }
  }
  // Step 2: decode every chunk of every variable with the OpenMP team.
  std::vector<std::pair<std::size_t, std::size_t>> work;
  for (std::size_t i = 0; i < vars.size(); ++i)
    for (std::size_t c = 0; c < vars[i]->stored.size(); ++c) work.emplace_back(i, c);
  const long long n_work = static_cast<long long>(work.size());
#pragma omp parallel for schedule(dynamic, 1)
  for (long long w = 0; w < n_work; ++w) decode_into(*vars[work[static_cast<std::size_t>(w)].first], work[static_cast<std::size_t>(w)].second);
  std::map<std::string, std::vector<double>> out;
  for (auto& v : vars)
    if (!v->failed) out[v->name] = std::move(v->values);
  return out;
}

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

bool MapWriter::write_encoded(const std::string& var, std::size_t first_map, const std::vector<std::vector<unsigned char>>& chunks,
                              std::size_t extent0, bool shuffle, int level, std::size_t element_size) {
  if (!impl_ || impl_->file < 0) return false;
  if (element_size == sizeof(float))
    return impl_->write_maps<float>(var, first_map, chunks.size(), nullptr, extent0, H5T_NATIVE_FLOAT, &chunks, shuffle, level);
  return element_size == sizeof(double) &&
         impl_->write_maps<double>(var, first_map, chunks.size(), nullptr, extent0, H5T_NATIVE_DOUBLE, &chunks, shuffle, level);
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
std::map<std::string, std::vector<double>> read_variables(const std::string&, const std::vector<std::string>&, std::recursive_mutex&) {
  return {};
}
std::string library_version() { return ""; }
std::unique_ptr<MapWriter> MapWriter::open(const std::string&) { return nullptr; }
MapWriter::~MapWriter() = default;
bool MapWriter::write_maps(const std::string&, std::size_t, std::size_t, const double*, std::size_t) { return false; }
bool MapWriter::write_maps(const std::string&, std::size_t, std::size_t, const float*, std::size_t) { return false; }
bool MapWriter::write_slab(const std::string&, const std::vector<std::size_t>&, const std::vector<std::size_t>&, const double*) {
  return false;
}
bool MapWriter::write_encoded(const std::string&, std::size_t, const std::vector<std::vector<unsigned char>>&, std::size_t, bool, int,
                              std::size_t) {
  return false;
}
void MapWriter::flush() {}
bool MapWriter::close() { return true; }

#endif

}  // namespace sprtzpp::h5direct
