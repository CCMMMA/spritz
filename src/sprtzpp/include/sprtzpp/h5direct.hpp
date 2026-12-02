// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Parallel compression of chunked NetCDF-4 map variables.
//
// NetCDF-C (and the HDF5 filter pipeline under it) compresses every chunk on
// the calling thread, which makes large NetCDF-CF products the serial
// (Amdahl) fraction of otherwise OpenMP-parallel runs.  Sprtz products store
// one horizontal (y, x) map per chunk, so the chunks of a variable are
// independent.  ``MapWriter`` reopens a file that NetCDF-C has already
// defined and closed, applies the dataset's own filter pipeline (byte
// shuffle, then zlib deflate at the dataset's level) to many chunks in
// parallel with OpenMP, and stores the encoded chunks with HDF5 direct chunk
// writes in a fixed order.  The encoded bytes are those the HDF5 filters
// would produce, so the file content (values, layout, metadata) does not
// depend on the thread count and stays readable by any NetCDF/HDF5 reader.
//
// Datasets whose pipeline, chunk shape or element type is not supported are
// written with ordinary (serial) HDF5 hyperslab writes instead.  Without HDF5
// at build time ``MapWriter::open`` returns nullptr and callers keep their
// NetCDF-C code path.
#pragma once

#include <cstddef>
#include <map>
#include <memory>
#include <mutex>
#include <string>
#include <vector>

namespace sprtzpp::h5direct {

// True when sprtzpp was built with HDF5 direct chunk writes.
bool available();
// HDF5 library version ("1.14.6") or "" when unavailable.
std::string library_version();

class MapWriter {
 public:
  // Open ``path`` read-write; nullptr when HDF5 support is unavailable or the
  // file cannot be opened.  The file must not be open in NetCDF-C.
  static std::unique_ptr<MapWriter> open(const std::string& path);
  ~MapWriter();
  MapWriter(const MapWriter&) = delete;
  MapWriter& operator=(const MapWriter&) = delete;

  // Write ``n_maps`` consecutive horizontal maps of variable ``var``
  // (dimensions (d0, ..., dk, y, x), maps indexed in row-major order of the
  // leading dimensions) starting at flat map index ``first_map``.  ``data``
  // holds n_maps * ny * nx values.  ``extent0`` grows an unlimited leading
  // dimension when needed.  Returns false (nothing is guaranteed written) on
  // HDF5 errors.
  bool write_maps(const std::string& var, std::size_t first_map, std::size_t n_maps, const double* data, std::size_t extent0);
  bool write_maps(const std::string& var, std::size_t first_map, std::size_t n_maps, const float* data, std::size_t extent0);
  // Store float64 (``element_size`` 8) or float32 (4) maps whose chunks
  // were already encoded with encode_chunk(raw, bytes, element_size,
  // shuffle, level), e.g. on other MPI ranks.  Returns false (nothing
  // written) unless the dataset has that element type and is map-chunked
  // with exactly that [shuffle] + [deflate level] pipeline; callers then
  // fall back to write_maps with the raw values.
  bool write_encoded(const std::string& var, std::size_t first_map, const std::vector<std::vector<unsigned char>>& chunks,
                     std::size_t extent0, bool shuffle, int level, std::size_t element_size = sizeof(double));
  // Write a full (small) variable or a hyperslab through the HDF5 pipeline.
  bool write_slab(const std::string& var, const std::vector<std::size_t>& start, const std::vector<std::size_t>& count,
                  const double* data);
  // Flush every completed write to disk.
  void flush();
  // Close the file (idempotent).  Returns false on HDF5 errors.
  bool close();

 private:
  MapWriter() = default;
  struct Impl;
  std::unique_ptr<Impl> impl_;
};

// Parallel read of chunked, compressed input variables (WRF files).
//
// Step 1 (serial, ``library_lock`` held): open ``path`` read-only with HDF5
// and fetch every stored chunk of each listed dataset with H5Dread_chunk,
// i.e. the compressed bytes without running the filter pipeline.
// Step 2 (OpenMP team, lock released): inflate, unshuffle and convert every
// chunk of every variable to float64 and scatter it into the row-major
// array.  The values are those the HDF5 filters and nc_get_var_double give.
// Only datasets with a native-order integer or IEEE float type, a chunked
// layout, a [shuffle] + [deflate] pipeline and all chunks allocated are
// returned; the caller reads the others through NetCDF-C.
std::map<std::string, std::vector<double>> read_variables(const std::string& path, const std::vector<std::string>& names,
                                                          std::recursive_mutex& library_lock);

// Decode one stored chunk (inverse of encode_chunk); ``n_bytes`` is the
// decoded chunk size.  Returns an empty vector on errors.  Exposed for tests.
std::vector<unsigned char> decode_chunk(const unsigned char* stored, std::size_t stored_bytes, std::size_t n_bytes,
                                        std::size_t element_size, bool shuffle, bool deflate);

// Encode one chunk exactly as the HDF5 shuffle (optional) and deflate
// filters do; exposed for unit tests.  ``level`` < 0 disables deflate.
std::vector<unsigned char> encode_chunk(const unsigned char* raw, std::size_t n_bytes, std::size_t element_size, bool shuffle,
                                        int level);

}  // namespace sprtzpp::h5direct
