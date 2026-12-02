// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Hybrid and heterogeneous parallelism layer:
//   * MPI (optional, SPRTZPP_HAVE_MPI): domain / receptor / source /
//     realization decomposition with the same balanced contiguous partition
//     as ``sprtz.parallel.mpi.partition_indices``; only rank 0 writes files.
//   * OpenMP (optional, _OPENMP): rank-local loop parallelism.
//   * CUDA (optional, SPRTZPP_HAVE_CUDA): device kernels selected at run time
//     with ``--gpu-backend cuda|auto``; any device error falls back to CPU.
// Serial execution never requires MPI, OpenMP or CUDA.
#pragma once

#include <cstddef>
#include <string>
#include <utility>
#include <vector>

namespace sprtzpp {

struct Range {
  std::size_t start = 0, stop = 0;
  std::size_t size() const { return stop - start; }
};

// Balanced contiguous slice: the first n % size ranks receive one extra item.
Range partition_indices(std::size_t n_items, int size, int rank);

class Parallel {
 public:
  // mode: serial | auto | mpi.  "auto" enables MPI when launched with >1 rank.
  static void init(int* argc, char*** argv);
  static void finalize();
  // Terminate every rank (MPI_Abort) when a multi-rank job fails on one rank;
  // a no-op for serial runs. Peers may be blocked in a collective.
  static void abort(int code);
  static Parallel& instance();
  void configure(const std::string& mode);

  bool enabled() const { return enabled_; }
  int rank() const { return enabled_ ? rank_ : 0; }
  int size() const { return enabled_ ? size_ : 1; }
  bool is_root() const { return rank() == 0; }
  int world_size() const { return size_; }
  Range partition(std::size_t n) const { return partition_indices(n, size(), rank()); }

  void barrier() const;
  // In-place sum across ranks (all ranks receive the result).
  void allreduce_sum(std::vector<double>& values) const;
  void allreduce_sum(std::vector<unsigned char>& values) const;
  // In-place element-wise maximum across ranks (order-free, hence exact).
  void allreduce_max(float* values, std::size_t n) const;
  void allreduce_max(long long* values, std::size_t n) const;
  // In-place variable-size gathers: rank r owns full[displ(r), displ(r) + counts[r])
  // with displ the prefix sum of counts; every rank / only rank 0 receives all.
  void allgatherv(std::vector<double>& full, const std::vector<std::size_t>& counts) const;
  void gatherv(std::vector<double>& full, const std::vector<std::size_t>& counts) const;
  // Concatenation of every rank's ``mine`` in rank order on rank 0 (sizes
  // per rank in ``counts``); other ranks receive nothing.
  std::vector<double> gather_concat(const std::vector<double>& mine, std::vector<std::size_t>* counts = nullptr) const;
  // Personalised exchange: send[displ(r), displ(r) + send_counts[r]) goes to
  // rank r; the result concatenates the received segments in rank order.
  std::vector<double> alltoallv(const std::vector<double>& send, const std::vector<std::size_t>& send_counts,
                                std::vector<std::size_t>* recv_counts = nullptr) const;
  // Gather contiguous row blocks [start, stop) * row_len onto every rank / root.
  void allgather_rows(std::vector<double>& full, std::size_t n_rows, std::size_t row_len, Range local) const;
  void gather_rows(std::vector<double>& full, std::size_t n_rows, std::size_t row_len, Range local) const;
  void bcast(std::vector<double>& values) const;
  void bcast(std::string& text) const;
  // Point-to-point transfer of variable-length payloads (rank-local frames).
  void send(const std::vector<double>& values, int dest, int tag) const;
  void recv(std::vector<double>& values, int source, int tag) const;
  void send(const std::string& text, int dest, int tag) const;
  void recv(std::string& text, int source, int tag) const;
  // Temporarily run rank-local kernels serially (frame decomposition):
  // returns the previous state, restore it with set_enabled(previous).
  bool set_enabled(bool enabled) {
    bool previous = enabled_;
    enabled_ = enabled && size_ > 1;
    return previous;
  }

  static int omp_threads();
  static void set_omp_threads(int n);
  static bool have_mpi();
  static bool mpi_active();
  static bool have_openmp();

 private:
  bool enabled_ = false;
  int rank_ = 0, size_ = 1;
};

// GPU selection --------------------------------------------------------------
struct GPUContext {
  std::string requested = "numpy";
  std::string backend = "numpy";  // "numpy" (CPU) or "cuda"
  int device_id = 0;
  bool enabled() const { return backend == "cuda"; }
};

// mode: numpy|cpu|auto|cuda|cupy.  cuda/cupy raise when no device is usable.
GPUContext select_gpu(const std::string& mode, int rank, int device_id = -1);
bool have_cuda_build();

}  // namespace sprtzpp
