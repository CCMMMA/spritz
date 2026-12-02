// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/parallel.hpp"

#include <algorithm>
#include <cstdlib>
#include <limits>
#include <stdexcept>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/log.hpp"

#ifdef SPRTZPP_HAVE_MPI
#include <mpi.h>
#endif
#ifdef _OPENMP
#include <omp.h>
#endif

namespace sprtzpp {

Range partition_indices(std::size_t n_items, int size, int rank) {
  if (size <= 0) throw std::invalid_argument("size must be positive");
  if (rank < 0 || rank >= size) throw std::invalid_argument("rank must be in [0, size)");
  std::size_t s = static_cast<std::size_t>(size), r = static_cast<std::size_t>(rank);
  std::size_t base = n_items / s, rem = n_items % s;
  std::size_t start = r * base + (r < rem ? r : rem);
  std::size_t stop = start + base + (r < rem ? 1 : 0);
  return {start, stop};
}

namespace {
[[maybe_unused]] bool g_mpi_initialized_here = false;
}

void Parallel::init(int* argc, char*** argv) {
#ifdef SPRTZPP_HAVE_MPI
  int initialized = 0;
  MPI_Initialized(&initialized);
  // Initialise MPI only when a launcher (mpiexec/srun) reports more than one
  // rank, or when SPRTZPP_FORCE_MPI_INIT is set.  A single-task launch (for
  // example plain ``srun`` without ``--mpi=pmix``) runs serially, which is the
  // equivalent result and avoids MPI start-up failures and costs.
  const char* size_vars[] = {"OMPI_COMM_WORLD_SIZE", "PMI_SIZE", "PMIX_SIZE", "MV2_COMM_WORLD_SIZE", "MPI_LOCALNRANKS",
                             "SLURM_STEP_NUM_TASKS"};
  bool launched = std::getenv("SPRTZPP_FORCE_MPI_INIT") != nullptr;
  for (const char* v : size_vars) {
    const char* value = std::getenv(v);
    if (value && std::strtol(value, nullptr, 10) > 1) launched = true;
  }
  if (!initialized && !launched) return;
  if (!initialized) {
    int provided = 0;
    MPI_Init_thread(argc, argv, MPI_THREAD_FUNNELED, &provided);
    g_mpi_initialized_here = true;
  }
  MPI_Comm_rank(MPI_COMM_WORLD, &instance().rank_);
  MPI_Comm_size(MPI_COMM_WORLD, &instance().size_);
  log::set_rank(instance().rank_);
#else
  (void)argc;
  (void)argv;
#endif
}

void Parallel::finalize() {
#ifdef SPRTZPP_HAVE_MPI
  if (!g_mpi_initialized_here) return;
  int finalized = 0;
  MPI_Finalized(&finalized);
  if (g_mpi_initialized_here && !finalized) MPI_Finalize();
#endif
}

void Parallel::abort(int code) {
#ifdef SPRTZPP_HAVE_MPI
  if (mpi_active() && instance().size_ > 1) MPI_Abort(MPI_COMM_WORLD, code);
#else
  (void)code;
#endif
}

Parallel& Parallel::instance() {
  static Parallel p;
  return p;
}

void Parallel::configure(const std::string& mode) {
  if (mode != "serial" && mode != "auto" && mode != "mpi") throw std::invalid_argument("parallel must be serial, auto, or mpi");
  if (mode == "serial") {
    enabled_ = false;
  } else if (mode == "mpi") {
    if (!have_mpi()) throw std::runtime_error("MPI execution requested but sprtzpp was built without MPI (SPRTZPP_ENABLE_MPI=ON)");
    enabled_ = mpi_active();
    if (!enabled_) SPRTZ_LOG_INFO("parallel=mpi requested outside an MPI launcher; running as a single serial process");
  } else {
    enabled_ = have_mpi() && size_ > 1;
  }
  // Non-root ranks of a serial run must not duplicate work or writes.
  if (!enabled_ && rank_ != 0 && size_ > 1)
    SPRTZ_LOG_WARN("rank %d of %d running with parallel=serial: every rank repeats the serial run", rank_, size_);
}

bool Parallel::mpi_active() {
#ifdef SPRTZPP_HAVE_MPI
  int initialized = 0, finalized = 0;
  MPI_Initialized(&initialized);
  MPI_Finalized(&finalized);
  return initialized && !finalized;
#else
  return false;
#endif
}

void Parallel::barrier() const {
#ifdef SPRTZPP_HAVE_MPI
  if (enabled_) MPI_Barrier(MPI_COMM_WORLD);
#endif
}

void Parallel::allreduce_sum(std::vector<double>& values) const {
#ifdef SPRTZPP_HAVE_MPI
  if (enabled_ && !values.empty())
    MPI_Allreduce(MPI_IN_PLACE, values.data(), static_cast<int>(values.size()), MPI_DOUBLE, MPI_SUM, MPI_COMM_WORLD);
#else
  (void)values;
#endif
}

void Parallel::allreduce_sum(std::vector<unsigned char>& values) const {
#ifdef SPRTZPP_HAVE_MPI
  if (enabled_ && !values.empty())
    MPI_Allreduce(MPI_IN_PLACE, values.data(), static_cast<int>(values.size()), MPI_UNSIGNED_CHAR, MPI_MAX, MPI_COMM_WORLD);
#else
  (void)values;
#endif
}

void Parallel::allreduce_max(float* values, std::size_t n) const {
#ifdef SPRTZPP_HAVE_MPI
  if (enabled_ && n > 0) MPI_Allreduce(MPI_IN_PLACE, values, static_cast<int>(n), MPI_FLOAT, MPI_MAX, MPI_COMM_WORLD);
#else
  (void)values;
  (void)n;
#endif
}

void Parallel::allreduce_max(long long* values, std::size_t n) const {
#ifdef SPRTZPP_HAVE_MPI
  if (enabled_ && n > 0) MPI_Allreduce(MPI_IN_PLACE, values, static_cast<int>(n), MPI_LONG_LONG, MPI_MAX, MPI_COMM_WORLD);
#else
  (void)values;
  (void)n;
#endif
}

#ifdef SPRTZPP_HAVE_MPI
namespace {
void counts_displs(const std::vector<std::size_t>& counts, std::vector<int>& c, std::vector<int>& d) {
  c.resize(counts.size());
  d.resize(counts.size());
  std::size_t at = 0;
  for (std::size_t r = 0; r < counts.size(); ++r) {
    if (at + counts[r] > static_cast<std::size_t>(std::numeric_limits<int>::max()))
      throw std::overflow_error("MPI gather larger than INT_MAX elements");
    c[r] = static_cast<int>(counts[r]);
    d[r] = static_cast<int>(at);
    at += counts[r];
  }
}
}  // namespace
#endif

void Parallel::allgatherv(std::vector<double>& full, const std::vector<std::size_t>& counts) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  std::vector<int> c, d;
  counts_displs(counts, c, d);
  MPI_Allgatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, full.data(), c.data(), d.data(), MPI_DOUBLE, MPI_COMM_WORLD);
#else
  (void)full;
  (void)counts;
#endif
}

void Parallel::gatherv(std::vector<double>& full, const std::vector<std::size_t>& counts) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  std::vector<int> c, d;
  counts_displs(counts, c, d);
  const std::size_t me = static_cast<std::size_t>(rank_);
  if (rank_ == 0)
    MPI_Gatherv(MPI_IN_PLACE, 0, MPI_DATATYPE_NULL, full.data(), c.data(), d.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
  else
    MPI_Gatherv(full.data() + d[me], c[me], MPI_DOUBLE, nullptr, nullptr, nullptr, MPI_DOUBLE, 0, MPI_COMM_WORLD);
#else
  (void)full;
  (void)counts;
#endif
}

std::vector<double> Parallel::gather_concat(const std::vector<double>& mine, std::vector<std::size_t>* counts) const {
  if (!enabled_) {
    if (counts) *counts = {mine.size()};
    return mine;
  }
#ifdef SPRTZPP_HAVE_MPI
  long long n = static_cast<long long>(mine.size());
  std::vector<long long> sizes(rank_ == 0 ? static_cast<std::size_t>(size_) : 0);
  MPI_Gather(&n, 1, MPI_LONG_LONG, sizes.data(), 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
  std::vector<double> out;
  std::vector<int> c, d;
  if (rank_ == 0) {
    std::vector<std::size_t> sz(sizes.begin(), sizes.end());
    counts_displs(sz, c, d);
    out.resize(static_cast<std::size_t>(d.back()) + static_cast<std::size_t>(c.back()));
    if (counts) *counts = sz;
  }
  MPI_Gatherv(mine.data(), static_cast<int>(n), MPI_DOUBLE, out.data(), c.data(), d.data(), MPI_DOUBLE, 0, MPI_COMM_WORLD);
  return out;
#else
  return mine;
#endif
}

std::vector<double> Parallel::alltoallv(const std::vector<double>& send, const std::vector<std::size_t>& send_counts,
                                        std::vector<std::size_t>* recv_counts) const {
  if (!enabled_) {
    if (recv_counts) *recv_counts = {send.size()};
    return send;
  }
#ifdef SPRTZPP_HAVE_MPI
  const std::size_t n = static_cast<std::size_t>(size_);
  std::vector<long long> sc(send_counts.begin(), send_counts.end()), rc(n);
  MPI_Alltoall(sc.data(), 1, MPI_LONG_LONG, rc.data(), 1, MPI_LONG_LONG, MPI_COMM_WORLD);
  std::vector<std::size_t> rsz(rc.begin(), rc.end());
  std::vector<int> scnt, sdis, rcnt, rdis;
  counts_displs(send_counts, scnt, sdis);
  counts_displs(rsz, rcnt, rdis);
  std::vector<double> out(static_cast<std::size_t>(rdis.back()) + static_cast<std::size_t>(rcnt.back()));
  MPI_Alltoallv(send.data(), scnt.data(), sdis.data(), MPI_DOUBLE, out.data(), rcnt.data(), rdis.data(), MPI_DOUBLE, MPI_COMM_WORLD);
  if (recv_counts) *recv_counts = rsz;
  return out;
#else
  return send;
#endif
}

void Parallel::allgather_rows(std::vector<double>& full, std::size_t n_rows, std::size_t row_len, Range local) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  std::vector<int> counts(static_cast<std::size_t>(size_)), displs(static_cast<std::size_t>(size_));
  for (int r = 0; r < size_; ++r) {
    Range rr = partition_indices(n_rows, size_, r);
    counts[static_cast<std::size_t>(r)] = static_cast<int>(rr.size() * row_len);
    displs[static_cast<std::size_t>(r)] = static_cast<int>(rr.start * row_len);
  }
  std::vector<double> mine(full.begin() + static_cast<long>(local.start * row_len), full.begin() + static_cast<long>(local.stop * row_len));
  MPI_Allgatherv(mine.data(), static_cast<int>(mine.size()), MPI_DOUBLE, full.data(), counts.data(), displs.data(), MPI_DOUBLE,
                 MPI_COMM_WORLD);
#else
  (void)full;
  (void)n_rows;
  (void)row_len;
  (void)local;
#endif
}

void Parallel::gather_rows(std::vector<double>& full, std::size_t n_rows, std::size_t row_len, Range local) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  std::vector<int> counts(static_cast<std::size_t>(size_)), displs(static_cast<std::size_t>(size_));
  for (int r = 0; r < size_; ++r) {
    Range rr = partition_indices(n_rows, size_, r);
    counts[static_cast<std::size_t>(r)] = static_cast<int>(rr.size() * row_len);
    displs[static_cast<std::size_t>(r)] = static_cast<int>(rr.start * row_len);
  }
  std::vector<double> mine(full.begin() + static_cast<long>(local.start * row_len), full.begin() + static_cast<long>(local.stop * row_len));
  MPI_Gatherv(mine.data(), static_cast<int>(mine.size()), MPI_DOUBLE, full.data(), counts.data(), displs.data(), MPI_DOUBLE, 0,
              MPI_COMM_WORLD);
#else
  (void)full;
  (void)n_rows;
  (void)row_len;
  (void)local;
#endif
}

void Parallel::bcast(std::vector<double>& values) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = static_cast<long long>(values.size());
  MPI_Bcast(&n, 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
  values.resize(static_cast<std::size_t>(n));
  if (n) MPI_Bcast(values.data(), static_cast<int>(n), MPI_DOUBLE, 0, MPI_COMM_WORLD);
#else
  (void)values;
#endif
}

void Parallel::bcast(std::string& text) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = static_cast<long long>(text.size());
  MPI_Bcast(&n, 1, MPI_LONG_LONG, 0, MPI_COMM_WORLD);
  text.resize(static_cast<std::size_t>(n));
  if (n) MPI_Bcast(&text[0], static_cast<int>(n), MPI_CHAR, 0, MPI_COMM_WORLD);
#else
  (void)text;
#endif
}

void Parallel::send(const std::vector<double>& values, int dest, int tag) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = static_cast<long long>(values.size());
  MPI_Send(&n, 1, MPI_LONG_LONG, dest, tag, MPI_COMM_WORLD);
  // Large payloads are sent in INT_MAX-safe chunks.
  const long long chunk = 1LL << 28;
  for (long long off = 0; off < n; off += chunk)
    MPI_Send(values.data() + off, static_cast<int>(std::min(chunk, n - off)), MPI_DOUBLE, dest, tag, MPI_COMM_WORLD);
#else
  (void)values;
  (void)dest;
  (void)tag;
#endif
}

void Parallel::recv(std::vector<double>& values, int source, int tag) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = 0;
  MPI_Recv(&n, 1, MPI_LONG_LONG, source, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  values.resize(static_cast<std::size_t>(n));
  const long long chunk = 1LL << 28;
  for (long long off = 0; off < n; off += chunk)
    MPI_Recv(values.data() + off, static_cast<int>(std::min(chunk, n - off)), MPI_DOUBLE, source, tag, MPI_COMM_WORLD,
             MPI_STATUS_IGNORE);
#else
  (void)values;
  (void)source;
  (void)tag;
#endif
}

void Parallel::send(const std::string& text, int dest, int tag) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = static_cast<long long>(text.size());
  MPI_Send(&n, 1, MPI_LONG_LONG, dest, tag, MPI_COMM_WORLD);
  if (n) MPI_Send(text.data(), static_cast<int>(n), MPI_CHAR, dest, tag, MPI_COMM_WORLD);
#else
  (void)text;
  (void)dest;
  (void)tag;
#endif
}

void Parallel::recv(std::string& text, int source, int tag) const {
#ifdef SPRTZPP_HAVE_MPI
  if (!enabled_) return;
  long long n = 0;
  MPI_Recv(&n, 1, MPI_LONG_LONG, source, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
  text.resize(static_cast<std::size_t>(n));
  if (n) MPI_Recv(&text[0], static_cast<int>(n), MPI_CHAR, source, tag, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
#else
  (void)text;
  (void)source;
  (void)tag;
#endif
}

int Parallel::omp_threads() {
#ifdef _OPENMP
  return omp_get_max_threads();
#else
  return 1;
#endif
}

bool Parallel::have_mpi() {
#ifdef SPRTZPP_HAVE_MPI
  return true;
#else
  return false;
#endif
}

void Parallel::set_omp_threads(int n) {
#ifdef _OPENMP
  if (n > 0) omp_set_num_threads(n);
#else
  (void)n;
#endif
}

bool Parallel::have_openmp() {
#ifdef _OPENMP
  return true;
#else
  return false;
#endif
}

bool have_cuda_build() {
#ifdef SPRTZPP_HAVE_CUDA
  return true;
#else
  return false;
#endif
}

GPUContext select_gpu(const std::string& mode_in, int rank, int device_id) {
  GPUContext ctx;
  std::string mode = mode_in.empty() ? "numpy" : mode_in;
  ctx.requested = mode;
  if (mode == "numpy" || mode == "cpu" || mode == "serial") return ctx;
  if (mode != "auto" && mode != "cuda" && mode != "cupy")
    throw std::invalid_argument("gpu backend must be numpy, cpu, auto, cuda, or cupy");
  int n = cuda::device_count();
  if (n <= 0) {
    if (mode == "auto") {
      SPRTZ_LOG_INFO("GPU backend: requested=auto resolved=numpy (no CUDA device) rank=%d", rank);
      return ctx;
    }
    throw std::runtime_error("CUDA backend requested but unavailable (no device or built without SPRTZPP_ENABLE_CUDA)");
  }
  ctx.device_id = device_id >= 0 ? device_id : rank % n;
  if (!cuda::select_device(ctx.device_id)) {
    if (mode == "auto") return ctx;
    throw std::runtime_error("CUDA device selection failed");
  }
  ctx.backend = "cuda";
  SPRTZ_LOG_INFO("GPU backend: requested=%s resolved=cuda device=%d (%s) rank=%d", mode.c_str(), ctx.device_id,
                 cuda::device_name(), rank);
  return ctx;
}

}  // namespace sprtzpp
