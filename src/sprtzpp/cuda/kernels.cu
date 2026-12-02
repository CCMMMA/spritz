// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// CUDA kernels.  Each thread owns one output element and accumulates in the
// same order as the CPU loop; the build uses -fmad=false so no fused
// multiply-add changes rounding.  Device math functions (exp, cos, tan) are
// accurate to a few ulp, so GPU results agree with the CPU to round-off.
// Every entry point returns false on any CUDA error and the caller falls
// back to the OpenMP implementation.
#include <cuda_runtime.h>

#include <cstdio>
#include <vector>

#include "sprtzpp/cuda_kernels.hpp"
#include "sprtzpp/physics.hpp"

namespace sprtzpp::cuda {

namespace {
char g_name[256] = "none";

bool ok(cudaError_t e) { return e == cudaSuccess; }

template <typename T>
struct DeviceBuffer {
  T* ptr = nullptr;
  std::size_t n = 0;
  DeviceBuffer() = default;
  DeviceBuffer(const DeviceBuffer&) = delete;
  DeviceBuffer& operator=(const DeviceBuffer&) = delete;
  void reset() {
    if (ptr) cudaFree(ptr);
    ptr = nullptr;
    n = 0;
  }
  bool alloc(std::size_t count) {
    reset();
    n = count;
    return count == 0 || ok(cudaMalloc(&ptr, count * sizeof(T)));
  }
  bool upload(const T* host) { return n == 0 || ok(cudaMemcpy(ptr, host, n * sizeof(T), cudaMemcpyHostToDevice)); }
  bool download(T* host) const { return n == 0 || ok(cudaMemcpy(host, ptr, n * sizeof(T), cudaMemcpyDeviceToHost)); }
  ~DeviceBuffer() {
    if (ptr) cudaFree(ptr);
  }
};

__global__ void puff_grid_kernel(const double* x, int nx, const double* y, int ny, const double* z, int nz, const Puff* puffs,
                                 long n_puffs, double two_pi_15, double* conc, double* dry, double* wet) {
  long idx = static_cast<long>(blockIdx.x) * blockDim.x + threadIdx.x;
  long total = static_cast<long>(nx) * ny * nz;
  if (idx >= total) return;
  int i = static_cast<int>(idx % nx);
  int j = static_cast<int>((idx / nx) % ny);
  int k = static_cast<int>(idx / (static_cast<long>(nx) * ny));
  double c = 0.0, d = 0.0, w = 0.0;
  for (long p = 0; p < n_puffs; ++p) {
    const Puff& pf = puffs[p];
    double v = physics::gaussian_puff(pf.mass, x[i], y[j], z[k], pf.cx, pf.cy, pf.cz, pf.sx, pf.sy, pf.sz, two_pi_15);
    c += v;
    d += v * pf.dry_factor;
    w += v * pf.wet_rate * pf.mixing_height;
  }
  conc[idx] = c;
  dry[idx] = d;
  wet[idx] = w;
}

// NumPy pairwise sum for n <= 8 blocks of the IDW products (k is small).
__device__ double pairwise_small(const double* a, int n) {
  if (n < 8) {
    double r = 0.0;
    for (int i = 0; i < n; ++i) r += a[i];
    return r;
  }
  double r[8];
  for (int j = 0; j < 8; ++j) r[j] = a[j];
  int i = 8;
  for (; i < n - (n % 8); i += 8)
    for (int j = 0; j < 8; ++j) r[j] += a[i + j];
  double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
  for (; i < n; ++i) res += a[i];
  return res;
}

__global__ void idw_kernel(const double* src, long n_src, const long long* nearest, const double* weights, const long long* exact, long n_dst,
                           int k, double* out, long n_slices) {
  long idx = static_cast<long>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (idx >= n_dst * n_slices) return;
  long s = idx / n_dst, d = idx % n_dst;
  const double* sl = src + s * n_src;
  if (exact[d] >= 0) {
    out[idx] = sl[exact[d]];
    return;
  }
  double prod[64];
  for (int j = 0; j < k; ++j) prod[j] = weights[d * k + j] * sl[nearest[d * k + j]];
  out[idx] = pairwise_small(prod, k);
}

__constant__ double c_ros[7] = {0.000, 0.025, 0.042, 0.058, 0.075, 0.017, 0.008};
__constant__ double c_pnom[49] = {0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.00, 0.30, 0.35, 0.25, 0.40, 0.20, 0.15,
                                  0.00, 0.40, 0.55, 0.45, 0.60, 0.35, 0.25, 0.00, 0.35, 0.45, 0.50, 0.50, 0.30, 0.20,
                                  0.00, 0.55, 0.65, 0.55, 0.75, 0.45, 0.35, 0.00, 0.25, 0.30, 0.25, 0.35, 0.20, 0.15,
                                  0.00, 0.15, 0.20, 0.15, 0.25, 0.12, 0.10};
// Row index increases northward, as in the host CA (neighbour k at bearing k * 45 deg).
__constant__ int c_dr[8] = {1, 1, 0, -1, -1, -1, 0, 1};
__constant__ int c_dc[8] = {0, 1, 1, 1, 0, -1, -1, -1};

__device__ unsigned long long mix64(unsigned long long z) {
  z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
  z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
  return z ^ (z >> 31);
}

__device__ double fire_factor(double base_or_ros, double bearing, double wd, double ws, double slope, double fmc, int wang) {
  const double PI = 3.141592653589793;
  double fw = wang ? exp(0.1783 * ws * cos(bearing - wd)) : 1.0 + 0.045 * ws * fmax(0.0, cos(bearing - wd));
  double t = tan(slope * (PI / 180.0));
  double fs = fmax(0.1, 1.0 + 3.533 * (t * t));
  double fm = exp(-0.014 * fmc * 100.0);
  return base_or_ros * fw * fs * fm;
}

__global__ void fire_kernel(FireStepArgs a, float* ros_real) {
  // One thread per (realization, target cell) of the active rows.
  long q = static_cast<long>(blockIdx.x) * blockDim.x + threadIdx.x;
  long plane = static_cast<long>(a.ny) * a.nx;
  long wplane = static_cast<long>(a.row1 - a.row0) * a.nx;
  if (q >= wplane * a.realizations) return;
  long real = q / wplane, tgt = static_cast<long>(a.row0) * a.nx + q % wplane, off = real * plane;
  float limit = static_cast<float>(a.t + a.dt);
  ros_real[q] = 0.0f;
  if (a.burning[off + tgt] || a.pending[off + tgt] <= limit) return;
  int fj = a.fuel[tgt];
  if (fj == 0) return;
  const double PI = 3.141592653589793;
  int nr = static_cast<int>(tgt / a.nx), nc = static_cast<int>(tgt % a.nx);
  float best = 0.0f, pend = a.pending[off + tgt];
  for (int k = 0; k < 8; ++k) {
    int r = nr - c_dr[k], c = nc - c_dc[k];
    // Rows outside the active window hold no burning cell (and may be stale on the device).
    if (r < a.row0 || r >= a.row1 || c < 0 || c >= a.nx) continue;
    long src = static_cast<long>(r) * a.nx + c;
    if (!a.burning[off + src]) continue;
    double bearing = k * (PI / 4);
    double sl = a.slope[src * 8 + k];
    double base = c_pnom[a.fuel[src] * 7 + fj];
    if (base <= 0.0) continue;
    double p = fmin(1.0, fire_factor(base, bearing, a.wind_dir[tgt], a.wind_speed[tgt], sl, a.moisture[tgt], a.ros_model_wang));
    unsigned long long h = mix64(a.seed + 0x9E3779B97F4A7C15ULL * (a.step + 1));
    h = mix64(h ^ (static_cast<unsigned long long>(real + static_cast<long>(a.real_offset)) * 0xD1B54A32D192ED03ULL));
    h = mix64(h ^ (static_cast<unsigned long long>(src) * 8 + k));
    double u = static_cast<double>(h >> 11) * (1.0 / 9007199254740992.0);
    if (u >= p) continue;
    double rj = c_ros[fj] < 1e-9 ? 0.0 : fmax(1e-5, fire_factor(c_ros[fj], bearing, a.wind_dir[tgt], a.wind_speed[tgt], sl, a.moisture[tgt], a.ros_model_wang));
    best = fmaxf(best, static_cast<float>(rj));
    double tt = a.dx * ((k % 2) ? 1.4142135623730951 : 1.0) / fmax(rj, 1e-5);
    pend = fminf(pend, static_cast<float>(a.t + tt));
  }
  a.pending[off + tgt] = pend;
  ros_real[q] = best;
}

// Maximum rate of spread over realizations (order-free, so bit-identical).
__global__ void fire_ros_max_kernel(const float* ros_real, long wplane, int realizations, float* ros_window) {
  long cell = static_cast<long>(blockIdx.x) * blockDim.x + threadIdx.x;
  if (cell >= wplane) return;
  float best = 0.0f;
  for (int r = 0; r < realizations; ++r) {
    float v = ros_real[static_cast<long>(r) * wplane + cell];
    best = best > v ? best : v;
  }
  ros_window[cell] = best;
}

int blocks_for(long n, int threads) { return static_cast<int>((n + threads - 1) / threads); }
}  // namespace

int device_count() {
  int n = 0;
  if (!ok(cudaGetDeviceCount(&n))) return 0;
  return n;
}

bool select_device(int id) {
  if (!ok(cudaSetDevice(id))) return false;
  cudaDeviceProp prop;
  if (ok(cudaGetDeviceProperties(&prop, id))) std::snprintf(g_name, sizeof(g_name), "%s", prop.name);
  return true;
}

const char* device_name() { return g_name; }

bool gaussian_puff_grid(const double* x, std::size_t nx, const double* y, std::size_t ny, const double* levels, std::size_t nz,
                        const Puff* puffs, std::size_t n_puffs, double* conc, double* dry, double* wet) {
  const std::size_t total = nx * ny * nz;
  DeviceBuffer<double> dx, dy, dz, dc, dd, dw;
  DeviceBuffer<Puff> dp;
  if (!(dx.alloc(nx) && dy.alloc(ny) && dz.alloc(nz) && dp.alloc(n_puffs) && dc.alloc(total) && dd.alloc(total) && dw.alloc(total)))
    return false;
  if (!(dx.upload(x) && dy.upload(y) && dz.upload(levels) && dp.upload(puffs))) return false;
  if (total == 0) return true;
  puff_grid_kernel<<<blocks_for(static_cast<long>(total), 256), 256>>>(dx.ptr, static_cast<int>(nx), dy.ptr, static_cast<int>(ny), dz.ptr,
                                                                       static_cast<int>(nz), dp.ptr, static_cast<long>(n_puffs),
                                                                       physics::two_pi_pow_1_5(), dc.ptr, dd.ptr, dw.ptr);
  if (!ok(cudaGetLastError()) || !ok(cudaDeviceSynchronize())) return false;
  return dc.download(conc) && dd.download(dry) && dw.download(wet);
}

bool idw_apply(const double* src, std::size_t n_src, const std::int64_t* nearest, const double* weights, const std::int64_t* exact,
               std::size_t n_dst, std::size_t k, double* out, std::size_t n_slices) {
  if (k > 64) return false;
  DeviceBuffer<double> ds, dw, dout;
  DeviceBuffer<long long> dn, de;
  if (!(ds.alloc(n_src * n_slices) && dw.alloc(n_dst * k) && dn.alloc(n_dst * k) && de.alloc(n_dst) && dout.alloc(n_dst * n_slices)))
    return false;
  if (!(ds.upload(src) && dw.upload(weights) && dn.upload(reinterpret_cast<const long long*>(nearest)) &&
        de.upload(reinterpret_cast<const long long*>(exact))))
    return false;
  long total = static_cast<long>(n_dst * n_slices);
  if (total == 0) return true;
  idw_kernel<<<blocks_for(total, 256), 256>>>(ds.ptr, static_cast<long>(n_src), dn.ptr, dw.ptr, de.ptr, static_cast<long>(n_dst),
                                              static_cast<int>(k), dout.ptr, static_cast<long>(n_slices));
  if (!ok(cudaGetLastError()) || !ok(cudaDeviceSynchronize())) return false;
  return dout.download(out);
}

namespace {
// Device state reused across CA steps (allocation and the static fields cost
// far more than one sweep). Intentionally leaked: freeing during static
// destruction can run after the CUDA runtime has shut down.
struct FireDeviceState {
  std::size_t plane = 0, total = 0;
  const void* fuel_src = nullptr;
  const void* slope_src = nullptr;
  DeviceBuffer<std::int8_t> fuel;
  DeviceBuffer<float> slope, ws, wd, mst, pend, ros_real, ros_window;
  DeviceBuffer<std::uint8_t> burn;
  bool reserve(std::size_t p, std::size_t t) {
    if (p == plane && t == total && (p == 0 || fuel.ptr != nullptr)) return true;
    // alloc() releases any previous buffer; force a fresh upload of the static fields.
    fuel_src = slope_src = nullptr;
    plane = p;
    total = t;
    if (fuel.alloc(p) && slope.alloc(p * 8) && ws.alloc(p) && wd.alloc(p) && mst.alloc(p) && pend.alloc(t) && ros_real.alloc(t) &&
        ros_window.alloc(p) && burn.alloc(t))
      return true;
    plane = total = 0;  // incomplete: retry the allocation on the next call
    fuel.reset();
    return false;
  }
};
FireDeviceState* fire_state() {
  static FireDeviceState* state = new FireDeviceState();
  return state;
}

// Copy rows [row0, row1) of every realization plane between host and device.
template <typename T>
bool copy_rows(T* dst, const T* src, std::size_t plane, std::size_t row_offset, std::size_t row_elems, int realizations, cudaMemcpyKind kind) {
  if (row_elems == 0 || realizations == 0) return true;
  return ok(cudaMemcpy2D(dst + row_offset, plane * sizeof(T), src + row_offset, plane * sizeof(T), row_elems * sizeof(T),
                         static_cast<std::size_t>(realizations), kind));
}
}  // namespace

bool fire_ca_step(const FireStepArgs& a) {
  const std::size_t plane = static_cast<std::size_t>(a.ny) * a.nx, total = plane * a.realizations;
  const int row0 = a.row1 < 0 ? 0 : a.row0, row1 = a.row1 < 0 ? a.ny : a.row1;
  if (row1 <= row0) return true;
  FireDeviceState& st = *fire_state();
  if (!st.reserve(plane, total)) return false;
  // Static fields: upload once per FireFront (identified by its host buffers).
  if (st.fuel_src != a.fuel || st.slope_src != a.slope) {
    if (!(st.fuel.upload(a.fuel) && st.slope.upload(a.slope))) return false;
    st.fuel_src = a.fuel;
    st.slope_src = a.slope;
  }
  const std::size_t off = static_cast<std::size_t>(row0) * a.nx, wplane = static_cast<std::size_t>(row1 - row0) * a.nx;
  // Forcing (may change between steps) and the ensemble state of the active rows.
  if (!(copy_rows(st.ws.ptr, a.wind_speed, plane, off, wplane, 1, cudaMemcpyHostToDevice) &&
        copy_rows(st.wd.ptr, a.wind_dir, plane, off, wplane, 1, cudaMemcpyHostToDevice) &&
        copy_rows(st.mst.ptr, a.moisture, plane, off, wplane, 1, cudaMemcpyHostToDevice) &&
        copy_rows(st.burn.ptr, a.burning, plane, off, wplane, a.realizations, cudaMemcpyHostToDevice) &&
        copy_rows(st.pend.ptr, a.pending, plane, off, wplane, a.realizations, cudaMemcpyHostToDevice)))
    return false;
  FireStepArgs d = a;
  d.fuel = st.fuel.ptr;
  d.slope = st.slope.ptr;
  d.wind_speed = st.ws.ptr;
  d.wind_dir = st.wd.ptr;
  d.moisture = st.mst.ptr;
  d.burning = st.burn.ptr;
  d.pending = st.pend.ptr;
  d.row0 = row0;
  d.row1 = row1;
  const long work = static_cast<long>(wplane) * a.realizations;
  fire_kernel<<<blocks_for(work, 256), 256>>>(d, st.ros_real.ptr);
  fire_ros_max_kernel<<<blocks_for(static_cast<long>(wplane), 256), 256>>>(st.ros_real.ptr, static_cast<long>(wplane), a.realizations,
                                                                           st.ros_window.ptr);
  if (!ok(cudaGetLastError()) || !ok(cudaDeviceSynchronize())) return false;
  if (!copy_rows(a.pending, st.pend.ptr, plane, off, wplane, a.realizations, cudaMemcpyDeviceToHost)) return false;
  return ok(cudaMemcpy(a.ros_grid + off, st.ros_window.ptr, wplane * sizeof(float), cudaMemcpyDeviceToHost));
}

}  // namespace sprtzpp::cuda
