// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Host-side interface of the optional CUDA kernels.  When sprtzpp is built
// without CUDA these functions are stubs that report "no device"; callers
// always keep a CPU (OpenMP) path, so results never depend on a GPU.
#pragma once

#include <cstddef>
#include <cstdint>

namespace sprtzpp::cuda {

int device_count();
bool select_device(int device_id);
const char* device_name();

// Gaussian puff kernel parameters, one entry per puff (released sample).
struct Puff {
  double mass, cx, cy, cz, sx, sy, sz;
  double dry_factor;  // max(deposition_velocity, 0)
  double wet_rate;      // source wet scavenging + washout rate (s-1)
  double mixing_height; // wet flux = value * wet_rate * mixing_height
};

// Accumulate the reflected Gaussian puff ensemble on an (nz, ny, nx) grid.
// Each thread owns one grid cell and sums puffs in input order, which keeps
// the floating-point summation order of the CPU implementation.
bool gaussian_puff_grid(const double* x, std::size_t nx, const double* y, std::size_t ny, const double* levels,
                        std::size_t nz, const Puff* puffs, std::size_t n_puffs, double* conc, double* dry, double* wet);

// Apply a reusable IDW plan: out[d] = sum_k w[d,k] * src[nearest[d,k]] using
// NumPy's 8-way pairwise order, or src[exact[d]] when exact[d] >= 0.
bool idw_apply(const double* src, std::size_t n_src, const std::int64_t* nearest, const double* weights,
               const std::int64_t* exact, std::size_t n_dst, std::size_t k, double* out, std::size_t n_slices);

// One SpritzFire CA transition sweep for all realizations in "parallel" RNG
// mode (counter-based per-cell streams); see spritzfire.cpp for semantics.
// Only rows [row0, row1) (the burning bounding box padded by one cell) are
// swept and transferred; device buffers persist across steps and the static
// fuel/slope fields are uploaded once per FireFront.
struct FireStepArgs {
  int ny, nx, realizations;
  const std::int8_t* fuel;
  const float* slope;      // (ny, nx, 8)
  const float* wind_speed; // (ny, nx)
  const float* wind_dir;   // (ny, nx)
  const float* moisture;   // (ny, nx)
  std::uint8_t* burning;   // (R, ny, nx)
  float* pending;          // (R, ny, nx)
  float* ros_grid;         // (ny, nx) max-reduced
  double t, dt, dx;
  int ros_model_wang;
  std::uint64_t seed, step;
  int row0 = 0, row1 = -1;  // active rows; row1 < 0 means all rows
  std::uint64_t real_offset = 0;  // global index of the first realization (MPI split)
};
bool fire_ca_step(const FireStepArgs& args);

}  // namespace sprtzpp::cuda
