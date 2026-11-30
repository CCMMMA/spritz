// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// CPU-only build: the CUDA entry points report "no device" so every caller
// takes its OpenMP path.
#include "sprtzpp/cuda_kernels.hpp"

namespace sprtzpp::cuda {

int device_count() { return 0; }
bool select_device(int) { return false; }
const char* device_name() { return "none"; }
bool gaussian_puff_grid(const double*, std::size_t, const double*, std::size_t, const double*, std::size_t, const Puff*, std::size_t,
                        double*, double*, double*) {
  return false;
}
bool idw_apply(const double*, std::size_t, const std::int64_t*, const double*, const std::int64_t*, std::size_t, std::size_t, double*,
               std::size_t) {
  return false;
}
bool fire_ca_step(const FireStepArgs&) { return false; }

}  // namespace sprtzpp::cuda
