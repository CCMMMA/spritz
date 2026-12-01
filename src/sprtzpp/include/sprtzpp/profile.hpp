// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Coarse wall-clock phase profiler.  Model drivers wrap their main phases
// (input, compute kernels, serial bookkeeping, output) in ``ScopedPhase``;
// the accumulated seconds are logged at DEBUG level (``--verbose``) when the
// command finishes:
//   ... DEBUG sprtzpp[rank 0]: phase particles.advect: 1.234 s (24 calls)
// The profiler only reads a monotonic clock at phase boundaries, so it is
// always on and does not perturb results.  It is meant for strong-scaling
// analysis (``tools/sprtzpp_openmp_scaling.py``): phases whose time does not
// shrink with OpenMP threads are the serial (Amdahl) fraction.
#pragma once

#include <chrono>
#include <string>

namespace sprtzpp::profile {

// Add ``seconds`` to the named phase (thread-safe).
void add(const std::string& name, double seconds);
// Log every phase in first-use order at DEBUG level and clear the table.
void report();

class ScopedPhase {
 public:
  explicit ScopedPhase(std::string name) : name_(std::move(name)), start_(std::chrono::steady_clock::now()) {}
  ~ScopedPhase() { stop(); }
  ScopedPhase(const ScopedPhase&) = delete;
  ScopedPhase& operator=(const ScopedPhase&) = delete;
  // End the phase early (idempotent).
  void stop() {
    if (done_) return;
    done_ = true;
    add(name_, std::chrono::duration<double>(std::chrono::steady_clock::now() - start_).count());
  }

 private:
  std::string name_;
  std::chrono::steady_clock::time_point start_;
  bool done_ = false;
};

}  // namespace sprtzpp::profile
