// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Bit-compatible re-implementation of the random stream used by the Python
// suite: ``numpy.random.default_rng(seed)`` = SeedSequence -> PCG64 (XSL-RR
// 128/64) with the Generator methods ``random``, ``uniform``, ``normal``
// (256-layer ziggurat) and ``lognormal``.  Matching the stream makes the
// stochastic models (particles, SpritzFire) reproduce Python outputs for the
// same seed when run serially.  The algorithms follow the published
// descriptions of PCG (O'Neill 2014), SeedSequence (randomgen/NumPy NEP 19)
// and the Marsaglia-Tsang ziggurat; no third-party source is copied.
#pragma once

#include <array>
#include <cstdint>
#include <vector>

namespace sprtzpp {

class SeedSequence {
 public:
  explicit SeedSequence(std::uint64_t entropy, std::vector<std::uint32_t> spawn_key = {});
  std::vector<std::uint32_t> generate_state_u32(std::size_t n_words) const;
  std::vector<std::uint64_t> generate_state_u64(std::size_t n_words) const;

 private:
  std::array<std::uint32_t, 4> pool_{};
};

class PCG64 {
 public:
  explicit PCG64(std::uint64_t seed, std::vector<std::uint32_t> spawn_key = {});
  std::uint64_t next_u64();
  double next_double() { return static_cast<double>(next_u64() >> 11) * (1.0 / 9007199254740992.0); }

 private:
  unsigned __int128 state_ = 0;
  unsigned __int128 inc_ = 0;
};

// numpy.random.Generator subset.
class Generator {
 public:
  explicit Generator(std::uint64_t seed, std::vector<std::uint32_t> spawn_key = {}) : bitgen_(seed, std::move(spawn_key)) {}
  double random() { return bitgen_.next_double(); }
  double uniform(double low, double high) { return low + (high - low) * bitgen_.next_double(); }
  double standard_normal();
  double normal(double loc, double scale) { return loc + scale * standard_normal(); }
  double lognormal(double mean, double sigma);

 private:
  PCG64 bitgen_;
};

}  // namespace sprtzpp
