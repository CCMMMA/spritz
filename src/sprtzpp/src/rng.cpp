// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/rng.hpp"

#include <cmath>

namespace sprtzpp {
namespace {
// SeedSequence hashing constants (NEP 19 / randomgen description).
constexpr std::uint32_t INIT_A = 0x43b0d7e5u;
constexpr std::uint32_t MULT_A = 0x931e8875u;
constexpr std::uint32_t INIT_B = 0x8b51f9ddu;
constexpr std::uint32_t MULT_B = 0x58f38dedu;
constexpr std::uint32_t MIX_MULT_L = 0xca01f9ddu;
constexpr std::uint32_t MIX_MULT_R = 0x4973f715u;
constexpr int XSHIFT = 16;
constexpr std::size_t POOL_SIZE = 4;

std::uint32_t hashmix(std::uint32_t value, std::uint32_t& hash_const) {
  value ^= hash_const;
  hash_const *= MULT_A;
  value *= hash_const;
  value ^= value >> XSHIFT;
  return value;
}

std::uint32_t mix(std::uint32_t x, std::uint32_t y) {
  std::uint32_t result = MIX_MULT_L * x - MIX_MULT_R * y;
  result ^= result >> XSHIFT;
  return result;
}

// PCG default 128-bit multiplier.
const unsigned __int128 PCG_MULT =
    (static_cast<unsigned __int128>(2549297995355413924ULL) << 64) + 4865540595714422341ULL;

// 256-layer ziggurat for the standard normal with 52-bit mantissa draws.
struct Ziggurat {
  std::uint64_t ki[256];
  double wi[256];
  double fi[256];
  Ziggurat() {
    // Layer boundaries are generated with the widest available floating type
    // (80-bit extended on x86-64) and rounded once to double.
    using real = double;
    const real m1 = 4503599627370496.0L;  // 2^52
    real dn = 3.6541528853610087963519472518;
    real tn = dn;
    const real vn = 0.0049286732339746519;
    const real q = vn / std::exp(-0.5 * dn * dn);
    ki[0] = static_cast<std::uint64_t>((dn / q) * m1);
    ki[1] = 0;
    wi[0] = static_cast<double>(q / m1);
    wi[255] = static_cast<double>(dn / m1);
    fi[0] = 1.0;
    fi[255] = static_cast<double>(std::exp(-0.5 * dn * dn));
    for (int i = 254; i >= 1; --i) {
      dn = std::sqrt(-2.0 * std::log(vn / dn + std::exp(-0.5 * dn * dn)));
      ki[i + 1] = static_cast<std::uint64_t>((dn / tn) * m1);
      tn = dn;
      fi[i] = static_cast<double>(std::exp(-0.5 * dn * dn));
      wi[i] = static_cast<double>(dn / m1);
    }
  }
};
const Ziggurat& zig() {
  static const Ziggurat table;
  return table;
}
constexpr double ZIGGURAT_NOR_R = 3.6541528853610087963519472518;
constexpr double ZIGGURAT_NOR_INV_R = 0.27366123732975827203338247596;
}  // namespace

SeedSequence::SeedSequence(std::uint64_t entropy, std::vector<std::uint32_t> spawn_key) {
  // Coerce the integer entropy into little-endian 32-bit words.
  std::vector<std::uint32_t> run_entropy;
  if (entropy == 0) run_entropy.push_back(0);
  while (entropy > 0) {
    run_entropy.push_back(static_cast<std::uint32_t>(entropy & 0xffffffffu));
    entropy >>= 32;
  }
  if (!spawn_key.empty() && run_entropy.size() < POOL_SIZE) run_entropy.resize(POOL_SIZE, 0u);
  std::vector<std::uint32_t> entropy_array = run_entropy;
  entropy_array.insert(entropy_array.end(), spawn_key.begin(), spawn_key.end());

  std::uint32_t hash_const = INIT_A;
  for (std::size_t i = 0; i < POOL_SIZE; ++i)
    pool_[i] = hashmix(i < entropy_array.size() ? entropy_array[i] : 0u, hash_const);
  for (std::size_t i_src = 0; i_src < POOL_SIZE; ++i_src)
    for (std::size_t i_dst = 0; i_dst < POOL_SIZE; ++i_dst)
      if (i_src != i_dst) pool_[i_dst] = mix(pool_[i_dst], hashmix(pool_[i_src], hash_const));
  for (std::size_t i_src = POOL_SIZE; i_src < entropy_array.size(); ++i_src)
    for (std::size_t i_dst = 0; i_dst < POOL_SIZE; ++i_dst)
      pool_[i_dst] = mix(pool_[i_dst], hashmix(entropy_array[i_src], hash_const));
}

std::vector<std::uint32_t> SeedSequence::generate_state_u32(std::size_t n_words) const {
  std::vector<std::uint32_t> state(n_words);
  std::uint32_t hash_const = INIT_B;
  for (std::size_t i = 0; i < n_words; ++i) {
    std::uint32_t data = pool_[i % POOL_SIZE];
    data ^= hash_const;
    hash_const *= MULT_B;
    data *= hash_const;
    data ^= data >> XSHIFT;
    state[i] = data;
  }
  return state;
}

std::vector<std::uint64_t> SeedSequence::generate_state_u64(std::size_t n_words) const {
  auto words = generate_state_u32(n_words * 2);
  std::vector<std::uint64_t> out(n_words);
  for (std::size_t i = 0; i < n_words; ++i)
    out[i] = static_cast<std::uint64_t>(words[2 * i]) | (static_cast<std::uint64_t>(words[2 * i + 1]) << 32);
  return out;
}

PCG64::PCG64(std::uint64_t seed, std::vector<std::uint32_t> spawn_key) {
  SeedSequence seq(seed, std::move(spawn_key));
  auto v = seq.generate_state_u64(4);
  unsigned __int128 initstate = (static_cast<unsigned __int128>(v[0]) << 64) | v[1];
  unsigned __int128 initseq = (static_cast<unsigned __int128>(v[2]) << 64) | v[3];
  state_ = 0;
  inc_ = (initseq << 1) | 1u;
  state_ = state_ * PCG_MULT + inc_;
  state_ += initstate;
  state_ = state_ * PCG_MULT + inc_;
}

std::uint64_t PCG64::next_u64() {
  state_ = state_ * PCG_MULT + inc_;
  std::uint64_t hi = static_cast<std::uint64_t>(state_ >> 64);
  std::uint64_t lo = static_cast<std::uint64_t>(state_);
  unsigned rot = static_cast<unsigned>(state_ >> 122);
  std::uint64_t x = hi ^ lo;
  return (x >> rot) | (x << ((64u - rot) & 63u));
}

double Generator::standard_normal() {
  const Ziggurat& z = zig();
  for (;;) {
    std::uint64_t r = bitgen_.next_u64();
    int idx = static_cast<int>(r & 0xff);
    r >>= 8;
    int sign = static_cast<int>(r & 0x1);
    std::uint64_t rabs = (r >> 1) & 0x000fffffffffffffULL;
    double x = static_cast<double>(rabs) * z.wi[idx];
    if (sign & 0x1) x = -x;
    if (rabs < z.ki[idx]) return x;
    if (idx == 0) {
      for (;;) {
        double xx = -ZIGGURAT_NOR_INV_R * std::log1p(-bitgen_.next_double());
        double yy = -std::log1p(-bitgen_.next_double());
        if (yy + yy > xx * xx)
          return ((rabs >> 8) & 0x1) ? -(ZIGGURAT_NOR_R + xx) : ZIGGURAT_NOR_R + xx;
      }
    } else {
      if (((z.fi[idx - 1] - z.fi[idx]) * bitgen_.next_double() + z.fi[idx]) < std::exp(-0.5 * x * x)) return x;
    }
  }
}

double Generator::lognormal(double mean, double sigma) { return std::exp(normal(mean, sigma)); }

}  // namespace sprtzpp
