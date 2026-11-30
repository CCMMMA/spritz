// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// NumPy-equivalent reductions and finite differences.  Reductions reproduce
// NumPy's documented pairwise summation (8-way unrolled blocks of up to 128
// elements, recursive halving above) so means and sums agree bit-for-bit with
// the Python implementation on contiguous float64 data.
#pragma once

#include <cmath>
#include <cstddef>
#include <limits>
#include <vector>

namespace sprtzpp::num {

inline double pairwise_sum(const double* a, std::size_t n, std::size_t stride = 1) {
  if (n < 8) {
    double res = 0.0;
    for (std::size_t i = 0; i < n; ++i) res += a[i * stride];
    return res;
  }
  if (n <= 128) {
    double r[8];
    for (int j = 0; j < 8; ++j) r[j] = a[static_cast<std::size_t>(j) * stride];
    std::size_t i = 8;
    for (; i < n - (n % 8); i += 8)
      for (int j = 0; j < 8; ++j) r[j] += a[(i + static_cast<std::size_t>(j)) * stride];
    double res = ((r[0] + r[1]) + (r[2] + r[3])) + ((r[4] + r[5]) + (r[6] + r[7]));
    for (; i < n; ++i) res += a[i * stride];
    return res;
  }
  std::size_t n2 = n / 2;
  n2 -= n2 % 8;
  return pairwise_sum(a, n2, stride) + pairwise_sum(a + n2 * stride, n - n2, stride);
}

inline double sum(const std::vector<double>& v) { return pairwise_sum(v.data(), v.size()); }
inline double mean(const std::vector<double>& v) { return v.empty() ? std::nan("") : sum(v) / static_cast<double>(v.size()); }

// np.nanmean: NaN replaced with 0 for the sum, divided by the finite count.
inline double nanmean(const double* a, std::size_t n) {
  std::vector<double> tmp(a, a + n);
  std::size_t cnt = 0;
  for (auto& x : tmp) {
    if (std::isnan(x)) x = 0.0;
    else ++cnt;
  }
  if (cnt == 0) return std::nan("");
  return pairwise_sum(tmp.data(), n) / static_cast<double>(cnt);
}
inline double nanmean(const std::vector<double>& v) { return nanmean(v.data(), v.size()); }

// np.nanstd (ddof=0).
inline double nanstd(const double* a, std::size_t n) {
  double avg = nanmean(a, n);
  std::vector<double> sq(n, 0.0);
  std::size_t cnt = 0;
  for (std::size_t i = 0; i < n; ++i) {
    if (std::isnan(a[i])) continue;
    double d = a[i] - avg;
    sq[i] = d * d;
    ++cnt;
  }
  if (cnt == 0) return std::nan("");
  return std::sqrt(pairwise_sum(sq.data(), n) / static_cast<double>(cnt));
}
inline double nanstd(const std::vector<double>& v) { return nanstd(v.data(), v.size()); }

inline double nanmax(const double* a, std::size_t n) {
  double m = -std::numeric_limits<double>::infinity();
  bool any = false;
  for (std::size_t i = 0; i < n; ++i)
    if (!std::isnan(a[i])) {
      m = any ? std::fmax(m, a[i]) : a[i];
      any = true;
    }
  return any ? m : std::nan("");
}
inline double nanmin(const double* a, std::size_t n) {
  double m = std::numeric_limits<double>::infinity();
  bool any = false;
  for (std::size_t i = 0; i < n; ++i)
    if (!std::isnan(a[i])) {
      m = any ? std::fmin(m, a[i]) : a[i];
      any = true;
    }
  return any ? m : std::nan("");
}
inline double nanmax(const std::vector<double>& v) { return nanmax(v.data(), v.size()); }
inline double nanmin(const std::vector<double>& v) { return nanmin(v.data(), v.size()); }

// np.gradient(f, dy, dx) for a C-ordered (ny, nx) field: second-order
// central differences inside, first-order one-sided at the edges.
inline void gradient2d(const double* f, std::size_t ny, std::size_t nx, double dy, double dx, std::vector<double>& gy,
                       std::vector<double>& gx) {
  gy.assign(ny * nx, 0.0);
  gx.assign(ny * nx, 0.0);
  for (std::size_t j = 0; j < ny; ++j)
    for (std::size_t i = 0; i < nx; ++i) {
      std::size_t k = j * nx + i;
      if (nx > 1) {
        if (i == 0) gx[k] = (f[k + 1] - f[k]) / dx;
        else if (i == nx - 1) gx[k] = (f[k] - f[k - 1]) / dx;
        else gx[k] = (f[k + 1] - f[k - 1]) / (2.0 * dx);
      }
      if (ny > 1) {
        if (j == 0) gy[k] = (f[k + nx] - f[k]) / dy;
        else if (j == ny - 1) gy[k] = (f[k] - f[k - nx]) / dy;
        else gy[k] = (f[k + nx] - f[k - nx]) / (2.0 * dy);
      }
    }
}

inline double clip(double v, double lo, double hi) { return v < lo ? lo : (v > hi ? hi : v); }

// Python modulo for floats (sign of divisor).
inline double pymod(double a, double b) {
  double r = std::fmod(a, b);
  if (r != 0.0 && ((r < 0) != (b < 0))) r += b;
  return r;
}

// (270 - degrees(arctan2(v, u))) % 360 : meteorological direction.
inline double wind_from_direction(double u, double v) {
  return pymod(270.0 - std::atan2(v, u) * (180.0 / 3.14159265358979323846), 360.0);
}

}  // namespace sprtzpp::num
