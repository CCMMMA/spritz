// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Screening dispersion physics equivalent to ``sprtz.core.physics``.  Every
// expression keeps the Python operation order so results agree bit for bit
// (the build disables floating-point contraction).
#pragma once

#include <algorithm>
#include <cctype>
#include <cmath>
#include <string>

#ifdef __CUDACC__
#define SPRTZ_HD __host__ __device__
#else
#define SPRTZ_HD
#endif

namespace sprtzpp::physics {

constexpr double PI = 3.141592653589793;
constexpr double GRAVITY = 9.80665;
constexpr double POSITIVE_FLOOR = 1.0e-12;

struct Sigmas {
  double sigma_x, sigma_y, sigma_z;
};

inline double positive(double v, double floor = POSITIVE_FLOOR) { return std::max(v, floor); }

// Python ``math.hypot`` with two or three arguments.
inline double hypot3(double a, double b, double c) {
  // CPython math.hypot(*args) uses a scaled, compensated algorithm; for the
  // common case where one argument is zero it reduces to hypot of the others.
  if (c == 0.0) return std::hypot(a, b);
  if (b == 0.0) return std::hypot(a, c);
  if (a == 0.0) return std::hypot(b, c);
  return std::hypot(std::hypot(a, b), c);
}

inline void pasquill_coefficients(char stability, double& ay, double& az) {
  switch (std::toupper(static_cast<unsigned char>(stability))) {
    case 'A': ay = 0.22; az = 0.20; return;
    case 'B': ay = 0.16; az = 0.12; return;
    case 'C': ay = 0.11; az = 0.08; return;
    case 'E': ay = 0.06; az = 0.03; return;
    case 'F': ay = 0.04; az = 0.016; return;
    default: ay = 0.08; az = 0.06; return;
  }
}

inline char stability_class(const std::string& s) {
  if (s.size() != 1) return 'D';
  char c = static_cast<char>(std::toupper(static_cast<unsigned char>(s[0])));
  return (c >= 'A' && c <= 'F') ? c : 'D';
}

inline void pasquill_sigmas(double distance_m, char stability, double& sy, double& sz) {
  double x = std::max(distance_m, 1.0);
  double ay, az;
  pasquill_coefficients(stability, ay, az);
  sy = ay * x * std::pow(1 + 0.0001 * x, -0.5);
  sz = az * x;
}

inline Sigmas dispersion_parameters(double travel_distance_m, char stability, const double* elapsed_s, double initial_sigma_y,
                                    double initial_sigma_z, double source_width, double source_length, double source_height) {
  double x = std::max(travel_distance_m, 1.0);
  double sy, sz;
  pasquill_sigmas(x, stability, sy, sz);
  const double sqrt12 = std::sqrt(12.0);
  double wl = std::max(source_width, source_length);
  double finite_y = wl > 0 ? wl / sqrt12 : 0.0;
  double finite_x = source_length > 0 ? source_length / sqrt12 : finite_y;
  double finite_z = source_height > 0 ? source_height / sqrt12 : 0.0;
  double turbulent_x = elapsed_s == nullptr ? sy : std::max({sy, 0.10 * x, 0.1 * std::sqrt(std::max(*elapsed_s, 1.0))});
  return Sigmas{positive(std::hypot(turbulent_x, finite_x)), positive(hypot3(sy, initial_sigma_y, finite_y)),
                positive(hypot3(sz, initial_sigma_z, finite_z))};
}

inline double plume_rise_briggs(double wind_speed, double stack_diameter, double exit_velocity, double exit_temperature,
                                double ambient_temperature, double heat_release, double downwind_distance) {
  double u = std::max(wind_speed, 0.1);
  double diameter = std::max(stack_diameter, 0.1);
  double delta_t = std::max(exit_temperature - ambient_temperature, 0.0);
  double buoyancy = GRAVITY * exit_velocity * (diameter * diameter) * delta_t / (4.0 * std::max(ambient_temperature, 1.0));
  if (heat_release > 0) buoyancy += 8.8e-6 * heat_release;
  double momentum = std::max(exit_velocity, 0.0) * diameter / u;
  double x = std::max(downwind_distance, 1.0);
  double buoyant_rise = buoyancy > 0 ? 1.6 * std::pow(std::max(buoyancy, 0.0), 1.0 / 3.0) * std::pow(x, 2.0 / 3.0) / u : 0.0;
  return std::max(buoyant_rise, 3.0 * momentum);
}

inline double stack_tip_downwash(double stack_height, double stack_diameter, double exit_velocity, double wind_speed) {
  if (exit_velocity <= 1.5 * std::max(wind_speed, 0.1)) return std::min(stack_height, 2.0 * std::max(stack_diameter, 0.0));
  return 0.0;
}

inline double effective_release_height(double stack_height, double source_z, double receptor_z, double wind_speed,
                                       double downwind_distance, double stack_diameter, double exit_velocity,
                                       double exit_temperature, double ambient_temperature, double heat_release,
                                       bool downwash = true) {
  double rise = plume_rise_briggs(wind_speed, stack_diameter, exit_velocity, exit_temperature, ambient_temperature, heat_release,
                                  downwind_distance);
  double penalty = downwash ? stack_tip_downwash(stack_height, stack_diameter, exit_velocity, wind_speed) : 0.0;
  return std::max(source_z + stack_height + rise - penalty - receptor_z, 0.0);
}

inline double depletion_factor(double travel_time_s, double decay_rate_s, double deposition_velocity, double mixing_height_m,
                               double wet_scavenging_s, double settling_velocity) {
  double hmix = std::max(mixing_height_m, 1.0);
  double rate = std::max(decay_rate_s, 0.0) + std::max(wet_scavenging_s, 0.0);
  rate += std::max(deposition_velocity, 0.0) / hmix;
  rate += std::max(settling_velocity, 0.0) / hmix;
  return std::exp(-rate * std::max(travel_time_s, 0.0));
}

inline double sq(double v) { return v * v; }

inline double gaussian_plume(double q, double wind_speed, double x_downwind, double y_crosswind, double z, double h, char stability) {
  if (x_downwind <= 0 || wind_speed <= 0) return 0.0;
  double sy, sz;
  pasquill_sigmas(x_downwind, stability, sy, sz);
  double lateral = std::exp(-0.5 * sq(y_crosswind / sy));
  double vertical = std::exp(-0.5 * sq((z - h) / sz)) + std::exp(-0.5 * sq((z + h) / sz));
  return q / (2 * PI * wind_speed * sy * sz) * lateral * vertical;
}

// (2*pi)**1.5 as evaluated by CPython (pow of the double 2*pi).
inline double two_pi_pow_1_5() { return std::pow(2.0 * PI, 1.5); }

SPRTZ_HD inline double gaussian_puff(double mass, double xr, double yr, double zr, double xc, double yc, double zc, double sx_in,
                                     double sy_in, double sz_in, double two_pi_15, bool reflection = true) {
  double sx = sx_in > POSITIVE_FLOOR ? sx_in : POSITIVE_FLOOR;
  double sy = sy_in > POSITIVE_FLOOR ? sy_in : POSITIVE_FLOOR;
  double sz = sz_in > POSITIVE_FLOOR ? sz_in : POSITIVE_FLOOR;
  double norm = mass / (two_pi_15 * sx * sy * sz);
  double ax = (xr - xc) / sx, ay = (yr - yc) / sy, az = (zr - zc) / sz;
  double gx = exp(-0.5 * (ax * ax));
  double gy = exp(-0.5 * (ay * ay));
  double gz = exp(-0.5 * (az * az));
  if (reflection) {
    double ar = (zr + zc) / sz;
    gz += exp(-0.5 * (ar * ar));
  }
  return norm * gx * gy * gz;
}

inline void wind_components(double speed, double direction_from, double& u, double& v) {
  double theta = (270.0 - direction_from) * (PI / 180.0);
  u = speed * std::cos(theta);
  v = speed * std::sin(theta);
}

}  // namespace sprtzpp::physics
