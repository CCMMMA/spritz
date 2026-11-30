// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/geodesy.hpp"

#include <cmath>

namespace sprtzpp {
namespace {
constexpr double kA = 6378137.0;                 // WGS84 semi-major axis
constexpr double kF = 1.0 / 298.257223563;       // WGS84 flattening
constexpr double kB = kA * (1.0 - kF);
constexpr double kPi = 3.14159265358979323846;
constexpr double kDeg = kPi / 180.0;
constexpr double kTol = 1e-15;
constexpr int kMaxIter = 200;

// Vincenty inverse: distance s and forward azimuth a1 from (lat1,lon1) to (lat2,lon2).
void vincenty_inverse(double lat1, double lon1, double lat2, double lon2, double& s, double& az1) {
  const double L = lon2 - lon1;
  const double U1 = std::atan((1.0 - kF) * std::tan(lat1));
  const double U2 = std::atan((1.0 - kF) * std::tan(lat2));
  const double sinU1 = std::sin(U1), cosU1 = std::cos(U1);
  const double sinU2 = std::sin(U2), cosU2 = std::cos(U2);
  double lambda = L, lambda_prev;
  double sinSigma = 0, cosSigma = 1, sigma = 0, cos2Alpha = 1, cos2SigmaM = 0, sinLambda = 0, cosLambda = 1;
  for (int i = 0; i < kMaxIter; ++i) {
    sinLambda = std::sin(lambda);
    cosLambda = std::cos(lambda);
    const double t1 = cosU2 * sinLambda;
    const double t2 = cosU1 * sinU2 - sinU1 * cosU2 * cosLambda;
    sinSigma = std::sqrt(t1 * t1 + t2 * t2);
    if (sinSigma == 0.0) {
      s = 0.0;
      az1 = 0.0;
      return;
    }
    cosSigma = sinU1 * sinU2 + cosU1 * cosU2 * cosLambda;
    sigma = std::atan2(sinSigma, cosSigma);
    const double sinAlpha = cosU1 * cosU2 * sinLambda / sinSigma;
    cos2Alpha = 1.0 - sinAlpha * sinAlpha;
    cos2SigmaM = cos2Alpha != 0.0 ? cosSigma - 2.0 * sinU1 * sinU2 / cos2Alpha : 0.0;
    const double C = kF / 16.0 * cos2Alpha * (4.0 + kF * (4.0 - 3.0 * cos2Alpha));
    lambda_prev = lambda;
    lambda = L + (1.0 - C) * kF * sinAlpha *
                     (sigma + C * sinSigma * (cos2SigmaM + C * cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM)));
    if (std::fabs(lambda - lambda_prev) < kTol) break;
  }
  const double u2 = cos2Alpha * (kA * kA - kB * kB) / (kB * kB);
  const double A = 1.0 + u2 / 16384.0 * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)));
  const double B = u2 / 1024.0 * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)));
  const double dSigma =
      B * sinSigma *
      (cos2SigmaM + B / 4.0 *
                        (cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM) -
                         B / 6.0 * cos2SigmaM * (-3.0 + 4.0 * sinSigma * sinSigma) * (-3.0 + 4.0 * cos2SigmaM * cos2SigmaM)));
  s = kB * A * (sigma - dSigma);
  az1 = std::atan2(cosU2 * sinLambda, cosU1 * sinU2 - sinU1 * cosU2 * cosLambda);
}

// Vincenty direct: destination from (lat1,lon1) along azimuth a1 for distance s.
void vincenty_direct(double lat1, double lon1, double a1, double s, double& lat2, double& lon2) {
  const double sinA1 = std::sin(a1), cosA1 = std::cos(a1);
  const double tanU1 = (1.0 - kF) * std::tan(lat1);
  const double cosU1 = 1.0 / std::sqrt(1.0 + tanU1 * tanU1), sinU1 = tanU1 * cosU1;
  const double sigma1 = std::atan2(tanU1, cosA1);
  const double sinAlpha = cosU1 * sinA1;
  const double cos2Alpha = 1.0 - sinAlpha * sinAlpha;
  const double u2 = cos2Alpha * (kA * kA - kB * kB) / (kB * kB);
  const double A = 1.0 + u2 / 16384.0 * (4096.0 + u2 * (-768.0 + u2 * (320.0 - 175.0 * u2)));
  const double B = u2 / 1024.0 * (256.0 + u2 * (-128.0 + u2 * (74.0 - 47.0 * u2)));
  double sigma = s / (kB * A), sigma_prev;
  double cos2SigmaM = 0, sinSigma = 0, cosSigma = 1;
  for (int i = 0; i < kMaxIter; ++i) {
    cos2SigmaM = std::cos(2.0 * sigma1 + sigma);
    sinSigma = std::sin(sigma);
    cosSigma = std::cos(sigma);
    const double dSigma =
        B * sinSigma *
        (cos2SigmaM + B / 4.0 *
                          (cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM) -
                           B / 6.0 * cos2SigmaM * (-3.0 + 4.0 * sinSigma * sinSigma) * (-3.0 + 4.0 * cos2SigmaM * cos2SigmaM)));
    sigma_prev = sigma;
    sigma = s / (kB * A) + dSigma;
    if (std::fabs(sigma - sigma_prev) < kTol) break;
  }
  cos2SigmaM = std::cos(2.0 * sigma1 + sigma);
  sinSigma = std::sin(sigma);
  cosSigma = std::cos(sigma);
  const double tmp = sinU1 * sinSigma - cosU1 * cosSigma * cosA1;
  lat2 = std::atan2(sinU1 * cosSigma + cosU1 * sinSigma * cosA1, (1.0 - kF) * std::sqrt(sinAlpha * sinAlpha + tmp * tmp));
  const double lambda = std::atan2(sinSigma * sinA1, cosU1 * cosSigma - sinU1 * sinSigma * cosA1);
  const double C = kF / 16.0 * cos2Alpha * (4.0 + kF * (4.0 - 3.0 * cos2Alpha));
  const double L = lambda - (1.0 - C) * kF * sinAlpha *
                                (sigma + C * sinSigma * (cos2SigmaM + C * cosSigma * (-1.0 + 2.0 * cos2SigmaM * cos2SigmaM)));
  lon2 = lon1 + L;
}
}  // namespace

LocalAEQD::LocalAEQD(double center_lat, double center_lon) : lat0_(center_lat * kDeg), lon0_(center_lon * kDeg) {}

std::pair<double, double> LocalAEQD::forward(double lon, double lat) const {
  double s, az;
  vincenty_inverse(lat0_, lon0_, lat * kDeg, lon * kDeg, s, az);
  return {s * std::sin(az), s * std::cos(az)};
}

std::pair<double, double> LocalAEQD::inverse(double x, double y) const {
  const double s = std::hypot(x, y);
  if (s == 0.0) return {lon0_ / kDeg, lat0_ / kDeg};
  const double az = std::atan2(x, y);
  double lat, lon;
  vincenty_direct(lat0_, lon0_, az, s, lat, lon);
  double lon_deg = lon / kDeg;
  while (lon_deg > 180.0) lon_deg -= 360.0;
  while (lon_deg < -180.0) lon_deg += 360.0;
  return {lon_deg, lat / kDeg};
}

}  // namespace sprtzpp
