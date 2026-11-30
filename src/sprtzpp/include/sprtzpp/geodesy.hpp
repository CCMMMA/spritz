// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Local azimuthal-equidistant (AEQD) projection on the WGS84 ellipsoid, the
// CRS used by SpritzMet/Spritz (``+proj=aeqd +lat_0 +lon_0 +datum=WGS84``).
// PROJ evaluates the ellipsoidal AEQD with geodesics: forward = inverse
// geodesic problem from the centre (x = s sin a, y = s cos a), inverse =
// direct geodesic problem.  Both are solved here with Vincenty's iterative
// formulae (Vincenty 1975) iterated to 1e-15 rad, which agrees with PROJ to
// well below a millimetre on Sprtz local domains.
#pragma once

#include <utility>

namespace sprtzpp {

class LocalAEQD {
 public:
  LocalAEQD(double center_lat, double center_lon);
  // geographic (lon, lat) degrees -> local (x, y) metres
  std::pair<double, double> forward(double lon, double lat) const;
  // local (x, y) metres -> geographic (lon, lat) degrees
  std::pair<double, double> inverse(double x, double y) const;

 private:
  double lat0_, lon0_;
};

}  // namespace sprtzpp
