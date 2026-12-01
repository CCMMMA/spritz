// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Dependency-free unit tests (ctest).  Reference values were produced with
// the Python suite / NumPy 2 and are compared exactly where the algorithm is
// bit-reproducible (RNG streams, pairwise sums, parsing) and with tight
// tolerances elsewhere.
#include <cmath>
#include <cstdio>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/geodesy.hpp"
#include "sprtzpp/json.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/numerics.hpp"
#include "sprtzpp/physics.hpp"
#include "sprtzpp/rng.hpp"
#include "sprtzpp/spritzfire.hpp"
#include "sprtzpp/spritzmet.hpp"

using namespace sprtzpp;

static int failures = 0;
#define CHECK(cond)                                                       \
  do {                                                                    \
    if (!(cond)) {                                                        \
      std::fprintf(stderr, "FAIL %s:%d: %s\n", __FILE__, __LINE__, #cond); \
      ++failures;                                                         \
    }                                                                     \
  } while (0)
#define CHECK_CLOSE(a, b, tol) CHECK(std::fabs((a) - (b)) <= (tol) * std::max(1.0, std::fabs(b)))

static void test_rng() {
  // numpy.random.default_rng(42): random(), standard_normal()
  Generator g(42);
  CHECK(g.random() == 0.7739560485559633);
  Generator h(42);
  CHECK(h.standard_normal() == 0.30471707975443135);
  Generator k(0);
  CHECK(k.random() == 0.6369616873214543);
}

static void test_numerics() {
  std::vector<double> v(1000);
  for (std::size_t i = 0; i < v.size(); ++i) v[i] = 0.1 * static_cast<double>(i);
  CHECK_CLOSE(num::sum(v), 49950.0, 1e-12);
  std::vector<double> n = {1.0, std::nan(""), 3.0};
  CHECK(num::nanmean(n) == 2.0);
  CHECK(num::nanmax(n) == 3.0);
}

static void test_datetime() {
  auto d = parse_utc_datetime("2026-06-21T12:00:00Z");
  CHECK(d.has_value());
  CHECK(d->iso_utc() == "2026-06-21T12:00:00Z");
  auto c = parse_compact_utc("20260621Z1230");
  CHECK(c.has_value() && c->iso_utc() == "2026-06-21T12:30:00Z");
  auto cf = decode_cf_time(3600.0, "seconds since 2026-06-21 00:00:00");
  CHECK(cf.has_value() && cf->iso_utc() == "2026-06-21T01:00:00Z");
}

static void test_json() {
  Json j = Json::parse("{\"b\": [1, 2.5, null], \"a\": \"x\"}");
  CHECK(j.at("a").as_string() == "x");
  CHECK(j.at("b").as_array().size() == 3);
  CHECK(py_float_repr(0.1) == "0.1");
  CHECK(py_float_repr(1e-30) == "1e-30");
  CHECK(py_float_repr(100.0) == "100.0");
}

static void test_geodesy() {
  LocalAEQD p(40.815, 14.255);
  auto xy = p.forward(14.33, 40.85);
  auto ll = p.inverse(xy.first, xy.second);
  CHECK_CLOSE(ll.first, 14.33, 1e-12);
  CHECK_CLOSE(ll.second, 40.85, 1e-12);
  auto o = p.forward(14.255, 40.815);
  CHECK(std::fabs(o.first) < 1e-6 && std::fabs(o.second) < 1e-6);
}

static void test_physics() {
  double sy = 0, sz = 0;
  physics::pasquill_sigmas(1000.0, 'D', sy, sz);
  CHECK(sy > 0 && sz > 0);
  double u = 0, v = 0;
  physics::wind_components(4.0, 270.0, u, v);
  CHECK_CLOSE(u, 4.0, 1e-12);
  CHECK(std::fabs(v) < 1e-12);
  CHECK(spritzmet::rh_t_to_fmc(50.0f, 293.15f) > 0.01f);
}

static void test_fire() {
  CHECK(spritzfire::transition_probability(0, 3, 0.0, 0.0, 4.0, 0.0, 0.08, true) == 0.0);
  double p = spritzfire::transition_probability(3, 3, 0.0, 0.0, 0.0, 0.0, 0.0, true);
  CHECK_CLOSE(p, 0.5, 1e-15);
  FireConfig cfg;
  cfg.realizations = 4;
  cfg.t_max_seconds = 600;
  cfg.output_interval_seconds = 300;
  const std::size_t n = 15;
  spritzfire::FireFront front(std::vector<float>(n * n, 0.0f), std::vector<std::int8_t>(n * n, 3), n, n, cfg, 100.0);
  auto r = front.run(std::vector<float>(n * n, 4.0f), std::vector<float>(n * n, 1.5707964f), nullptr, 0.0, false);
  CHECK(r.fire_probability[7 * n + 7] == 1.0f);
  CHECK(r.snapshots.size() == 3);
  // Parallel RNG mode is thread-count independent and reproducible.
  cfg.rng_mode = "parallel";
  spritzfire::FireFront a(std::vector<float>(n * n, 0.0f), std::vector<std::int8_t>(n * n, 3), n, n, cfg, 100.0);
  spritzfire::FireFront b(std::vector<float>(n * n, 0.0f), std::vector<std::int8_t>(n * n, 3), n, n, cfg, 100.0);
  auto ra = a.run(std::vector<float>(n * n, 4.0f), std::vector<float>(n * n, 1.5707964f), nullptr, 0.0, false);
  auto rb = b.run(std::vector<float>(n * n, 4.0f), std::vector<float>(n * n, 1.5707964f), nullptr, 0.0, false);
  CHECK(ra.fire_probability == rb.fire_probability);
  // Row index increases northward: wind toward bearing 0 moves fire to higher rows.
  cfg.rng_mode = "numpy";
  cfg.realizations = 8;
  cfg.t_max_seconds = 7200;
  const std::size_t m = 41;
  spritzfire::FireFront north(std::vector<float>(m * m, 0.0f), std::vector<std::int8_t>(m * m, 3), m, m, cfg, 100.0);
  north.set_ignitions({{20, 20}}, 0.0);
  auto rn = north.run(std::vector<float>(m * m, 12.0f), std::vector<float>(m * m, 0.0f), nullptr, 0.0, false);
  double wsum = 0.0, psum = 0.0;
  for (std::size_t r = 0; r < m; ++r)
    for (std::size_t c = 0; c < m; ++c) wsum += static_cast<double>(r) * rn.fire_probability[r * m + c], psum += rn.fire_probability[r * m + c];
  CHECK(wsum / psum > 21.0);
  // Grids wider than 127 cells and scheduled ignitions.
  const std::size_t big = 140;
  cfg.t_max_seconds = 1200;
  spritzfire::FireFront wide(std::vector<float>(big * big, 0.0f), std::vector<std::int8_t>(big * big, 3), big, big, cfg, 100.0);
  wide.schedule_ignitions({{130, 135, 0.0}, {5, 5, 600.0}});
  wide.run(std::vector<float>(big * big, 4.0f), std::vector<float>(big * big, 1.5707964f), nullptr, 0.0, false);
  CHECK(wide.arrived()[130 * big + 135] == 0.0f);
  CHECK(wide.arrived()[5 * big + 5] == 600.0f);
}

int main() {
  log::configure(false);
  test_rng();
  test_numerics();
  test_datetime();
  test_json();
  test_geodesy();
  test_physics();
  test_fire();
  if (failures) {
    std::fprintf(stderr, "%d check(s) failed\n", failures);
    return 1;
  }
  std::printf("sprtzpp unit tests passed\n");
  return 0;
}
