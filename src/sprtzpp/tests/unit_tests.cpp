// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Dependency-free unit tests (ctest).  Reference values were produced with
// the Python suite / NumPy 2 and are compared exactly where the algorithm is
// bit-reproducible (RNG streams, pairwise sums, parsing) and with tight
// tolerances elsewhere.
#include <cmath>
#include <cstdio>
#include <cstring>
#include <filesystem>
#include <string>
#include <vector>

#include "sprtzpp/config.hpp"
#include "sprtzpp/datetime.hpp"
#include "sprtzpp/geodesy.hpp"
#include <map>

#include "sprtzpp/h5direct.hpp"
#include "sprtzpp/json.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/netcdf.hpp"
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
  // Shortest round-trip digits, also with the snprintf fallback of old compilers.
  CHECK(py_float_repr(1.0 / 3.0) == "0.3333333333333333");
  CHECK(py_float_repr(5e-324) == "5e-324");
  CHECK(py_float_repr(1.7976931348623157e308) == "1.7976931348623157e+308");
  CHECK(py_float_repr(9.5367431640625e-07) == "9.5367431640625e-07");
  CHECK(py_float_repr(-123456789.125) == "-123456789.125");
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

// Parallel chunk encoding (h5direct): HDF5 shuffle layout, and a NetCDF-4
// file whose map chunks are written directly reads back the same values as
// NetCDF-C writes (direct path, float path and pipeline fallback).
static void test_h5direct() {
  const double two[2] = {1.0, -2.5};
  auto raw = reinterpret_cast<const unsigned char*>(two);
  auto sh = h5direct::encode_chunk(raw, sizeof(two), sizeof(double), true, -1);
  CHECK(sh.size() == sizeof(two));
  for (std::size_t j = 0; j < sizeof(double); ++j) {
    CHECK(sh[2 * j] == raw[j]);
    CHECK(sh[2 * j + 1] == raw[sizeof(double) + j]);
  }
  auto plain = h5direct::encode_chunk(raw, sizeof(two), sizeof(double), false, -1);
  CHECK(std::memcmp(plain.data(), raw, sizeof(two)) == 0);
  if (!netcdf_available() || !h5direct::available()) return;
  const std::string path = (std::filesystem::temp_directory_path() / "sprtzpp_h5direct_test.nc").string();
  const std::size_t nt = 3, nz = 2, ny = 5, nx = 7, plane = ny * nx;
  std::vector<double> a(nt * nz * plane), b(nt * plane);
  std::vector<float> c(nt * plane);
  for (std::size_t i = 0; i < a.size(); ++i) a[i] = std::sin(0.37 * static_cast<double>(i)) * 10.0 + (i % 11 == 0 ? std::nan("") : 0.0);
  for (std::size_t i = 0; i < b.size(); ++i) b[i] = 0.5 * static_cast<double>(i % 13);
  for (std::size_t i = 0; i < c.size(); ++i) c[i] = static_cast<float>(i) * 0.25f;
  {
    NcFile f = NcFile::create(path);
    f.def_dim("time", NcFile::kUnlimited);
    f.def_dim("z", nz);
    f.def_dim("y", ny);
    f.def_dim("x", nx);
    int va = f.def_var("a", nct::DOUBLE, {"time", "z", "y", "x"}, true, 4);
    f.def_chunking(va, {1, 1, ny, nx});
    int vb = f.def_var("b", nct::DOUBLE, {"time", "y", "x"}, true, 2);
    f.def_chunking(vb, {2, ny, nx});  // not one map per chunk: HDF5 pipeline fallback
    int vc = f.def_var("c", nct::FLOAT, {"time", "y", "x"}, true, 4);
    f.def_chunking(vc, {1, ny, nx});
    f.close();
  }
  {
    auto w = h5direct::MapWriter::open(path);
    CHECK(w != nullptr);
    if (!w) return;
    CHECK(w->write_maps("a", 0, 2, a.data(), nt));  // two calls, as streamed time steps
    CHECK(w->write_maps("a", 2, nt * nz - 2, a.data() + 2 * plane, nt));
    CHECK(w->write_maps("b", 0, nt, b.data(), nt));
    CHECK(w->write_maps("c", 0, nt, c.data(), nt));
    CHECK(!w->write_maps("missing", 0, 1, b.data(), nt));
    CHECK(w->close());
  }
  NcFile f = NcFile::open(path);
  CHECK(f.dim_len("time") == nt);
  auto ra = f.get_double("a"), rb = f.get_double("b"), rc = f.get_double("c");
  CHECK(ra.size() == a.size() && rb.size() == b.size() && rc.size() == c.size());
  bool same = ra.size() == a.size();
  for (std::size_t i = 0; same && i < a.size(); ++i) same = std::isnan(a[i]) ? std::isnan(ra[i]) : ra[i] == a[i];
  CHECK(same);
  for (std::size_t i = 0; i < rb.size() && i < b.size(); ++i) CHECK(rb[i] == b[i]);
  for (std::size_t i = 0; i < rc.size() && i < c.size(); ++i) CHECK(rc[i] == static_cast<double>(c[i]));
  f.close();
  std::filesystem::remove(path);
}

// Parallel chunk reads (NcFile::prefetch / h5direct::read_variables): partial
// edge chunks, shuffle + deflate, plain chunked data, integer and float
// types and scale_factor must give exactly the values of nc_get_var_double.
static void test_h5direct_read() {
  const unsigned char bytes[6] = {1, 2, 3, 4, 5, 6};
  auto enc = h5direct::encode_chunk(bytes, 6, 2, true, 3);
  auto dec = h5direct::decode_chunk(enc.data(), enc.size(), 6, 2, true, h5direct::available());
  if (h5direct::available()) CHECK(dec.size() == 6 && std::memcmp(dec.data(), bytes, 6) == 0);
  if (!netcdf_available() || !h5direct::available()) return;
  const std::string path = (std::filesystem::temp_directory_path() / "sprtzpp_h5direct_read_test.nc").string();
  const std::size_t nt = 2, nz = 3, ny = 67, nx = 71, plane = ny * nx;
  std::vector<float> fv(nt * nz * plane);
  std::vector<int> iv(ny * nx);
  std::vector<double> dv(nz * plane), sv(nt * nz * plane);
  for (std::size_t i = 0; i < fv.size(); ++i) fv[i] = static_cast<float>(std::sin(0.11 * static_cast<double>(i)) * 30.0);
  for (std::size_t i = 0; i < iv.size(); ++i) iv[i] = static_cast<int>(i % 97) - 40;
  for (std::size_t i = 0; i < dv.size(); ++i) dv[i] = std::cos(0.07 * static_cast<double>(i)) * 1e3;
  for (std::size_t i = 0; i < sv.size(); ++i) sv[i] = static_cast<double>(i % 251);
  {
    NcFile f = NcFile::create(path);
    f.def_dim("Time", nt);
    f.def_dim("z", nz);
    f.def_dim("y", ny);
    f.def_dim("x", nx);
    int a = f.def_var("F", nct::FLOAT, {"Time", "z", "y", "x"}, true, 2);
    f.def_chunking(a, {1, nz, 16, 15});  // partial edge chunks in y and x
    int b = f.def_var("I", nct::INT, {"y", "x"}, true, 5);
    f.def_chunking(b, {10, 10});
    int c = f.def_var("D", nct::DOUBLE, {"z", "y", "x"});
    f.def_chunking(c, {1, 20, 71});  // chunked, no filters
    int d = f.def_var("S", nct::DOUBLE, {"Time", "z", "y", "x"}, true, 1);
    f.def_chunking(d, {1, 1, ny, nx});
    f.att_double(d, "scale_factor", 0.5);
    f.att_double(d, "add_offset", -3.0);
    f.put_float(a, fv);
    f.put_int(b, iv);
    f.put_double(c, dv);
    f.put_double(d, sv);
    f.close();
  }
  std::map<std::string, std::vector<double>> serial;
  {
    NcFile f = NcFile::open(path);
    for (const char* n : {"F", "I", "D", "S"}) serial[n] = f.get_double(n);
  }
  NcFile f = NcFile::open(path);
  CHECK(f.prefetch({"F", "I", "D", "S", "missing"}) == 4);
  for (const char* n : {"F", "I", "D", "S"}) {
    auto v = f.get_double(n);
    CHECK(v == serial[n]);
  }
  CHECK(f.get_double("F") == serial["F"]);  // second read: NetCDF-C path
  CHECK(serial["S"][3] == 0.5 * 3.0 - 3.0);
  f.close();
  std::filesystem::remove(path);
}

static void test_encoded_maps_roundtrip() {
  // MPI transfer of pre-encoded SpritzMet chunks keeps every byte.
  sprtzpp::spritzmet::EncodedMaps maps;
  maps["eastward_wind"] = {{1, 2, 3}, {}, {255, 0}};
  maps["U10M"] = {{7}};
  auto back = sprtzpp::spritzmet::unpack_encoded_maps(sprtzpp::spritzmet::pack_encoded_maps(maps));
  CHECK(back == maps);
}

static void test_fire_step_count() {
  // Idle MPI ranks take part in exactly the ROS reductions of run(): one per
  // step whose intensity is read, plus the result when the last is not.
  for (double interval : {900.0, 7.0, 1e9}) {
    sprtzpp::FireConfig cfg;
    cfg.realizations = 1;
    cfg.rng_mode = "parallel";
    cfg.t_max_seconds = 1234.0;
    cfg.output_interval_seconds = interval;
    sprtzpp::spritzfire::FireFront front(std::vector<float>(9, 0.0f), std::vector<std::int8_t>(9, 3), 3, 3, cfg, 30.0);
    std::size_t calls = 0;
    front.set_ros_reducer([&calls](std::vector<float>&) { ++calls; });
    front.run(std::vector<float>(9, 5.0f), std::vector<float>(9, 1.0f), nullptr, 0.0, false);
    CHECK(calls == front.ros_reduction_count(0.0));
    CHECK(calls > 0);
    CHECK(calls <= front.step_count(0.0) + 1);
  }
}

int main() {
  log::configure(false);
  test_rng();
  test_numerics();
  test_datetime();
  test_json();
  test_encoded_maps_roundtrip();
  test_fire_step_count();
  test_geodesy();
  test_physics();
  test_fire();
  test_h5direct();
  test_h5direct_read();
  if (failures) {
    std::fprintf(stderr, "%d check(s) failed\n", failures);
    return 1;
  }
  std::printf("sprtzpp unit tests passed\n");
  return 0;
}
