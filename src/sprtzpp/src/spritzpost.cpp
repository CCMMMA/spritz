// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// SpritzPost: per-receptor count/mean/max/nth-highest/98th percentile and
// optional threshold exceedances, with NumPy reduction semantics (pairwise
// mean, linear percentile interpolation).
#include "sprtzpp/spritzpost.hpp"

#include <algorithm>
#include <cmath>
#include <filesystem>
#include <map>

#include "sprtzpp/config.hpp"
#include "sprtzpp/log.hpp"
#include "sprtzpp/numerics.hpp"

namespace sprtzpp::spritzpost {

namespace {
std::string lower_ext(const std::string& path) {
  std::string ext = std::filesystem::path(path).extension().string();
  std::transform(ext.begin(), ext.end(), ext.begin(), [](unsigned char c) { return static_cast<char>(std::tolower(c)); });
  return ext;
}

// numpy.percentile(..., method="linear") on sorted data.
double percentile(std::vector<double> v, double q) {
  std::sort(v.begin(), v.end());
  double idx = (static_cast<double>(v.size()) - 1.0) * q / 100.0;
  std::size_t lo = static_cast<std::size_t>(std::floor(idx));
  std::size_t hi = std::min(lo + 1, v.size() - 1);
  double t = idx - static_cast<double>(lo), a = v[lo], b = v[hi], d = b - a;
  return t >= 0.5 ? b - d * (1.0 - t) : a + d * t;
}
}  // namespace

std::vector<ConcRow> read_concentrations(const std::string& path) {
  if (!std::filesystem::exists(path)) throw DataFormatError("concentration file not found: " + path);
  std::string ext = lower_ext(path);
  if (ext == ".nc" || ext == ".cdf" || ext == ".netcdf" || ext == ".json" || ext == ".jsn") return read_cf_concentration(path);
  return read_concentration_csv(path);
}

Json summary(const std::vector<double>& raw, long rank, std::optional<long> window, const std::string& kind) {
  std::vector<double> s = raw;
  if (window) {
    long w = *window;
    if (w <= 0) throw DataFormatError(kind == "running" ? "window must be positive" : "block must be positive");
    s.clear();
    if (kind == "running") {
      for (std::size_t i = 0; i + static_cast<std::size_t>(w) <= raw.size(); ++i) {
        double acc = 0.0;
        for (long k = 0; k < w; ++k) acc += raw[i + static_cast<std::size_t>(k)] * (1.0 / static_cast<double>(w));
        s.push_back(acc);
      }
    } else {
      std::size_t nb = raw.size() / static_cast<std::size_t>(w);
      for (std::size_t b = 0; b < nb; ++b) s.push_back(num::pairwise_sum(raw.data() + b * static_cast<std::size_t>(w), static_cast<std::size_t>(w)) / static_cast<double>(w));
    }
  }
  Json out = Json::object();
  if (s.empty()) {
    out.set("count", 0LL);
    for (const char* k : {"mean", "max", "rank", "p98"}) out.set(k, std::nan(""));
    return out;
  }
  out.set("count", static_cast<double>(s.size()));
  out.set("mean", num::mean(s));
  double mx = s[0];
  for (double v : s) mx = (std::isnan(v) || std::isnan(mx)) ? std::nan("") : std::max(mx, v);
  out.set("max", mx);
  std::vector<double> sorted = s;
  std::sort(sorted.begin(), sorted.end(), [](double a, double b) { return a > b; });
  std::size_t idx = static_cast<std::size_t>(std::min<long>(std::max<long>(rank, 1), static_cast<long>(sorted.size())) - 1);
  out.set("rank", sorted[idx]);
  out.set("p98", percentile(s, 98.0));
  return out;
}

Json postprocess(const std::vector<ConcRow>& rows, std::optional<double> threshold, long rank, std::optional<long> window,
                 const std::string& kind) {
  if (threshold && *threshold < 0) throw DataFormatError("threshold must be non-negative");
  std::map<std::string, std::vector<double>> by_rec;
  for (const auto& r : rows) by_rec[r.receptor].push_back(r.concentration);
  Json receptors = Json::object();
  for (const auto& [rec, values] : by_rec) {
    Json stats = summary(values, rank, window, kind);
    if (threshold) {
      double n = 0;
      for (double v : values) n += v > *threshold;
      stats.set("exceedances", n);
    }
    // Keys of ``by_rec`` are unique and sorted: append directly instead of the
    // linear key lookup of Json::set (quadratic for gridded receptor tables).
    receptors.as_object().emplace_back(rec, std::move(stats));
  }
  Json out = Json::object();
  out.set("component", "spritzpost");
  out.set("receptors", receptors);
  return out;
}

Json run(const std::string& input, const std::string& output, std::optional<double> threshold, long rank, std::optional<long> window,
         const std::string& kind) {
  SPRTZ_LOG_INFO("SpritzPost: summarising %s", input.c_str());
  Json result = postprocess(read_concentrations(input), threshold, rank, window, kind);
  write_json_file(output, result);
  return result;
}

}  // namespace sprtzpp::spritzpost
