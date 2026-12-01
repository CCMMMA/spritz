// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/profile.hpp"

#include <mutex>
#include <utility>
#include <vector>

#include "sprtzpp/log.hpp"

namespace sprtzpp::profile {
namespace {
struct Entry {
  std::string name;
  double seconds = 0.0;
  long long calls = 0;
};
std::mutex g_mutex;
std::vector<Entry> g_entries;  // first-use order; a handful of phases, linear lookup
}  // namespace

void add(const std::string& name, double seconds) {
  std::lock_guard<std::mutex> lock(g_mutex);
  for (auto& e : g_entries)
    if (e.name == name) {
      e.seconds += seconds;
      ++e.calls;
      return;
    }
  g_entries.push_back({name, seconds, 1});
}

void report() {
  std::vector<Entry> entries;
  {
    std::lock_guard<std::mutex> lock(g_mutex);
    entries.swap(g_entries);
  }
  for (const auto& e : entries) SPRTZ_LOG_DEBUG("phase %s: %.3f s (%lld calls)", e.name.c_str(), e.seconds, e.calls);
}

}  // namespace sprtzpp::profile
