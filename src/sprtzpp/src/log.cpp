// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/log.hpp"

#include <chrono>
#include <cstdio>
#include <ctime>
#include <mutex>

namespace sprtzpp::log {
namespace {
const auto g_start = std::chrono::steady_clock::now();
bool g_verbose = false;
int g_rank = 0;
std::mutex g_mutex;
const char* level_name(Level level) {
  switch (level) {
    case Level::Debug: return "DEBUG";
    case Level::Info: return "INFO";
    case Level::Warning: return "WARNING";
    default: return "ERROR";
  }
}
}  // namespace

void configure(bool verbose) { g_verbose = verbose; }
void set_rank(int rank) { g_rank = rank; }

void write(Level level, const char* name, const char* fmt, ...) {
  if (level == Level::Debug && !g_verbose) return;
  if (level == Level::Info && g_rank != 0 && !g_verbose) return;
  char message[4096];
  va_list args;
  va_start(args, fmt);
  std::vsnprintf(message, sizeof(message), fmt, args);
  va_end(args);
  std::time_t now = std::time(nullptr);
  std::tm local{};
  localtime_r(&now, &local);
  char stamp[64];
  std::strftime(stamp, sizeof(stamp), "%Y-%m-%dT%H:%M:%S%z", &local);
  long long elapsed = std::chrono::duration_cast<std::chrono::milliseconds>(std::chrono::steady_clock::now() - g_start).count();
  std::lock_guard<std::mutex> lock(g_mutex);
  FILE* stream = level >= Level::Warning ? stderr : stdout;
  if (g_verbose)
    std::fprintf(stream, "%s +%lldms %s %s[rank %d]: %s\n", stamp, elapsed, level_name(level), name, g_rank, message);
  else
    std::fprintf(stream, "%s +%lldms %s\n", stamp, elapsed, message);
  std::fflush(stream);
}

}  // namespace sprtzpp::log
