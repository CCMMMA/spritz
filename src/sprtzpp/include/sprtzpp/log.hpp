// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Logging mirrors ``sprtz.logging``: every record carries an absolute
// timestamp and the elapsed milliseconds since process start so wall-clock
// performance can be evaluated from logs:
//   2026-06-21T10:00:00+0200 +12ms SpritzMet: ...
#pragma once

#include <cstdarg>
#include <string>

namespace sprtzpp::log {

enum class Level { Debug = 10, Info = 20, Warning = 30, Error = 40 };

void configure(bool verbose);
void set_rank(int rank);  // only rank 0 logs at INFO unless verbose
void write(Level level, const char* name, const char* fmt, ...)
#if defined(__GNUC__)
    __attribute__((format(printf, 3, 4)))
#endif
    ;

}  // namespace sprtzpp::log

#define SPRTZ_LOG_INFO(...) ::sprtzpp::log::write(::sprtzpp::log::Level::Info, "sprtzpp", __VA_ARGS__)
#define SPRTZ_LOG_DEBUG(...) ::sprtzpp::log::write(::sprtzpp::log::Level::Debug, "sprtzpp", __VA_ARGS__)
#define SPRTZ_LOG_WARN(...) ::sprtzpp::log::write(::sprtzpp::log::Level::Warning, "sprtzpp", __VA_ARGS__)
#define SPRTZ_LOG_ERROR(...) ::sprtzpp::log::write(::sprtzpp::log::Level::Error, "sprtzpp", __VA_ARGS__)
