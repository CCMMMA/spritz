// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Proleptic-Gregorian datetimes with the subset of Python ``datetime``
// semantics used by Sprtz: ISO-8601 parsing (``fromisoformat`` after the
// ``Z`` -> ``+00:00`` substitution), naive/aware distinction, ``isoformat``
// rendering, and the UTC normalisation of ``sprtz.io.netcdf_cf``.
#pragma once

#include <cstdint>
#include <optional>
#include <string>

namespace sprtzpp {

struct DateTime {
  // Wall-clock seconds since 1970-01-01T00:00:00 in the datetime's own
  // offset (naive values keep their wall clock); ``offset_min`` converts to UTC.
  std::int64_t local_seconds = 0;
  int microsecond = 0;
  bool aware = false;
  int offset_min = 0;

  std::int64_t utc_seconds() const { return local_seconds - static_cast<std::int64_t>(offset_min) * 60; }
  double utc_seconds_f() const { return static_cast<double>(utc_seconds()) + microsecond * 1e-6; }
  DateTime plus_seconds(double seconds) const;
  // Python ``datetime.isoformat()``.
  std::string isoformat() const;
  // ``isoformat(timespec="seconds")`` in UTC with a trailing ``Z``.
  std::string iso_utc() const;
  // "YYYY-MM-DD HH:MM:SS" (UTC) for CF units.
  std::string cf_stamp_utc() const;
  DateTime to_utc() const;
};

// Python ``datetime.fromisoformat`` after replacing a trailing ``Z``.
std::optional<DateTime> parse_iso_datetime(const std::string& text);
// ``sprtz.io.netcdf_cf.parse_utc_datetime``: also maps ``_`` to ``T`` and
// treats naive values as UTC; the result is UTC.
std::optional<DateTime> parse_utc_datetime(const std::string& text);
std::optional<std::string> iso_utc(const std::string& text);
// Compact script argument format YYYYMMDDZhhmm.
std::optional<DateTime> parse_compact_utc(const std::string& text);

std::int64_t days_from_civil(std::int64_t y, unsigned m, unsigned d);
void civil_from_days(std::int64_t z, std::int64_t& y, unsigned& m, unsigned& d);

// Decode "<unit> since <reference>" CF time values (standard calendars).
std::optional<DateTime> decode_cf_time(double value, const std::string& units);

}  // namespace sprtzpp
