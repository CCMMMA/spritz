// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/datetime.hpp"

#include <algorithm>
#include <cctype>
#include <cmath>
#include <cstdio>
#include <cstdlib>

namespace sprtzpp {

std::int64_t days_from_civil(std::int64_t y, unsigned m, unsigned d) {
  y -= m <= 2;
  const std::int64_t era = (y >= 0 ? y : y - 399) / 400;
  const unsigned yoe = static_cast<unsigned>(y - era * 400);
  const unsigned doy = (153 * (m + (m > 2 ? -3 : 9)) + 2) / 5 + d - 1;
  const unsigned doe = yoe * 365 + yoe / 4 - yoe / 100 + doy;
  return era * 146097 + static_cast<std::int64_t>(doe) - 719468;
}

void civil_from_days(std::int64_t z, std::int64_t& y, unsigned& m, unsigned& d) {
  z += 719468;
  const std::int64_t era = (z >= 0 ? z : z - 146096) / 146097;
  const unsigned doe = static_cast<unsigned>(z - era * 146097);
  const unsigned yoe = (doe - doe / 1460 + doe / 36524 - doe / 146096) / 365;
  y = static_cast<std::int64_t>(yoe) + era * 400;
  const unsigned doy = doe - (365 * yoe + yoe / 4 - yoe / 100);
  const unsigned mp = (5 * doy + 2) / 153;
  d = doy - (153 * mp + 2) / 5 + 1;
  m = mp + (mp < 10 ? 3 : -9);
  y += m <= 2;
}

namespace {
std::string fmt_local(std::int64_t secs, int micro, bool with_micro, char sep = 'T') {
  std::int64_t days = secs >= 0 ? secs / 86400 : -((-secs + 86399) / 86400);
  std::int64_t rem = secs - days * 86400;
  std::int64_t y;
  unsigned m, d;
  civil_from_days(days, y, m, d);
  char buf[64];
  std::snprintf(buf, sizeof(buf), "%04lld-%02u-%02u%c%02lld:%02lld:%02lld", static_cast<long long>(y), m, d, sep,
                static_cast<long long>(rem / 3600), static_cast<long long>((rem % 3600) / 60),
                static_cast<long long>(rem % 60));
  std::string out(buf);
  if (with_micro && micro != 0) {
    std::snprintf(buf, sizeof(buf), ".%06d", micro);
    out += buf;
  }
  return out;
}

bool digits(const std::string& s, std::size_t pos, std::size_t n, int& out) {
  if (pos + n > s.size()) return false;
  int v = 0;
  for (std::size_t i = 0; i < n; ++i) {
    char c = s[pos + i];
    if (!std::isdigit(static_cast<unsigned char>(c))) return false;
    v = v * 10 + (c - '0');
  }
  out = v;
  return true;
}
}  // namespace

DateTime DateTime::plus_seconds(double seconds) const {
  DateTime out = *this;
  double total_us = static_cast<double>(microsecond) + seconds * 1e6;
  // Python timedelta(seconds=x) rounds to the nearest microsecond.
  long long us = static_cast<long long>(std::llround(total_us));
  long long whole = us >= 0 ? us / 1000000 : -((-us + 999999) / 1000000);
  out.local_seconds += whole;
  out.microsecond = static_cast<int>(us - whole * 1000000);
  return out;
}

std::string DateTime::isoformat() const {
  std::string out = fmt_local(local_seconds, microsecond, true);
  if (aware) {
    int off = offset_min;
    char sign = off < 0 ? '-' : '+';
    off = std::abs(off);
    char buf[16];
    std::snprintf(buf, sizeof(buf), "%c%02d:%02d", sign, off / 60, off % 60);
    out += buf;
  }
  return out;
}

DateTime DateTime::to_utc() const {
  DateTime out = *this;
  out.local_seconds = utc_seconds();
  out.offset_min = 0;
  out.aware = true;
  return out;
}

std::string DateTime::iso_utc() const { return fmt_local(utc_seconds(), 0, false) + "Z"; }

std::string DateTime::cf_stamp_utc() const { return fmt_local(utc_seconds(), 0, false, ' '); }

std::optional<DateTime> parse_iso_datetime(const std::string& raw) {
  std::string s = raw;
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
  std::size_t lead = 0;
  while (lead < s.size() && std::isspace(static_cast<unsigned char>(s[lead]))) ++lead;
  s = s.substr(lead);
  if (!s.empty() && (s.back() == 'Z' || s.back() == 'z')) s = s.substr(0, s.size() - 1) + "+00:00";
  int y = 0, mo = 0, d = 0, h = 0, mi = 0, se = 0, us = 0;
  std::size_t p = 0;
  if (!digits(s, 0, 4, y)) return std::nullopt;
  if (s.size() >= 10 && s[4] == '-' && s[7] == '-') {
    if (!digits(s, 5, 2, mo) || !digits(s, 8, 2, d)) return std::nullopt;
    p = 10;
  } else if (digits(s, 4, 2, mo) && digits(s, 6, 2, d)) {
    p = 8;
  } else {
    return std::nullopt;
  }
  if (mo < 1 || mo > 12 || d < 1 || d > 31) return std::nullopt;
  DateTime dt;
  if (p < s.size()) {
    char sep = s[p];
    if (sep != 'T' && sep != ' ' && sep != 't') return std::nullopt;
    ++p;
    if (!digits(s, p, 2, h)) return std::nullopt;
    p += 2;
    bool colon = p < s.size() && s[p] == ':';
    if (colon) ++p;
    if (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) {
      if (!digits(s, p, 2, mi)) return std::nullopt;
      p += 2;
      if (p < s.size() && s[p] == ':') ++p;
      if (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) {
        if (!digits(s, p, 2, se)) return std::nullopt;
        p += 2;
        if (p < s.size() && (s[p] == '.' || s[p] == ',')) {
          ++p;
          std::size_t start = p;
          while (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) ++p;
          std::string frac = s.substr(start, p - start);
          if (frac.empty()) return std::nullopt;
          frac = (frac + "000000").substr(0, 6);
          us = std::atoi(frac.c_str());
        }
      }
    }
    if (p < s.size()) {
      char sign = s[p];
      if (sign != '+' && sign != '-') return std::nullopt;
      ++p;
      int oh = 0, om = 0;
      if (!digits(s, p, 2, oh)) return std::nullopt;
      p += 2;
      if (p < s.size() && s[p] == ':') ++p;
      if (p < s.size()) {
        if (!digits(s, p, 2, om)) return std::nullopt;
        p += 2;
      }
      if (p != s.size()) return std::nullopt;
      dt.aware = true;
      dt.offset_min = (sign == '-' ? -1 : 1) * (oh * 60 + om);
    }
  }
  if (h > 23 || mi > 59 || se > 59) return std::nullopt;
  dt.local_seconds = days_from_civil(y, static_cast<unsigned>(mo), static_cast<unsigned>(d)) * 86400 + h * 3600 + mi * 60 + se;
  dt.microsecond = us;
  return dt;
}

std::optional<DateTime> parse_utc_datetime(const std::string& text) {
  std::string s = text;
  std::size_t a = 0;
  while (a < s.size() && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  s = s.substr(a);
  while (!s.empty() && std::isspace(static_cast<unsigned char>(s.back()))) s.pop_back();
  if (s.empty()) return std::nullopt;
  std::replace(s.begin(), s.end(), '_', 'T');
  auto dt = parse_iso_datetime(s);
  if (!dt) return std::nullopt;
  return dt->to_utc();
}

std::optional<std::string> iso_utc(const std::string& text) {
  auto dt = parse_utc_datetime(text);
  if (!dt) return std::nullopt;
  return dt->iso_utc();
}

std::optional<DateTime> parse_compact_utc(const std::string& text) {
  int y, mo, d, h, mi;
  if (text.size() != 13 || (text[8] != 'Z' && text[8] != 'z')) return std::nullopt;
  if (!digits(text, 0, 4, y) || !digits(text, 4, 2, mo) || !digits(text, 6, 2, d) || !digits(text, 9, 2, h) ||
      !digits(text, 11, 2, mi))
    return std::nullopt;
  DateTime dt;
  dt.aware = true;
  dt.local_seconds = days_from_civil(y, static_cast<unsigned>(mo), static_cast<unsigned>(d)) * 86400 + h * 3600 + mi * 60;
  return dt;
}

std::optional<DateTime> decode_cf_time(double value, const std::string& units) {
  std::string u = units;
  std::string low = u;
  std::transform(low.begin(), low.end(), low.begin(), ::tolower);
  std::size_t since = low.find(" since ");
  if (since == std::string::npos) return std::nullopt;
  std::string unit = low.substr(0, since);
  while (!unit.empty() && std::isspace(static_cast<unsigned char>(unit.back()))) unit.pop_back();
  double scale = 0.0;
  if (unit == "seconds" || unit == "second" || unit == "s" || unit == "secs" || unit == "sec") scale = 1.0;
  else if (unit == "minutes" || unit == "minute" || unit == "min" || unit == "mins") scale = 60.0;
  else if (unit == "hours" || unit == "hour" || unit == "h" || unit == "hr" || unit == "hrs") scale = 3600.0;
  else if (unit == "days" || unit == "day" || unit == "d") scale = 86400.0;
  else return std::nullopt;
  std::string ref = u.substr(since + 7);
  // Strip a trailing " UTC"/" utc" timezone label used by Sprtz units.
  std::string refl = ref;
  std::transform(refl.begin(), refl.end(), refl.begin(), ::tolower);
  for (const char* label : {" utc", " gmt"}) {
    std::size_t pos = refl.rfind(label);
    if (pos != std::string::npos && pos + std::char_traits<char>::length(label) == refl.size()) ref = ref.substr(0, pos);
  }
  // CF allows single-digit fields ("1970-1-1 0:0:0"); normalise them.
  int y = 0, mo = 1, d = 1, h = 0, mi = 0;
  double se = 0.0;
  int n = std::sscanf(ref.c_str(), "%d-%d-%d%*[ T]%d:%d:%lf", &y, &mo, &d, &h, &mi, &se);
  if (n < 3) return std::nullopt;
  DateTime base;
  base.aware = true;
  base.local_seconds = days_from_civil(y, static_cast<unsigned>(mo), static_cast<unsigned>(d)) * 86400 + h * 3600 + mi * 60;
  return base.plus_seconds(se + value * scale);
}

}  // namespace sprtzpp
