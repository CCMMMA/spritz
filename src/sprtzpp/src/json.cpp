// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
#include "sprtzpp/json.hpp"

#include <unistd.h>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <filesystem>
#include <fstream>
#include <sstream>

namespace sprtzpp {

Json::Json(const std::vector<double>& values) : type_(Type::Array), a_(std::make_shared<Array>()) {
  a_->reserve(values.size());
  for (double v : values) a_->emplace_back(v);
}

Json::Json(const std::vector<std::string>& values) : type_(Type::Array), a_(std::make_shared<Array>()) {
  a_->reserve(values.size());
  for (const auto& v : values) a_->emplace_back(v);
}

void Json::detach() {
  if (a_ && a_.use_count() > 1) a_ = std::make_shared<Array>(*a_);
  if (o_ && o_.use_count() > 1) o_ = std::make_shared<Object>(*o_);
}

bool Json::as_bool() const {
  switch (type_) {
    case Type::Bool: return b_;
    case Type::Int: return i_ != 0;
    case Type::Double: return d_ != 0.0;
    case Type::String: return !s_.empty();
    case Type::Null: return false;
    default: return size() > 0;
  }
}

static std::string trim(const std::string& s) {
  std::size_t a = 0, b = s.size();
  while (a < b && std::isspace(static_cast<unsigned char>(s[a]))) ++a;
  while (b > a && std::isspace(static_cast<unsigned char>(s[b - 1]))) --b;
  return s.substr(a, b - a);
}

double Json::as_double() const {
  switch (type_) {
    case Type::Int: return static_cast<double>(i_);
    case Type::Double: return d_;
    case Type::Bool: return b_ ? 1.0 : 0.0;
    case Type::String: {
      std::string t = trim(s_);
      std::string low = t;
      std::transform(low.begin(), low.end(), low.begin(), ::tolower);
      if (low == "nan" || low == "+nan" || low == "-nan") return std::nan("");
      if (low == "inf" || low == "+inf" || low == "infinity") return INFINITY;
      if (low == "-inf" || low == "-infinity") return -INFINITY;
      char* end = nullptr;
      double v = std::strtod(t.c_str(), &end);
      if (t.empty() || end == nullptr || *end != '\0') throw JsonError("could not convert string to float: '" + s_ + "'");
      return v;
    }
    default: throw JsonError("value is not a number");
  }
}

long long Json::as_int() const {
  switch (type_) {
    case Type::Int: return i_;
    case Type::Double: return static_cast<long long>(std::trunc(d_));
    case Type::Bool: return b_ ? 1 : 0;
    case Type::String: {
      std::string t = trim(s_);
      char* end = nullptr;
      long long v = std::strtoll(t.c_str(), &end, 10);
      if (t.empty() || *end != '\0') throw JsonError("invalid literal for int(): '" + s_ + "'");
      return v;
    }
    default: throw JsonError("value is not an integer");
  }
}

std::string Json::as_string() const {
  switch (type_) {
    case Type::String: return s_;
    case Type::Int: return std::to_string(i_);
    case Type::Double: return py_float_repr(d_);
    case Type::Bool: return b_ ? "True" : "False";
    case Type::Null: return "None";
    default: return dump(-1, false);
  }
}

const std::string& Json::str() const {
  if (type_ != Type::String) throw JsonError("value is not a string");
  return s_;
}

const Json::Array& Json::as_array() const {
  if (type_ != Type::Array) throw JsonError("value is not an array");
  return *a_;
}
Json::Array& Json::as_array() {
  if (type_ != Type::Array) throw JsonError("value is not an array");
  detach();
  return *a_;
}
const Json::Object& Json::as_object() const {
  if (type_ != Type::Object) throw JsonError("value is not an object");
  return *o_;
}
Json::Object& Json::as_object() {
  if (type_ != Type::Object) throw JsonError("value is not an object");
  detach();
  return *o_;
}

bool Json::contains(const std::string& key) const { return find(key) != nullptr; }

const Json* Json::find(const std::string& key) const {
  if (type_ != Type::Object) return nullptr;
  for (const auto& kv : *o_)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

Json* Json::find(const std::string& key) {
  if (type_ != Type::Object) return nullptr;
  detach();
  for (auto& kv : *o_)
    if (kv.first == key) return &kv.second;
  return nullptr;
}

const Json& Json::at(const std::string& key) const {
  const Json* v = find(key);
  if (!v) throw JsonError("missing key: " + key);
  return *v;
}

Json& Json::operator[](const std::string& key) {
  if (type_ == Type::Null) *this = object();
  if (Json* v = find(key)) return *v;
  as_object().emplace_back(key, Json());
  return o_->back().second;
}

void Json::set(const std::string& key, Json value) { (*this)[key] = std::move(value); }

void Json::erase(const std::string& key) {
  if (type_ != Type::Object) return;
  auto& obj = as_object();
  obj.erase(std::remove_if(obj.begin(), obj.end(), [&](const auto& kv) { return kv.first == key; }), obj.end());
}

std::size_t Json::size() const {
  if (type_ == Type::Array) return a_->size();
  if (type_ == Type::Object) return o_->size();
  if (type_ == Type::String) return s_.size();
  return 0;
}

void Json::push_back(Json value) {
  if (type_ == Type::Null) *this = array();
  as_array().push_back(std::move(value));
}

bool Json::truthy() const {
  if (type_ == Type::Bool) return b_;
  if (type_ == Type::Null) return false;
  std::string t = trim(as_string());
  std::transform(t.begin(), t.end(), t.begin(), ::tolower);
  return t == "1" || t == "true" || t == "yes" || t == "y" || t == "on";
}

// ---------------------------------------------------------------- parsing
namespace {
struct Parser {
  const std::string& s;
  std::size_t p = 0;
  explicit Parser(const std::string& text) : s(text) {}
  [[noreturn]] void fail(const std::string& msg) const {
    throw JsonError("invalid JSON at offset " + std::to_string(p) + ": " + msg);
  }
  void ws() {
    while (p < s.size() && (s[p] == ' ' || s[p] == '\t' || s[p] == '\n' || s[p] == '\r')) ++p;
  }
  bool lit(const char* t) {
    std::size_t n = std::strlen(t);
    if (s.compare(p, n, t) == 0) {
      p += n;
      return true;
    }
    return false;
  }
  static void utf8(std::string& out, unsigned cp) {
    if (cp < 0x80) out += static_cast<char>(cp);
    else if (cp < 0x800) {
      out += static_cast<char>(0xC0 | (cp >> 6));
      out += static_cast<char>(0x80 | (cp & 0x3F));
    } else if (cp < 0x10000) {
      out += static_cast<char>(0xE0 | (cp >> 12));
      out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
      out += static_cast<char>(0x80 | (cp & 0x3F));
    } else {
      out += static_cast<char>(0xF0 | (cp >> 18));
      out += static_cast<char>(0x80 | ((cp >> 12) & 0x3F));
      out += static_cast<char>(0x80 | ((cp >> 6) & 0x3F));
      out += static_cast<char>(0x80 | (cp & 0x3F));
    }
  }
  unsigned hex4() {
    if (p + 4 > s.size()) fail("truncated unicode escape");
    unsigned v = 0;
    for (int i = 0; i < 4; ++i) {
      char c = s[p++];
      v <<= 4;
      if (c >= '0' && c <= '9') v |= c - '0';
      else if (c >= 'a' && c <= 'f') v |= c - 'a' + 10;
      else if (c >= 'A' && c <= 'F') v |= c - 'A' + 10;
      else fail("bad unicode escape");
    }
    return v;
  }
  std::string string() {
    if (s[p] != '"') fail("expected string");
    ++p;
    std::string out;
    while (true) {
      if (p >= s.size()) fail("unterminated string");
      char c = s[p++];
      if (c == '"') break;
      if (c == '\\') {
        if (p >= s.size()) fail("bad escape");
        char e = s[p++];
        switch (e) {
          case '"': out += '"'; break;
          case '\\': out += '\\'; break;
          case '/': out += '/'; break;
          case 'b': out += '\b'; break;
          case 'f': out += '\f'; break;
          case 'n': out += '\n'; break;
          case 'r': out += '\r'; break;
          case 't': out += '\t'; break;
          case 'u': {
            unsigned cp = hex4();
            if (cp >= 0xD800 && cp < 0xDC00 && p + 1 < s.size() && s[p] == '\\' && s[p + 1] == 'u') {
              p += 2;
              unsigned lo = hex4();
              cp = 0x10000 + ((cp - 0xD800) << 10) + (lo - 0xDC00);
            }
            utf8(out, cp);
            break;
          }
          default: fail("bad escape");
        }
      } else {
        out += c;
      }
    }
    return out;
  }
  Json number() {
    std::size_t start = p;
    bool is_float = false;
    if (s[p] == '-') ++p;
    while (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) ++p;
    if (p < s.size() && s[p] == '.') {
      is_float = true;
      ++p;
      while (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) ++p;
    }
    if (p < s.size() && (s[p] == 'e' || s[p] == 'E')) {
      is_float = true;
      ++p;
      if (p < s.size() && (s[p] == '+' || s[p] == '-')) ++p;
      while (p < s.size() && std::isdigit(static_cast<unsigned char>(s[p]))) ++p;
    }
    std::string t = s.substr(start, p - start);
    if (t.empty() || t == "-") fail("bad number");
    if (!is_float) {
      errno = 0;
      long long v = std::strtoll(t.c_str(), nullptr, 10);
      if (errno == 0) return Json(v);
    }
    return Json(std::strtod(t.c_str(), nullptr));
  }
  Json value() {
    ws();
    if (p >= s.size()) fail("unexpected end");
    char c = s[p];
    if (c == '{') {
      ++p;
      Json obj = Json::object();
      ws();
      if (p < s.size() && s[p] == '}') {
        ++p;
        return obj;
      }
      while (true) {
        ws();
        std::string key = string();
        ws();
        if (p >= s.size() || s[p] != ':') fail("expected ':'");
        ++p;
        Json v = value();
        // Python dict semantics: duplicate keys keep the last value.
        if (Json* existing = obj.find(key)) *existing = std::move(v);
        else obj.as_object().emplace_back(std::move(key), std::move(v));
        ws();
        if (p < s.size() && s[p] == ',') {
          ++p;
          continue;
        }
        if (p < s.size() && s[p] == '}') {
          ++p;
          break;
        }
        fail("expected ',' or '}'");
      }
      return obj;
    }
    if (c == '[') {
      ++p;
      Json arr = Json::array();
      ws();
      if (p < s.size() && s[p] == ']') {
        ++p;
        return arr;
      }
      while (true) {
        arr.as_array().push_back(value());
        ws();
        if (p < s.size() && s[p] == ',') {
          ++p;
          continue;
        }
        if (p < s.size() && s[p] == ']') {
          ++p;
          break;
        }
        fail("expected ',' or ']'");
      }
      return arr;
    }
    if (c == '"') return Json(string());
    if (lit("true")) return Json(true);
    if (lit("false")) return Json(false);
    if (lit("null")) return Json();
    // Python's json module accepts these non-standard constants by default.
    if (lit("NaN")) return Json(std::nan(""));
    if (lit("Infinity")) return Json(INFINITY);
    if (lit("-Infinity")) return Json(-INFINITY);
    return number();
  }
};
}  // namespace

Json Json::parse(const std::string& text) {
  Parser parser(text);
  Json v = parser.value();
  parser.ws();
  if (parser.p != text.size()) parser.fail("extra data");
  return v;
}

Json Json::parse_file(const std::string& path) {
  std::ifstream in(path, std::ios::binary);
  if (!in) throw JsonError("JSON file not found: " + path);
  std::stringstream ss;
  ss << in.rdbuf();
  try {
    return parse(ss.str());
  } catch (const JsonError& e) {
    throw JsonError("invalid JSON in " + path + ": " + e.what());
  }
}

// ---------------------------------------------------------------- writing
std::string py_float_repr(double value) {
  if (std::isnan(value)) return "nan";
  if (std::isinf(value)) return value > 0 ? "inf" : "-inf";
  if (value == 0.0) return std::signbit(value) ? "-0.0" : "0.0";
  // Shortest round-trip digits in scientific form: d.ddddde[+-]x
  char buf[64];
#if defined(SPRTZPP_HAVE_FP_TO_CHARS)
  auto res = std::to_chars(buf, buf + sizeof(buf), value, std::chars_format::scientific);
  std::string sci(buf, res.ptr);
#else
  // No floating-point to_chars (GCC < 11): the shortest precision whose
  // correctly rounded %e text parses back to the same double. Correct
  // rounding picks the closest candidate, as to_chars and Python repr do.
  std::string sci;
  for (int prec = 0; prec <= 17; ++prec) {
    std::snprintf(buf, sizeof(buf), "%.*e", prec, value);
    if (std::strtod(buf, nullptr) == value || prec == 17) {
      sci = buf;
      break;
    }
  }
#endif
  bool neg = sci[0] == '-';
  if (neg) sci.erase(0, 1);
  std::size_t epos = sci.find('e');
  std::string mant = sci.substr(0, epos);
  int exp10 = std::stoi(sci.substr(epos + 1));
  std::string digits;
  for (char c : mant)
    if (c != '.') digits += c;
  while (digits.size() > 1 && digits.back() == '0') digits.pop_back();
  int ndigits = static_cast<int>(digits.size());
  int decpt = exp10 + 1;  // position of the decimal point relative to digits
  std::string out;
  if (decpt > -4 && decpt <= 16) {
    if (decpt <= 0) {
      out = "0." + std::string(static_cast<std::size_t>(-decpt), '0') + digits;
    } else if (decpt >= ndigits) {
      out = digits + std::string(static_cast<std::size_t>(decpt - ndigits), '0') + ".0";
    } else {
      out = digits.substr(0, static_cast<std::size_t>(decpt)) + "." + digits.substr(static_cast<std::size_t>(decpt));
    }
  } else {
    out = digits.substr(0, 1);
    if (ndigits > 1) out += "." + digits.substr(1);
    int e = decpt - 1;
    char eb[16];
    std::snprintf(eb, sizeof(eb), "e%c%02d", e < 0 ? '-' : '+', std::abs(e));
    out += eb;
  }
  return neg ? "-" + out : out;
}

std::string py_list_repr(const std::vector<double>& values) {
  std::string out = "[";
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i) out += ", ";
    out += py_float_repr(values[i]);
  }
  return out + "]";
}

std::string py_int_list_repr(const std::vector<long long>& values) {
  std::string out = "[";
  for (std::size_t i = 0; i < values.size(); ++i) {
    if (i) out += ", ";
    out += std::to_string(values[i]);
  }
  return out + "]";
}

std::string json_escape(const std::string& text) {
  std::string out = "\"";
  std::size_t i = 0;
  auto emit_u = [&](unsigned cp) {
    char b[8];
    std::snprintf(b, sizeof(b), "\\u%04x", cp);
    out += b;
  };
  while (i < text.size()) {
    unsigned char c = static_cast<unsigned char>(text[i]);
    if (c == '"') out += "\\\"";
    else if (c == '\\') out += "\\\\";
    else if (c == '\n') out += "\\n";
    else if (c == '\r') out += "\\r";
    else if (c == '\t') out += "\\t";
    else if (c == '\b') out += "\\b";
    else if (c == '\f') out += "\\f";
    else if (c < 0x20) emit_u(c);
    else if (c < 0x80) out += static_cast<char>(c);
    else {
      // Decode UTF-8 and emit \uXXXX (with surrogate pairs) like ensure_ascii.
      unsigned cp = 0;
      int extra = 0;
      if ((c & 0xE0) == 0xC0) { cp = c & 0x1F; extra = 1; }
      else if ((c & 0xF0) == 0xE0) { cp = c & 0x0F; extra = 2; }
      else { cp = c & 0x07; extra = 3; }
      for (int k = 0; k < extra && i + 1 < text.size(); ++k) cp = (cp << 6) | (static_cast<unsigned char>(text[++i]) & 0x3F);
      if (cp >= 0x10000) {
        cp -= 0x10000;
        emit_u(0xD800 + (cp >> 10));
        emit_u(0xDC00 + (cp & 0x3FF));
      } else {
        emit_u(cp);
      }
    }
    ++i;
  }
  return out + "\"";
}

void Json::dump_into(std::string& out, int indent, int level, bool sort_keys) const {
  auto newline = [&](int lvl) {
    if (indent >= 0) {
      out += '\n';
      out += std::string(static_cast<std::size_t>(indent * lvl), ' ');
    }
  };
  switch (type_) {
    case Type::Null: out += "null"; break;
    case Type::Bool: out += b_ ? "true" : "false"; break;
    case Type::Int: out += std::to_string(i_); break;
    case Type::Double:
      if (!std::isfinite(d_)) throw JsonError("Out of range float values are not JSON compliant");
      out += py_float_repr(d_);
      break;
    case Type::String: out += json_escape(s_); break;
    case Type::Array: {
      if (a_->empty()) {
        out += "[]";
        break;
      }
      out += '[';
      for (std::size_t i = 0; i < a_->size(); ++i) {
        if (i) out += indent >= 0 ? "," : ", ";
        newline(level + 1);
        (*a_)[i].dump_into(out, indent, level + 1, sort_keys);
      }
      newline(level);
      out += ']';
      break;
    }
    case Type::Object: {
      if (o_->empty()) {
        out += "{}";
        break;
      }
      std::vector<const std::pair<std::string, Json>*> items;
      for (const auto& kv : *o_) items.push_back(&kv);
      if (sort_keys)
        std::stable_sort(items.begin(), items.end(), [](auto* a, auto* b) { return a->first < b->first; });
      out += '{';
      for (std::size_t i = 0; i < items.size(); ++i) {
        if (i) out += indent >= 0 ? "," : ", ";
        newline(level + 1);
        out += json_escape(items[i]->first);
        out += ": ";
        items[i]->second.dump_into(out, indent, level + 1, sort_keys);
      }
      newline(level);
      out += '}';
      break;
    }
  }
}

std::string Json::dump(int indent, bool sort_keys) const {
  std::string out;
  dump_into(out, indent, 0, sort_keys);
  return out;
}

void write_json_file(const std::string& path, const Json& value) {
  namespace fs = std::filesystem;
  fs::path p(path);
  if (p.has_parent_path()) fs::create_directories(p.parent_path());
  std::string text = value.dump(2, true) + "\n";
  fs::path tmp = p;
  tmp += ".tmp" + std::to_string(::getpid());
  {
    std::ofstream out(tmp, std::ios::binary);
    if (!out) throw JsonError("cannot write " + tmp.string());
    out << text;
  }
  fs::rename(tmp, p);
}

}  // namespace sprtzpp
