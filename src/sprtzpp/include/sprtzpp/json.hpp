// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Minimal ordered JSON value with a parser and a writer that reproduces the
// byte layout of Python's ``json.dump(data, indent=2, sort_keys=True,
// allow_nan=False)`` used by ``sprtz.io.jsonio.write_json``.  Floats are
// rendered with Python ``repr`` semantics (shortest round-trip digits) so
// JSON fallback products are interchangeable with the Python suite.
#pragma once

#include <cstdint>
#include <map>
#include <memory>
#include <stdexcept>
#include <string>
#include <utility>
#include <vector>

namespace sprtzpp {

class JsonError : public std::runtime_error {
 public:
  using std::runtime_error::runtime_error;
};

class Json {
 public:
  enum class Type { Null, Bool, Int, Double, String, Array, Object };
  using Array = std::vector<Json>;
  using Object = std::vector<std::pair<std::string, Json>>;  // insertion ordered

  Json() = default;
  Json(std::nullptr_t) {}
  Json(bool b) : type_(Type::Bool), b_(b) {}
  Json(int v) : type_(Type::Int), i_(v) {}
  Json(long v) : type_(Type::Int), i_(v) {}
  Json(long long v) : type_(Type::Int), i_(v) {}
  Json(unsigned v) : type_(Type::Int), i_(static_cast<long long>(v)) {}
  Json(unsigned long v) : type_(Type::Int), i_(static_cast<long long>(v)) {}
  Json(unsigned long long v) : type_(Type::Int), i_(static_cast<long long>(v)) {}
  Json(double v) : type_(Type::Double), d_(v) {}
  Json(const char* s) : type_(Type::String), s_(s) {}
  Json(std::string s) : type_(Type::String), s_(std::move(s)) {}
  Json(Array a) : type_(Type::Array), a_(std::make_shared<Array>(std::move(a))) {}
  Json(Object o) : type_(Type::Object), o_(std::make_shared<Object>(std::move(o))) {}
  Json(const std::vector<double>& values);
  Json(const std::vector<std::string>& values);

  static Json array() { return Json(Array{}); }
  static Json object() { return Json(Object{}); }

  Type type() const { return type_; }
  bool is_null() const { return type_ == Type::Null; }
  bool is_bool() const { return type_ == Type::Bool; }
  bool is_number() const { return type_ == Type::Int || type_ == Type::Double; }
  bool is_int() const { return type_ == Type::Int; }
  bool is_string() const { return type_ == Type::String; }
  bool is_array() const { return type_ == Type::Array; }
  bool is_object() const { return type_ == Type::Object; }

  bool as_bool() const;
  double as_double() const;   // numbers, numeric strings and bools (Python float())
  long long as_int() const;   // Python int() semantics for numbers / numeric strings
  std::string as_string() const;  // Python str() of the value
  const std::string& str() const;
  const Array& as_array() const;
  Array& as_array();
  const Object& as_object() const;
  Object& as_object();

  // Object helpers ------------------------------------------------------
  bool contains(const std::string& key) const;
  const Json* find(const std::string& key) const;
  Json* find(const std::string& key);
  const Json& at(const std::string& key) const;
  Json& operator[](const std::string& key);  // inserts null when missing
  void set(const std::string& key, Json value);
  void erase(const std::string& key);
  std::size_t size() const;
  // Array helpers -------------------------------------------------------
  void push_back(Json value);
  const Json& operator[](std::size_t i) const { return as_array().at(i); }

  // Truthiness used by the tolerant configuration readers (Python _truthy).
  bool truthy() const;

  static Json parse(const std::string& text);
  static Json parse_file(const std::string& path);
  // Python json.dumps(indent=2, sort_keys=True) layout.
  std::string dump(int indent = 2, bool sort_keys = true) const;

 private:
  Type type_ = Type::Null;
  bool b_ = false;
  long long i_ = 0;
  double d_ = 0.0;
  std::string s_;
  std::shared_ptr<Array> a_;
  std::shared_ptr<Object> o_;

  void dump_into(std::string& out, int indent, int level, bool sort_keys) const;
  void detach();
};

// Python ``repr(float)`` formatting (shortest round-trip, Py_DTSF_ADD_DOT_0).
std::string py_float_repr(double value);
// Python ``str()`` of a list of floats, e.g. "[10.0, 15.5]".
std::string py_list_repr(const std::vector<double>& values);
std::string py_int_list_repr(const std::vector<long long>& values);
// JSON string escaping with ``ensure_ascii=True``.
std::string json_escape(const std::string& text);

// Atomic JSON write (temporary file + rename) with trailing newline.
void write_json_file(const std::string& path, const Json& value);

}  // namespace sprtzpp
