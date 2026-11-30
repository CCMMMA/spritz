// Sprtz C++ implementation (sprtzpp) - MIT License, clean-room.
//
// Minimal row-major N-d array helpers (take / transpose / squeeze) used to
// reproduce NumPy axis selection in the WRF reader.
#pragma once

#include <cstddef>
#include <stdexcept>
#include <vector>

#include "sprtzpp/netcdf_cf.hpp"

namespace sprtzpp::nd {

inline std::vector<std::size_t> strides(const std::vector<std::size_t>& shape) {
  std::vector<std::size_t> s(shape.size(), 1);
  for (std::size_t i = shape.size(); i-- > 1;) s[i - 1] = s[i] * shape[i];
  return s;
}

// np.take(a, index, axis=axis)
inline Field take(const Field& a, std::size_t axis, std::size_t index) {
  Field out;
  out.shape = a.shape;
  out.shape.erase(out.shape.begin() + static_cast<long>(axis));
  std::size_t outer = 1, inner = 1;
  for (std::size_t i = 0; i < axis; ++i) outer *= a.shape[i];
  for (std::size_t i = axis + 1; i < a.shape.size(); ++i) inner *= a.shape[i];
  out.data.resize(outer * inner);
  for (std::size_t o = 0; o < outer; ++o)
    for (std::size_t i = 0; i < inner; ++i) out.data[o * inner + i] = a.data[(o * a.shape[axis] + index) * inner + i];
  return out;
}

// np.transpose(a, perm)
inline Field transpose(const Field& a, const std::vector<std::size_t>& perm) {
  Field out;
  const std::size_t nd = a.shape.size();
  out.shape.resize(nd);
  for (std::size_t i = 0; i < nd; ++i) out.shape[i] = a.shape[perm[i]];
  out.data.resize(a.data.size());
  auto in_strides = strides(a.shape);
  std::vector<std::size_t> idx(nd, 0);
  for (std::size_t k = 0; k < out.data.size(); ++k) {
    std::size_t src = 0;
    for (std::size_t i = 0; i < nd; ++i) src += idx[i] * in_strides[perm[i]];
    out.data[k] = a.data[src];
    for (std::size_t i = nd; i-- > 0;) {
      if (++idx[i] < out.shape[i]) break;
      idx[i] = 0;
    }
  }
  return out;
}

inline Field reshape(Field a, std::vector<std::size_t> shape) {
  a.shape = std::move(shape);
  return a;
}

inline Field prepend_axis(Field a) {
  a.shape.insert(a.shape.begin(), 1);
  return a;
}

}  // namespace sprtzpp::nd
