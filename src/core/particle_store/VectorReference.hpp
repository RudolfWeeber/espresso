/*
 * Copyright (C) 2017-2026 The ESPResSo project
 *
 * This file is part of ESPResSo.
 *
 * ESPResSo is free software: you can redistribute it and/or modify
 * it under the terms of the GNU General Public License as published by
 * the Free Software Foundation, either version 3 of the License, or
 * (at your option) any later version.
 *
 * ESPResSo is distributed in the hope that it will be useful,
 * but WITHOUT ANY WARRANTY; without even the implied warranty of
 * MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
 * GNU General Public License for more details.
 *
 * You should have received a copy of the GNU General Public License
 * along with this program.  If not, see <http://www.gnu.org/licenses/>.
 */
#pragma once
#include <utils/Vector.hpp>
#include <utils/quaternion.hpp>

#include <cassert>
#include <cmath>
#include <cstddef>

/**
 * @brief Write-through reference to one particle's @p N-component value
 * stored in a strided column; component @c j lives at
 * <tt>base[j * stride]</tt>.
 *
 * Arithmetic with @p Value needs an explicit conversion,
 * e.g. <tt>Utils::Vector3d(proxy) - vector</tt>.
 *
 * @tparam T      Component type.
 * @tparam N      Number of components.
 * @tparam Value  Value type the proxy converts to and from.
 */
template <class T, std::size_t N, class Value> class StridedReference {
  T *m_base;
  std::size_t m_stride;

public:
  StridedReference(T *base, std::size_t stride)
      : m_base(base), m_stride(stride) {
    assert(base != nullptr);
  }

  operator Value() const {
    Value value;
    for (std::size_t j = 0u; j < N; ++j) {
      value[j] = m_base[j * m_stride];
    }
    return value;
  }

  StridedReference &operator=(Value const &value) {
    for (std::size_t j = 0u; j < N; ++j) {
      m_base[j * m_stride] = value[j];
    }
    return *this;
  }

  /** Copying the proxy rebinds the reference; assignment writes through. */
  StridedReference(StridedReference const &) = default;

  // Copy-assignment writes values through, like std::vector<bool>::reference.
  StridedReference &operator=(StridedReference const &other) {
    if (this == &other) {
      return *this;
    }
    return *this = Value(other);
  }

  StridedReference &operator+=(Value const &value) {
    for (std::size_t j = 0u; j < N; ++j) {
      m_base[j * m_stride] += value[j];
    }
    return *this;
  }

  StridedReference &operator-=(Value const &value) {
    for (std::size_t j = 0u; j < N; ++j) {
      m_base[j * m_stride] -= value[j];
    }
    return *this;
  }

  StridedReference &operator*=(T const factor) {
    for (std::size_t j = 0u; j < N; ++j) {
      m_base[j * m_stride] *= factor;
    }
    return *this;
  }

  StridedReference &operator/=(T const divisor) {
    for (std::size_t j = 0u; j < N; ++j) {
      m_base[j * m_stride] /= divisor;
    }
    return *this;
  }

  T &operator[](std::size_t const j) {
    assert(j < N);
    return m_base[j * m_stride];
  }
  T const &operator[](std::size_t const j) const {
    assert(j < N);
    return m_base[j * m_stride];
  }

  T norm2() const {
    T result = m_base[0u] * m_base[0u];
    for (std::size_t j = 1u; j < N; ++j) {
      result += m_base[j * m_stride] * m_base[j * m_stride];
    }
    return result;
  }
  T norm() const { return std::sqrt(norm2()); }
};

using VectorReference = StridedReference<double, 3u, Utils::Vector3d>;
using IntegerVectorReference = StridedReference<int, 3u, Utils::Vector3i>;
using QuaternionReference =
    StridedReference<double, 4u, Utils::Quaternion<double>>;
