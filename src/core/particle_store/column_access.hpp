/*
 * Copyright (C) 2026 The ESPResSo project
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

/**
 * @file
 * Read and write one row of a 2-D column view as a vector or quaternion.
 * The functions work for any layout of the view.
 */

#include <utils/Vector.hpp>
#include <utils/quaternion.hpp>

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <type_traits>

/** @brief Copy the @p N components of row @p row into a vector. */
template <class T, std::size_t N, class... Properties>
Utils::Vector<std::remove_const_t<T>, N>
get_vector_at(Kokkos::View<T *[N], Properties...> const &view,
              std::size_t const row) {
  Utils::Vector<std::remove_const_t<T>, N> value;
  for (std::size_t j = 0u; j < N; ++j) {
    value[j] = view(row, j);
  }
  return value;
}

/** @brief Copy the components of @p value into row @p row. */
template <class T, std::size_t N, class... Properties>
void set_vector_at(Kokkos::View<T *[N], Properties...> const &view,
                   std::size_t const row, Utils::Vector<T, N> const &value) {
  for (std::size_t j = 0u; j < N; ++j) {
    view(row, j) = value[j];
  }
}

/** @brief Copy the four components of row @p row into a quaternion. */
template <class T, class... Properties>
Utils::Quaternion<std::remove_const_t<T>>
get_quaternion_at(Kokkos::View<T *[4], Properties...> const &view,
                  std::size_t const row) {
  Utils::Quaternion<std::remove_const_t<T>> value;
  for (std::size_t j = 0u; j < 4u; ++j) {
    value[j] = view(row, j);
  }
  return value;
}

/** @brief Copy the components of @p value into row @p row. */
template <class T, class... Properties>
void set_quaternion_at(Kokkos::View<T *[4], Properties...> const &view,
                       std::size_t const row,
                       Utils::Quaternion<T> const &value) {
  for (std::size_t j = 0u; j < 4u; ++j) {
    view(row, j) = value[j];
  }
}
