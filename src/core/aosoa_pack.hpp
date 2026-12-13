/*
 * Copyright (C) 2025-2026 The ESPResSo project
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

#include <config/config.hpp>

#include "cell_system/CellStructure.hpp"

#include <utils/attributes.hpp>
#include <utils/device_qualifier.hpp>

#include <Kokkos_Core.hpp>

#include <omp.h>

#include <atomic>
#include <cstdint>
#include <span>

struct CellStructure::AoSoA_pack {
  // Store-aliased views are indexed by store row, obtained from a pack index
  // through row(i); their layout must match the store columns' layout.
  // Pack-owned columns are caches of store columns, indexed by pack index.
  using PositionViewType =
      Kokkos::View<double *[3], ParticleStore::StateVectorLayout,
                   Kokkos::HostSpace>;
  using VelocityViewType =
      Kokkos::View<double *[3], ParticleStore::StateVectorLayout,
                   Kokkos::HostSpace>;
  using DirectorViewType =
      Kokkos::View<double *[3], ParticleStore::StateVectorLayout,
                   Kokkos::HostSpace>;
  using ImageViewType = Kokkos::View<int *[3], ParticleStore::StateVectorLayout,
                                     Kokkos::HostSpace>;
  using RowMapViewType = Kokkos::View<int const *, Kokkos::HostSpace>;
  using ChargeViewType = Kokkos::View<double *, Kokkos::HostSpace>;
  using DipmViewType = Kokkos::View<double *, Kokkos::HostSpace>;
  using IdViewType = Kokkos::View<int *, Kokkos::HostSpace>;
  using TypeViewType = Kokkos::View<int *, Kokkos::HostSpace>;
  using MassViewType = Kokkos::View<double *, Kokkos::HostSpace>;
  using FlagsViewType = Kokkos::View<uint8_t *, Kokkos::HostSpace>;

  // Store-aliased / store-derived columns (indexed by store row).
  PositionViewType position;
  ImageViewType image;
  DirectorViewType director;
  VelocityViewType velocity;
  IdViewType id;
  MassViewType mass;
  // Bonded Coulomb needs charges without a solver, so `charge` aliases the
  // store rather than using `pair_charge`.
  ChargeViewType charge;
  // Pack-index -> store-row translation. Identity on the local prefix.
  RowMapViewType row_map;

  // Pack-owned columns (indexed by pack index). `type` is written on rebuild;
  // `pair_charge`/`pair_dipm` are refreshed per step only when the respective
  // solver is active.
  TypeViewType type;
  ChargeViewType pair_charge;
  DipmViewType pair_dipm;
  FlagsViewType flags;

  AoSoA_pack() = default;

  AoSoA_pack(std::size_t num_particles) { resize(num_particles); }

  /** @brief Translate a pack index to its ParticleStore row. */
  ESPRESSO_ATTR_ALWAYS_INLINE KOKKOS_INLINE_FUNCTION int
  row(std::size_t i) const {
    return row_map(i);
  }

  HOST_ONLY_QUALIFIER
  void resize(std::size_t num_particles) {
    // Only pack-owned columns are allocated; `flags` is the size sentinel.
    if (flags.extent(0) == 0) {
      // First allocation
      type =
          TypeViewType(Kokkos::view_alloc(Kokkos::WithoutInitializing, "type"),
                       num_particles);
      pair_charge = ChargeViewType(
          Kokkos::view_alloc(Kokkos::WithoutInitializing, "pair_charge"),
          num_particles);
      pair_dipm = DipmViewType(
          Kokkos::view_alloc(Kokkos::WithoutInitializing, "pair_dipm"),
          num_particles);
      flags = FlagsViewType("flags", num_particles);
    } else if (flags.extent(0) == num_particles) {
      // Same extent: keep the views. Kokkos::realloc() would zero-fill the
      // flags, but the caller zeroes them anyway.
      return;
    } else {
      // Reallocation
      Kokkos::realloc(Kokkos::WithoutInitializing, type, num_particles);
      Kokkos::realloc(Kokkos::WithoutInitializing, pair_charge, num_particles);
      Kokkos::realloc(Kokkos::WithoutInitializing, pair_dipm, num_particles);
      Kokkos::realloc(flags, num_particles);
    }
  }

  template <typename array_layout, typename T, std::size_t N>
  DEVICE_QUALIFIER std::span<T, N>
  get_span_at(Kokkos::View<T *[N], array_layout, Kokkos::HostSpace> const &view,
              std::size_t i) const {
    return std::span<T, N>(const_cast<T *>(&view(i, 0)), N);
  }

  template <typename array_layout, typename T, std::size_t N>
  DEVICE_QUALIFIER Utils::Vector<T, N> get_vector_at(
      Kokkos::View<T *[N], array_layout, Kokkos::HostSpace> const &view,
      std::size_t i) const {
    Utils::Vector<T, N> result;
    auto const data = result.data();
#if !defined(__NVCOMPILER) && !defined(__CUDACC__)
#if defined(__clang__)
#pragma omp unroll
#elif defined(__GNUC__) or defined(__GNUG__)
#pragma GCC unroll 8
#endif
#endif
    for (std::size_t j = 0ul; j < N; j += 1ul) {
      data[j] = view(i, j);
    }
    return result;
  }

  template <typename array_layout, typename T, std::size_t N>
  DEVICE_QUALIFIER void
  set_vector_at(Kokkos::View<T *[N], array_layout, Kokkos::HostSpace> &view,
                std::size_t i, Utils::Vector<T, N> const &value) {
#if !defined(__NVCOMPILER) && !defined(__CUDACC__)
#if defined(__clang__)
#pragma omp unroll
#elif defined(__GNUC__) or defined(__GNUG__)
#pragma GCC unroll 8
#endif
#endif
    for (std::size_t j = 0ul; j < N; j += 1ul) {
      view(i, j) = value[j];
    }
  }

  // Aggregate of the per-particle exclusion flag over the whole pack (local +
  // ghost). It lets the specialized-kernel dispatch decide in O(1) whether any
  // packed particle carries an exclusion, instead of sweeping every flag on
  // every force call. It is only ever transitioned false->true during a commit
  // sweep (which runs under Kokkos::parallel_for on the host execution space),
  // so a relaxed atomic store suffices; reads happen after the sweep's
  // Kokkos::fence() and are therefore race-free. The atomic member makes
  // AoSoA_pack non-copyable and non-movable, which is fine: it is only ever
  // default-constructed via std::make_unique and accessed by reference (see
  // CellStructure::m_aosoa).
  std::atomic<bool> any_exclusion{false};

  void reset_any_exclusion() {
    any_exclusion.store(false, std::memory_order_relaxed);
  }

  bool has_any_exclusion() const {
    return any_exclusion.load(std::memory_order_relaxed);
  }

  // Host-only: record that some particle carries an exclusion. Kept out of the
  // device-qualified set_has_exclusion so the atomic never appears in device
  // code; commit_particle calls this from the host commit sweep. Test before
  // setting: after the first write the flag's cache line stays shared, so
  // exclusion-heavy sweeps don't ping-pong it across threads.
  void mark_any_exclusion() {
    if (not any_exclusion.load(std::memory_order_relaxed)) {
      any_exclusion.store(true, std::memory_order_relaxed);
    }
  }

  DEVICE_QUALIFIER void set_has_exclusion(std::size_t i, bool value) {
    flags(i) = value ? uint8_t{1} : uint8_t{0};
  }

  DEVICE_QUALIFIER bool has_exclusion(std::size_t i) const {
    return flags(i) == uint8_t{1};
  }

#ifdef ESPRESSO_ELECTROSTATICS
  /**
   * @brief Debug freshness check for the pack-owned @ref pair_charge column.
   *
   * Checks that @ref pair_charge equals the store charges for the first
   * @p n_part pack entries. Only active with ESPRESSO_ADDITIONAL_CHECKS.
   */
  void assert_pair_charge_fresh([[maybe_unused]] std::size_t n_part) const {
#ifdef ESPRESSO_ADDITIONAL_CHECKS
    for (std::size_t i = 0ul; i < n_part; ++i) {
      assert(pair_charge(i) == charge(row(i)) &&
             "P3M/Coulomb gather read a STALE pack charge column: "
             "refresh_pack_charges was not called after the store q column "
             "last changed");
    }
#endif
  }
#endif
};
