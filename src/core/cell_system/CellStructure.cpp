/*
 * Copyright (C) 2010-2026 The ESPResSo project
 * Copyright (C) 2002,2003,2004,2005,2006,2007,2008,2009,2010
 *   Max-Planck-Institute for Polymer Research, Theory Group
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

#include "cell_system/CellStructure.hpp"

#include "cell_system/AtomDecomposition.hpp"
#include "cell_system/HybridDecomposition.hpp"
#include "cell_system/ParticleDecomposition.hpp"
#include "cell_system/ParticleListOperations.hpp"
#include "cell_system/RegularDecomposition.hpp"

#include "BoxGeometry.hpp"
#include "LocalBondState.hpp"
#include "LocalBox.hpp"
#include "Particle.hpp"
#include "aosoa_pack.hpp"
#include "cell_system/CellStructureType.hpp"
#include "communication.hpp"
#include "errorhandling.hpp"
#include "ghosts.hpp"
#include "ghosts/HaloExchange.hpp"
#include "integrators/Propagation.hpp"
#include "kokkos_helpers.hpp"
#include "lees_edwards/lees_edwards.hpp"
#include "particle_enumeration.hpp"
#include "particle_node.hpp"
#include "particle_reduction.hpp"
#include "system/System.hpp"

#include <utils/Vector.hpp>
#include <utils/contains.hpp>
#include <utils/math/int_pow.hpp>
#include <utils/math/quaternion.hpp>
#include <utils/math/sqr.hpp>
#include <utils/quaternion.hpp>

#ifdef ESPRESSO_CALIPER
#include "caliper_utils.hpp"
#endif

#include <boost/mpi/collectives/all_reduce.hpp>

#include <omp.h>

#include <algorithm>
#include <cassert>
#include <cmath>
#include <cstddef>
#include <cstdint>
#include <iterator>
#include <memory>
#include <numbers>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <variant>
#include <vector>

CellStructure::~CellStructure() {
  assert(not m_pending_ghost_reduce.has_value() &&
         "~CellStructure: ghost force reduction still in flight at destruction "
         "— ghosts_reduce_forces_finish() was not called");
  clear_local_properties();
  // The handle reset below may finalize Kokkos: free the stores first.
  m_particle_store.release_columns();
  m_staging_store.release_columns();
  // Kokkos handle can only be freed after all Cabana containers have been freed
  m_kokkos_handle.reset();
}

void CellStructure::clear_local_properties() {
  m_scatter_force.reset();
  m_local_force.reset();
#ifdef ESPRESSO_ROTATION
  m_scatter_torque.reset();
  m_local_torque.reset();
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  m_scatter_dip_fld.reset();
  m_local_dip_fld.reset();
#endif
#ifdef ESPRESSO_NPT
  m_scatter_virial.reset();
  m_local_virial.reset();
#endif
  m_id_to_index.reset();
  m_aosoa.reset();
  m_verlet_list_cabana.reset();
  m_bond_state->clear();
  // Must run while Kokkos is alive.
  m_pack_index_to_store_row = Kokkos::View<int *, Kokkos::HostSpace>{};
#if defined(ESPRESSO_GAY_BERNE) or defined(ESPRESSO_DIPOLES)
  m_director_view = Kokkos::View<double *[3], ParticleStore::StateVectorLayout,
                                 Kokkos::HostSpace>{};
#endif
  m_rebuild_verlet_list_cabana = true;
}
void CellStructure::clear_bond_properties() { m_bond_state->reset(); }

void CellStructure::set_kokkos_handle(std::shared_ptr<KokkosHandle> handle) {
  m_kokkos_handle = std::move(handle);
  m_bond_state = std::make_unique<LocalBondState>();
}

static auto estimate_max_counts(double pair_cutoff,
                                std::size_t number_of_unique_particles,
                                double local_box_volume,
                                std::size_t num_local_particles) {
  if (std::isinf(pair_cutoff)) {
    return number_of_unique_particles;
  }
  if (pair_cutoff < 0.) {
    pair_cutoff = 0.;
  }
  // Estimate number of neighbors based on local density and cutoff sphere:
  // volume n_neighbors = rho * (4/3) * pi * r^3, where rho = n_particles /
  // volume
  auto const local_density =
      (local_box_volume > 0. && num_local_particles > 0)
          ? static_cast<double>(num_local_particles) / local_box_volume
          : 0.;
  auto const cutoff_sphere_volume =
      (4. / 3.) * std::numbers::pi * Utils::int_pow<3>(pair_cutoff);
  // account for local fluctuations. Empirical.
  auto const fluctuation_factor = 2.;
  auto max_counts = static_cast<std::size_t>(
      std::ceil(fluctuation_factor * local_density * cutoff_sphere_volume));
  std::size_t constexpr threshold_num = 16;
  if (max_counts < threshold_num) {
    max_counts = std::min(threshold_num, number_of_unique_particles);
  }
  return max_counts;
}

void CellStructure::rebuild_local_properties(double const pair_cutoff) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  assert(m_kokkos_handle);
  auto const num_part = get_unique_particles().size();
  auto const &system = get_system();
  auto const local_box_volume = system.local_geo->volume();
  auto max_counts = estimate_max_counts(pair_cutoff, num_part, local_box_volume,
                                        get_num_local_particles_cached());
#ifdef ESPRESSO_COLLISION_DETECTION
  if (system.has_collision_detection_enabled()) {
    // TODO: use other types of Verlet list data structures
    max_counts = num_part * 2ul;
  }
#endif
  if (m_local_force) { // local properties are reallocated
    if (get_local_force().extent(0) == num_part) {
      // Extents unchanged (always the case with a single MPI rank): zero the
      // existing buffers in place instead of freeing and reallocating the
      // O(n_threads * N) ScatterView scratch on every Verlet rebuild.
      reset_local_force_buffers();
      reset_torque_replicas_if_dirty();
      reset_dip_fld_replicas_if_dirty();
    } else {
      Kokkos::realloc(get_local_force(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_force.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_force()));
#ifdef ESPRESSO_ROTATION
      Kokkos::realloc(get_local_torque(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_torque.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_torque()));
      m_torque_replicas_dirty = false;
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
      Kokkos::realloc(get_local_dip_fld(), num_part);
      // underlying View extent changed -> scratch buffers must be rebuilt
      m_scatter_dip_fld.emplace(
          Kokkos::Experimental::create_scatter_view(get_local_dip_fld()));
      m_dip_fld_replicas_dirty = false;
#endif
    }
    auto const required_index_size = get_cached_max_local_particle_id() + 1;
    if (get_id_to_index().extent(0) !=
        static_cast<std::size_t>(required_index_size)) {
      Kokkos::realloc(Kokkos::WithoutInitializing, get_id_to_index(),
                      required_index_size);
    }
    kokkos_deep_copy(execution_space{}, get_id_to_index(), -1);
    // Resize particle views using AoSoA_pack's resize method
    m_aosoa->resize(num_part);
    kokkos_deep_copy(execution_space{}, m_aosoa->flags, uint8_t{0});
    m_verlet_list_cabana->reallocData(num_part, max_counts);
  } else { // local properties are initialized
    m_local_force = std::make_unique<ForceType>("local_force", num_part);
    m_scatter_force.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_force));
#ifdef ESPRESSO_ROTATION
    m_local_torque = std::make_unique<ForceType>("local_torque", num_part);
    m_scatter_torque.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_torque));
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
    m_local_dip_fld = std::make_unique<ForceType>("local_dip_fld", num_part);
    m_scatter_dip_fld.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_dip_fld));
#endif
    m_id_to_index = std::make_unique<Kokkos::View<int *, memory_space>>(
        Kokkos::view_alloc(execution_space{}, Kokkos::WithoutInitializing,
                           "id_to_index"),
        get_cached_max_local_particle_id() + 1);
    kokkos_deep_copy(execution_space{}, get_id_to_index(), -1);
    // Create AoSoA_pack and initialize with resize
    m_aosoa = std::make_unique<AoSoA_pack>();
    m_aosoa->resize(num_part);
    kokkos_deep_copy(execution_space{}, m_aosoa->flags, uint8_t{0});

    m_verlet_list_cabana =
        std::make_unique<ListType>(0ul, num_part, max_counts);
  }
#ifdef ESPRESSO_NPT
  if (not m_local_virial) {
    m_local_virial = std::make_unique<VirialType>("local_virial");
    m_scatter_virial.emplace(
        Kokkos::Experimental::create_scatter_view(*m_local_virial));
  } else {
    reset_virial_replicas_if_dirty();
  }
#endif
}

/** @brief Check one value per 4 KiB page, cheap enough for every step. */
[[maybe_unused]] static bool
sampled_values_are_zero(std::span<double const> values) {
  for (std::size_t i = 0u; i < values.size(); i += 512u) {
    if (values[i] != 0.) {
      return false;
    }
  }
  return true;
}

void CellStructure::reset_local_force_buffers() {
  kokkos_deep_copy(execution_space{}, get_local_force(), 0.);
  assert(
      sampled_values_are_zero(kokkos_scatter_view_replicas(*m_scatter_force)));
}

void CellStructure::contribute_and_reset_force_replicas() {
  kokkos_contribute_and_zero_replicas(get_local_force(), *m_scatter_force);
}

void CellStructure::reset_torque_replicas_if_dirty() {
#ifdef ESPRESSO_ROTATION
  if (m_torque_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_torque(), 0.);
    m_scatter_torque->reset();
    m_torque_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_dip_fld_replicas_if_dirty() {
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
  if (m_dip_fld_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_dip_fld(), 0.);
    m_scatter_dip_fld->reset();
    m_dip_fld_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_virial_replicas_if_dirty() {
#ifdef ESPRESSO_NPT
  if (m_virial_replicas_dirty) {
    kokkos_deep_copy(execution_space{}, get_local_virial(), 0.);
    m_scatter_virial->reset();
    m_virial_replicas_dirty = false;
  }
#endif
}

void CellStructure::reset_local_properties() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  reset_local_force_buffers();
  reset_torque_replicas_if_dirty();
  reset_dip_fld_replicas_if_dirty();
  reset_virial_replicas_if_dirty();
  // The exclusion `flags` column is only written on rebuild and must be kept.
}

void CellStructure::update_bond_storage(int &pair_count, int &angle_count,
                                        int &dihedral_count,
                                        Particle const &p) {
  auto &pair_list = m_bond_state->pair_list;
  auto &pair_ids = m_bond_state->pair_ids;
  auto &angle_list = m_bond_state->angle_list;
  auto &angle_ids = m_bond_state->angle_ids;
  auto &dihedral_list = m_bond_state->dihedral_list;
  auto &dihedral_ids = m_bond_state->dihedral_ids;
  for (auto const bond : p.bonds()) {
    auto const partner_ids = bond.partner_ids();
    try {
      auto const partners = resolve_bond_partners(partner_ids);
      // NOLINTNEXTLINE(clang-analyzer-security.ArrayBound)
      if (partners.size() == 1u) { // pair bonds
        auto p_index = Kokkos::atomic_fetch_add(&pair_count, 1);
        pair_list(p_index, 0) = p.id();
        pair_list(p_index, 1) = partners[0].id();
        pair_ids(p_index) = bond.bond_id();
      } else if (partners.size() == 2u) { // angle bond
        auto a_index = Kokkos::atomic_fetch_add(&angle_count, 1);
        angle_list(a_index, 0) = p.id();
        angle_list(a_index, 1) = partners[0].id();
        angle_list(a_index, 2) = partners[1].id();
        angle_ids(a_index) = bond.bond_id();
      } else if (partners.size() == 3u) { // dihedral bond
        auto d_index = Kokkos::atomic_fetch_add(&dihedral_count, 1);
        dihedral_list(d_index, 0) = p.id();
        dihedral_list(d_index, 1) = partners[0].id();
        dihedral_list(d_index, 2) = partners[1].id();
        dihedral_list(d_index, 3) = partners[2].id();
        dihedral_ids(d_index) = bond.bond_id();
      }
    } catch (BondResolutionError const &) {
      bond_resolution_error(partner_ids);
    }
  }
}

void CellStructure::set_index_map() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  // Pack order: all local rows, then each ghost row the particle index
  // resolves its id to.
  assert(not m_particle_store.is_dirty());
  auto &unique_particles = m_unique_particles;
  auto &unique_particle_views = m_unique_particle_views;
  unique_particles.clear();
  unique_particle_views.clear();
  auto const n_local = m_particle_store.number_of_local_particles();
  auto const n_total = m_particle_store.number_of_particles();
  unique_particle_views.reserve(n_total);
  int max_id = -1;
  int pair_count = 0;
  int angle_count = 0;
  int dihedral_count = 0;
  m_bond_state->reset_counts();
  // Local prefix: every local row participates, in row order.
  for (std::size_t r = 0u; r < n_local; ++r) {
    auto const &p = unique_particle_views.emplace_back(
        m_particle_store.make_view(static_cast<int>(r)));
    max_id = std::max(p.id(), max_id);
    for (auto const bond : p.bonds()) {
      auto const partner_ids = bond.partner_ids();
      if (partner_ids.empty()) {
        continue;
      }
      if (partner_ids.size() == 1u) {
        ++pair_count;
      } else if (partner_ids.size() == 2u) {
        ++angle_count;
      } else if (partner_ids.size() == 3u) {
        ++dihedral_count;
      }
    }
  }
  for (std::size_t r = n_local; r < n_total; ++r) {
    auto const id = m_particle_store.id(static_cast<int>(r));
    if (id < 0) {
      continue;
    }
    auto const resolved =
        (static_cast<unsigned int>(id) < m_id_to_store_row.size())
            ? m_id_to_store_row[static_cast<unsigned int>(id)]
            : no_store_row;
    if (resolved != static_cast<int>(r)) {
      continue; // shadowed by a local or by an earlier ghost of the same id
    }
    auto const &p = unique_particle_views.emplace_back(
        m_particle_store.make_view(static_cast<int>(r)));
    max_id = std::max(p.id(), max_id);
  }
  // The buffer is final-sized: the pointers stay stable.
  unique_particles.reserve(unique_particle_views.size());
  for (auto &p : unique_particle_views) {
    unique_particles.emplace_back(std::addressof(p));
  }
  set_local_bond_numbers(pair_count, angle_count, dihedral_count);
  m_bond_state->allocate();
  m_cached_max_local_particle_id = max_id;
  m_num_local_particles_cached = unique_particles.size();

  // Pack-index to store-row map; the identity on the locals.
  assert(not m_particle_store.is_dirty());
  auto const n_unique = unique_particles.size();
  if (m_pack_index_to_store_row.extent(0) != n_unique) {
    m_pack_index_to_store_row = Kokkos::View<int *, Kokkos::HostSpace>(
        Kokkos::ViewAllocateWithoutInitializing("pack_index_to_store_row"),
        n_unique);
  }
  for (std::size_t i = 0u; i < n_unique; ++i) {
    m_pack_index_to_store_row(i) = unique_particles[i]->store_row();
    assert(i >= n_local or m_pack_index_to_store_row(i) == static_cast<int>(i));
  }
  static_cast<void>(n_local);
}

void CellStructure::bind_pack_store_views() {
  auto &aosoa = *m_aosoa;
  aosoa.position = m_particle_store.position_view();
  aosoa.image = m_particle_store.image_box_view();
  aosoa.velocity = m_particle_store.velocity_view();
  // Charge must always be valid: BondedCoulomb needs it without a solver.
  // type, pair_charge and pair_dipm are pack-owned and not bound here.
  aosoa.id = m_particle_store.id_view();
#ifdef ESPRESSO_ELECTROSTATICS
  aosoa.charge = m_particle_store.q_view();
#endif
#ifdef ESPRESSO_MASS
  aosoa.mass = m_particle_store.mass_view();
#endif
  aosoa.row_map = m_pack_index_to_store_row;
#if defined(ESPRESSO_GAY_BERNE) or defined(ESPRESSO_DIPOLES)
  aosoa.director = m_director_view;
#endif
}

#if defined(ESPRESSO_GAY_BERNE) or defined(ESPRESSO_DIPOLES)
void CellStructure::update_director_view() {
#ifdef ESPRESSO_CALIPER
  CALI_CXX_MARK_FUNCTION;
#endif
  auto const n_total = m_particle_store.number_of_particles();
  if (m_director_view.extent(0) != n_total) {
    m_director_view =
        Kokkos::View<double *[3], ParticleStore::StateVectorLayout,
                     Kokkos::HostSpace>(
            Kokkos::ViewAllocateWithoutInitializing("director"), n_total);
  }
  auto quaternion = m_particle_store.quaternion_view();
  auto director = m_director_view;
  Kokkos::parallel_for("update_director_view",
                       Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(
                           std::size_t{0}, n_total),
                       [quaternion, director](std::size_t row) {
                         Utils::Quaternion<double> q;
                         q[0] = quaternion(row, 0);
                         q[1] = quaternion(row, 1);
                         q[2] = quaternion(row, 2);
                         q[3] = quaternion(row, 3);
                         auto const d =
                             Utils::convert_quaternion_to_director(q);
                         director(row, 0) = d[0];
                         director(row, 1) = d[1];
                         director(row, 2) = d[2];
                       });
  Kokkos::fence();
}
#endif

CellStructure::CellStructure(BoxGeometry const &box)
    : m_decomposition{std::make_unique<AtomDecomposition>(box)} {
  mark_particle_store_dirty();
}

// Must run before permute_rebuild: reads the current pending-removal mask
// and cell ranges.
void CellStructure::build_resort_permutation(
    std::vector<int> &permutation,
    std::vector<std::pair<std::size_t, std::size_t>> &cell_ranges) const {
  permutation.clear();
  cell_ranges.clear();
  auto const &store = m_particle_store;
  auto emit_cells = [&permutation, &cell_ranges,
                     &store](std::span<Cell *const> cells) {
    for (auto const *cell : cells) {
      auto const offset = permutation.size();
      auto const raw_offset = cell->offset();
      auto const raw_count = cell->count();
      for (std::size_t k = 0u; k < raw_count; ++k) {
        auto const old_row = static_cast<int>(raw_offset + k);
        if (store.is_pending_removal(old_row)) {
          continue;
        }
        permutation.push_back(old_row);
      }
      // Staged rows have no old row.
      for (std::size_t k = 0u; k < cell->staged().size(); ++k) {
        permutation.push_back(-1);
      }
      auto const count = permutation.size() - offset;
      cell_ranges.emplace_back(offset, count);
    }
  };
  emit_cells(decomposition().local_cells());
  emit_cells(decomposition().ghost_cells());
}

void CellStructure::ensure_particle_store_synchronized() {
  if (not m_particle_store.is_dirty()) {
    return;
  }
  auto wire_stores = [this](std::span<Cell *const> cells) {
    for (auto *cell : cells) {
      cell->set_store(m_particle_store);
    }
  };
  wire_stores(decomposition().local_cells());
  wire_stores(decomposition().ghost_cells());

  // rows() excludes pending-removed rows.
  auto cell_count = [](Cell const *cell) {
    return cell->rows().size() + cell->staged().size();
  };
  std::size_t n_local = 0u;
  for (auto const *cell : decomposition().local_cells()) {
    n_local += cell_count(cell);
  }
  std::size_t n_ghost = 0u;
  for (auto const *cell : decomposition().ghost_cells()) {
    n_ghost += cell_count(cell);
  }

  // Step 1: build the permutation and the new cell ranges.
  std::vector<int> permutation;
  std::vector<std::pair<std::size_t, std::size_t>> cell_ranges;
  build_resort_permutation(permutation, cell_ranges);
  assert(permutation.size() == n_local + n_ghost);

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  // Expected id per new row, checked after the rebuild.
  std::vector<int> debug_expected_ids;
  debug_expected_ids.reserve(permutation.size());
  {
    auto const &store = m_particle_store;
    auto capture_expected =
        [&store, &debug_expected_ids](std::span<Cell *const> cells) {
          for (auto const *cell : cells) {
            auto const raw_offset = cell->offset();
            auto const raw_count = cell->count();
            for (std::size_t k = 0u; k < raw_count; ++k) {
              auto const old_row = static_cast<int>(raw_offset + k);
              if (store.is_pending_removal(old_row)) {
                continue;
              }
              debug_expected_ids.push_back(store.id(old_row));
            }
            for (auto const &staged : cell->staged()) {
              debug_expected_ids.push_back(
                  staged.source_store != nullptr
                      ? staged.source_store->id(staged.source_row)
                      : -1);
            }
          }
        };
    capture_expected(decomposition().local_cells());
    capture_expected(decomposition().ghost_cells());
  }
#endif

  // Destination row of each staged entry, in build_resort_permutation order.
  struct StagedCopy {
    ParticleStore *source_store;
    int source_row;
    int destination_row;
  };
  std::vector<StagedCopy> staged_copies;
  {
    std::size_t new_row = 0u;
    auto collect_staged = [this, &new_row,
                           &staged_copies](std::span<Cell *const> cells) {
      for (auto *cell : cells) {
        auto const raw_offset = cell->offset();
        auto const raw_count = cell->count();
        for (std::size_t k = 0u; k < raw_count; ++k) {
          if (not m_particle_store.is_pending_removal(
                  static_cast<int>(raw_offset + k))) {
            ++new_row;
          }
        }
        for (auto const &staged : cell->staged()) {
          if (staged.source_store != nullptr) {
            staged_copies.push_back(StagedCopy{staged.source_store,
                                               staged.source_row,
                                               static_cast<int>(new_row)});
          }
          ++new_row;
        }
      }
    };
    collect_staged(decomposition().local_cells());
    collect_staged(decomposition().ghost_cells());
    assert(new_row == permutation.size());
  }

  // Step 2: move surviving rows, seed the others to defaults.
  m_particle_store.permute_rebuild(permutation, n_local, n_ghost);

  // Step 3: copy staged rows; new ghost rows stay at defaults.
  for (auto const &copy : staged_copies) {
    m_particle_store.copy_row(*copy.source_store, copy.source_row,
                              copy.destination_row);
  }

  // Step 4: write the new ranges back onto the cells.
  {
    std::size_t range_index = 0u;
    auto writeback = [&cell_ranges,
                      &range_index](std::span<Cell *const> cells) {
      for (auto *cell : cells) {
        auto const &[offset, count] = cell_ranges[range_index++];
        cell->set_range(offset, count);
        cell->staged().clear();
      }
    };
    writeback(decomposition().local_cells());
    writeback(decomposition().ghost_cells());
    assert(range_index == cell_ranges.size());
  }

  // Staged rows must stay valid until this commit, so the staging store is
  // cleared here and not at the end of a resort.
  clear_staging_store();

  rebuild_particle_index();

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  // Each cell range must match the store and have no pending removals.
  auto check_cell_rows = [this](std::span<Cell *const> cells) {
    for (auto *cell : cells) {
      auto const raw_offset = cell->offset();
      auto const raw_count = cell->count();
      std::size_t k = 0u;
      for (auto const &p : cell->particles()) {
        auto const row = static_cast<int>(raw_offset + k);
        auto const stored_id = m_particle_store.id(row);
        if (stored_id != p.id()) {
          throw std::runtime_error(
              "cell range id mismatch at position " + std::to_string(k) +
              ": store.id(row) = " + std::to_string(stored_id) +
              " but view id = " + std::to_string(p.id()));
        }
        ++k;
      }
      if (k != raw_count) {
        throw std::runtime_error("cell range size mismatch (a fresh rebuild "
                                 "must leave no pending-removed rows)");
      }
    }
  };
  check_cell_rows(decomposition().local_cells());
  check_cell_rows(decomposition().ghost_cells());

  // The ids must match the ones captured before the rebuild.
  if (permutation.size() != m_particle_store.number_of_particles()) {
    throw std::runtime_error(
        "resort permutation size " + std::to_string(permutation.size()) +
        " != store row count " +
        std::to_string(m_particle_store.number_of_particles()));
  }
  for (std::size_t new_row = 0u; new_row < permutation.size(); ++new_row) {
    auto const stored_id = m_particle_store.id(static_cast<int>(new_row));
    if (stored_id != debug_expected_ids[new_row]) {
      throw std::runtime_error("resort permutation id mismatch at new row " +
                               std::to_string(new_row) +
                               ": builder expected id " +
                               std::to_string(debug_expected_ids[new_row]) +
                               " but store holds " + std::to_string(stored_id));
    }
  }
  // The cell ranges must tile the store contiguously.
  {
    std::size_t expected_offset = 0u;
    auto check_ranges = [&expected_offset](std::span<Cell *const> cells) {
      for (auto const *cell : cells) {
        if (cell->offset() != expected_offset) {
          throw std::runtime_error("resort cell range not contiguous");
        }
        expected_offset += cell->count();
      }
    };
    check_ranges(decomposition().local_cells());
    check_ranges(decomposition().ghost_cells());
    if (expected_offset != m_particle_store.number_of_particles()) {
      throw std::runtime_error("resort cell ranges do not tile the store");
    }
  }
#endif
}

void CellStructure::ensure_staging_capacity(std::size_t const needed) {
  if (needed <= m_staging_store_capacity) {
    return;
  }
  auto new_capacity = std::max<std::size_t>(m_staging_store_capacity * 2u, 8u);
  while (new_capacity < needed) {
    new_capacity *= 2u;
  }
  ParticleStore grown{};
  grown.begin_rebuild(new_capacity, 0u);
  grown.finish_rebuild();
  for (int r = 0; r < m_staging_store_next_row; ++r) {
    grown.copy_row(m_staging_store, r, r);
  }
  using std::swap;
  swap(m_staging_store, grown);
  m_staging_store_capacity = new_capacity;
}

int CellStructure::stage_row(int const live_row) {
  ensure_staging_capacity(static_cast<std::size_t>(m_staging_store_next_row) +
                          1u);
  auto const staging_row = m_staging_store_next_row++;
  m_staging_store.copy_row(m_particle_store, live_row, staging_row);
  return staging_row;
}

int CellStructure::reserve_staging_rows(int const count) {
  assert(count >= 0);
  ensure_staging_capacity(static_cast<std::size_t>(m_staging_store_next_row) +
                          static_cast<std::size_t>(count));
  auto const first_row = m_staging_store_next_row;
  m_staging_store_next_row += count;
  return first_row;
}

Particle CellStructure::make_new_particle_view() {
  auto const staging_row = reserve_staging_rows(1);
  m_staging_store.seed_default_row(staging_row);
  return m_staging_store.make_view(staging_row);
}

void CellStructure::rebuild_particle_index() {
  assert(not m_particle_store.is_dirty());
  m_id_to_store_row.clear();
  auto const n_local = m_particle_store.number_of_local_particles();
  for (std::size_t r = 0u; r < n_local; ++r) {
    update_particle_index(m_particle_store.id(static_cast<int>(r)),
                          static_cast<int>(r));
  }
  // Keep the ghosts already filled by ghosts_update; new ghost rows have id -1
  // and are indexed after the next ghosts_update.
  index_ghost_particles();
}

void CellStructure::index_ghost_particles() {
  assert(not m_particle_store.is_dirty());
  auto const n_total = m_particle_store.number_of_particles();
  auto const n_local = m_particle_store.number_of_local_particles();
  // New ghost rows have id -1 until ghosts_update fills them.
  for (std::size_t r = n_local; r < n_total; ++r) {
    auto const id = m_particle_store.id(static_cast<int>(r));
    if (id < 0 or get_local_particle(id).has_value()) {
      continue;
    }
    update_particle_index(id, static_cast<int>(r));
  }
}

void CellStructure::check_particle_index() const {
  auto const max_id = get_max_local_particle_id();

  for (auto const &p : local_particles()) {
    auto const id = p.id();

    if (id < 0 or id > max_id) {
      throw std::runtime_error("Particle id out of bounds.");
    }

    // Views are compared by store row, not by address.
    auto const indexed = get_local_particle(id);
    if (not indexed or indexed->store() != p.store() or
        indexed->store_row() != p.store_row()) {
      throw std::runtime_error("Invalid local particle index entry.");
    }
  }

  /* checks: local particle id. The index also holds ghosts. */
  std::size_t local_part_cnt = 0u;
  for (int n = 0; n < get_max_local_particle_id() + 1; n++) {
    auto const indexed = get_local_particle(n);
    if (indexed) {
      if (indexed->id() != n) {
        throw std::runtime_error("local_particles part has corrupted id.");
      }
      if (not indexed->is_ghost()) {
        local_part_cnt++;
      }
    }
  }

  if (local_part_cnt != local_particles().size()) {
    throw std::runtime_error(
        std::to_string(local_particles().size()) + " parts in cells but " +
        std::to_string(local_part_cnt) + " parts in local_particles");
  }
}

void CellStructure::check_particle_sorting() const {
  for (auto cell : decomposition().local_cells()) {
    for (auto const &p : cell->particles()) {
      if (particle_to_cell(p) != cell) {
        throw std::runtime_error("misplaced particle with id " +
                                 std::to_string(p.id()));
      }
    }
  }
}

void CellStructure::remove_particle(int id) {
  auto remove_all_bonds_to = [id](BondList &bl) {
    for (auto it = bl.begin(); it != bl.end();) {
      if (Utils::contains(it->partner_ids(), id)) {
        it = bl.erase(it);
      } else {
        std::advance(it, 1);
      }
    }
  };

  for (auto cell : decomposition().local_cells()) {
    cell->set_store(m_particle_store);
    // drop_row marks the row pending-removed until the next rebuild.
    auto const offset = cell->offset();
    auto const count = cell->count();
    for (std::size_t index = 0u; index < count; ++index) {
      auto const row = static_cast<int>(offset + index);
      if (m_particle_store.is_pending_removal(row)) {
        continue;
      }
      auto view = m_particle_store.make_view(row);
      if (view.id() == id) {
        CellParticleStorage::drop_row(*cell, index);
      } else {
        remove_all_bonds_to(view.bonds());
      }
    }
  }
  // Hide the particle from get_local_particle until the next rebuild.
  if (id >= 0 and static_cast<unsigned int>(id) < m_id_to_store_row.size()) {
    m_id_to_store_row[static_cast<unsigned int>(id)] = no_store_row;
  }
  mark_particle_store_dirty();
}

std::optional<Particle> CellStructure::add_local_particle(Particle &&p) {
  auto const sort_cell = particle_to_cell(p);
  if (sort_cell) {
    sort_cell->set_store(m_particle_store);
    auto const id = p.id();
    append_staged_particle(*sort_cell, std::move(p));
    mark_particle_store_dirty();
    ensure_particle_store_synchronized();
    return get_local_particle(id);
  }

  return std::nullopt;
}

std::optional<Particle> CellStructure::add_particle(Particle &&p) {
  auto const sort_cell = particle_to_cell(p);
  /* There is always at least one cell, so if the particle
   * does not belong to a cell on this node we can put it there. */
  auto cell = sort_cell ? sort_cell : decomposition().local_cells()[0];
  cell->set_store(m_particle_store);

  /* If the particle isn't local a global resort may be
   * needed, otherwise a local resort if sufficient. */
  set_resort_particles(sort_cell ? Cells::RESORT_LOCAL : Cells::RESORT_GLOBAL);

  auto const id = p.id();
  append_staged_particle(*cell, std::move(p));
  mark_particle_store_dirty();
  ensure_particle_store_synchronized();
  return get_local_particle(id);
}

int CellStructure::get_max_local_particle_id() const {
  auto const it =
      std::ranges::find_if(std::ranges::views::reverse(m_id_to_store_row),
                           [](int const row) { return row != no_store_row; });

  return (it != m_id_to_store_row.rend())
             ? static_cast<int>(m_id_to_store_row.rend() - it) - 1
             : -1;
}

int CellStructure::get_local_pair_bond_numbers() const {
  return m_bond_state->pair_count;
}
int CellStructure::get_local_angle_bond_numbers() const {
  return m_bond_state->angle_count;
}
int CellStructure::get_local_dihedral_bond_numbers() const {
  return m_bond_state->dihedral_count;
}
void CellStructure::set_local_bond_numbers(int pair_value, int angle_value,
                                           int dihedral_value) {
  m_bond_state->set_counts(pair_value, angle_value, dihedral_value);
}
#ifdef ESPRESSO_COLLISION_DETECTION
void CellStructure::clear_new_bonds() { m_bond_state->clear_new_bonds(); }
void CellStructure::add_new_bond(int bond_id,
                                 std::vector<int> const &particle_ids) {
  m_bond_state->add_new_bond(bond_id, particle_ids, get_id_to_index());
}
void CellStructure::rebuild_bond_list() { m_bond_state->rebuild(); }
#endif // ESPRESSO_COLLISION_DETECTION

void CellStructure::remove_all_particles() {
  for (auto cell : decomposition().local_cells()) {
    CellParticleStorage::clear_particles(*cell);
  }
  // Clear the ghosts too, otherwise the next rebuild would index their ids.
  for (auto cell : decomposition().ghost_cells()) {
    CellParticleStorage::clear_particles(*cell);
  }

  clear_particle_index();
  clear_bond_properties();
  // The store still holds the rows until the next rebuild.
  mark_particle_store_dirty();
  clear_particle_node();
  get_system().on_particle_change();
}

/* Map the data parts flags from cells to those used internally
 * by the ghost communication */
unsigned map_data_parts(unsigned data_parts) {
  using namespace Cells;

  /* clang-format off */
  return GHOSTTRANS_NONE
         | ((data_parts & DATA_PART_PROPERTIES) ? GHOSTTRANS_PROPRTS : 0u)
         | ((data_parts & DATA_PART_POSITION) ? GHOSTTRANS_POSITION : 0u)
         | ((data_parts & DATA_PART_MOMENTUM) ? GHOSTTRANS_MOMENTUM : 0u)
         | ((data_parts & DATA_PART_FORCE) ? GHOSTTRANS_FORCE : 0u)
#ifdef ESPRESSO_BOND_CONSTRAINT
         | ((data_parts & DATA_PART_RATTLE) ? GHOSTTRANS_RATTLE : 0u)
         | ((data_parts & DATA_PART_POS_LAST) ? GHOSTTRANS_POS_LAST : 0u)
#endif
#ifdef ESPRESSO_ROTATION
         | ((data_parts & DATA_PART_QUAT) ? GHOSTTRANS_QUAT : 0u)
         | ((data_parts & DATA_PART_TORQUE) ? GHOSTTRANS_TORQUE : 0u)
#endif
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
         | ((data_parts & DATA_PART_DIPFLD) ? GHOSTTRANS_DIPFLD : 0u)
#endif
         | ((data_parts & DATA_PART_BONDS) ? GHOSTTRANS_BONDS : 0u);
  /* clang-format on */
}

void CellStructure::ghosts_count() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_PARTNUM,
      {GhostComm::Direction::Push, GhostComm::Combine::Overwrite},
      m_ghost_buffers);
  // PARTNUM staged new ghost rows.
  mark_particle_store_dirty();
}

void CellStructure::ghosts_update(unsigned data_parts) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  auto const parts = map_data_parts(data_parts);
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, parts,
      {GhostComm::Direction::Push, GhostComm::Combine::Overwrite},
      m_ghost_buffers);
}

void CellStructure::ghosts_reduce_forces() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo,
      get_system().get_force_reduce_ghost_flags(),
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}

#ifdef ESPRESSO_CALIPER
// caliper annotation for split phase ghost forces reduction
static cali_id_t ghost_reduce_async_attr() {
  static const cali_id_t id =
      espresso_cali_active()
          ? cali_create_attribute("ghosts_reduce_forces_async",
                                  CALI_TYPE_STRING,
                                  CALI_ATTR_ASVALUE | CALI_ATTR_SCOPE_THREAD)
          : CALI_INV_ID;
  return id;
}
#endif // ESPRESSO_CALIPER

void CellStructure::ghosts_reduce_forces_start() {
  assert(not m_pending_ghost_reduce.has_value() &&
         "ghosts_reduce_forces_start: a reduction is already in flight");
  // BEGIN fires only after emplace succeeds so a throwing start cannot
  // leave the Caliper region open without a matching END.
  m_pending_ghost_reduce.emplace(GhostComm::halo_exchange_start(
      *decomposition().halo_plan(), *get_system().box_geo,
      get_system().get_force_reduce_ghost_flags(),
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add},
      m_ghost_buffers));
#ifdef ESPRESSO_CALIPER
  if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
    cali_begin_string(id, "in_flight");
#endif
}

void CellStructure::ghosts_reduce_forces_finish() {
  assert(m_pending_ghost_reduce.has_value() &&
         "ghosts_reduce_forces_finish: no reduction is in flight");
  try {
    GhostComm::halo_exchange_finish(*m_pending_ghost_reduce);
  } catch (...) {
    // A failed finish cannot be retried: the exchange state is half-consumed
    // (some requests waited, some buffers unpacked). Drop the pending state so
    // a later finish attempt (e.g. the ReduceGuard in integrate.cpp) does not
    // re-run MPI waits on completed requests.
    m_pending_ghost_reduce.reset();
#ifdef ESPRESSO_CALIPER
    if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
      cali_end(id);
#endif
    throw;
  }
#ifdef ESPRESSO_CALIPER
  // END before reset so the region is closed before the optional is cleared.
  if (auto id = ghost_reduce_async_attr(); id != CALI_INV_ID)
    cali_end(id);
#endif
  m_pending_ghost_reduce.reset();
}
#ifdef ESPRESSO_DIPOLE_FIELD_TRACKING
void CellStructure::ghosts_reduce_dipole_field() {
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_DIPFLD,
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
void CellStructure::ghosts_reduce_rattle_correction() {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  GhostComm::halo_exchange(
      *decomposition().halo_plan(), *get_system().box_geo, GHOSTTRANS_RATTLE,
      {GhostComm::Direction::Reduce, GhostComm::Combine::Add}, m_ghost_buffers);
}
#endif

void CellStructure::resort_particles(bool global_flag, bool commit) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  assert(not m_pending_ghost_reduce.has_value() &&
         "resort_particles: ghost force reduction is still in flight — "
         "call ghosts_reduce_forces_finish() first");
  // The particle index is rebuilt by the next store rebuild.
  clear_particle_index();

  // Drop all ghosts, otherwise the index rebuild would resurrect the ids of
  // removed particles. The next ghosts_count re-creates them.
  for (auto *cell : m_decomposition->ghost_cells()) {
    cell->set_store(m_particle_store);
    CellParticleStorage::resize_ghost_storage(*cell, 0ul);
  }

  std::vector<ParticleChange> diff;

  for (auto *cell : m_decomposition->local_cells()) {
    cell->set_store(m_particle_store);
  }
  for (auto *cell : m_decomposition->ghost_cells()) {
    cell->set_store(m_particle_store);
  }

  // Mark dirty before the resort: HybridDecomposition runs ghost updates
  // inside it, which must see the dirty flag.
  mark_particle_store_dirty();
  m_decomposition->resort(global_flag, diff);
  static_cast<void>(diff);

  if (commit) {
    ensure_particle_store_synchronized();
  }

  auto const &lebc = get_system().box_geo->lees_edwards_bc();
  m_rebuild_verlet_list = true;
  m_rebuild_verlet_list_cabana = true;
  m_le_pos_offset_at_last_resort = lebc.pos_offset;

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  // A failed check is reported as a runtime error: throwing on a single rank
  // would leave the other ranks blocked in the next collective call.
  if (commit) {
    try {
      check_particle_index();
      check_particle_sorting();
    } catch (std::exception const &err) {
      runtimeErrorMsg() << err.what();
    }
  }
#endif
}

void CellStructure::set_atom_decomposition() {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  auto atom = std::make_unique<AtomDecomposition>(::comm_cart, box_geo);
  atom->set_migration_staging(make_migration_staging());
  set_particle_decomposition(std::move(atom));
  m_type = CellStructureType::NSQUARE;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_regular_decomposition(
    double range, std::optional<std::pair<int, int>> fully_connected_boundary) {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  auto regular = std::make_unique<RegularDecomposition>(
      ::comm_cart, range, box_geo, local_geo, fully_connected_boundary);
  regular->set_migration_staging(make_migration_staging());
  set_particle_decomposition(std::move(regular));
  m_type = CellStructureType::REGULAR;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_hybrid_decomposition(double cutoff_regular,
                                             std::set<int> n_square_types) {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  auto hybrid = std::make_unique<HybridDecomposition>(
      ::comm_cart, cutoff_regular, m_verlet_skin,
      [&system]() { return system.get_global_ghost_flags(); }, box_geo,
      local_geo, n_square_types);
  // The ghost resize does not mark the store dirty, so force the rebuild.
  hybrid->set_commit_store([this]() {
    mark_particle_store_dirty();
    ensure_particle_store_synchronized();
  });
  hybrid->set_migration_staging(make_migration_staging());
  set_particle_decomposition(std::move(hybrid));
  m_type = CellStructureType::HYBRID;
  local_geo.set_cell_structure_type(m_type);
  system.on_cell_structure_change();
}

void CellStructure::set_verlet_skin(double value) {
  assert(value >= 0.);
  m_verlet_skin = value;
  m_verlet_skin_set = true;
  m_rebuild_verlet_list_cabana = true;
  get_system().on_verlet_skin_change();
}

void CellStructure::set_verlet_skin_heuristic() {
  assert(not is_verlet_skin_set());
  auto const max_cut = get_system().maximal_cutoff();
  if (max_cut <= 0.) {
    throw std::runtime_error(
        "cannot automatically determine skin, please set it manually");
  }
  /* maximal skin that can be used without resorting is the maximal
   * range of the cell system minus what is needed for interactions. */
  auto const max_range = std::ranges::min(max_cutoff());
  auto const new_skin = std::min(0.4 * max_cut, max_range - max_cut);
  set_verlet_skin(new_skin);
}

void CellStructure::update_ghosts_and_resort_particle(unsigned data_parts) {
#ifdef ESPRESSO_CALIPER
  ESPRESSO_CALI_MARK_FUNCTION;
#endif
  /* data parts that are only updated on resort */
  auto constexpr resort_only_parts =
      Cells::DATA_PART_PROPERTIES | Cells::DATA_PART_BONDS;

  auto const global_resort = boost::mpi::all_reduce(
      ::comm_cart, m_resort_particles, std::bit_or<unsigned>());

  if (global_resort != Cells::RESORT_NONE) {
    auto const do_global_resort = (global_resort & Cells::RESORT_GLOBAL) != 0;

    /* Resort cell system; commit after ghosts_count in a single rebuild. */
    resort_particles(do_global_resort, /*commit=*/false);
    ghosts_count();
    /* A dirty store would force ghosts_update onto the slow path. */
    ensure_particle_store_synchronized();
    ghosts_update(data_parts);

    /* Add the ghost particles to the index if we don't already
     * have them. */
    index_ghost_particles();

    /* Particles are now sorted */
    clear_resort_particles();
  } else {
    /* Communication step: ghost information */
    ghosts_update(data_parts & ~resort_only_parts);
  }
}

bool CellStructure::check_resort_required(
    Utils::Vector3d const &additional_offset) const {
  auto const lim = Utils::sqr(m_verlet_skin / 2.) - additional_offset.norm2();

  auto add_partial = [lim](bool &result, Particle const &p) {
    if ((Utils::Vector3d(p.pos()) -
         Utils::Vector3d(p.pos_at_last_verlet_update()))
            .norm2() > lim) {
      result = true;
    }
  };

  auto reduce_op = [](bool &acc, bool const &val) { acc |= val; };

  return reduce_over_local_particles<bool>(*this, add_partial, reduce_op);
}
