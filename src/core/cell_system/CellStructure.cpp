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
#include "cell_system/CellParticleStorage.hpp"
#include "cell_system/HybridDecomposition.hpp"
#include "cell_system/ParticleDecomposition.hpp"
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
#include <numeric>
#include <optional>
#include <ranges>
#include <set>
#include <span>
#include <stdexcept>
#include <string>
#include <unordered_set>
#include <utility>
#include <vector>

CellStructure::~CellStructure() {
  assert(not m_pending_ghost_reduce.has_value() &&
         "~CellStructure: ghost force reduction still in flight at destruction "
         "— ghosts_reduce_forces_finish() was not called");
  clear_local_properties();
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

#ifdef ESPRESSO_ADDITIONAL_CHECKS
/**
 * @brief Run a rank-local consistency check and report a failure as a
 * runtime error: throwing on a single rank would leave the other ranks
 * blocked in the next collective call.
 */
static void run_rank_local_check(auto const &check) {
  try {
    check();
  } catch (std::exception const &err) {
    runtimeErrorMsg() << err.what();
  }
}
#endif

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
  using Policy = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>;
  auto const &store = std::as_const(m_particle_store);
  auto const &index = m_id_to_store_row;
  auto const n_local = store.number_of_local_particles();
  auto const n_total = store.number_of_particles();
  auto const in_pack = [n_local, &store, &index](std::size_t const row) {
    if (row < n_local) {
      return true;
    }
    auto const id = store.id(static_cast<int>(row));
    // A ghost row is shadowed by a local or by an earlier ghost of its id.
    return id >= 0 and static_cast<std::size_t>(id) < index.size() and
           index[static_cast<std::size_t>(id)] == static_cast<int>(row);
  };

  // Pack size, largest id and local bond counts. The reductions are over
  // integers, so the result does not depend on the thread count.
  int max_id = -1;
  int n_unique = 0;
  int pair_count = 0;
  int angle_count = 0;
  int dihedral_count = 0;
  Kokkos::parallel_reduce(
      "index_map_counts", Policy(std::size_t{0}, n_total),
      [n_local, &store, &in_pack](std::size_t const row, int &row_max_id,
                                  int &row_count, int &pairs, int &angles,
                                  int &dihedrals) {
        if (not in_pack(row)) {
          return;
        }
        row_max_id = std::max(row_max_id, store.id(static_cast<int>(row)));
        ++row_count;
        if (row >= n_local) {
          return;
        }
        for (auto const bond :
             store.bonds_sidecar_reference(static_cast<int>(row))) {
          auto const n_partners = bond.partner_ids().size();
          if (n_partners == 1u) {
            ++pairs;
          } else if (n_partners == 2u) {
            ++angles;
          } else if (n_partners == 3u) {
            ++dihedrals;
          }
        }
      },
      Kokkos::Max<int>(max_id), Kokkos::Sum<int>(n_unique),
      Kokkos::Sum<int>(pair_count), Kokkos::Sum<int>(angle_count),
      Kokkos::Sum<int>(dihedral_count));
  // The maximum of an empty range is the lowest int.
  max_id = std::max(max_id, -1);

  // Each pack row writes its view to its scanned slot. The scan assigns
  // every slot, so the resize constructs only the new slots.
  auto &views = m_unique_particle_views;
  views.resize(static_cast<std::size_t>(n_unique));
  Kokkos::parallel_scan(
      "index_map_views", Policy(std::size_t{0}, n_total),
      [this, &views, &in_pack](std::size_t const row, std::size_t &slot,
                               bool const final) {
        if (in_pack(row)) {
          if (final) {
            views[slot] = m_particle_store.make_view(static_cast<int>(row));
          }
          ++slot;
        }
      });

  // Pointers into the final-sized view buffer, and the pack-index to
  // store-row map, which is the identity on the locals.
  auto &unique_particles = m_unique_particles;
  unique_particles.resize(views.size());
  if (m_pack_index_to_store_row.extent(0) != views.size()) {
    m_pack_index_to_store_row = Kokkos::View<int *, Kokkos::HostSpace>(
        Kokkos::ViewAllocateWithoutInitializing("pack_index_to_store_row"),
        views.size());
  }
  Kokkos::parallel_for(
      "index_map_pointers", Policy(std::size_t{0}, views.size()),
      [this, n_local, &views, &unique_particles](std::size_t const i) {
        unique_particles[i] = std::addressof(views[i]);
        m_pack_index_to_store_row(i) = views[i].store_row();
        assert(i >= n_local or
               m_pack_index_to_store_row(i) == static_cast<int>(i));
      });
  Kokkos::DefaultHostExecutionSpace().fence();

  m_bond_state->reset_counts();
  set_local_bond_numbers(pair_count, angle_count, dihedral_count);
  m_bond_state->allocate();
  m_cached_max_local_particle_id = max_id;
  m_num_local_particles_cached = unique_particles.size();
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
  bind_cells_to_store();
  mark_particle_store_dirty();
}

Cell *CellStructure::store_cell(std::size_t const index) const {
  auto const local_cells = decomposition().local_cells();
  if (index < local_cells.size()) {
    return local_cells[index];
  }
  return decomposition().ghost_cells()[index - local_cells.size()];
}

std::size_t CellStructure::number_of_store_cells() const {
  return decomposition().local_cells().size() +
         decomposition().ghost_cells().size();
}

CellStructure::StoreRebuildPlan CellStructure::plan_store_rebuild() const {
  StoreRebuildPlan plan;
  auto const n_cells = number_of_store_cells();
  auto const n_local_cells = decomposition().local_cells().size();
  auto const cells = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(
      std::size_t{0}, n_cells);

  std::vector<std::size_t> sizes(n_cells);
  Kokkos::parallel_for("plan_store_rebuild_sizes", cells,
                       [this, &sizes](std::size_t const i) {
                         auto const *cell = store_cell(i);
                         sizes[i] = cell->rows().size() + cell->staged().size();
                       });
  Kokkos::DefaultHostExecutionSpace().fence();

  std::vector<std::size_t> offsets(n_cells);
  std::exclusive_scan(sizes.begin(), sizes.end(), offsets.begin(),
                      std::size_t{0});
  auto const n_total = (n_cells == 0u) ? 0u : offsets.back() + sizes.back();

  plan.permutation.resize(n_total);
  Kokkos::parallel_for("plan_store_rebuild_permutation", cells,
                       [this, &offsets, &plan](std::size_t const i) {
                         auto const *cell = store_cell(i);
                         auto new_row = offsets[i];
                         for (int const old_row : cell->rows()) {
                           plan.permutation[new_row++] = old_row;
                         }
                         std::fill_n(plan.permutation.begin() +
                                         static_cast<std::ptrdiff_t>(new_row),
                                     cell->staged().size(), -1);
                       });
  Kokkos::DefaultHostExecutionSpace().fence();

  plan.cell_ranges.reserve(n_cells);
  for (std::size_t i = 0u; i < n_cells; ++i) {
    plan.cell_ranges.emplace_back(offsets[i], sizes[i]);
    auto const &staged_rows = store_cell(i)->staged();
    auto new_row = offsets[i] + sizes[i] - staged_rows.size();
    for (auto const &staged : staged_rows) {
      if (staged.source_store != nullptr) {
        plan.staged_copies.push_back({staged.source_store, staged.source_row,
                                      static_cast<int>(new_row)});
      }
      ++new_row;
    }
  }
  if (n_local_cells != 0u) {
    plan.number_of_local_rows =
        offsets[n_local_cells - 1u] + sizes[n_local_cells - 1u];
  }

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  // The store permutation requires distinct source rows.
  run_rank_local_check([&plan] {
    std::vector<int> old_rows;
    std::ranges::copy_if(plan.permutation, std::back_inserter(old_rows),
                         [](int const old_row) { return old_row >= 0; });
    std::ranges::sort(old_rows);
    if (std::ranges::adjacent_find(old_rows) != old_rows.end()) {
      throw std::runtime_error("store rebuild plan repeats a source row");
    }
  });
#endif
  return plan;
}

#ifdef ESPRESSO_ADDITIONAL_CHECKS
std::vector<int>
CellStructure::expected_ids_after_rebuild(StoreRebuildPlan const &plan) const {
  auto const &store = m_particle_store;
  auto const &permutation = plan.permutation;
  std::vector<int> ids(permutation.size(), -1);
  for (std::size_t new_row = 0u; new_row < permutation.size(); ++new_row) {
    if (permutation[new_row] >= 0) {
      ids[new_row] = store.id(permutation[new_row]);
    }
  }
  for (auto const &copy : plan.staged_copies) {
    ids[static_cast<std::size_t>(copy.destination_row)] =
        copy.source_store->id(copy.source_row);
  }
  return ids;
}

void CellStructure::check_store_rebuild(
    std::vector<int> const &expected_ids) const {
  auto const &store = m_particle_store;
  // The cell ranges must tile the store contiguously, without pending
  // removals.
  std::size_t expected_offset = 0u;
  for_each_store_cell([&expected_offset](Cell const &cell) {
    if (cell.offset() != expected_offset) {
      throw std::runtime_error("resort cell range not contiguous");
    }
    if (cell.rows().size() != cell.count()) {
      throw std::runtime_error("cell range size mismatch (a fresh rebuild "
                               "must leave no pending-removed rows)");
    }
    expected_offset += cell.count();
  });
  if (expected_offset != store.number_of_particles()) {
    throw std::runtime_error("resort cell ranges do not tile the store");
  }
  // The ids must match the ones planned before the rebuild.
  if (expected_ids.size() != store.number_of_particles()) {
    throw std::runtime_error(
        "resort permutation size " + std::to_string(expected_ids.size()) +
        " != store row count " + std::to_string(store.number_of_particles()));
  }
  for (std::size_t new_row = 0u; new_row < expected_ids.size(); ++new_row) {
    auto const stored_id = store.id(static_cast<int>(new_row));
    if (stored_id != expected_ids[new_row]) {
      throw std::runtime_error("resort permutation id mismatch at new row " +
                               std::to_string(new_row) +
                               ": builder expected id " +
                               std::to_string(expected_ids[new_row]) +
                               " but store holds " + std::to_string(stored_id));
    }
  }
}
#endif

void CellStructure::ensure_particle_store_synchronized() {
  if (not m_particle_store.is_dirty()) {
    return;
  }
  auto const plan = plan_store_rebuild();
#ifdef ESPRESSO_ADDITIONAL_CHECKS
  auto const expected_ids = expected_ids_after_rebuild(plan);
#endif

  // Move surviving rows, seed the others to defaults.
  auto const n_total = plan.permutation.size();
  m_particle_store.permute_rebuild(plan.permutation, plan.number_of_local_rows,
                                   n_total - plan.number_of_local_rows);

  // Copy staged rows; new ghost rows stay at defaults. The destination rows
  // are distinct and the source rows belong to other stores, so each copy
  // runs independently.
  Kokkos::parallel_for("copy_staged_rows",
                       Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(
                           std::size_t{0}, plan.staged_copies.size()),
                       [this, &plan](std::size_t const i) {
                         auto const &copy = plan.staged_copies[i];
                         assert(copy.source_store != &m_particle_store);
                         m_particle_store.copy_row(*copy.source_store,
                                                   copy.source_row,
                                                   copy.destination_row);
                       });
  Kokkos::DefaultHostExecutionSpace().fence();

  // Write the new ranges back onto the cells.
  assert(plan.cell_ranges.size() == number_of_store_cells());
  Kokkos::parallel_for("write_store_cell_ranges",
                       Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(
                           std::size_t{0}, plan.cell_ranges.size()),
                       [this, &plan](std::size_t const i) {
                         auto *cell = store_cell(i);
                         auto const &[offset, count] = plan.cell_ranges[i];
                         cell->set_range(offset, count);
                         cell->staged().clear();
                       });
  Kokkos::DefaultHostExecutionSpace().fence();

  // Staged rows must stay valid until this commit, so the staging store is
  // cleared here and not at the end of a resort.
  clear_staging_store();

  rebuild_particle_index();

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  run_rank_local_check([&] { check_store_rebuild(expected_ids); });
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
  grown.allocate_rows(new_capacity, 0u);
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
  using Policy = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>;
  auto const &store = std::as_const(m_particle_store);
  auto const locals = Policy(std::size_t{0}, store.number_of_local_particles());
  int max_id = -1;
  Kokkos::parallel_reduce(
      "particle_index_max_local_id", locals,
      [&store](std::size_t const row, int &row_max_id) {
        row_max_id = std::max(row_max_id, store.id(static_cast<int>(row)));
      },
      Kokkos::Max<int>(max_id));
  max_id = std::max(max_id, -1);
  auto const n_ids = static_cast<std::size_t>(max_id + 1);
  auto const n_kept = std::min(m_id_to_store_row.size(), n_ids);
  m_id_to_store_row.resize(n_ids, no_store_row);
  if (not m_particle_index_cleared) {
    Kokkos::parallel_for(
        "particle_index_reset", Policy(std::size_t{0}, n_kept),
        [this](std::size_t const id) { m_id_to_store_row[id] = no_store_row; });
    Kokkos::DefaultHostExecutionSpace().fence();
  }
  m_particle_index_cleared = false;
  // Local ids are unique, so each entry has a single writer.
  Kokkos::parallel_for(
      "particle_index_locals", locals, [this, &store](std::size_t const row) {
        auto const id = store.id(static_cast<int>(row));
        assert(id >= 0);
        m_id_to_store_row[static_cast<std::size_t>(id)] = static_cast<int>(row);
      });
  Kokkos::DefaultHostExecutionSpace().fence();
  // Keep the ghosts already filled by ghosts_update; new ghost rows have id -1
  // and are indexed after the next ghosts_update.
  index_ghost_particles();
}

void CellStructure::clear_particle_index() {
  m_particle_index_cleared = true;
  if (m_id_to_store_row.empty()) {
    return;
  }
  Kokkos::parallel_for(
      "particle_index_clear",
      Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>(
          std::size_t{0}, m_id_to_store_row.size()),
      [this](std::size_t const id) { m_id_to_store_row[id] = no_store_row; });
  Kokkos::DefaultHostExecutionSpace().fence();
}

void CellStructure::index_ghost_particles() {
  assert(not m_particle_store.is_dirty());
  m_particle_index_cleared = false;
  using Policy = Kokkos::RangePolicy<Kokkos::DefaultHostExecutionSpace>;
  auto const &store = std::as_const(m_particle_store);
  auto const n_total = store.number_of_particles();
  auto const ghosts = Policy(store.number_of_local_particles(), n_total);
  // New ghost rows have id -1 until ghosts_update fills them.
  int max_id = -1;
  Kokkos::parallel_reduce(
      "particle_index_max_ghost_id", ghosts,
      [&store](std::size_t const row, int &row_max_id) {
        row_max_id = std::max(row_max_id, store.id(static_cast<int>(row)));
      },
      Kokkos::Max<int>(max_id));
  if (max_id < 0) {
    return;
  }
  if (static_cast<std::size_t>(max_id) >= m_id_to_store_row.size()) {
    m_id_to_store_row.resize(static_cast<std::size_t>(max_id) + 1u,
                             no_store_row);
  }
  // Ids indexed before this call keep their row. An id without an entry
  // resolves to its first ghost row: its entry is marked unclaimed, then each
  // ghost row of the id claims it with the code n_total + row. A claim
  // compares greater than every indexed row and less than the unclaimed
  // marker, so the minimum claim is the first row. Every marked entry is
  // claimed by the row that marked it.
  assert(n_total < static_cast<std::size_t>(unclaimed_store_row / 2));
  auto *const index = m_id_to_store_row.data();
  auto const claim = [n_total](std::size_t const row) {
    return static_cast<int>(n_total + row);
  };
  Kokkos::parallel_for("particle_index_mark_unclaimed", ghosts,
                       [&store, index](std::size_t const row) {
                         auto const id = store.id(static_cast<int>(row));
                         if (id >= 0) {
                           Kokkos::atomic_compare_exchange(
                               &index[id], no_store_row, unclaimed_store_row);
                         }
                       });
  Kokkos::DefaultHostExecutionSpace().fence();
  Kokkos::parallel_for("particle_index_claim_ghosts", ghosts,
                       [&store, index, claim](std::size_t const row) {
                         auto const id = store.id(static_cast<int>(row));
                         if (id >= 0) {
                           Kokkos::atomic_min(&index[id], claim(row));
                         }
                       });
  Kokkos::DefaultHostExecutionSpace().fence();
  // Only the winning row of each id finds its own claim.
  Kokkos::parallel_for("particle_index_resolve_claims", ghosts,
                       [&store, index, claim](std::size_t const row) {
                         auto const id = store.id(static_cast<int>(row));
                         if (id >= 0) {
                           Kokkos::atomic_compare_exchange(
                               &index[id], claim(row), static_cast<int>(row));
                         }
                       });
  Kokkos::DefaultHostExecutionSpace().fence();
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
}

std::optional<Particle> CellStructure::add_local_particle(Particle &&p) {
  auto const sort_cell = particle_to_cell(p);
  if (sort_cell) {
    auto const id = p.id();
    append_staged_particle(*sort_cell, std::move(p));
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

  /* If the particle isn't local a global resort may be
   * needed, otherwise a local resort if sufficient. */
  set_resort_particles(sort_cell ? Cells::RESORT_LOCAL : Cells::RESORT_GLOBAL);

  auto const id = p.id();
  append_staged_particle(*cell, std::move(p));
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
    CellParticleStorage::resize_ghost_storage(*cell, 0ul);
  }

  // The particle index holds no rows, so the next commit must rebuild it even
  // if no particle moves.
  mark_particle_store_dirty();
  m_decomposition->resort(global_flag, make_migration_staging());

  if (commit) {
    ensure_particle_store_synchronized();
  }

  auto const &lebc = get_system().box_geo->lees_edwards_bc();
  m_rebuild_verlet_list = true;
  m_rebuild_verlet_list_cabana = true;
  m_le_pos_offset_at_last_resort = lebc.pos_offset;

#ifdef ESPRESSO_ADDITIONAL_CHECKS
  if (commit) {
    run_rank_local_check([this] {
      check_particle_index();
      check_particle_sorting();
    });
  }
#endif
}

void CellStructure::set_atom_decomposition() {
  auto &system = get_system();
  auto &local_geo = *system.local_geo;
  auto const &box_geo = *system.box_geo;
  auto atom = std::make_unique<AtomDecomposition>(::comm_cart, box_geo);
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
    if ((p.pos() - p.pos_at_last_verlet_update()).norm2() > lim) {
      result = true;
    }
  };

  auto reduce_op = [](bool &acc, bool const &val) { acc |= val; };

  return reduce_over_local_particles<bool>(*this, add_partial, reduce_op);
}
