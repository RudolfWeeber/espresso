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

#define BOOST_TEST_MODULE ParticleStore test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "ParticleStoreMaximalPopulation.hpp"

#include "particle_store/ParticleStore.hpp"

#include "BondList.hpp"
#include "Particle.hpp"

#include <utils/Vector.hpp>
#include <utils/compact_vector.hpp>
#include <utils/quaternion.hpp>

#include <Kokkos_Core.hpp>

#include <algorithm>
#include <array>
#include <cstddef>
#include <numeric>
#include <random>
#include <span>
#include <vector>

// ParticleStore allocates Kokkos Views, which requires an initialized runtime.
struct GlobalConfig {
  GlobalConfig() { Kokkos::initialize(); }
  ~GlobalConfig() { Kokkos::finalize(); }
};

BOOST_TEST_GLOBAL_CONFIGURATION(GlobalConfig);

BOOST_AUTO_TEST_CASE(default_constructed_store_is_empty) {
  ParticleStore const store{};
  BOOST_CHECK_EQUAL(store.number_of_local_particles(), 0ul);
  BOOST_CHECK_EQUAL(store.number_of_ghost_particles(), 0ul);
}

BOOST_AUTO_TEST_CASE(rebuild_assigns_rows_and_zero_initializes) {
  ParticleStore store{};
  Particle p0{}, p1{};
  store.mark_dirty();
  BOOST_CHECK(store.is_dirty());
  store.allocate_rows(2u, 0u);
  store.seed_default_row(0);
  p0 = store.make_view(0);
  store.seed_default_row(1);
  p1 = store.make_view(1);
  BOOST_CHECK(not store.is_dirty());
  BOOST_CHECK_EQUAL(store.number_of_local_particles(), 2ul);
  BOOST_CHECK_EQUAL(p0.store_row(), 0);
  BOOST_CHECK_EQUAL(p1.store_row(), 1);
  Utils::Vector3d const f0 = store.force_value(0);
  BOOST_CHECK_EQUAL(f0.norm2(), 0.);
}

BOOST_AUTO_TEST_CASE(ghost_rows_follow_locals) {
  ParticleStore store{};
  store.allocate_rows(1u, 1u);
  store.seed_default_row(0);
  store.seed_default_row(1);
  BOOST_CHECK_EQUAL(store.number_of_local_particles(), 1ul);
  BOOST_CHECK_EQUAL(store.number_of_ghost_particles(), 1ul);
}

// A migrating particle carries its force and torque via
// ParticleStore::copy_row.
BOOST_AUTO_TEST_CASE(rebuild_seeds_migrated_particle_force_from_carrier) {
  // Source row with a known force.
  ParticleStore source{};
  source.allocate_rows(1u, 0u);
  source.seed_default_row(0);
  auto const f_ref = Utils::Vector3d{-1.5, 2.25, -3.75};
  source.force_reference(0) = f_ref;
#ifdef ESPRESSO_ROTATION
  auto const t_ref = Utils::Vector3d{4.5, -5.5, 6.5};
  source.torque_reference(0) = t_ref;
#endif

  // The receiving store copies the row.
  ParticleStore target{};
  target.allocate_rows(1u, 0u);
  target.copy_row(source, 0, 0);
  auto const f_new = target.force_value(0);
  BOOST_CHECK_EQUAL(f_new[0], f_ref[0]);
  BOOST_CHECK_EQUAL(f_new[1], f_ref[1]);
  BOOST_CHECK_EQUAL(f_new[2], f_ref[2]);
#ifdef ESPRESSO_ROTATION
  auto const t_new = target.torque_value(0);
  BOOST_CHECK_EQUAL(t_new[0], t_ref[0]);
  BOOST_CHECK_EQUAL(t_new[2], t_ref[2]);
#endif
}

// A new row defaults to Particle's member defaults: identity quaternion (not
// zero), zero velocity and angular velocity.
BOOST_AUTO_TEST_CASE(new_row_state_defaults) {
  ParticleStore store{};
  Particle p{};
  store.allocate_rows(1u, 0u);
  store.seed_default_row(0);
  p = store.make_view(0);

  Utils::Vector3d const pos = store.position_value(p.store_row());
  BOOST_CHECK_EQUAL(pos.norm2(), 0.);
  Utils::Vector3i const img = store.image_box_value(p.store_row());
  BOOST_CHECK_EQUAL(img[0], 0);
  BOOST_CHECK_EQUAL(img[1], 0);
  BOOST_CHECK_EQUAL(img[2], 0);
  BOOST_CHECK_EQUAL(store.lees_edwards_offset(p.store_row()), 0.);
  BOOST_CHECK_EQUAL(store.lees_edwards_flag(p.store_row()),
                    static_cast<short>(0));
  // Velocity defaults to zero.
  Utils::Vector3d const vel = store.velocity_value(p.store_row());
  BOOST_CHECK_EQUAL(vel.norm2(), 0.);
#ifdef ESPRESSO_ROTATION
  Utils::Quaternion<double> const quat = store.quaternion_value(p.store_row());
  BOOST_CHECK_EQUAL(quat[0], 1.); // identity, not zero
  BOOST_CHECK_EQUAL(quat[1], 0.);
  BOOST_CHECK_EQUAL(quat[2], 0.);
  BOOST_CHECK_EQUAL(quat[3], 0.);
  // Angular velocity defaults to zero.
  Utils::Vector3d const av = store.angular_velocity_value(p.store_row());
  BOOST_CHECK_EQUAL(av.norm2(), 0.);
#endif
}

// seed_default_row seeds a new row's velocity column with zero.
BOOST_AUTO_TEST_CASE(rebuild_seeds_velocity_from_carrier) {
  Particle p{};

  ParticleStore store{};
  store.allocate_rows(1u, 0u);
  store.seed_default_row(0);
  p = store.make_view(0);

  Utils::Vector3d const vel = store.velocity_value(p.store_row());
  BOOST_CHECK_EQUAL(vel[0], 0.);
  BOOST_CHECK_EQUAL(vel[1], 0.);
  BOOST_CHECK_EQUAL(vel[2], 0.);
#ifdef ESPRESSO_ROTATION
  Utils::Vector3d const av = store.angular_velocity_value(p.store_row());
  BOOST_CHECK_EQUAL(av[0], 0.);
  BOOST_CHECK_EQUAL(av[1], 0.);
  BOOST_CHECK_EQUAL(av[2], 0.);
#endif
}

// A migrating row carries all state columns via ParticleStore::copy_row.
BOOST_AUTO_TEST_CASE(rebuild_seeds_migrated_particle_state_from_carrier) {
  ParticleStore source{};
  source.allocate_rows(1u, 0u);
  source.seed_default_row(0);
  source.id(0) = 11;
  source.position_reference(0) = Utils::Vector3d{1.5, -2.5, 3.5};
  source.image_box_reference(0) = Utils::Vector3i{4, -5, 6};
  source.position_at_last_verlet_update_reference(0) =
      Utils::Vector3d{7.5, 8.5, 9.5};
  source.lees_edwards_offset(0) = 12.75;
  source.lees_edwards_flag(0) = static_cast<short>(2);
#ifdef ESPRESSO_ROTATION
  source.quaternion_reference(0) = Utils::Quaternion<double>{{0., 0., 1., 0.}};
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
  source.position_last_time_step_reference(0) = Utils::Vector3d{-1., -2., -3.};
#endif

  ParticleStore target{};
  target.allocate_rows(1u, 0u);
  target.copy_row(source, 0, 0);

  BOOST_CHECK_EQUAL(target.id(0), 11);
  Utils::Vector3d const pos = target.position_value(0);
  BOOST_CHECK_EQUAL(pos[0], 1.5);
  BOOST_CHECK_EQUAL(pos[1], -2.5);
  BOOST_CHECK_EQUAL(pos[2], 3.5);
  Utils::Vector3i const img = target.image_box_value(0);
  BOOST_CHECK_EQUAL(img[0], 4);
  BOOST_CHECK_EQUAL(img[2], 6);
  Utils::Vector3d const pold = target.position_at_last_verlet_update_value(0);
  BOOST_CHECK_EQUAL(pold[1], 8.5);
  BOOST_CHECK_EQUAL(target.lees_edwards_offset(0), 12.75);
  BOOST_CHECK_EQUAL(target.lees_edwards_flag(0), static_cast<short>(2));
#ifdef ESPRESSO_ROTATION
  Utils::Quaternion<double> const quat = target.quaternion_value(0);
  BOOST_CHECK_EQUAL(quat[2], 1.);
  BOOST_CHECK_EQUAL(quat[0], 0.);
#endif
#ifdef ESPRESSO_BOND_CONSTRAINT
  Utils::Vector3d const plast = target.position_last_time_step_value(0);
  BOOST_CHECK_EQUAL(plast[0], -1.);
  BOOST_CHECK_EQUAL(plast[2], -3.);
#endif
}

// A fixed-capacity target store filled via copy_row keeps each row's own data.
BOOST_AUTO_TEST_CASE(snapshot_store_attaches_batch_of_detached_particles) {
  constexpr std::size_t capacity = 4u;

  // Source store with `capacity` rows of known, per-row data.
  ParticleStore source{};
  source.allocate_rows(capacity, 0u);
  for (std::size_t i = 0u; i < capacity; ++i) {
    source.seed_default_row(static_cast<int>(i));
  }
  for (std::size_t i = 0u; i < capacity; ++i) {
    auto const row = static_cast<int>(i);
    source.id(row) = row;
    source.position_reference(row) =
        Utils::Vector3d{double(i), double(i) + 0.5, double(i) + 0.25};
    source.image_box_reference(row) =
        Utils::Vector3i{int(i), -int(i), 2 * int(i)};
  }

  // Target store: copy each source row into a consecutive target row.
  ParticleStore store{};
  store.allocate_rows(capacity, 0u);
  int next_row = 0;
  for (std::size_t i = 0u; i < capacity; ++i) {
    store.copy_row(source, static_cast<int>(i), next_row++);
  }

  for (std::size_t i = 0u; i < capacity; ++i) {
    auto const row = static_cast<int>(i);
    BOOST_CHECK_EQUAL(store.id(row), row);
    auto const pos = store.position_value(row);
    BOOST_CHECK_EQUAL(pos[0], double(i));
    BOOST_CHECK_EQUAL(pos[1], double(i) + 0.5);
    auto const img = store.image_box_value(row);
    BOOST_CHECK_EQUAL(img[0], int(i));
    BOOST_CHECK_EQUAL(img[2], 2 * int(i));
    // Reading through a view over the row matches the column.
    BOOST_CHECK_EQUAL(store.make_view(row).pos()[0], double(i));
  }
}

// copy_row carries bond and exclusion sidecars.
BOOST_AUTO_TEST_CASE(rebuild_seeds_ragged_sidecars_from_carrier) {
  ParticleStore source{};
  source.allocate_rows(1u, 0u);
  source.seed_default_row(0);
  {
    std::array<int, 1> const partners{99};
    source.bonds_sidecar_reference(0).insert(BondView{2, partners});
  }
#ifdef ESPRESSO_EXCLUSIONS
  source.exclusions_sidecar_reference(0).push_back(55);
#endif

  ParticleStore store{};
  store.allocate_rows(1u, 0u);
  store.copy_row(source, 0, 0);

  auto const &seeded_bonds = store.bonds_sidecar_reference(0);
  BOOST_REQUIRE_EQUAL(seeded_bonds.size(), 1u);
  auto const bond = *seeded_bonds.begin();
  BOOST_CHECK_EQUAL(bond.bond_id(), 2);
  BOOST_REQUIRE_EQUAL(bond.partner_ids().size(), 1u);
  BOOST_CHECK_EQUAL(bond.partner_ids()[0], 99);
#ifdef ESPRESSO_EXCLUSIONS
  auto const &seeded_excl = store.exclusions_sidecar_reference(0);
  BOOST_REQUIRE_EQUAL(seeded_excl.size(), 1u);
  BOOST_CHECK_EQUAL(seeded_excl[0], 55);
#endif
}

// New rows get the default parameter values.
BOOST_AUTO_TEST_CASE(new_row_parameter_defaults) {
  ParticleStore store{};
  Particle p{};
  BOOST_REQUIRE(p.store() == nullptr);
  store.allocate_rows(1u, 0u);
  store.seed_default_row(0);
  p = store.make_view(0);

  BOOST_CHECK_EQUAL(store.id(p.store_row()), -1);
  BOOST_CHECK_EQUAL(store.mol_id(p.store_row()), 0);
  BOOST_CHECK_EQUAL(store.type(p.store_row()), 0);
  BOOST_CHECK_EQUAL(store.propagation(p.store_row()),
                    static_cast<int>(PropagationMode::SYSTEM_DEFAULT));
#ifdef ESPRESSO_MASS
  BOOST_CHECK_EQUAL(store.mass(p.store_row()), 1.0);
#endif
#ifdef ESPRESSO_ELECTROSTATICS
  BOOST_CHECK_EQUAL(store.q(p.store_row()), 0.0);
#endif
#ifdef ESPRESSO_ROTATIONAL_INERTIA
  Utils::Vector3d const ri = store.rinertia_value(p.store_row());
  BOOST_CHECK_EQUAL(ri[0], 1.);
  BOOST_CHECK_EQUAL(ri[1], 1.);
  BOOST_CHECK_EQUAL(ri[2], 1.);
#endif
#ifdef ESPRESSO_EXTERNAL_FORCES
  BOOST_CHECK_EQUAL(store.ext_force_value(p.store_row()).norm2(), 0.);
  BOOST_CHECK_EQUAL(store.ext_flag(p.store_row()),
                    static_cast<std::uint8_t>(0u));
#endif
#ifdef ESPRESSO_ROTATION
  BOOST_CHECK_EQUAL(store.rotation(p.store_row()),
                    static_cast<std::uint8_t>(0u));
#endif
#ifdef ESPRESSO_THERMOSTAT_PER_PARTICLE
#ifdef ESPRESSO_PARTICLE_ANISOTROPY
  Utils::Vector3d const g = store.gamma_value(p.store_row());
  BOOST_CHECK_EQUAL(g[0], -1.);
  BOOST_CHECK_EQUAL(g[2], -1.);
#else
  BOOST_CHECK_EQUAL(store.gamma_value(p.store_row()), -1.);
#endif
#endif
}

// copy_row carries parameter columns and POD sidecars.
BOOST_AUTO_TEST_CASE(rebuild_seeds_parameters_from_carrier) {
  ParticleStore source{};
  source.allocate_rows(1u, 0u);
  source.seed_default_row(0);
  source.id(0) = 42;
  source.type(0) = 5;
#ifdef ESPRESSO_MASS
  source.mass(0) = 3.5;
#endif
#ifdef ESPRESSO_ENGINE
  source.swimming(0).f_swim = 9.5;
#endif

  ParticleStore store{};
  store.allocate_rows(1u, 0u);
  store.copy_row(source, 0, 0);

  BOOST_CHECK_EQUAL(store.id(0), 42);
  BOOST_CHECK_EQUAL(store.type(0), 5);
#ifdef ESPRESSO_MASS
  BOOST_CHECK_EQUAL(store.mass(0), 3.5);
#endif
#ifdef ESPRESSO_ENGINE
  BOOST_CHECK_EQUAL(store.swimming(0).f_swim, 9.5);
#endif
}

// make_view(r) reads and writes row r's columns.
BOOST_AUTO_TEST_CASE(make_view_identity_and_write_through) {
  ParticleStore store{};
  store.allocate_rows(2u, 0u);
  store.seed_default_row(0);
  store.seed_default_row(1);

  store.id(0) = 10;
  store.id(1) = 20;
  store.position_reference(0) = Utils::Vector3d{1., 2., 3.};
  store.position_reference(1) = Utils::Vector3d{4., 5., 6.};

  // The view is attached to this store at row r.
  for (int r = 0; r < 2; ++r) {
    auto view = store.make_view(r);
    BOOST_REQUIRE(view.store() == &store);
    BOOST_CHECK_EQUAL(view.store_row(), r);
    BOOST_CHECK_EQUAL(view.id(), store.id(r));
    BOOST_CHECK_EQUAL(view.pos()[0], store.position_value(r)[0]);
    BOOST_CHECK_EQUAL(view.pos()[2], store.position_value(r)[2]);
  }

  // A write through the view lands in the column.
  auto view = store.make_view(0);
  view.pos() = Utils::Vector3d{-7., -8., -9.};
  Utils::Vector3d const back = store.position_value(0);
  BOOST_CHECK_EQUAL(back[0], -7.);
  BOOST_CHECK_EQUAL(back[1], -8.);
  BOOST_CHECK_EQUAL(back[2], -9.);
  // And the OTHER row is untouched (no cross-row aliasing).
  BOOST_CHECK_EQUAL(store.position_value(1)[0], 4.);
}

// Scalar column references write through to the stored value.
BOOST_AUTO_TEST_CASE(scalar_column_references_write_through) {
  ParticleStore store{};
  Particle p{};
  store.allocate_rows(1u, 0u);
  store.seed_default_row(0);
  p = store.make_view(0);

  store.lees_edwards_offset(p.store_row()) = 3.14;
  BOOST_CHECK_EQUAL(store.lees_edwards_offset(p.store_row()), 3.14);
  double &offset_ref = store.lees_edwards_offset(p.store_row());
  offset_ref = -1.0;
  BOOST_CHECK_EQUAL(store.lees_edwards_offset(p.store_row()), -1.0);

  store.lees_edwards_flag(p.store_row()) = static_cast<short>(5);
  BOOST_CHECK_EQUAL(store.lees_edwards_flag(p.store_row()),
                    static_cast<short>(5));
  short &flag_ref = store.lees_edwards_flag(p.store_row());
  flag_ref = static_cast<short>(-7);
  BOOST_CHECK_EQUAL(store.lees_edwards_flag(p.store_row()),
                    static_cast<short>(-7));
}

// -- permute_rebuild ----------------------------------------------------------
// permute_rebuild moves new-row data from old_row = permutation[new_row], or
// seeds defaults for a negative entry. Maximal population exercises every
// field.

using maximal_population::check_row_equal;
using maximal_population::fill_maximal;
using maximal_population::make_store;

namespace {
// Build a store of `count` maximally-populated rows with distinct sentinels.
ParticleStore make_maximal_store(std::size_t const count) {
  auto store = make_store(count);
  for (std::size_t r = 0u; r < count; ++r) {
    fill_maximal(store, static_cast<int>(r), 1000. + 7. * double(r));
  }
  return store;
}
} // namespace

// Identity permutation: the store is unchanged.
BOOST_AUTO_TEST_CASE(permute_rebuild_identity) {
  constexpr std::size_t n = 5u;
  auto const reference = make_maximal_store(n);
  auto store = make_maximal_store(n);

  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0); // 0,1,2,3,4
  store.permute_rebuild(std::span<int const>{perm}, n, 0u);

  BOOST_CHECK_EQUAL(store.number_of_local_particles(), n);
  BOOST_CHECK_EQUAL(store.number_of_ghost_particles(), 0u);
  for (std::size_t r = 0u; r < n; ++r) {
    check_row_equal(reference, static_cast<int>(r), store, static_cast<int>(r));
  }
}

// Reversal: new row r takes old row n-1-r.
BOOST_AUTO_TEST_CASE(permute_rebuild_reversal) {
  constexpr std::size_t n = 6u;
  auto const reference = make_maximal_store(n);
  auto store = make_maximal_store(n);

  std::vector<int> perm(n);
  for (std::size_t r = 0u; r < n; ++r) {
    perm[r] = static_cast<int>(n - 1u - r);
  }
  store.permute_rebuild(std::span<int const>{perm}, n, 0u);

  for (std::size_t r = 0u; r < n; ++r) {
    check_row_equal(reference, perm[r], store, static_cast<int>(r));
  }
}

// Arbitrary bijection, including ragged contents.
BOOST_AUTO_TEST_CASE(permute_rebuild_random) {
  constexpr std::size_t n = 8u;
  auto const reference = make_maximal_store(n);
  auto store = make_maximal_store(n);

  // A fixed arbitrary bijection of [0, 8).
  std::vector<int> const perm{3, 0, 7, 1, 6, 2, 5, 4};
  BOOST_REQUIRE_EQUAL(perm.size(), n);
  store.permute_rebuild(std::span<int const>{perm}, n, 0u);

  for (std::size_t r = 0u; r < n; ++r) {
    check_row_equal(reference, perm[r], store, static_cast<int>(r));
  }
}

// Ragged contents survive a reversal.
BOOST_AUTO_TEST_CASE(permute_rebuild_ragged_intact) {
  constexpr std::size_t n = 4u;
  auto const reference = make_maximal_store(n);
  auto store = make_maximal_store(n);

  std::vector<int> const perm{2, 3, 0, 1};
  store.permute_rebuild(std::span<int const>{perm}, n, 0u);

  for (std::size_t r = 0u; r < n; ++r) {
    using maximal_population::flatten_bonds;
    BOOST_CHECK(
        flatten_bonds(reference.bonds_sidecar_reference(perm[r])) ==
        flatten_bonds(store.bonds_sidecar_reference(static_cast<int>(r))));
#ifdef ESPRESSO_EXCLUSIONS
    BOOST_CHECK(reference.exclusions_sidecar_reference(perm[r]) ==
                store.exclusions_sidecar_reference(static_cast<int>(r)));
#endif
  }
}

// uint8 columns (rotation, ext_flag) write through references and keep
// bitfield values across a permutation.
#if defined(ESPRESSO_ROTATION) || defined(ESPRESSO_EXTERNAL_FORCES)
BOOST_AUTO_TEST_CASE(permute_rebuild_uint8_columns) {
  auto store = make_store(2u);
#ifdef ESPRESSO_ROTATION
  store.rotation(0) = static_cast<std::uint8_t>(0b101u);
  std::uint8_t &rot_ref = store.rotation(1);
  rot_ref = static_cast<std::uint8_t>(0b111u);
  BOOST_CHECK_EQUAL(store.rotation(1), static_cast<std::uint8_t>(0b111u));
#endif
#ifdef ESPRESSO_EXTERNAL_FORCES
  store.ext_flag(0) = static_cast<std::uint8_t>(0b011u);
  store.ext_flag(1) = static_cast<std::uint8_t>(0b100u);
#endif

  // Swap the two rows and append a new one.
  std::vector<int> const perm{1, 0, -1};
  store.permute_rebuild(std::span<int const>{perm}, 3u, 0u);

#ifdef ESPRESSO_ROTATION
  BOOST_CHECK_EQUAL(store.rotation(0), static_cast<std::uint8_t>(0b111u));
  BOOST_CHECK_EQUAL(store.rotation(1), static_cast<std::uint8_t>(0b101u));
  BOOST_CHECK_EQUAL(store.rotation(2), static_cast<std::uint8_t>(0u));
#endif
#ifdef ESPRESSO_EXTERNAL_FORCES
  BOOST_CHECK_EQUAL(store.ext_flag(0), static_cast<std::uint8_t>(0b100u));
  BOOST_CHECK_EQUAL(store.ext_flag(1), static_cast<std::uint8_t>(0b011u));
  BOOST_CHECK_EQUAL(store.ext_flag(2), static_cast<std::uint8_t>(0u));
#endif
}
#endif

// Negative entries on the ghost suffix seed defaults, not stale data.
BOOST_AUTO_TEST_CASE(permute_rebuild_ghost_tail_seeded) {
  constexpr std::size_t n_local = 3u;
  constexpr std::size_t n_ghost = 2u;
  auto const reference = make_maximal_store(n_local);
  // Ghost rows hold non-default data beforehand.
  auto store = make_maximal_store(n_local + n_ghost);

  // Locals survive in place; ghost tail entries are -1 (seed defaults).
  std::vector<int> perm(n_local + n_ghost, -1);
  for (std::size_t r = 0u; r < n_local; ++r) {
    perm[r] = static_cast<int>(r);
  }
  store.permute_rebuild(std::span<int const>{perm}, n_local, n_ghost);

  BOOST_CHECK_EQUAL(store.number_of_local_particles(), n_local);
  BOOST_CHECK_EQUAL(store.number_of_ghost_particles(), n_ghost);

  // Locals: field-for-field identical to the reference.
  for (std::size_t r = 0u; r < n_local; ++r) {
    check_row_equal(reference, static_cast<int>(r), store, static_cast<int>(r));
  }
  // Ghost tail: the new-particle defaults (matches seed_default_row).
  auto const defaults = make_store(1u); // one all-defaults row
  for (std::size_t r = n_local; r < n_local + n_ghost; ++r) {
    check_row_equal(defaults, 0, store, static_cast<int>(r));
  }
}

// A large shuffled permutation with about 10 % new rows matches a row-by-row
// reference built with copy_row and seed_default_row.
BOOST_AUTO_TEST_CASE(permute_rebuild_large_random_matches_reference) {
  constexpr std::size_t n = 5000u;
  auto const source = make_maximal_store(n);
  auto store = make_maximal_store(n);

  std::mt19937 generator{42u};
  std::vector<int> perm(n);
  std::iota(perm.begin(), perm.end(), 0);
  std::shuffle(perm.begin(), perm.end(), generator);
  std::bernoulli_distribution is_new_row{0.1};
  for (auto &entry : perm) {
    if (is_new_row(generator)) {
      entry = -1;
    }
  }

  auto expected = make_store(n);
  for (std::size_t r = 0u; r < n; ++r) {
    if (perm[r] < 0) {
      expected.seed_default_row(static_cast<int>(r));
    } else {
      expected.copy_row(source, perm[r], static_cast<int>(r));
    }
  }

  store.permute_rebuild(std::span<int const>{perm}, n, 0u);

  for (std::size_t r = 0u; r < n; ++r) {
    check_row_equal(expected, static_cast<int>(r), store, static_cast<int>(r));
  }
}

// A staged local is seeded to defaults, then overwritten via copy_row.
BOOST_AUTO_TEST_CASE(permute_rebuild_staged_local_seed_then_copy) {
  constexpr std::size_t n = 4u;
  auto const reference = make_maximal_store(n);
  auto store = make_maximal_store(n);

  // A separate source store holds the staged particle's data.
  auto source = make_store(1u);
  fill_maximal(source, 0, 9999.);

  // New layout: rows 0,1 survive (old 0,1); row 2 is a staged local (-1);
  // row 3 survives (old 2). n_local = 4, no ghosts.
  std::vector<int> const perm{0, 1, -1, 2};
  store.permute_rebuild(std::span<int const>{perm}, n, 0u);
  // Caller commits the staged local: copy the source row into the seeded slot.
  store.copy_row(source, 0, 2);

  check_row_equal(reference, 0, store, 0);
  check_row_equal(reference, 1, store, 1);
  check_row_equal(source, 0, store, 2);
  check_row_equal(reference, 2, store, 3);
}
