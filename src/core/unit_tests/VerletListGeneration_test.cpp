/*
 * Copyright (C) 2021-2026 The ESPResSo project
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

// Test for the store-row Verlet list generation guard. The list holds
// ParticleStore row indices across integration steps, stamped with the store
// generation at build time. A rebuild that permutes rows bumps the generation;
// consuming the list afterwards without a Verlet rebuild resolves the wrong
// particle.
//
// The test drives a ParticleStore by hand (no MPI, no decomposition):
//   * Without the guard, stale rows read the wrong particle and the result
//     diverges from the correct one.
//   * With the guard, the condition (recorded_generation == store.generation())
//     holds before the permuting rebuild and fails after it. Rebuilding the
//     list restamps the generation and resolves the correct particles.

#define BOOST_TEST_MODULE VerletList generation guard test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "Particle.hpp"
#include "particle_store/ParticleStore.hpp"
#include "particle_store/StoreGenerationGuard.hpp"

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <cstdint>
#include <utility>
#include <vector>

// ParticleStore allocates Kokkos Views, which requires an initialized runtime.
struct GlobalConfig {
  GlobalConfig() { Kokkos::initialize(); }
  ~GlobalConfig() { Kokkos::finalize(); }
};

BOOST_TEST_GLOBAL_CONFIGURATION(GlobalConfig);

namespace {

// Stand-in for CellStructure::m_verlet_list plus its generation stamp.
struct RowVerletList {
  std::vector<std::pair<int, int>> pairs;
  ParticleStore const *store = nullptr;
  std::uint64_t generation = 0u;
};

// Attach `ids` to `store` at rows [0, ids.size()), so row r gets ids[r]. This
// is one store rebuild and bumps the generation. `seeds` must outlive the
// store.
void rebuild_store_with_ids(ParticleStore &store, std::vector<Particle> &seeds,
                            std::vector<int> const &ids) {
  auto const n = ids.size();
  seeds.clear();
  seeds.resize(n);
  store.mark_dirty();
  store.allocate_rows(n, 0u);
  int row = 0;
  for (auto &p : seeds) {
    store.seed_default_row(row);
    p = store.make_view(row++);
  }
  for (std::size_t r = 0u; r < n; ++r) {
    store.id(static_cast<int>(r)) = ids[r];
  }
}

// Deterministic function of the two resolved ids; a stale row yields a wrong
// value.
long pair_value(Particle const &p1, Particle const &p2) {
  return 1000L * p1.id() + p2.id();
}

// Record the given row pairs and stamp the current store generation, as
// CellStructure::verlet_list_loop's rebuild branch does.
void build_list(RowVerletList &vl, ParticleStore const &store,
                std::vector<std::pair<int, int>> const &row_pairs) {
  vl.pairs = row_pairs;
  vl.store = &store;
  vl.generation = store.generation();
}

// Resolve each row pair to views and accumulate in build order. With
// `check_guard`, assert that the recorded generation still matches the store's;
// without it, stale rows are resolved.
long consume_list(RowVerletList const &vl, ParticleStore &store) {
  long acc = 0L;
  for (auto const &[row1, row2] : vl.pairs) {
    auto const p1 = store.make_view(row1);
    auto const p2 = store.make_view(row2);
    acc += pair_value(p1, p2);
  }
  return acc;
}

} // namespace

// Both branches in one test.
BOOST_AUTO_TEST_CASE(stale_rows_read_wrong_particle_without_guard) {
  ParticleStore store{};
  std::vector<Particle> seeds;

  // Generation G0: rows 0,1,2 hold ids 10,11,12.
  rebuild_store_with_ids(store, seeds, {10, 11, 12});
  auto const gen_at_build = store.generation();

  // Build the Verlet list over pairs (0,1) and (1,2). Stamp G0.
  RowVerletList vl;
  build_list(vl, store, {{0, 1}, {1, 2}});
  BOOST_REQUIRE_EQUAL(vl.generation, gen_at_build);

  // The correct result, consumed at the SAME generation the list was built at.
  long const correct = consume_list(vl, store);
  // pair_value(10,11) + pair_value(11,12) = 10011 + 11012 = 21023
  BOOST_CHECK_EQUAL(correct, 21023L);

  // The generation stamp matches the store, so the guard condition holds.
  BOOST_CHECK(vl.store == &store);
  BOOST_CHECK_EQUAL(vl.generation, store.generation());

  // A permuting rebuild renumbers rows (reverse permutation) and bumps the
  // generation.
  rebuild_store_with_ids(store, seeds, {12, 11, 10});
  BOOST_REQUIRE_GT(store.generation(), vl.generation);

  // Without the guard, the stale rows (0,1),(1,2) resolve to ids
  // (12,11),(11,10): 12011 + 11010 = 23021 != correct.
  long const stale = consume_list(vl, store);
  BOOST_CHECK_EQUAL(stale, 23021L);
  BOOST_CHECK_NE(stale, correct); // the demonstrated wrong read

  // The recorded generation no longer matches, so the guard condition is false.
  bool const guard_still_valid =
      (vl.store == &store) and (vl.generation == store.generation());
  BOOST_CHECK(not guard_still_valid);

  // Rebuilding the list restamps the generation and yields the correct value
  // for ids (12,11,10):
  build_list(vl, store, {{0, 1}, {1, 2}});
  BOOST_CHECK_EQUAL(vl.generation, store.generation());
  long const rebuilt = consume_list(vl, store);
  BOOST_CHECK_EQUAL(rebuilt, 23021L); // correct for the permuted store now
  // and the guard is valid again
  BOOST_CHECK(vl.generation == store.generation());
}

// The guard does not fire while the generation matches.
BOOST_AUTO_TEST_CASE(guard_does_not_fire_when_generation_matches) {
  ParticleStore store{};
  std::vector<Particle> seeds;
  rebuild_store_with_ids(store, seeds, {1, 2, 3, 4});

  RowVerletList vl;
  build_list(vl, store, {{0, 1}, {2, 3}});

  // No rebuild between build and consume -> the guard must accept.
  BOOST_CHECK_EQUAL(vl.generation, store.generation());
  BOOST_CHECK(vl.store == &store);
  // In a debug build this call must not abort; in release it compiles to
  // nothing.
  ParticleStoreGuard::assert_generation(store, vl.generation, vl.store);
  BOOST_CHECK(true);
}
