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

// A Cell holds ParticleStore row indices plus a staging buffer of
// StagedParticle entries (a source-store row reference or a fresh-default
// marker). These tests pin the CellParticleStorage row/staging operations with
// a hand-built store and cell (no MPI, no decomposition).

#define BOOST_TEST_MODULE ParticleListOperations test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "Particle.hpp"
#include "cell_system/Cell.hpp"
#include "cell_system/ParticleListOperations.hpp"
#include "particle_store/ParticleStore.hpp"

#include <Kokkos_Core.hpp>

#include <cstddef>
#include <vector>

// ParticleStore allocates Kokkos Views, which requires an initialized runtime.
struct GlobalConfig {
  GlobalConfig() { Kokkos::initialize(); }
  ~GlobalConfig() { Kokkos::finalize(); }
};

BOOST_TEST_GLOBAL_CONFIGURATION(GlobalConfig);

namespace {
// A source store that outlives the commit, with one row per particle to stage.
// Each row is seeded to the new-particle defaults and its id set.
struct SourceStore {
  ParticleStore store{};
  int next_row = 0;

  explicit SourceStore(std::size_t capacity) {
    store.allocate_rows(capacity, 0u);
    for (std::size_t i = 0u; i < capacity; ++i) {
      store.seed_default_row(static_cast<int>(i));
    }
  }
  // Seed the next source row with the given id and return it.
  int make_source_row(int id) {
    auto const row = next_row++;
    store.id(row) = id;
    return row;
  }
};

// Commit a cell's staged rows into store rows, as the staged loop of
// CellStructure::ensure_particle_store_synchronized does for a single cell.
// Each staged entry becomes a row, copied via copy_row or seeded to defaults.
// The cell's range is written back as (0, count).
void commit(Cell &cell, ParticleStore &store) {
  // Snapshot the surviving live rows (skips pending-removed) before the swap.
  std::vector<int> survivors;
  for (int const r : cell.rows()) {
    survivors.push_back(r);
  }
  auto const n = survivors.size() + cell.staged().size();
  int row = 0;
  // Survivors are not re-committed here; the tests never mix them with a
  // commit.
  BOOST_REQUIRE(survivors.empty());
  store.mark_dirty();
  store.allocate_rows(n, 0u);
  for (auto const &staged : cell.staged()) {
    if (staged.source_store != nullptr) {
      store.copy_row(*staged.source_store, staged.source_row, row);
    } else {
      store.seed_default_row(row);
    }
    ++row;
  }
  cell.set_range(0u, static_cast<std::size_t>(row));
  cell.staged().clear();
  cell.set_store(store);
}
} // namespace

BOOST_AUTO_TEST_CASE(insert_staged_row_stages_a_row_reference) {
  SourceStore src{1u};
  auto const row = src.make_source_row(7);

  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store, row);
  // Not committed yet: no rows, one staged entry referencing the source row.
  BOOST_CHECK(store.is_dirty());
  BOOST_CHECK_EQUAL(cell.rows().size(), 0ul);
  BOOST_REQUIRE_EQUAL(cell.staged().size(), 1ul);
  BOOST_CHECK(cell.staged()[0].source_store == &src.store);
  BOOST_CHECK_EQUAL(cell.staged()[0].source_row, row);
}

// drop_row marks the raw range position pending-removed; survivors keep their
// store-row order and iteration skips the dropped row.
BOOST_AUTO_TEST_CASE(drop_row_marks_pending_and_preserves_order) {
  SourceStore src{3u};
  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(1));
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(2));
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(3));
  commit(cell, store);
  BOOST_REQUIRE_EQUAL(cell.rows().size(), 3ul);
  // Committed rows 0,1,2 hold ids 1,2,3 respectively.
  BOOST_REQUIRE_EQUAL(store.id(0), 1);
  BOOST_REQUIRE_EQUAL(store.id(2), 3);

  // Drop the first range position (row 0, id 1); rows 1, 2 (ids 2, 3) remain.
  BOOST_REQUIRE(not store.is_dirty());
  CellParticleStorage::drop_row(cell, 0u);
  BOOST_CHECK(store.is_dirty());
  BOOST_CHECK_EQUAL(cell.rows().size(), 2ul);
  BOOST_CHECK(store.is_pending_removal(0));
  std::vector<int> ids;
  for (auto const &p : cell.particles()) {
    ids.push_back(p.id());
  }
  std::vector<int> const expected{2, 3};
  BOOST_CHECK(ids == expected);
}

BOOST_AUTO_TEST_CASE(drop_row_on_single_element_empties_range) {
  SourceStore src{1u};
  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(42));
  commit(cell, store);
  BOOST_REQUIRE_EQUAL(cell.rows().size(), 1ul);

  CellParticleStorage::drop_row(cell, 0u);
  BOOST_CHECK_EQUAL(cell.rows().size(), 0ul);
  BOOST_CHECK(cell.rows().empty());
}

BOOST_AUTO_TEST_CASE(clear_particles_empties_rows_and_staging) {
  SourceStore src{2u};
  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(1));
  commit(cell, store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(2)); // staged
  CellParticleStorage::clear_particles(cell);
  BOOST_CHECK(store.is_dirty());
  BOOST_CHECK_EQUAL(cell.rows().size(), 0ul);
  BOOST_CHECK_EQUAL(cell.staged().size(), 0ul);
}

BOOST_AUTO_TEST_CASE(resize_ghost_storage_stages_ghosts) {
  SourceStore src{1u};
  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(1));
  // An empty rebuild leaves the store clean.
  store.mark_dirty();
  store.allocate_rows(0u, 0u);
  BOOST_REQUIRE(not store.is_dirty());
  CellParticleStorage::resize_ghost_storage(cell, 3ul);
  BOOST_CHECK(store.is_dirty());
  // Stages exactly `count` fresh-default ghost entries, dropping any prior
  // content.
  BOOST_CHECK_EQUAL(cell.rows().size(), 0ul);
  BOOST_REQUIRE_EQUAL(cell.staged().size(), 3ul);
  // Fresh-default ghost: null source store (the rebuild seeds defaults).
  for (auto const &staged : cell.staged()) {
    BOOST_CHECK(staged.source_store == nullptr);
  }
}

BOOST_AUTO_TEST_CASE(resize_ghost_storage_shrinks) {
  SourceStore src{3u};
  ParticleStore store{};
  Cell cell;
  cell.set_store(store);
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(1));
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(2));
  CellParticleStorage::insert_staged_row(cell, src.store,
                                         src.make_source_row(3));

  CellParticleStorage::resize_ghost_storage(cell, 1ul);
  BOOST_REQUIRE_EQUAL(cell.staged().size(), 1ul);
  for (auto const &staged : cell.staged()) {
    BOOST_CHECK(staged.source_store == nullptr);
  }
}
