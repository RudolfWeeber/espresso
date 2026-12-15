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

// Tests for range-collapsed cell iteration: a Cell holds a contiguous
// (offset, count) store-row range (CellRowSpan), and RowParticleRange yields
// Particle views over it, skipping rows marked pending-removed. The tests are
// standalone (no MPI, no decomposition): GhostTest::CellFixture lays out the
// cells as ensure_particle_store_synchronized does.

#define BOOST_TEST_MODULE RowParticleRange test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "KokkosGlobalConfig.hpp"
#include "cell_system/Cell.hpp"
#include "cell_system/CellRows.hpp"
#include "cell_system/RowParticleRange.hpp"

#include "Particle.hpp"
#include "ghost_cell_fixture.hpp"
#include "particle_store/ParticleStore.hpp"

#include <cstddef>
#include <vector>

BOOST_TEST_GLOBAL_CONFIGURATION(KokkosGlobalConfig);

namespace {
// Set row r's id to `first_id + r`.
void set_ids(ParticleStore &store, int first_id) {
  auto const n = static_cast<int>(store.number_of_particles());
  for (int r = 0; r < n; ++r) {
    store.id(r) = first_id + r;
  }
}
} // namespace

// The cell's committed range records the exact store rows in ascending order.
BOOST_AUTO_TEST_CASE(cell_range_matches_store_order) {
  // 3 local rows [0,3) then 2 ghost rows [3,5), ids 100..104.
  GhostTest::CellFixture cells{{3u, 2u}, 1u};
  set_ids(cells.store(), 100);
  auto const &local_cell = cells.cell(0u);
  auto const &ghost_cell = cells.cell(1u);

  auto check = [](Cell const &cell, int base_id) {
    auto const bag = cell.particles();
    auto const rows = cell.rows();
    BOOST_REQUIRE_EQUAL(rows.size(), bag.size());
    int expected = base_id;
    for (auto const &p : bag) {
      // store.id(row) == view.id(), the ADDITIONAL_CHECKS invariant.
      BOOST_CHECK_EQUAL(p.id(), expected);
      ++expected;
    }
  };
  check(local_cell, 100);
  check(ghost_cell, 103);

  BOOST_REQUIRE_EQUAL(local_cell.rows().size(), 3u);
  BOOST_CHECK_EQUAL(local_cell.offset(), 0u);
  BOOST_CHECK_EQUAL(local_cell.count(), 3u);
  BOOST_REQUIRE_EQUAL(ghost_cell.rows().size(), 2u);
  BOOST_CHECK_EQUAL(ghost_cell.offset(), 3u);
  BOOST_CHECK_EQUAL(ghost_cell.count(), 2u);
}

// The range yields the cell's particles by ascending row with the store's ids.
BOOST_AUTO_TEST_CASE(row_range_multi) {
  GhostTest::CellFixture cells{{4u}, 1u};
  auto &store = cells.store();
  set_ids(store, 200);
  auto const &cell = cells.cell(0u);

  std::vector<int> range_ids;
  RowParticleRange range{cell.rows(), store};
  BOOST_CHECK_EQUAL(range.size(), cell.rows().size());
  for (auto const &p : range) {
    range_ids.push_back(p.id());
  }

  BOOST_REQUIRE_EQUAL(range_ids.size(), 4u);
  BOOST_CHECK_EQUAL(range_ids[0], 200);
  BOOST_CHECK_EQUAL(range_ids[3], 203);
}

// A single-row cell yields exactly one particle.
BOOST_AUTO_TEST_CASE(row_range_single) {
  GhostTest::CellFixture cells{{1u, 1u}, 2u};
  auto &store = cells.store();
  set_ids(store, 400);
  auto const &cell = cells.cell(1u); // just row 1 (id 401)
  RowParticleRange range{cell.rows(), store};
  BOOST_CHECK_EQUAL(range.size(), 1u);
  std::size_t count = 0u;
  for (auto const &p : range) {
    BOOST_CHECK_EQUAL(p.id(), 401);
    ++count;
  }
  BOOST_CHECK_EQUAL(count, 1u);
}

// An empty range has begin() == end().
BOOST_AUTO_TEST_CASE(row_range_empty) {
  GhostTest::CellFixture cells{{1u, 0u}, 2u};
  auto &store = cells.store();
  auto const &cell = cells.cell(1u);
  RowParticleRange range{cell.rows(), store};
  BOOST_CHECK_EQUAL(range.size(), 0u);
  BOOST_CHECK(range.begin() == range.end());
  std::size_t count = 0u;
  for (auto const &p : range) {
    static_cast<void>(p);
    ++count;
  }
  BOOST_CHECK_EQUAL(count, 0u);
}

// A row marked pending-removed is invisible to iteration and to the live size
// before any rebuild; survivors keep their store-row order.
BOOST_AUTO_TEST_CASE(row_range_skips_pending_removed) {
  GhostTest::CellFixture cells{{5u}, 1u};
  auto &store = cells.store();
  set_ids(store, 500); // ids 500..504
  auto const &cell = cells.cell(0u);
  BOOST_REQUIRE_EQUAL(cell.rows().size(), 5u);
  BOOST_REQUIRE_EQUAL(cell.size(), 5u);

  // Drop the middle row (row 2, id 502).
  store.mark_pending_removal(2);
  BOOST_CHECK_EQUAL(cell.rows().size(), 4u); // live count excludes it
  BOOST_CHECK_EQUAL(cell.size(), 4u);        // Cell::size() excludes it too
  {
    std::vector<int> ids;
    for (auto const &p : cell.particles()) {
      ids.push_back(p.id());
    }
    BOOST_REQUIRE_EQUAL(ids.size(), 4u);
    BOOST_CHECK_EQUAL(ids[0], 500);
    BOOST_CHECK_EQUAL(ids[1], 501);
    BOOST_CHECK_EQUAL(ids[2], 503); // 502 skipped, order preserved
    BOOST_CHECK_EQUAL(ids[3], 504);
  }
  // The CellRowSpan iteration yields the raw surviving rows, skipping row 2.
  {
    std::vector<int> rows;
    for (int const r : cell.rows()) {
      rows.push_back(r);
    }
    std::vector<int> const expected{0, 1, 3, 4};
    BOOST_CHECK(rows == expected);
  }
  // Iterators stay valid after the span they came from is destroyed.
  {
    auto const first = cell.rows().begin();
    auto const last = cell.rows().end();
    std::vector<int> rows(first, last);
    std::vector<int> const expected{0, 1, 3, 4};
    BOOST_CHECK(rows == expected);
  }

  // Also drop the first (row 0) and last (row 4): only 501, 503 remain.
  store.mark_pending_removal(0);
  store.mark_pending_removal(4);
  {
    std::vector<int> ids;
    for (auto const &p : cell.particles()) {
      ids.push_back(p.id());
    }
    std::vector<int> const expected{501, 503};
    BOOST_CHECK(ids == expected);
  }

  // Dropping every row yields an empty range.
  store.mark_pending_removal(1);
  store.mark_pending_removal(3);
  {
    RowParticleRange range{cell.rows(), store};
    BOOST_CHECK_EQUAL(range.size(), 0u);
    BOOST_CHECK(range.begin() == range.end());
  }
}

// `Particle &p = *it` stays valid while the iterator lives and is not
// incremented. The bond handlers rely on this.
BOOST_AUTO_TEST_CASE(
    row_range_dereference_reference_stable_while_iterator_lives) {
  GhostTest::CellFixture cells{{3u}, 1u};
  auto &store = cells.store();
  set_ids(store, 300);
  auto const &cell = cells.cell(0u);

  RowParticleRange range{cell.rows(), store};
  auto it = range.begin();

  // Bind a reference to the current view and use it across other statements.
  Particle &p = *it;
  int const id_at_bind = p.id();
  BOOST_CHECK_EQUAL(id_at_bind, 300);

  // The reference must still refer to row 0.
  volatile int scratch = 0;
  for (int i = 0; i < 1000; ++i) {
    // Not `scratch += i;`: compound assignment to a volatile is deprecated in
    // C++20 and rejected under -Werror by gcc-12.
    scratch = scratch + i;
  }
  static_cast<void>(scratch);

  BOOST_CHECK_EQUAL(p.id(), 300);
  BOOST_CHECK_EQUAL(p.store_row(), 0);
  BOOST_CHECK(p.store() == &store);
  // A write through the still-live reference reaches the store row it names.
  p.pos() = Utils::Vector3d{1., 2., 3.};
  BOOST_CHECK_EQUAL(store.position_value(0)[1], 2.);

  // After incrementing, a fresh dereference names the next row.
  ++it;
  Particle &p_next = *it;
  BOOST_CHECK_EQUAL(p_next.id(), 301);
  BOOST_CHECK_EQUAL(p_next.store_row(), 1);
}
