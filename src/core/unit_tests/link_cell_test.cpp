/*
 * Copyright (C) 2010-2026 The ESPResSo project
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

#define BOOST_TEST_MODULE link_cell test
#define BOOST_TEST_DYN_LINK
#include <boost/test/unit_test.hpp>

#include "KokkosGlobalConfig.hpp"
#include "algorithm/link_cell.hpp"

#include "Particle.hpp"
#include "cell_system/Cell.hpp"
#include "ghost_cell_fixture.hpp"
#include "particle_store/ParticleStore.hpp"

#include <cstddef>
#include <utility>
#include <vector>

BOOST_TEST_GLOBAL_CONFIGURATION(KokkosGlobalConfig);

BOOST_AUTO_TEST_CASE(link_cell) {
  auto const n_cells = 10u;
  auto const n_part_per_cell = 10u;
  auto const n_part = n_cells * n_part_per_cell;

  // Ids 0..n_part-1 in cell-major order, one block of rows per cell.
  GhostTest::CellFixture fixture{
      std::vector<std::size_t>(n_cells, n_part_per_cell), n_cells};
  auto &store = fixture.store();
  for (int r = 0; r < static_cast<int>(n_part); ++r) {
    store.id(r) = r;
  }

  std::vector<Cell *> cell_ptrs;
  for (std::size_t i = 0u; i < n_cells; ++i) {
    cell_ptrs.push_back(fixture.ptr(i));
  }
  for (auto *c : cell_ptrs) {
    std::vector<Cell *> neighbors;
    for (auto *n : cell_ptrs) {
      if (c != n)
        neighbors.push_back(n);
    }
    c->m_neighbors = Neighbors<Cell *>(neighbors, {});
  }

  std::vector<std::pair<int, int>> lc_pairs;
  lc_pairs.reserve((n_part * (n_part - 1u)) / 2u);

  auto const distance = [](Particle const &, Particle const &) { return 0; };
  auto kernel = [&lc_pairs](Particle const &p1, Particle const &p2, int) {
    if (p1.id() <= p2.id())
      lc_pairs.emplace_back(p1.id(), p2.id());
  };
  Algorithm::link_cell(store, cell_ptrs, distance, kernel);

  BOOST_CHECK(lc_pairs.size() == (n_part * (n_part - 1u) / 2u));

  auto it = lc_pairs.begin();
  for (auto i = 0; i < static_cast<int>(n_part); i++)
    for (auto j = i + 1; j < static_cast<int>(n_part); j++) {
      BOOST_CHECK((it->first == i) && (it->second == j));
      ++it;
    }
}
