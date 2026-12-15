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

/** @file
 *  Store-backed cells for the ghost-communication unit tests.
 *
 *  One store backs all cells: the first @c n_local cells get local rows, the
 *  rest get ghost rows, as @c ensure_particle_store_synchronized lays them out.
 */

#include "Particle.hpp"
#include "cell_system/Cell.hpp"
#include "particle_store/ParticleStore.hpp"

#include <cassert>
#include <cstddef>
#include <numeric>
#include <vector>

namespace GhostTest {

class CellFixture {
  ParticleStore m_store;
  std::vector<Cell> m_cells;

public:
  /**
   * @param counts   Particle count per cell, in store-row order.
   * @param n_local  Number of leading cells that hold LOCAL rows; the
   *                 remaining cells hold ghost rows.
   */
  CellFixture(std::vector<std::size_t> const &counts, std::size_t n_local) {
    auto const rows_in = [&counts](std::size_t first, std::size_t last) {
      return std::accumulate(
          counts.begin() + static_cast<std::ptrdiff_t>(first),
          counts.begin() + static_cast<std::ptrdiff_t>(last), std::size_t{0});
    };
    auto const n_local_rows = rows_in(0u, n_local);
    auto const n_total_rows = rows_in(0u, counts.size());

    m_store.mark_dirty();
    m_store.allocate_rows(n_local_rows, n_total_rows - n_local_rows);
    for (std::size_t row = 0u; row < n_total_rows; ++row) {
      m_store.seed_default_row(static_cast<int>(row));
    }

    // Cells are laid out back to back, as the permutation rebuild leaves them.
    m_cells.resize(counts.size());
    std::size_t offset = 0u;
    for (std::size_t i = 0u; i < counts.size(); ++i) {
      m_cells[i].set_store(m_store);
      m_cells[i].set_range(offset, counts[i]);
      offset += counts[i];
    }
  }

  Cell &cell(std::size_t i) { return m_cells[i]; }
  Cell const &cell(std::size_t i) const { return m_cells[i]; }
  Cell *ptr(std::size_t i) { return &m_cells[i]; }

  /** @brief View of the @p j-th particle of cell @p i. */
  Particle particle(std::size_t i, std::size_t j) {
    assert(j < m_cells[i].count());
    return m_store.make_view(static_cast<int>(m_cells[i].offset() + j));
  }

  /** @brief View of the first particle of cell @p i. */
  Particle front(std::size_t i) { return particle(i, 0u); }

  ParticleStore &store() { return m_store; }
};

} // namespace GhostTest
