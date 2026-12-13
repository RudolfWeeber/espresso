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

#pragma once

#include "Particle.hpp"
#include "cell_system/CellRows.hpp"
#include "cell_system/RowParticleRange.hpp"
#include "particle_store/ParticleStore.hpp"

#include <boost/range/iterator_range.hpp>

#include <algorithm>
#include <cassert>
#include <cstddef>
#include <span>
#include <utility>
#include <vector>

/** @brief A particle staged for insertion into a cell.
 *
 *  The next store rebuild copies @c source_row of @c source_store into a new
 *  row, or seeds a default row if @c source_store is null (new ghosts). */
struct StagedParticle {
  ParticleStore *source_store = nullptr;
  int source_row = -1;
};

template <class CellRef> class Neighbors {
  using storage_type = std::vector<CellRef>;

public:
  using value_type = storage_type::value_type;
  using iterator = storage_type::iterator;
  using const_iterator = storage_type::const_iterator;
  using cell_range = boost::iterator_range<iterator>;

private:
  void copy(const Neighbors &rhs) {
    m_neighbors = rhs.m_neighbors;
    m_red_black_divider =
        m_neighbors.begin() +
        std::distance(rhs.m_neighbors.begin(),
                      const_iterator(rhs.m_red_black_divider));
  }

public:
  Neighbors() = default;
  Neighbors(const Neighbors &rhs) { copy(rhs); }
  Neighbors &operator=(const Neighbors &rhs) {
    copy(rhs);
    return *this;
  }

  Neighbors(std::span<const CellRef> red_neighbors,
            std::span<const CellRef> black_neighbors) {
    m_neighbors.resize(red_neighbors.size() + black_neighbors.size());
    auto const res = std::ranges::copy(red_neighbors, m_neighbors.begin());
    m_red_black_divider = res.out;
    std::ranges::copy(black_neighbors, m_red_black_divider);
  }

  /**
   * @brief All neighbors.
   */
  cell_range all() { return {m_neighbors.begin(), m_neighbors.end()}; }
  /**
   * @brief Red partition of neighbors.
   *
   * An partition of the neighbors so that iterating over all
   * neighbors_red of all cells visits every pair exactly once.
   * Complement of neighbors_black.
   */
  cell_range red() { return {m_neighbors.begin(), m_red_black_divider}; }
  /**
   * @brief Black partition of neighbors.
   *
   * An partition of the neighbors so that iterating over all
   * neighbors_black of all cells visits every pair exactly once.
   * Complement of neighbors_red.
   */
  cell_range black() { return {m_red_black_divider, m_neighbors.end()}; }

private:
  /** Container with all the neighbors.
      Red neighbors are first, black second. */
  storage_type m_neighbors;
  /** Iterator pointing to the first black neighbor
      in the container. */
  iterator m_red_black_divider;
};

class Cell {
  using neighbors_type = Neighbors<Cell *>;

  /** Store rows @c [m_offset, m_offset+m_count) of the committed particles.
   *  Set by the store rebuild. Rows marked pending-removed stay in the range
   *  and are skipped by @ref rows() and @ref particles(). */
  std::size_t m_offset = 0u;
  std::size_t m_count = 0u;

  /** Particles added since the last store rebuild. They are not visible to
   *  @ref particles() until the next rebuild commits them. */
  std::vector<StagedParticle> m_staged;

  /** The store the row indices point into. */
  ParticleStore *m_store = nullptr;

public:
  /** @brief Bind the @ref ParticleStore this cell's rows index into. */
  void set_store(ParticleStore &store) { m_store = &store; }
  /** @brief The store this cell's rows index into. */
  ParticleStore &store() {
    assert(m_store != nullptr);
    return *m_store;
  }

  /** @brief Views of the committed particles, excluding staged ones.
   *  Invalidated by a store rebuild. */
  RowParticleRange particles() {
    assert(m_store != nullptr);
    return {m_offset, m_count, *m_store};
  }
  RowParticleRange particles() const {
    assert(m_store != nullptr);
    return {m_offset, m_count, *m_store};
  }

  /** @brief Committed store rows, skipping pending-removed rows. */
  CellRowSpan rows() const { return {m_offset, m_count, m_store}; }

  /** @brief Raw store-row range, including pending-removed rows. */
  std::size_t offset() const { return m_offset; }
  std::size_t count() const { return m_count; }
  /** @brief Set the committed row range (written by the store rebuild). */
  void set_range(std::size_t offset, std::size_t count) {
    m_offset = offset;
    m_count = count;
  }

  /** @brief Staged particles. */
  auto &staged() { return m_staged; }
  auto const &staged() const { return m_staged; }

  /** @brief Number of live committed plus staged particles. Used by the
   *  ghost count, which runs before staged ghosts are committed. */
  std::size_t size() const { return rows().size() + m_staged.size(); }

  neighbors_type m_neighbors;

  /** Interaction pairs as store rows. */
  std::vector<std::pair<int, int>> m_verlet_list;

  /**
   * @brief All neighbors of the cell.
   */
  neighbors_type &neighbors() { return m_neighbors; }

  /**
   * @brief Interior/boundary classification.
   *
   * A local cell is *boundary* iff at least one of its neighbors is a ghost
   * cell.  Set by GhostComm::mark_boundary_cells() after neighbor setup.
   * Default false (interior).
   */
  bool m_is_boundary = false;

  bool is_boundary() const { return m_is_boundary; }
};
