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
#include "particle_store/ParticleStore.hpp"

#include <boost/iterator/iterator_facade.hpp>
#include <boost/range/iterator_range.hpp>

#include <cstddef>
#include <optional>

/**
 * @brief Forward iterator over a @ref Cell's store-row range yielding
 * @ref Particle views.
 *
 * Rows marked pending-removed on the store are skipped.
 *
 * @c operator* returns a reference to a view cached inside the iterator and
 * rebound to the current row. The reference is valid until the iterator is
 * incremented or destroyed, and until the next store rebuild.
 * The view is created lazily on first dereference, so constructing and
 * copying iterators is cheap.
 */
class RowParticleIterator
    : public boost::iterator_facade<RowParticleIterator, Particle,
                                    boost::forward_traversal_tag, Particle &> {
  std::size_t m_row;
  std::size_t m_end;
  ParticleStore *m_store;
  /** Cached view over the current row; the target of @c operator*. */
  mutable std::optional<Particle> m_view;

  // First row at or after `raw` that is not pending removal, clamped to m_end.
  // The store-level flag avoids a per-row mask load in the steady state.
  std::size_t skip_removed(std::size_t raw) const {
    if (m_store == nullptr or not m_store->has_pending_removals()) {
      return raw;
    }
    while (raw < m_end and m_store->is_pending_removal(static_cast<int>(raw))) {
      ++raw;
    }
    return raw;
  }

public:
  /** @brief Default (singular) iterator. Never dereferenced. */
  RowParticleIterator() : m_row(0u), m_end(0u), m_store(nullptr) {}

  /** @brief Iterator at the first live row at or after @p row. */
  RowParticleIterator(std::size_t row, std::size_t end, ParticleStore &store)
      : m_row(row), m_end(end), m_store(&store) {
    m_row = skip_removed(m_row);
  }

  /** @brief Past-the-end iterator. */
  explicit RowParticleIterator(std::size_t end)
      : m_row(end), m_end(end), m_store(nullptr) {}

  /** @brief Store and row of the current position, for composing iterators
   *  that keep their own view. Valid only on a non-end iterator. */
  ParticleStore *current_store() const { return m_store; }
  int current_row() const { return static_cast<int>(m_row); }

private:
  friend class boost::iterator_core_access;

  void increment() { m_row = skip_removed(m_row + 1u); }

  bool equal(RowParticleIterator const &rhs) const {
    return m_row == rhs.m_row;
  }

  // Rebinding sets only the store handle, never copy-assigns a Particle.
  Particle &dereference() const {
    auto const row = static_cast<int>(m_row);
    if (not m_view) {
      m_view.emplace();
      m_view->attach_to_store(*m_store, row);
    } else if (m_view->store() != m_store or m_view->store_row() != row) {
      m_view->attach_to_store(*m_store, row);
    }
    return *m_view;
  }
};

/**
 * @brief Range of @ref Particle views over a @ref Cell's store-row range.
 *
 * Yields the cell's live particles; pending-removed rows are skipped and not
 * counted in @c size().
 */
class RowParticleRange : public boost::iterator_range<RowParticleIterator> {
  using base_type = boost::iterator_range<RowParticleIterator>;

  static std::size_t count_live(std::size_t offset, std::size_t count,
                                ParticleStore const &store) {
    if (not store.has_pending_removals()) {
      return count;
    }
    std::size_t live = 0u;
    for (std::size_t raw = offset; raw < offset + count; ++raw) {
      if (not store.is_pending_removal(static_cast<int>(raw))) {
        ++live;
      }
    }
    return live;
  }

public:
  RowParticleRange(std::size_t offset, std::size_t count, ParticleStore &store)
      : base_type(count == 0u
                      ? RowParticleIterator(offset + count)
                      : RowParticleIterator(offset, offset + count, store),
                  RowParticleIterator(offset + count)),
        m_size(count == 0u ? 0u : count_live(offset, count, store)) {}

  /** @brief Construct from a @ref CellRowSpan. */
  RowParticleRange(CellRowSpan const &rows, ParticleStore &store)
      : RowParticleRange(rows.offset(), rows.count(), store) {}

  base_type::size_type size() const { return m_size; }

private:
  std::size_t m_size;
};
