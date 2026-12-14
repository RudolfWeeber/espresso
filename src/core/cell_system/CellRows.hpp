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

#include "particle_store/ParticleStore.hpp"

#include <cstddef>
#include <iterator>

/**
 * @brief Number of rows in @c [offset, offset + count) that are not marked
 * pending-removed on @p store. A null store has no pending removals.
 */
inline std::size_t count_live_rows(std::size_t offset, std::size_t count,
                                   ParticleStore const *store) {
  if (store == nullptr or not store->has_pending_removals()) {
    return count;
  }
  std::size_t live = 0u;
  for (std::size_t raw = offset; raw < offset + count; ++raw) {
    if (not store->is_pending_removal(static_cast<int>(raw))) {
      ++live;
    }
  }
  return live;
}

/**
 * @brief Forward iterator over the store rows of a range that are not
 * marked pending-removed.
 *
 * The iterator holds the range end and the store, so it does not refer to
 * the range object it came from.
 */
class LiveRowIterator {
  std::size_t m_row;
  std::size_t m_end;
  ParticleStore const *m_store;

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
  using value_type = int;
  using reference = int;
  using pointer = void;
  using difference_type = std::ptrdiff_t;
  using iterator_category = std::forward_iterator_tag;

  LiveRowIterator() : m_row(0u), m_end(0u), m_store(nullptr) {}
  /** @brief Iterator at the first live row in @c [row, end). */
  LiveRowIterator(std::size_t row, std::size_t end, ParticleStore const *store)
      : m_row(row), m_end(end), m_store(store) {
    m_row = skip_removed(m_row);
  }

  int operator*() const { return static_cast<int>(m_row); }
  LiveRowIterator &operator++() {
    m_row = skip_removed(m_row + 1u);
    return *this;
  }
  LiveRowIterator operator++(int) {
    auto const copy = *this;
    ++(*this);
    return copy;
  }
  bool operator==(LiveRowIterator const &rhs) const {
    return m_row == rhs.m_row;
  }
  bool operator!=(LiveRowIterator const &rhs) const {
    return not(*this == rhs);
  }
};

/**
 * @brief View over the contiguous store-row range of a @ref Cell.
 *
 * Rows dropped between store rebuilds are marked pending-removed on the
 * store. @ref begin, @ref end, @ref size and @ref empty skip them;
 * @ref offset and @ref count give the raw range.
 */
class CellRowSpan {
  std::size_t m_offset;
  std::size_t m_count;
  ParticleStore const *m_store;

public:
  using const_iterator = LiveRowIterator;

  CellRowSpan(std::size_t offset, std::size_t count, ParticleStore const *store)
      : m_offset(offset), m_count(count), m_store(store) {}

  /** @brief Raw range start. */
  std::size_t offset() const { return m_offset; }
  /** @brief Raw row count, including pending-removed rows. */
  std::size_t count() const { return m_count; }

  const_iterator begin() const {
    return {m_offset, m_offset + m_count, m_store};
  }
  const_iterator end() const {
    return {m_offset + m_count, m_offset + m_count, m_store};
  }

  /** @brief Number of rows not pending removal. */
  std::size_t size() const {
    return count_live_rows(m_offset, m_count, m_store);
  }

  bool empty() const { return begin() == end(); }
};
