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

  // First row at or after `raw` that is not pending-removed, or the range end.
  std::size_t skip_removed(std::size_t raw) const {
    auto const end = m_offset + m_count;
    while (raw < end and m_store != nullptr and
           m_store->is_pending_removal(static_cast<int>(raw))) {
      ++raw;
    }
    return raw;
  }

public:
  /** @brief Forward iterator over the rows not pending removal. */
  class const_iterator {
    std::size_t m_raw;
    CellRowSpan const *m_span;

  public:
    using value_type = int;
    using reference = int;
    using pointer = void;
    using difference_type = std::ptrdiff_t;
    using iterator_category = std::forward_iterator_tag;

    const_iterator() : m_raw(0u), m_span(nullptr) {}
    const_iterator(std::size_t raw, CellRowSpan const *span)
        : m_raw(raw), m_span(span) {}

    int operator*() const { return static_cast<int>(m_raw); }
    const_iterator &operator++() {
      m_raw = m_span->skip_removed(m_raw + 1u);
      return *this;
    }
    const_iterator operator++(int) {
      auto const copy = *this;
      ++(*this);
      return copy;
    }
    bool operator==(const_iterator const &rhs) const {
      return m_raw == rhs.m_raw;
    }
    bool operator!=(const_iterator const &rhs) const {
      return not(*this == rhs);
    }
  };

  CellRowSpan(std::size_t offset, std::size_t count, ParticleStore const *store)
      : m_offset(offset), m_count(count), m_store(store) {}

  /** @brief Raw range start. */
  std::size_t offset() const { return m_offset; }
  /** @brief Raw row count, including pending-removed rows. */
  std::size_t count() const { return m_count; }

  const_iterator begin() const { return {skip_removed(m_offset), this}; }
  const_iterator end() const { return {m_offset + m_count, this}; }

  /** @brief Number of rows not pending removal. */
  std::size_t size() const {
    if (m_store == nullptr) {
      return m_count;
    }
    std::size_t live = 0u;
    for (std::size_t raw = m_offset; raw < m_offset + m_count; ++raw) {
      if (not m_store->is_pending_removal(static_cast<int>(raw))) {
        ++live;
      }
    }
    return live;
  }

  bool empty() const { return begin() == end(); }
};
