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

/**
 * @file
 * @brief Per-field particle migration pack.
 *
 * Serializes @ref ParticleStore rows into a flat byte buffer and back,
 * field by field, for cross-rank particle migration.
 *
 * Wire layout (native-endian POD @c memcpy):
 *
 *   [ header : row count (u64), peeked by the receiver to reserve rows ]
 *   [ per row, the fixed-width legs POSITION, MOMENTUM, PROPRTS, FORCE ]
 *   [ ragged BONDS leg      : per row, run length (u64) then the ints ]
 *   [ ragged EXCLUSIONS leg : per row, run length (u64) then the ints ]
 *
 * The field set matches @ref ParticleStore::copy_row, minus the RATTLE
 * correction (per-iteration scratch).
 */

#include "particle_store/ParticleStore.hpp"

#include <cstddef>
#include <span>
#include <vector>

namespace MigrationPack {

/**
 * @brief Exact byte size @ref pack_rows will produce for @p rows of @p store.
 */
std::size_t packed_size(ParticleStore const &store, std::span<int const> rows);

/**
 * @brief Pack @p rows of @p store into @p buffer, resized to
 * @ref packed_size.
 */
void pack_rows(ParticleStore const &store, std::span<int const> rows,
               std::vector<char> &buffer);

/**
 * @brief Number of rows in a buffer produced by @ref pack_rows.
 * An empty buffer holds no rows.
 */
std::size_t row_count(std::span<char const> buffer);

/**
 * @brief Unpack a buffer produced by @ref pack_rows into consecutive rows
 * starting at @p first_row. The rows must already exist.
 * @return Number of rows unpacked.
 * @throws std::out_of_range if the rows do not fit into @p store.
 */
std::size_t unpack_rows(ParticleStore &store, int first_row,
                        std::vector<char> const &buffer);

} // namespace MigrationPack
