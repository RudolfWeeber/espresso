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

#pragma once

#include "Particle.hpp"
#include "cell_system/Cell.hpp"

#include <cassert>
#include <cstddef>
#include <utility>

/**
 * @brief Primitives for mutating the particle storage of cells.
 *
 * Every insertion, removal, or move of a particle in cell storage (including
 * ghost cells) must go through these functions. They only stage or mark rows
 * and mark the cell's store dirty; the next store rebuild materializes the
 * changes. The cell must be bound to its store (@ref Cell::set_store).
 */
namespace CellParticleStorage {

/**
 * @brief Stage a source-store row for insertion into a cell.
 *
 * The next store rebuild copies the row into the cell. The source row must
 * remain valid until then.
 */
inline void insert_staged_row(Cell &cell, ParticleStore &source_store,
                              int const source_row) {
  cell.staged().push_back(StagedParticle{&source_store, source_row});
  cell.store().mark_dirty();
}

/**
 * @brief Drop the committed row at raw range position @p index from a cell.
 *
 * The row is marked pending-removed, which hides it from iteration and id
 * lookup immediately. The next rebuild drops it. Since nothing is shuffled,
 * @p index stays valid for the other rows of the cell.
 */
inline void drop_row(Cell &cell, std::size_t index) {
  assert(index < cell.count());
  cell.store().mark_pending_removal(static_cast<int>(cell.offset() + index));
  cell.store().mark_dirty();
}

/** @brief Remove all committed rows and staged particles from a cell. */
inline void clear_particles(Cell &cell) {
  cell.set_range(0u, 0u);
  cell.staged().clear();
  cell.store().mark_dirty();
}

/**
 * @brief Resize a ghost cell to exactly @p count particles.
 *
 * Stages @p count default rows, which the next rebuild places in the store's
 * ghost suffix.
 */
inline void resize_ghost_storage(Cell &cell, std::size_t count) {
  cell.set_range(0u, 0u);
  auto &staged = cell.staged();
  staged.clear();
  staged.resize(count); // default StagedParticle: source_store == nullptr
  cell.store().mark_dirty();
}

} // namespace CellParticleStorage
