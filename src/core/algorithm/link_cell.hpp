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
#include "particle_store/ParticleStore.hpp"

#include <cassert>
#include <cstddef>

namespace Algorithm {

/**
 * @brief Iterates over all pairs within the cells and with
 *        their red neighbors.
 *
 * For each particle of a cell, the pairs with the later particles of the
 * same cell come first, then the pairs with the particles of the red
 * neighbors, in neighbor order. Walks the raw row range of each cell,
 * so the store must have no pending removals.
 *
 * @param store Store the cell rows index into.
 * @param cells Range of cell pointers.
 * @param df Distance function, callable with (Particle, Particle).
 * @param kernel Pair kernel, callable with (Particle, Particle, distance).
 */
template <class CellRange, class DistanceFunction, class Kernel>
void link_cell(ParticleStore &store, CellRange const &cells,
               DistanceFunction const &df, Kernel &kernel) {
  assert(not store.has_pending_removals());
  // Rebind three views instead of creating one per pair.
  Particle p1, p_self, p_nb;
  for (auto *cell : cells) {
    auto const offset = cell->offset();
    auto const n = cell->count();
    for (std::size_t i = 0u; i < n; ++i) {
      p1.attach_to_store(store, static_cast<int>(offset + i));
      for (std::size_t j = i + 1u; j < n; ++j) {
        p_self.attach_to_store(store, static_cast<int>(offset + j));
        kernel(p1, p_self, df(p1, p_self));
      }
      for (auto *neighbor : cell->neighbors().red()) {
        auto const nb_offset = neighbor->offset();
        auto const nb_n = neighbor->count();
        for (std::size_t k = 0u; k < nb_n; ++k) {
          p_nb.attach_to_store(store, static_cast<int>(nb_offset + k));
          kernel(p1, p_nb, df(p1, p_nb));
        }
      }
    }
  }
}

} // namespace Algorithm
