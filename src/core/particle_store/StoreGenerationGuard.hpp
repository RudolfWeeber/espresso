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

#include <cstdint>

/**
 * @brief Debug guard for caches of @ref ParticleStore row indices.
 *
 * Caches that keep row indices across steps (e.g. the Verlet list) record
 * @ref ParticleStore::generation() and check it before resolving rows:
 * a rebuild renumbers rows and bumps the generation. No-op with @c NDEBUG.
 */
namespace ParticleStoreGuard {

/** @brief Assert that @p recorded_generation matches @p store. */
inline void assert_generation(ParticleStore const &store,
                              std::uint64_t const recorded_generation) {
  assert(recorded_generation == store.generation() and
         "stale store-row cache: recorded generation does not match the "
         "current ParticleStore generation (a rebuild renumbered the rows "
         "without invalidating this cache)");
  static_cast<void>(store);
  static_cast<void>(recorded_generation);
}

/** @brief Assert that the recorded generation and store address match. */
inline void assert_generation(ParticleStore const &store,
                              std::uint64_t const recorded_generation,
                              void const *const recorded_store) {
  assert(recorded_store == &store and
         "stale store-row cache: recorded store identity does not match the "
         "current ParticleStore (a different store object is in use)");
  assert_generation(store, recorded_generation);
  static_cast<void>(recorded_store);
}

} // namespace ParticleStoreGuard
