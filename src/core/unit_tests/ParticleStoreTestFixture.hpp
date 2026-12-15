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

#include <boost/test/unit_test.hpp>

#include <cstddef>

/**
 * @brief Standalone store that hands out particles for unit tests.
 *
 * A @ref Particle is a view of one store row: all its properties live in the
 * store. @ref make seeds the next row to the new-particle defaults and returns
 * a view of it. The test module must initialize Kokkos, e.g. with
 * @ref KokkosGlobalConfig.
 */
struct ParticleStoreTestFixture {
  ParticleStore store{};
  std::size_t capacity;
  std::size_t next_row = 0u;

  explicit ParticleStoreTestFixture(std::size_t capacity_ = 8u)
      : capacity{capacity_} {
    store.allocate_rows(capacity, 0u);
  }

  /** Seed the next store row to the new-particle defaults and return a view
   *  bound to it. */
  Particle make() {
    BOOST_REQUIRE_LT(next_row, capacity);
    auto const row = static_cast<int>(next_row++);
    store.seed_default_row(row);
    return store.make_view(row);
  }
};
