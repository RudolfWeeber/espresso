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

#ifndef FETCH_PARTICLES_HPP
#define FETCH_PARTICLES_HPP

#include "PidObservable.hpp"
#include "cell_system/CellStructure.hpp"
#include "system/System.hpp"

#include <algorithm>
#include <functional>
#include <iterator>
#include <set>
#include <vector>

/** Result of @c fetch_particles: particle views and a reference range
 *  into them. Must outlive the use of @c refs. */
struct FetchedParticles {
  FetchedParticles() = default;
  // A copy of refs would point into the source's owned views.
  FetchedParticles(FetchedParticles const &) = delete;
  FetchedParticles &operator=(FetchedParticles const &) = delete;
  FetchedParticles(FetchedParticles &&) = default;
  FetchedParticles &operator=(FetchedParticles &&) = default;

  std::vector<Particle> owned;
  Observables::ParticleReferenceRange refs;
};

/** Fetch a group of particles.
 *
 *  @param ids particle identifiers
 *  @return owned particle views (with positions in the current box) plus a
 *          reference range into them.
 */
inline FetchedParticles fetch_particles(std::vector<int> const &ids) {
  auto const &system = System::get_system();
  auto &cell_structure = *system.cell_structure;
  FetchedParticles result;
  // Reserve so `owned` never reallocates while we take references into it.
  result.owned.reserve(ids.size());
  // Each local, non-ghost particle is included once.
  for (auto const id : std::set<int>{ids.begin(), ids.end()}) {
    auto const p = cell_structure.get_local_particle(id);
    if (p and not p->is_ghost()) {
      result.owned.emplace_back(*p);
    }
  }
  for (auto const &p : result.owned) {
    result.refs.emplace_back(std::cref(p));
  }
  return result;
}
#endif
