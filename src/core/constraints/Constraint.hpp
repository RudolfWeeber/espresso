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

#include "Observable_stat.hpp"
#include "Particle.hpp"

#include <utils/Vector.hpp>

class BoxGeometry;
class CellStructure;
struct Particle;
struct ParticleForce;

namespace Constraints {
class Constraint {
public:
  /**
   * @brief Add constraint energy for particle to the energy observable.
   *
   * @param[in] p The particle to add the energy for.
   * @param[in] folded_pos Folded position of the particle.
   * @param[in] time The time at which the energy should be calculated.
   * @param[out] energy Energy observable to add this constraint's energy to.
   */
  virtual void add_energy(const Particle &p, const Utils::Vector3d &folded_pos,
                          double time, Observable_stat &energy) const = 0;

  /**
   * @brief Add the force of the constraint to all local particles.
   *
   * Implementations may run the particle loop in parallel threads.
   *
   * @param[in] cell_structure Cell structure holding the local particles.
   * @param[in] box_geo Box geometry, to fold the particle positions.
   * @param[in] time The time at which the force should be calculated.
   */
  virtual void add_forces(CellStructure const &cell_structure,
                          BoxGeometry const &box_geo, double time) = 0;

  /**
   * @brief Check if constraints if compatible with box size.
   */
  virtual bool fits_in_box(Utils::Vector3d const &box) const = 0;

  /**
   * @brief Reload rank-local data after the local box or the box geometry
   * changed (node grid or periodicity change). Called on all ranks and
   * may be collective.
   */
  virtual void on_local_geometry_change() {}

  /**
   * @brief Prepare for a force calculation at integration start.
   * Called on all ranks and may be collective.
   * @throw std::runtime_error on all ranks if the constraint is unusable.
   */
  virtual void on_integration_start() {}

  virtual ~Constraint() = default;
};

/**
 * @brief Constraint that acts on each particle like an external field.
 *
 * The force on a particle depends on that particle only, and the
 * constraint records no reaction force. The particle loop runs in
 * parallel threads.
 */
class FieldConstraint : public Constraint {
public:
  /**
   * @brief Calculate the force of the constraint on a particle.
   *
   * Called concurrently from several threads.
   *
   * @param[in] p The particle to calculate the force for.
   * @param[in] folded_pos Folded position of the particle.
   * @param[in] time The time at which the force should be calculated.
   * @return The force on the particle.
   */
  virtual ParticleForce force(Particle const &p,
                              Utils::Vector3d const &folded_pos,
                              double time) const = 0;

  void add_forces(CellStructure const &cell_structure,
                  BoxGeometry const &box_geo, double time) override;
};
} // namespace Constraints
