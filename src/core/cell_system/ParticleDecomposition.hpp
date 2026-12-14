/*
 * Copyright (C) 2020-2026 The ESPResSo project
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

#include "cell_system/Cell.hpp"
#include "cell_system/CellRows.hpp"
#include "cell_system/MigrationStaging.hpp"

#include "BoxGeometry.hpp"
#include "ghosts/HaloPlan.hpp"

#include <utils/Vector.hpp>

#include <optional>
#include <span>
#include <vector>

/**
 * @brief A distributed particle decomposition.
 *
 * An implementation of this class organizes particles into cells.
 * Its cells hold row ranges of the particle store. It provides a way of
 * restoring the order when it is disturbed, and provides a description of the
 * neighborhood relations between the cells, by which pair interactions with
 * particles near-by can be calculated. Related to this it provides descriptions
 * of the ghost communications by which particles can be synchronized that
 * are not owned locally, but interact with local particles.
 */
class ParticleDecomposition {
public:
  /**
   * @brief Resort particles.
   *
   * After calling this function, every particle is staged into its home
   * cell. Particles that leave their cell are copied into staging rows and
   * their old rows are marked pending-removed; the next store rebuild
   * commits the changes.
   *
   * This is a collective call.
   *
   * @param[in] global_flag Expect particles to be displaced by more than a
   * local box size.
   * @param[in] staging Staging store for the moved particles.
   */
  virtual void resort(bool global_flag, MigrationStaging const &staging) = 0;

  /**
   * @brief Topology-agnostic halo-exchange plan.
   *
   * Returns a @ref GhostComm::HaloPlan describing the ghost communication for
   * this decomposition. All decompositions implement this.
   */
  virtual GhostComm::HaloPlan const *halo_plan() const = 0;

  /**
   * @brief Get pointer to local cells.
   *
   * Local cells are cells that contain particles
   * that are owned by this node.
   *
   * @return List of local cells.
   */
  virtual std::span<Cell *const> local_cells() const = 0;

  /**
   * @brief Get pointer to local cells.
   *
   * Ghost cells are cells that contain particles
   * that are owned by different nodes but interact
   * with particles on this node.
   *
   * @return List of ghost cells.
   */
  virtual std::span<Cell *const> ghost_cells() const = 0;

  /**
   * @brief Determine which cell a particle id belongs to.
   *
   * @param p Particle to find cell for.
   * @return Pointer to cell or nullptr if not local.
   */
  virtual Cell *particle_to_cell(Particle const &p) = 0;
  virtual Cell const *particle_to_cell(Particle const &p) const = 0;

  /**
   * @brief Maximum supported cutoff.
   */
  virtual Utils::Vector3d max_cutoff() const = 0;

  /**
   * @brief Range in which calculations are performed.
   */
  virtual Utils::Vector3d max_range() const = 0;

  /**
   * @brief Return the box geometry needed for distance calculation
   *        if minimum image convention should be used needed for
   *        distance calculation.
   */
  virtual std::optional<BoxGeometry> minimum_image_distance() const = 0;

  virtual BoxGeometry const &box() const = 0;

  virtual ~ParticleDecomposition() = default;
};
