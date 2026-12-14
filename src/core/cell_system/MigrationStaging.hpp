/*
 * Copyright (C) 2026 The ESPResSo project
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
 * @brief Handle a @ref ParticleDecomposition::resort uses to stage
 * migrating particles in the staging store of @ref CellStructure.
 *
 * Outgoing particles are copied into staging rows and packed per direction;
 * received particles are unpacked into reserved staging rows and staged into
 * their cells. The next store rebuild commits them.
 */

#include <functional>

class ParticleStore;

struct MigrationStaging {
  /** The staging store. Its address is stable when it grows. */
  ParticleStore *store = nullptr;
  /** Copy a live store row into a new staging row; returns the staging row. */
  std::function<int(int live_row)> stage_row;
  /** Reserve @p count fresh staging rows; returns the first reserved index. */
  std::function<int(int count)> reserve_rows;
  /** Commit the staged rows into the live store. */
  std::function<void()> commit;

  explicit operator bool() const { return store != nullptr; }
};
