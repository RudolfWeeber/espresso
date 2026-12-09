/*
 * Copyright (C) 2025-2026 The ESPResSo project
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

// Sole instantiation site of the update_cabana_state AoSoA-commit /
// Verlet-list-build template for VerletCriterion<>. forces.cpp, energy.cpp and
// pressure.cpp used to each instantiate this giant (identical each time); they
// now call the non-template wrapper below so the build-lambda instantiations
// exist ONLY here.

#include "short_range_verlet.hpp"

#include <config/config.hpp>

#include "bonded_interactions/bonded_interaction_data.hpp"
#include "cell_system/CellStructure.hpp"
#include "electrostatics/coulomb.hpp"
#include "forces_init_inline.hpp"
#include "integrators/Propagation.hpp"
#include "magnetostatics/dipoles.hpp"
#include "nonbonded_interactions/VerletCriterion.hpp"
#include "system/System.hpp"
#include "thermostat.hpp"

#include "short_range_cabana.hpp"

#include <optional>

bool update_verlet_state(System::System const &system,
                         double const collision_cut,
                         bool const init_local_forces) {
  auto &cell_structure = *system.cell_structure;
  std::optional<LocalForceInit> force_init;
  if (init_local_forces) {
    force_init.emplace(system);
  }
  auto const *const force_init_ptr = force_init ? &*force_init : nullptr;
  auto const skin = cell_structure.get_verlet_skin();
  auto const coulomb_cut = system.coulomb.cutoff();
  auto const dipolar_cut = system.dipoles.cutoff();
  auto const pair_cutoff = system.get_interaction_range();
  auto const integ_switch = system.propagation->integ_switch;
  // Between two Verlet rebuilds, the AoSoA velocities are only read by DPD,
  // thermalized bonds and OIF local forces (four-body bonds).
  auto const commit_velocity =
      system.bonded_ias->get_n_thermalized_bonds() != 0 or
      cell_structure.get_local_dihedral_bond_numbers() != 0 or
      (system.thermostat->thermo_switch & THERMO_DPD) != 0;
  // When no electrostatics/dipolar/collision cutoff is active, build the
  // criterion variant that compiles those dead per-candidate branches out of
  // the build loop; otherwise the full one. pair_cutoff is the interaction
  // range, which is also the criterion's maximum cutoff. Both
  // update_cabana_state instantiations live in this single TU. The criterion
  // is handed over as a factory so its O(n_types^2) cutoff table is only
  // built when the Verlet list is actually rebuilt.
  bool const short_range_only = coulomb_cut == inactive_cutoff and
                                dipolar_cut == inactive_cutoff and
                                collision_cut == inactive_cutoff;
  if (short_range_only) {
    auto const make_criterion = [&] {
      return VerletCriterion<GetNonbondedCutoff, true>{
          system, skin, pair_cutoff, coulomb_cut, dipolar_cut, collision_cut};
    };
    return update_cabana_state(cell_structure, make_criterion, pair_cutoff,
                               integ_switch, commit_velocity,
                               force_init_ptr);
  } else {
    auto const make_criterion = [&] {
      return VerletCriterion<GetNonbondedCutoff, false>{
          system, skin, pair_cutoff, coulomb_cut, dipolar_cut, collision_cut};
    };
    return update_cabana_state(cell_structure, make_criterion, pair_cutoff,
                               integ_switch, commit_velocity,
                               force_init_ptr);
  }
}
