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

#include <config/config.hpp>

#include "Particle.hpp"
#include "particle_store/VectorReference.hpp"
#include "rotation.hpp"

#include <cstdint>

// The translation steps take per-row VectorReference objects resolved once
// per particle by the caller.

/** Propagate the velocities and positions. Integration steps before force
 *  calculation of the Velocity Verlet integrator: <br> \f[ v(t+0.5 \Delta t) =
 *  v(t) + 0.5 \Delta t f(t)/m \f] <br> \f[ p(t+\Delta t) = p(t) + \Delta t
 *  v(t+0.5 \Delta t) \f]
 */
inline void
velocity_verlet_propagator_1(VectorReference vel, VectorReference pos,
                             VectorReference const force, double const mass,
                             std::uint8_t const fixed, double time_step) {
  for (unsigned int j = 0; j < 3; j++) {
    if (not detail::get_nth_bit(fixed, j)) {
      /* Propagate velocities: v(t+0.5*dt) = v(t) + 0.5 * dt * a(t) */
      vel[j] += 0.5 * time_step * force[j] / mass;

      /* Propagate positions (only NVT): p(t + dt)   = p(t) + dt *
       * v(t+0.5*dt) */
      pos[j] += time_step * vel[j];
    }
  }
}

/** Final integration step of the Velocity Verlet integrator
 *  \f[ v(t+\Delta t) = v(t+0.5 \Delta t) + 0.5 \Delta t f(t+\Delta t)/m \f]
 */
inline void velocity_verlet_propagator_2(VectorReference vel,
                                         VectorReference const force,
                                         double const mass,
                                         std::uint8_t const fixed,
                                         double time_step) {
  for (unsigned int j = 0; j < 3; j++) {
    if (not detail::get_nth_bit(fixed, j)) {
      /* Propagate velocity: v(t+dt) = v(t+0.5*dt) + 0.5*dt * a(t+dt) */
      vel[j] += 0.5 * time_step * force[j] / mass;
    }
  }
}

#ifdef ESPRESSO_ROTATION
// The rotation steps take hoisted column views and a store row.
template <class QuatView, class OmegaView, class RinertiaView, class TorqueView,
          class RotationView>
inline void velocity_verlet_rotator_1(QuatView const &quat_view,
                                      OmegaView const &omega_view,
                                      RinertiaView const &rinertia_view,
                                      TorqueView const &torque_view,
                                      RotationView const &rotation_view,
                                      int const row, double time_step) {
  velocity_verlet_rotator_1_kernel(quat_view, omega_view, rinertia_view,
                                   torque_view, rotation_view, row, time_step);
}

template <class QuatView, class OmegaView, class RinertiaView, class TorqueView,
          class RotationView>
inline void velocity_verlet_rotator_2(QuatView const &quat_view,
                                      OmegaView const &omega_view,
                                      RinertiaView const &rinertia_view,
                                      TorqueView const &torque_view,
                                      RotationView const &rotation_view,
                                      int const row, double time_step) {
  velocity_verlet_rotator_2_kernel(quat_view, omega_view, rinertia_view,
                                   torque_view, rotation_view, row, time_step);
}
#endif // ESPRESSO_ROTATION
