#
# Copyright (C) 2026 The ESPResSo project
#
# This file is part of ESPResSo.
#
# ESPResSo is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# ESPResSo is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program.  If not, see <http://www.gnu.org/licenses/>.
#

import unittest as ut
import unittest_decorators as utx
import numpy as np
import espressomd
import espressomd.interactions


class PartialCommit(ut.TestCase):
    """
    Between two Verlet rebuilds, the force calculation refreshes the
    velocities in its particle storage only when a velocity-dependent
    interaction is active.
    Every call to ``integrator.run()`` starts with a full refresh, so
    results with and without Verlet list reuse must agree.
    """
    system = espressomd.System(box_l=3 * [6.])
    system.time_step = 0.01
    system.cell_system.skin = 1.

    def setUp(self):
        rng = np.random.default_rng(42)
        grid = np.mgrid[0:6, 0:6, 0:6].reshape(3, -1).T
        pos = grid + 0.5 + 0.1 * (rng.random(grid.shape) - 0.5)
        self.system.part.add(pos=pos, v=rng.random(grid.shape) - 0.5)

    def tearDown(self):
        self.system.part.clear()
        self.system.thermostat.turn_off()
        self.system.bonded_inter.clear()
        if espressomd.has_features("DPD"):
            self.system.non_bonded_inter[0, 0].dpd.deactivate()

    def check_trajectory(self):
        """
        Compare 10 steps in one call to ``integrator.run()`` (one Verlet
        list for all steps) with 10 calls of one step each (full refresh
        of the particle storage before every step).
        """
        system = self.system
        partcls = system.part.all()
        system.integrator.run(0, recalc_forces=True)
        pos, vel = np.copy(partcls.pos), np.copy(partcls.v)
        system.integrator.run(10)
        # no particle moved by more than half the skin: no Verlet rebuild
        displacement = np.linalg.norm(partcls.pos - pos, axis=1)
        self.assertLess(np.max(displacement), 0.5 * system.cell_system.skin)
        ref = [np.copy(partcls.pos), np.copy(partcls.v), np.copy(partcls.f)]
        partcls.pos = pos
        partcls.v = vel
        system.integrator.run(0, recalc_forces=True)
        for _ in range(10):
            system.integrator.run(1)
        for value, value_ref in zip([partcls.pos, partcls.v, partcls.f], ref):
            np.testing.assert_allclose(value, value_ref, rtol=0., atol=1e-10)

    @utx.skipIfMissingFeatures("DPD")
    def test_dpd(self):
        self.system.thermostat.set_dpd(kT=0., seed=42)
        self.system.non_bonded_inter[0, 0].dpd.set_params(
            weight_function=0, gamma=5., r_cut=1.2,
            trans_weight_function=0, trans_gamma=5., trans_r_cut=1.2)
        self.check_trajectory()

    def test_thermalized_bond(self):
        self.system.thermostat.set_thermalized_bond(seed=42)
        bond = espressomd.interactions.ThermalizedBond(
            temp_com=0., gamma_com=5., temp_distance=0., gamma_distance=5.,
            r_cut=2.)
        self.system.bonded_inter.add(bond)
        for pid in range(0, len(self.system.part), 2):
            self.system.part.by_id(pid).add_bond((bond, pid + 1))
        self.check_trajectory()


if __name__ == "__main__":
    ut.main()
