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

"""
Check the force and torque back-transfer from relative virtual sites to
their reference particles. The test is registered with several thread
counts and MPI ranks. The force on the sites is integer-valued, so the
expected force on a reference particle is exact in any summation order.
"""

import unittest as ut
import unittest_decorators as utx
import espressomd
import espressomd.propagation
import numpy as np


@utx.skipIfMissingFeatures(
    ["VIRTUAL_SITES_RELATIVE", "ROTATION", "EXTERNAL_FORCES"])
class VirtualSitesBackTransfer(ut.TestCase):
    Propagation = espressomd.propagation.Propagation
    system = espressomd.System(box_l=[12.0, 12.0, 12.0])
    system.time_step = 0.01
    system.cell_system.skin = 0.1
    system.min_global_cut = 1.0

    def setUp(self):
        self.rng = np.random.default_rng(seed=42)

    def tearDown(self):
        self.system.part.clear()
        self.system.min_global_cut = 1.0

    def random_quaternion(self):
        q = self.rng.normal(size=4)
        return q / np.linalg.norm(q)

    def add_rigid_body(self, centre_id, pos, n_sites, radius):
        """
        Add a reference particle with ``n_sites`` virtual sites at random
        positions within ``radius`` of it. Return the reference particle
        and the site handles.
        """
        system = self.system
        centre = system.part.add(
            id=centre_id, pos=pos, rotation=3 * [True],
            quat=self.random_quaternion(),
            ext_force=self.rng.integers(-50, 51, size=3).astype(float))
        sites = []
        for i in range(n_sites):
            direction = self.rng.normal(size=3)
            direction /= np.linalg.norm(direction)
            offset = self.rng.uniform(0.1, radius) * direction
            site = system.part.add(
                id=centre_id + 1 + i, pos=pos + offset,
                ext_force=self.rng.integers(-50, 51, size=3).astype(float),
                ext_torque=self.rng.integers(-50, 51, size=3).astype(float))
            site.vs_auto_relate_to(centre)
            sites.append(site)
        return centre, sites

    def check_back_transfer(self, bodies, repeat=1):
        for _ in range(repeat):
            self.check_forces_and_torques(bodies)

    def check_forces_and_torques(self, bodies):
        system = self.system
        system.integrator.run(0, recalc_forces=True)
        for centre, sites in bodies:
            force_ref = np.copy(centre.ext_force)
            torque_ref = np.zeros(3)
            for site in sites:
                force_ref = force_ref + np.copy(site.ext_force)
                lever = system.distance_vec(centre, site)
                torque_ref = torque_ref + \
                    np.cross(lever, np.copy(site.ext_force))
                torque_ref = torque_ref + np.copy(site.ext_torque)
            np.testing.assert_array_equal(np.copy(centre.f), force_ref)
            np.testing.assert_allclose(
                np.copy(centre.torque_lab), torque_ref, rtol=1e-12,
                atol=1e-10)
            # the sites keep their own force
            for site in sites:
                np.testing.assert_array_equal(
                    np.copy(site.f), np.copy(site.ext_force))

    def test_small_bodies(self):
        """Many rigid bodies with three sites, like a coarse-grained ion."""
        box_l = np.copy(self.system.box_l)
        bodies = [
            self.add_rigid_body(4 * i, self.rng.uniform(0., 1., 3) * box_l,
                                3, 0.5)
            for i in range(400)]
        self.check_back_transfer(bodies)

    def test_domain_boundaries(self):
        """
        Rigid bodies whose sites lie on both sides of the periodic boundary
        and of the domain boundaries of up to 4 MPI ranks.
        """
        box_l = np.copy(self.system.box_l)
        bodies = []
        for i, frac in enumerate([0.0, 0.25, 0.5, 0.75]):
            for j in range(20):
                pos = self.rng.uniform(0., 1., 3) * box_l
                pos[j % 3] = frac * box_l[j % 3] + self.rng.uniform(-0.2, 0.2)
                bodies.append(self.add_rigid_body(
                    100 * (20 * i + j), pos, 5, 0.9))
        self.check_back_transfer(bodies)

    def test_independent_rotation(self):
        """
        Sites with their own rotation pass on their torque as well.
        """
        box_l = np.copy(self.system.box_l)
        bodies = [
            self.add_rigid_body(4 * i, self.rng.uniform(0., 1., 3) * box_l,
                                3, 0.5)
            for i in range(100)]
        for _, sites in bodies:
            sites[0].propagation = (self.Propagation.TRANS_VS_RELATIVE |
                                    self.Propagation.ROT_VS_INDEPENDENT)
        self.check_back_transfer(bodies)

    def test_large_body_sparse_ids(self):
        """
        One reference particle with many sites in many cells, so that
        several threads add to it, plus large and sparse particle ids.
        """
        self.system.min_global_cut = 2.9
        box_l = np.copy(self.system.box_l)
        bodies = [self.add_rigid_body(100000, 0.5 * box_l, 3000, 2.8)]
        bodies.append(self.add_rigid_body(250000, 0.1 * box_l, 3, 0.5))
        self.check_back_transfer(bodies, repeat=10)


if __name__ == "__main__":
    ut.main()
