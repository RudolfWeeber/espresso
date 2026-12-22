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
Check that the constraint forces do not depend on the number of threads.

The test runs the same system in child processes with 1, 2, 4 and 8
OpenMP threads. The particle forces and torques must be bitwise identical
to the single-threaded run. The total forces on the constraints are sums
over particles whose order depends on the thread count; they must agree
to rounding.
"""

import os
import pathlib
import subprocess
import sys
import tempfile
import unittest as ut

import numpy as np

import espressomd
import espressomd.constraints
import espressomd.shapes
import unittest_decorators as utx

THREAD_COUNTS = (1, 2, 4, 8)
CELL_SYSTEMS = ("regular", "n_square")


def voxel_mask_shape(box_l, out_path):
    """A random VoxelMask, or None if it is not available."""
    if not espressomd.has_features(["H5MD"]):
        return None
    try:
        import h5py  # h5py has to be imported *after* espressomd (MPI)
    except ImportError:
        return None
    rng = np.random.default_rng(seed=7)
    mask = rng.random((12, 12, 12)) < 0.1
    path = pathlib.Path(out_path).with_suffix(".mask.h5")
    with h5py.File(path, "w") as h5:
        h5.create_dataset("mask", data=mask.astype(np.uint8))
    return espressomd.shapes.VoxelMask(
        file=str(path), dataset="mask", voxel_size=box_l[0] / 12.,
        origin=[0., 0., 0.], halo=2)


def build_and_compute(cell_system, out_path):
    """Set up the system, compute the forces once and save them."""
    system = espressomd.System(box_l=[12., 12., 12.])
    system.time_step = 0.01
    system.cell_system.skin = 0.4
    if cell_system == "n_square":
        system.cell_system.set_n_square(use_verlet_lists=False)
    else:
        system.cell_system.set_regular_decomposition()

    # particles interact with the walls only, not with each other
    system.non_bonded_inter[0, 1].wca.set_params(epsilon=1., sigma=1.)
    system.non_bonded_inter[0, 2].wca.set_params(epsilon=1.5, sigma=0.8)

    box_l = np.copy(system.box_l)
    wall_bottom = espressomd.constraints.ShapeBasedConstraint(
        shape=espressomd.shapes.Wall(normal=[0., 0., 1.], dist=0.),
        particle_type=1)
    wall_top = espressomd.constraints.ShapeBasedConstraint(
        shape=espressomd.shapes.Wall(normal=[0., 0., -1.], dist=-box_l[2]),
        particle_type=1)
    # particles inside this sphere see the force of the mirrored distance
    sphere = espressomd.constraints.ShapeBasedConstraint(
        shape=espressomd.shapes.Sphere(center=box_l / 2., radius=2.5,
                                       direction=1.),
        particle_type=2, penetrable=True)
    shape_constraints = [wall_bottom, wall_top, sphere]
    for constraint in shape_constraints:
        system.constraints.add(constraint)
    system.constraints.add(espressomd.constraints.HomogeneousFlowField(
        u=[0.1, -0.2, 0.3], gamma=2.))
    if espressomd.has_features(["ELECTROSTATICS"]):
        system.constraints.add(espressomd.constraints.LinearElectricPotential(
            E=[0.5, 0.2, -0.1]))
    if espressomd.has_features(["DIPOLES"]):
        system.constraints.add(espressomd.constraints.HomogeneousMagneticField(
            H=[0.3, -0.4, 0.5]))

    # a penetrable voxel mask, the shape of the porous systems
    voxel_mask = voxel_mask_shape(box_l, out_path)
    if voxel_mask is not None:
        system.non_bonded_inter[0, 3].wca.set_params(epsilon=1., sigma=0.3)
        voxel_constraint = espressomd.constraints.ShapeBasedConstraint(
            shape=voxel_mask, particle_type=3, penetrable=True)
        system.constraints.add(voxel_constraint)
        shape_constraints.append(voxel_constraint)

    rng = np.random.default_rng(seed=42)
    n_part = 3000
    pos = rng.uniform(0., 1., size=(n_part, 3)) * box_l
    # keep away from the impenetrable walls, but inside their cutoff
    pos[:, 2] = rng.uniform(0.88, box_l[2] - 0.88, size=n_part)
    # keep away from the sphere surface, where the force diverges
    dist_sphere = np.abs(np.linalg.norm(pos - box_l / 2., axis=1) - 2.5)
    pos = pos[dist_sphere > 0.6]
    if voxel_mask is not None:
        dist_voxel = np.array([abs(voxel_mask.calc_distance(position=x)[0])
                               for x in pos])
        pos = pos[dist_voxel > 0.2]
    n_part = len(pos)
    partcls = system.part.add(pos=pos, type=[0] * n_part,
                              v=rng.uniform(-1., 1., size=(n_part, 3)))
    if espressomd.has_features(["ELECTROSTATICS"]):
        partcls.q = rng.choice([-1., 1.], size=n_part)
    if espressomd.has_features(["DIPOLES"]):
        partcls.dip = rng.uniform(-1., 1., size=(n_part, 3))

    system.integrator.run(0, recalc_forces=True)

    data = {
        "f": np.copy(partcls.f),
        "total_force": np.array([c.total_force() for c in shape_constraints]),
        "total_normal_force": np.array(
            [c.total_normal_force() for c in shape_constraints]),
    }
    if espressomd.has_features(["ROTATION"]):
        data["torque"] = np.copy(partcls.torque_lab)
    np.savez(out_path, **data)


@utx.skipIfMissingFeatures(["WCA"])
class ConstraintThreadInvariance(ut.TestCase):

    def run_child(self, cell_system, n_threads, out_path):
        env = os.environ.copy()
        env["OMP_NUM_THREADS"] = str(n_threads)
        env["OMP_PROC_BIND"] = "false"
        subprocess.run(
            [sys.executable, str(pathlib.Path(__file__).resolve()),
             "--child", cell_system, str(out_path)],
            env=env, check=True, timeout=300)
        with np.load(out_path) as data:
            return dict(data)

    def check_cell_system(self, cell_system):
        with tempfile.TemporaryDirectory() as tmp_dir:
            results = {
                n: self.run_child(cell_system, n,
                                  pathlib.Path(tmp_dir) / f"{n}.npz")
                for n in THREAD_COUNTS}
        ref = results[THREAD_COUNTS[0]]
        # the walls and the sphere must exert a force
        self.assertGreater(np.min(np.linalg.norm(ref["total_force"], axis=1)),
                           1.)
        for n_threads in THREAD_COUNTS[1:]:
            res = results[n_threads]
            with self.subTest(n_threads=n_threads):
                np.testing.assert_array_equal(res["f"], ref["f"])
                if "torque" in ref:
                    np.testing.assert_array_equal(res["torque"], ref["torque"])
                np.testing.assert_allclose(
                    res["total_force"], ref["total_force"],
                    rtol=1e-12, atol=1e-10 * np.max(np.abs(ref["f"])))
                np.testing.assert_allclose(
                    res["total_normal_force"], ref["total_normal_force"],
                    rtol=1e-12)

    def test_regular_decomposition(self):
        self.check_cell_system("regular")

    def test_n_square(self):
        self.check_cell_system("n_square")


if __name__ == "__main__":
    if len(sys.argv) == 4 and sys.argv[1] == "--child":
        assert sys.argv[2] in CELL_SYSTEMS
        build_and_compute(sys.argv[2], sys.argv[3])
    else:
        ut.main()
