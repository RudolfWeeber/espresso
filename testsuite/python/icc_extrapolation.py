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

import itertools
import math
import os
import unittest as ut
import unittest_decorators as utx
import espressomd
import espressomd.electrostatics
import espressomd.electrostatic_extensions
import numpy as np

N_SIDE = 8
EPS = 5.


@utx.skipIfMissingFeatures(["ELECTROSTATICS", "P3M", "EXTERNAL_FORCES"])
class TestICCExtrapolation(ut.TestCase):
    """ICC with ``extrapolate`` and a fixed number of ``iterations``: the
    charges follow the converged ones, and a restart with the saved history
    continues as the uninterrupted run (bit-identically with one OpenMP
    thread or one MPI rank)."""
    system = espressomd.System(box_l=[10., 10., 10.])
    system.cell_system.skin = 0.4
    system.time_step = 0.01

    def setUp(self):
        n = N_SIDE**2
        x = np.linspace(0., 10., N_SIDE, endpoint=False)
        gx, gy = np.meshgrid(x, x)
        pos = np.stack([gx, gy, np.zeros_like(gx)], axis=-1).reshape(-1, 3)
        self.sites = self.system.part.add(
            pos=pos, q=np.full(n, 1e-3), fix=[(True, True, True)] * n)
        rng = np.random.default_rng(42)
        self.ions = self.system.part.add(
            pos=np.column_stack([rng.uniform(0., 10., (6, 2)),
                                 rng.uniform(2.5, 3.5, 6)]),
            q=[1., -1.] * 3, v=np.column_stack([rng.normal(0., 1., (6, 2)),
                                                np.zeros(6)]))
        self.icc_params = {"n_icc": n, "first_id": 0,
                           "normals": [[0., 0., 1.]] * n,
                           "areas": np.full(n, 100. / n),
                           "epsilons": np.full(n, EPS), "eps_out": 1.,
                           "check_neutrality": False}
        p3m = espressomd.electrostatics.P3M(
            prefactor=1., accuracy=1e-6, mesh=[24, 24, 24], cao=6,
            r_cut=2.5, alpha=1.5, check_neutrality=False, tune=False)
        self.system.electrostatics.solver = p3m
        self.system.time = 0.

    def tearDown(self):
        self.system.electrostatics.clear()
        self.system.part.clear()

    def atol_restart(self):
        """Bit-identical with one MPI rank or one OpenMP thread; with both,
        the ICC force summation varies in the last bit."""
        n_nodes = self.system.cell_system.get_state()["n_nodes"]
        n_threads = int(os.environ.get("OMP_NUM_THREADS") or 0)
        if n_nodes == 1 or n_threads == 1:
            return 0.
        return 1e-13

    def icc(self, **params):
        icc = espressomd.electrostatic_extensions.ICC(
            **(self.icc_params | params))
        self.system.electrostatics.extension = icc
        return icc

    def state(self):
        return {"time": self.system.time,
                "pos": np.copy(self.system.part.all().pos),
                "v": np.copy(self.system.part.all().v),
                "q": np.copy(self.system.part.all().q)}

    def restore(self, state):
        self.system.time = state["time"]
        self.system.part.all().pos = state["pos"]
        self.system.part.all().v = state["v"]
        self.system.part.all().q = state["q"]

    def test_parameters(self):
        icc = self.icc(extrapolate=True, iterations=2)
        self.assertTrue(icc.extrapolate)
        self.assertEqual(icc.iterations, 2)
        self.assertIsNone(icc.get_charge_history())
        default = espressomd.electrostatic_extensions.ICC(**self.icc_params)
        self.assertFalse(default.extrapolate)
        self.assertEqual(default.iterations, 0)
        with self.assertRaisesRegex(ValueError, "'iterations' must be >= 0"):
            espressomd.electrostatic_extensions.ICC(
                **(self.icc_params | {"iterations": -1}))
        with self.assertRaisesRegex(ValueError, "one entry per ICC particle"):
            icc.set_charge_history({"n_entries": 2, "time_prev": 0.,
                                    "time_now": 0.01, "q_prev": [0.],
                                    "q_now": [0.]})
        n = N_SIDE**2
        old_format = {"n_entries": 2, "time_prev": 0., "time_now": 0.01,
                      "q_prev": np.zeros(n), "q_now": np.ones(n)}
        with self.assertRaisesRegex(ValueError, "'q_start' needs one entry"):
            icc.set_charge_history(old_format | {"q_start": [0.],
                                                 "extrapolated": True})
        # a history saved without 'q_start' is accepted
        icc.set_charge_history(old_format)
        history = icc.get_charge_history()
        self.assertIsNone(history["q_start"])
        self.assertFalse(history["extrapolated"])
        np.testing.assert_array_equal(history["q_now"], np.ones(n))
        icc.set_charge_history(old_format | {"q_start": np.full(n, 2.),
                                             "extrapolated": True})
        history = icc.get_charge_history()
        np.testing.assert_array_equal(history["q_start"], np.full(n, 2.))
        self.assertTrue(history["extrapolated"])
        icc.set_charge_history(None)
        self.assertIsNone(icc.get_charge_history())

    def test_extrapolation_follows_the_converged_charges(self):
        start = self.state()
        self.icc(convergence=1e-10, max_iterations=1000)
        self.system.integrator.run(50)
        q_ref = np.copy(self.sites.q)
        pos_ref = np.copy(self.ions.pos)

        self.system.electrostatics.extension = None
        self.restore(start)
        self.system.time = 0.
        icc = self.icc(extrapolate=True, iterations=1, relaxation=0.7)
        self.system.integrator.run(1)
        # no history yet: the first calls iterate until convergence
        self.assertGreater(icc.last_iterations(), 1)
        self.system.integrator.run(49)
        self.assertEqual(icc.last_iterations(), 1)
        history = icc.get_charge_history()
        self.assertEqual(history["n_entries"], 2)
        self.assertAlmostEqual(history["time_now"], 50 * 0.01, delta=1e-12)
        self.assertAlmostEqual(history["time_prev"], 49 * 0.01, delta=1e-12)
        np.testing.assert_array_equal(history["q_now"], self.sites.q)
        np.testing.assert_allclose(self.ions.pos, pos_ref, atol=1e-6)
        scale = np.max(np.abs(q_ref))
        np.testing.assert_allclose(self.sites.q, q_ref, atol=1e-4 * scale)

    def test_restart_with_the_history_is_bit_identical(self):
        params = {"extrapolate": True, "iterations": 1, "relaxation": 0.7}
        self.icc(**params)
        self.system.integrator.run(20)
        middle = self.state()
        history = self.system.electrostatics.extension.get_charge_history()
        self.assertTrue(history["extrapolated"])
        self.assertEqual(len(history["q_start"]), N_SIDE**2)
        # chunks without a force recalculation at the chunk boundary
        self.system.integrator.run(10)
        self.system.integrator.run(10)
        uninterrupted = self.state()

        for restore_history in (True, False):
            self.system.electrostatics.extension = None
            self.restore(middle)
            icc = self.icc(**params)
            if restore_history:
                icc.set_charge_history(history)
                restored = icc.get_charge_history()
                for key in ("q_prev", "q_now"):
                    np.testing.assert_array_equal(restored[key],
                                                  history[key])
            # repeated calls at the same time (energies, the force
            # recalculation at the start of an integration) do not change
            # the dynamics
            self.system.analysis.energy()
            self.system.integrator.run(10, recalc_forces=True)
            self.system.analysis.energy()
            self.system.integrator.run(10, recalc_forces=True)
            resumed = self.state()
            deviation = np.max(np.abs(resumed["q"] - uninterrupted["q"]))
            if restore_history:
                for key in ("pos", "v", "q"):
                    np.testing.assert_allclose(
                        resumed[key], uninterrupted[key], rtol=0.,
                        atol=self.atol_restart())
            else:
                # the first two steps converge instead of extrapolating
                self.assertGreater(deviation, 100. * self.atol_restart())
                self.assertGreater(deviation, 1e-12)

    def test_calls_outside_of_the_force_calculation_keep_the_forces(self):
        """ICC runs at the start of every integration and in every energy
        calculation; there, it restores the forces it overwrote, so the
        next time step starts from them without a force recalculation."""
        self.icc()
        self.system.non_bonded_inter[0, 0].wca.set_params(
            epsilon=1., sigma=1.)
        try:
            pair = self.system.part.add(pos=[[5., 5., 7.], [5.9, 5., 7.]],
                                        q=[0., 0.])
            self.system.integrator.run(0, recalc_forces=True)
            f_wca = np.copy(pair.f)
            self.assertGreater(f_wca[1, 0], 100.)
            self.system.analysis.energy()
            np.testing.assert_allclose(np.copy(pair.f), f_wca, atol=1e-6)
            self.system.integrator.run(0)
            np.testing.assert_allclose(np.copy(pair.f), f_wca, atol=1e-6)
        finally:
            self.system.non_bonded_inter.reset()

    def test_chunked_run_is_bit_identical(self):
        params = {"extrapolate": True, "iterations": 1, "relaxation": 0.7}
        start = self.state()
        self.icc(**params)
        self.system.integrator.run(30)
        continuous = self.state()
        self.system.electrostatics.extension = None
        self.restore(start)
        self.icc(**params)
        self.system.integrator.run(20)
        self.system.analysis.energy()
        self.system.integrator.run(5)
        self.system.integrator.run(5)
        chunked = self.state()
        for key in ("pos", "v", "q"):
            np.testing.assert_allclose(chunked[key], continuous[key],
                                       rtol=0., atol=self.atol_restart())

    def test_icc_particles_changing_rank(self):
        """An ICC particle that changes rank has no history on its new
        owner: the calls iterate until convergence until the new owner
        holds two steps, instead of extrapolating from stale entries."""
        n_nodes = self.system.cell_system.get_state()["n_nodes"]
        if n_nodes == 1:
            self.skipTest("needs more than one MPI rank")
        node_grid = np.copy(self.system.cell_system.node_grid)
        # the Coulomb range allows at most 3 domains per direction
        other_grid = [g for g in itertools.product(range(1, 4), repeat=3)
                      if math.prod(g) == n_nodes
                      and not np.array_equal(g, node_grid)][0]
        params = {"extrapolate": True, "iterations": 1, "relaxation": 0.7}
        start = self.state()
        self.icc(**params)
        self.system.integrator.run(20)
        self.system.integrator.run(3, recalc_forces=True)
        q_ref = np.copy(self.sites.q)

        self.system.electrostatics.extension = None
        self.restore(start)
        icc = self.icc(**params)
        try:
            self.system.integrator.run(20)
            self.system.cell_system.node_grid = other_grid
            self.system.cell_system.resort()
            # the new owners lack the entries of their ICC particles
            self.assertIsNone(icc.get_charge_history())
            self.system.integrator.run(1, recalc_forces=True)
            self.assertGreater(icc.last_iterations(), 1)
            self.system.integrator.run(1)
            self.assertEqual(icc.last_iterations(), 1)
            self.assertEqual(icc.get_charge_history()["n_entries"], 2)
            self.system.integrator.run(1)
        finally:
            self.system.cell_system.node_grid = node_grid
        scale = np.max(np.abs(q_ref))
        np.testing.assert_allclose(self.sites.q, q_ref, atol=1e-2 * scale)


if __name__ == "__main__":
    ut.main()
