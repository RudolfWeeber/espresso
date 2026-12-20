#
# Copyright (C) 2013-2026 The ESPResSo project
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

import numpy as np

from .script_interface import ScriptInterfaceHelper, script_interface_register
from .code_features import has_features


class ElectrostaticExtensions(ScriptInterfaceHelper):

    _so_creation_policy = "GLOBAL"

    def __init__(self, **kwargs):
        self._check_required_features()

        if 'sip' not in kwargs:
            params = self.default_params()
            params.update(kwargs)
            super().__init__(**params)
        else:
            super().__init__(**kwargs)

    def _check_required_features(self):
        if not has_features("ELECTROSTATICS"):
            raise NotImplementedError("Feature ELECTROSTATICS not compiled in")

    def default_params(self):
        raise NotImplementedError("Derived classes must implement this method")

    def valid_keys(self):
        raise NotImplementedError("Derived classes must implement this method")

    def required_keys(self):
        raise NotImplementedError("Derived classes must implement this method")


@script_interface_register
class ICC(ElectrostaticExtensions):
    """
    Interface to the induced charge calculation scheme for dielectric
    interfaces. See :ref:`Dielectric interfaces with the ICC algorithm`
    for more details.

    Parameters
    ----------
    n_icc : :obj:`int`
        Total number of ICC Particles.
    first_id : :obj:`int`, optional
        ID of the first ICC Particle.
    convergence : :obj:`float`, optional
        Abort criteria of the iteration. It corresponds to the maximum relative
        change of any of the interface particle's charge.
    relaxation : :obj:`float`, optional
        SOR relaxation parameter.
    ext_field : :obj:`float`, optional
        Homogeneous electric field added to the calculation of dielectric boundary forces.
    max_iterations : :obj:`int`, optional
        Maximal number of iterations.
    eps_out : :obj:`float`, optional
        Relative permittivity of the outer region (where the particles are).
    normals : (``n_icc``, 3) array_like :obj:`float`
        Normal vectors pointing into the outer region.
    areas : (``n_icc``, ) array_like :obj:`float`
        Areas of the discretized surface.
    sigmas : (``n_icc``, ) array_like :obj:`float`, optional
        Additional surface charge density in the absence of any charge
        induction.
    epsilons : (``n_icc``, ) array_like :obj:`float`
        Dielectric constant associated to the areas.
    extrapolate : :obj:`bool`, optional
        Start a new MD step from the induced charges extrapolated linearly
        from the two previous steps, ``2 q(t) - q(t - dt)``, instead of the
        present charges. A call counts as a new step when the simulation time
        is one time step after that of the last call, which was itself one
        time step after the one before. Repeated calls at the same time (the
        start of an integration, energy calculations) redo the call at that
        time from the charges it started from, so they do not change the
        dynamics. Any other change of time starts from the present charges.
        If ICC particles change MPI rank, the calls iterate until
        ``convergence`` until the new owners hold two steps. See
        :meth:`get_charge_history` to keep the history across a checkpoint.
    iterations : :obj:`int`, optional
        If > 0, perform this many iterations per call instead of iterating
        until ``convergence``; with ``extrapolate``, only in calls that
        extrapolated (the others iterate until ``convergence``). With
        ``extrapolate`` and one iteration, the scheme is stable for
        ``relaxation < 4/3 * (eps + eps_out) / (2 * eps)``.

    """
    _so_name = "Coulomb::ICCStar"
    _so_creation_policy = "GLOBAL"

    def valid_keys(self):
        return {"n_icc", "convergence", "relaxation", "ext_field",
                "max_iterations", "first_id", "eps_out", "normals",
                "areas", "sigmas", "epsilons", "check_neutrality",
                "extrapolate", "iterations"}

    def required_keys(self):
        return {"n_icc", "normals", "areas", "epsilons"}

    def default_params(self):
        return {"convergence": 1e-3,
                "relaxation": 0.7,
                "ext_field": [0., 0., 0.],
                "max_iterations": 100,
                "first_id": 0,
                "eps_out": 1,
                "check_neutrality": True,
                "extrapolate": False,
                "iterations": 0}

    def last_iterations(self):
        """
        Number of iterations needed in last relaxation to
        reach the convergence criterion.

        Returns
        -------
        iterations : :obj:`int`
            Number of iterations

        """
        return self.citeration

    def get_charge_history(self):
        """
        Induced charges of the two previous MD steps (``extrapolate``).

        Returns
        -------
        history : :obj:`dict` or ``None``
            ``n_entries`` (1 or 2), the simulation times ``time_prev`` and
            ``time_now``, per ICC particle the charges ``q_prev`` and
            ``q_now`` (arrays of length ``n_icc``, ordered by particle id),
            the charges ``q_start`` the call at ``time_now`` started from
            and whether it ``extrapolated``, or ``None`` without a history.
            A repeated call at ``time_now`` (the start of an integration,
            energy calculations) restarts from ``q_start`` and so reproduces
            the charges of that step. Entries that the present owner of an
            ICC particle does not hold (it changed MPI rank) are dropped.

        """
        history = self.call_method("get_charge_history")
        if not history:
            return None
        return {"n_entries": int(history["n_entries"]),
                "time_prev": float(history["time_prev"]),
                "time_now": float(history["time_now"]),
                "q_prev": np.array(history["q_prev"], dtype=float),
                "q_now": np.array(history["q_now"], dtype=float),
                "q_start": np.array(history["q_start"], dtype=float)
                if "q_start" in history else None,
                "extrapolated": bool(history["extrapolated"])}

    def set_charge_history(self, history):
        """
        Restore a history from :meth:`get_charge_history` (``None``: clear it),
        e.g. after loading a checkpoint, so that the next steps extrapolate as
        the uninterrupted run did. A history without ``q_start`` and
        ``extrapolated`` (saved before they were added) is accepted; the
        first call at ``time_now`` then iterates from the present charges
        until ``convergence`` and replaces ``q_now``, so the resumed run
        deviates from the uninterrupted one beyond round-off.

        """
        if history is None:
            self.call_method("set_charge_history", n_entries=0)
            return
        params = {"n_entries": int(history["n_entries"]),
                  "time_prev": float(history["time_prev"]),
                  "time_now": float(history["time_now"]),
                  "q_prev": [float(x) for x in history["q_prev"]],
                  "q_now": [float(x) for x in history["q_now"]]}
        if history.get("q_start") is not None:
            params["q_start"] = [float(x) for x in history["q_start"]]
            params["extrapolated"] = bool(history.get("extrapolated", False))
        self.call_method("set_charge_history", **params)
