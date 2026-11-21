r"""
Time integration of the pycnocline box model.

Prognostic variables
--------------------
* ``H_pyc`` - pycnocline depth (thickness of the upper box ``U``)
* ``H_deep`` - thickness of the deep box ``D`` (only independent when
  ``aabw=True``; otherwise ``H_deep = H_topo - H_pyc``)
* salt and heat content :math:`V_i S_i`, :math:`V_i T_i` of every box
  ``i = U, N, S, D``

Box volumes follow from the layer thicknesses:

.. math::

    V_U = A_U H_{pyc}, \quad V_D = A_U H_{deep}, \quad
    V_N = L_N B H_{topo}, \quad
    V_S = L_S B H_{topo} + A_U H_{aabw}

with :math:`A_U = L_U B` and :math:`H_{aabw} = H_{topo} - H_{pyc} - H_{deep}`
(zero without AABW).

Equations
---------
Layer thicknesses (volume budgets of the tropical layers):

.. math::

    A_U \frac{dH_{pyc}}{dt}  &= \phi_{up} + \phi_{Ek} - \phi_{GM} - \phi_N

    A_U \frac{dH_{deep}}{dt} &= \phi_N - \phi_{up} - \phi_{GM,deep} + \phi_{ITU}
    \qquad \text{(AABW only)}

Salt budgets, 4-box model (``aabw=False``):

.. math::

    \frac{d(V_U S_U)}{dt} &= \phi_{up} S_D + \phi_{Ek} S_S
                             - (\phi_N + \phi_{GM}) S_U + S_0 (F_N + F_S)

    \frac{d(V_N S_N)}{dt} &= \phi_N (S_U - S_N) - S_0 (F_N + F_{hosing})

    \frac{d(V_S S_S)}{dt} &= \phi_{Ek} (S_D - S_S) + \phi_{GM} (S_U - S_S) - S_0 F_S

    \frac{d(V_D S_D)}{dt} &= \phi_N S_N + \phi_{GM} S_S - (\phi_{up} + \phi_{Ek}) S_D

With AABW the Ekman upwelling is fed by the S box instead of the deep box,
and the S box exchanges with D through the abyssal layer:

.. math::

    \frac{d(V_S S_S)}{dt} &= \phi_{GM} S_U + \phi_{GM,deep} S_D
                             - (\phi_{Ek} + \phi_{ITU}) S_S - S_0 F_S

    \frac{d(V_D S_D)}{dt} &= \phi_N S_N + \phi_{ITU} S_S
                             - (\phi_{up} + \phi_{GM,deep}) S_D

Temperature obeys the same equations with the freshwater terms replaced by
restoring of the surface boxes U, N and S:
:math:`\gamma_i V_i (T_i^{relax} - T_i)`. The deep box D is not restored.

Time stepping is forward Euler, as in the MATLAB code: all transports are
computed from the old state, then the thicknesses and the salt/heat contents
are updated, and finally the new volumes are used to get S and T.
"""

from __future__ import annotations

import warnings
from dataclasses import dataclass, fields

import numpy as np

from .parameters import Parameters
from .physics import Diagnostics, compute_diagnostics


@dataclass
class State:
    """Prognostic state of the model."""

    H_pyc: float  #: pycnocline depth, m
    H_deep: float  #: deep-layer thickness, m
    S_U: float
    S_N: float
    S_S: float
    S_D: float
    T_U: float
    T_N: float
    T_S: float
    T_D: float

    @classmethod
    def initial(cls, p: Parameters) -> "State":
        """Initial state from the ``*_init`` fields of ``p``."""
        H_aabw = p.H_aabw_init if p.aabw else 0.0
        return cls(
            H_pyc=p.H_pyc_init,
            H_deep=p.H_topo - p.H_pyc_init - H_aabw,
            S_U=p.S_U_init,
            S_N=p.S_N_init,
            S_S=p.S_S_init,
            S_D=p.S_D_init,
            T_U=p.T_U_init,
            T_N=p.T_N_init,
            T_S=p.T_S_init,
            T_D=p.T_D_init,
        )


def layer_thicknesses(p: Parameters, H_pyc: float, H_deep: float):
    """Return ``(H_pyc, H_deep, H_aabw)``, with H_deep and H_aabw made consistent."""
    if p.aabw:
        return H_pyc, H_deep, p.H_topo - H_pyc - H_deep
    return H_pyc, p.H_topo - H_pyc, 0.0


def box_volumes(p: Parameters, H_pyc: float, H_deep: float):
    """Volumes ``(V_U, V_N, V_S, V_D)`` of the four boxes, m^3."""
    H_pyc, H_deep, H_aabw = layer_thicknesses(p, H_pyc, H_deep)
    V_U = p.area_U * H_pyc
    V_N = p.L_N * p.width * p.H_topo
    V_S = p.L_S * p.width * p.H_topo + p.area_U * H_aabw
    V_D = p.area_U * H_deep
    return V_U, V_N, V_S, V_D


class BoxModel:
    """Pycnocline box model (Gnanadesikan 1999; Ehlert & Levermann 2014).

    Example
    -------
    >>> from pycno import BoxModel, ehlert_levermann_2014
    >>> model = BoxModel(ehlert_levermann_2014())
    >>> res = model.run()
    >>> res.phi_N[-1] / 1e6  # AMOC strength at the end, Sv  # doctest: +SKIP
    """

    def __init__(self, params: Parameters, state: State | None = None):
        self.p = params
        self.state = state if state is not None else State.initial(params)
        self.time = 0.0  # model time, s

    # ------------------------------------------------------------------
    def diagnose(self) -> Diagnostics:
        """Transports and density differences for the current state."""
        return compute_diagnostics(self.p, self.state)

    # ------------------------------------------------------------------
    def tendencies(self, d: Diagnostics, F_hosing: float):
        """Time derivatives of the prognostic variables.

        Returns
        -------
        dH_pyc, dH_deep : float
            m/s
        dVS : dict
            d(V_i S_i)/dt for i in U, N, S, D, psu m^3/s
        dVT : dict
            d(V_i T_i)/dt, degC m^3/s (zeros if temperature is not evolved)
        """
        p, s = self.p, self.state
        V_U, V_N, V_S, V_D = box_volumes(p, s.H_pyc, s.H_deep)

        # --- layer thicknesses -----------------------------------------
        dH_pyc = (d.phi_up + d.phi_ek - d.phi_gm - d.phi_N) / p.area_U
        if p.aabw:
            dH_deep = (-d.phi_gm_deep + d.phi_itu + d.phi_N - d.phi_up) / p.area_U
        else:
            dH_deep = -dH_pyc

        # --- tracer budgets ---------------------------------------------
        # The advective part is the same for S and T; only the surface
        # fluxes differ, so we write it once as a function of the tracer.
        def advection(C_U, C_N, C_S, C_D):
            adv_U = d.phi_up * C_D + d.phi_ek * C_S - (d.phi_N + d.phi_gm) * C_U
            adv_N = d.phi_N * (C_U - C_N)
            if p.aabw:
                adv_S = d.phi_gm * C_U + d.phi_gm_deep * C_D - (d.phi_ek + d.phi_itu) * C_S
                adv_D = d.phi_N * C_N + d.phi_itu * C_S - (d.phi_up + d.phi_gm_deep) * C_D
            else:
                adv_S = d.phi_ek * (C_D - C_S) + d.phi_gm * (C_U - C_S)
                adv_D = d.phi_N * C_N + d.phi_gm * C_S - (d.phi_up + d.phi_ek) * C_D
            return adv_U, adv_N, adv_S, adv_D

        aU, aN, aS, aD = advection(s.S_U, s.S_N, s.S_S, s.S_D)
        # Virtual salt fluxes: evaporation in U, precipitation in N and S,
        # plus the hosing in N.
        dVS = {
            "U": aU + p.S0 * (p.F_N + p.F_S),
            "N": aN - p.S0 * (p.F_N + F_hosing),
            "S": aS - p.S0 * p.F_S,
            "D": aD,
        }

        if p.evolve_temperature:
            aU, aN, aS, aD = advection(s.T_U, s.T_N, s.T_S, s.T_D)
            dVT = {
                "U": aU + p.gamma_U * V_U * (p.T_U_relax - s.T_U),
                "N": aN + p.gamma_N * V_N * (p.T_N_relax - s.T_N),
                "S": aS + p.gamma_S * V_S * (p.T_S_relax - s.T_S),
                "D": aD,
            }
        else:
            dVT = {k: 0.0 for k in "UNSD"}
        return dH_pyc, dH_deep, dVS, dVT

    # ------------------------------------------------------------------
    def step(self, F_hosing: float = 0.0, d: Diagnostics | None = None) -> Diagnostics:
        """Advance the model by one forward-Euler time step.

        Returns the diagnostics of the state *before* the step.
        """
        p, s, dt = self.p, self.state, self.p.dt
        if d is None:
            d = self.diagnose()
        dH_pyc, dH_deep, dVS, dVT = self.tendencies(d, F_hosing)

        V_old = dict(zip("UNSD", box_volumes(p, s.H_pyc, s.H_deep)))
        H_pyc_new = s.H_pyc + dt * dH_pyc
        H_deep_new = s.H_deep + dt * dH_deep
        _, H_deep_new, H_aabw_new = layer_thicknesses(p, H_pyc_new, H_deep_new)
        if p.aabw and H_aabw_new < 0.0:
            # The MATLAB code printed a message here but did nothing else.
            warnings.warn("abyssal layer thickness H_aabw < 0", RuntimeWarning)
        V_new = dict(zip("UNSD", box_volumes(p, H_pyc_new, H_deep_new)))

        for box in "UNSD":
            S_old = getattr(s, f"S_{box}")
            setattr(s, f"S_{box}", (V_old[box] * S_old + dt * dVS[box]) / V_new[box])
            if p.evolve_temperature:
                T_old = getattr(s, f"T_{box}")
                setattr(s, f"T_{box}", (V_old[box] * T_old + dt * dVT[box]) / V_new[box])
        s.H_pyc = H_pyc_new
        s.H_deep = H_deep_new
        self.time += dt
        return d

    # ------------------------------------------------------------------
    def run(self, n_years: int | None = None) -> "Results":
        """Integrate for ``n_years`` (default ``p.run_years``) and return yearly output.

        The hosing flux is evaluated at the start of every model year.
        Output is written at the end of every year: the state after the last
        step of the year, and the transports diagnosed at the start of that
        last step (the same as MATLAB).
        """
        p = self.p
        n_years = int(p.run_years if n_years is None else n_years)
        nstep = p.steps_per_year
        rec = Recorder()
        start_year = int(round(self.time / (p.dt * nstep)))

        for year in range(start_year, start_year + n_years):
            F = p.hosing(year)
            for _ in range(nstep):
                d = self.diagnose()
                if d.drho_N < 0.0:
                    if p.on_reversal == "stop":
                        warnings.warn(
                            f"rho_N < rho_U in year {year}: overturning would reverse; run stopped",
                            RuntimeWarning,
                        )
                        return rec.finish(stopped_early=True)
                    if p.on_reversal == "clip":
                        d.phi_N = 0.0
                self.step(F, d)
            rec.append(year + 1, self.state, d, F, p)
        return rec.finish(stopped_early=False)


# ----------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------
@dataclass
class Results:
    """Yearly output. All arrays have one value per model year.

    Transports are in m^3/s (divide by :data:`pycno.SV` for Sv).
    """

    time: np.ndarray  #: years since start (end of each year)
    H_pyc: np.ndarray  #: pycnocline depth, m
    H_deep: np.ndarray  #: deep-layer thickness, m
    H_aabw: np.ndarray  #: abyssal-layer thickness, m
    S_U: np.ndarray
    S_N: np.ndarray
    S_S: np.ndarray
    S_D: np.ndarray
    T_U: np.ndarray
    T_N: np.ndarray
    T_S: np.ndarray
    T_D: np.ndarray
    phi_N: np.ndarray
    phi_up: np.ndarray
    phi_ek: np.ndarray
    phi_gm: np.ndarray
    phi_gm_deep: np.ndarray
    phi_itu: np.ndarray
    drho_N: np.ndarray
    drho_S: np.ndarray
    drho_ND: np.ndarray
    drho_SD: np.ndarray
    hosing: np.ndarray  #: hosing flux applied during the year, m^3/s
    stopped_early: bool = False

    def save(self, path: str) -> None:
        """Save to a ``.npz`` file."""
        np.savez(path, **{f.name: getattr(self, f.name) for f in fields(self)})

    def to_dataframe(self):
        """Return a :class:`pandas.DataFrame` indexed by time (needs pandas)."""
        import pandas as pd

        data = {f.name: getattr(self, f.name) for f in fields(self) if f.name not in ("time", "stopped_early")}
        return pd.DataFrame(data, index=pd.Index(self.time, name="year"))


_STATE_KEYS = ["H_pyc", "S_U", "S_N", "S_S", "S_D", "T_U", "T_N", "T_S", "T_D"]
_DIAG_KEYS = ["phi_N", "phi_up", "phi_ek", "phi_gm", "phi_gm_deep", "phi_itu", "drho_N", "drho_S", "drho_ND", "drho_SD"]


class Recorder:
    """Collects yearly output (internal helper)."""

    def __init__(self):
        self.data = {k: [] for k in ["time", "H_deep", "H_aabw", "hosing", *_STATE_KEYS, *_DIAG_KEYS]}

    def append(self, t_years, state: State, d: Diagnostics, F: float, p: Parameters):
        self.data["time"].append(t_years)
        for k in _STATE_KEYS:
            self.data[k].append(getattr(state, k))
        for k in _DIAG_KEYS:
            self.data[k].append(getattr(d, k))
        _, H_deep, H_aabw = layer_thicknesses(p, state.H_pyc, state.H_deep)
        self.data["H_deep"].append(H_deep)
        self.data["H_aabw"].append(H_aabw)
        self.data["hosing"].append(F)

    def finish(self, stopped_early: bool) -> Results:
        arrays = {k: np.asarray(v, dtype=float) for k, v in self.data.items()}
        return Results(**arrays, stopped_early=stopped_early)


def run(params: Parameters) -> Results:
    """Convenience wrapper: ``BoxModel(params).run()``."""
    return BoxModel(params).run()
