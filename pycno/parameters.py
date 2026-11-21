"""
Model parameters for the pycnocline box model.

All quantities are in SI units unless stated otherwise:

* lengths in m, time in s, transports in m^3/s (1 Sv = 1e6 m^3/s)
* temperature in degC, salinity in psu, density in kg/m^3

The parameter values come from Table 1 of

    Ehlert, D. and Levermann, A. (2014). Mechanism for potential
    strengthening of Atlantic overturning prior to collapse.
    Earth System Dynamics, 5, 383-397. doi:10.5194/esd-5-383-2014

with the changes made in the original MATLAB scripts (see ``matlab_legacy/``).
There are two ready-made presets:

* :func:`ehlert_levermann_2014` - the 4-box model
  (``compute_analytic_solution_Ehlert_and_Leverman_temp.m``)
* :func:`southern_sinking_aabw` - the variant with an abyssal (AABW) layer
  (``compute_analytic_solution_Ehlert_and_Leverman_temp_SOsinking.m``)

Each field below is commented with its MATLAB name in square brackets.
"""

from __future__ import annotations

from dataclasses import dataclass, field, replace
from typing import Callable, Literal

import numpy as np

SV = 1.0e6  #: 1 Sverdrup in m^3/s
DAY = 86400.0  #: seconds per day
#: Model year used for output and time stepping. The MATLAB code uses a
#: 360-day year for the clock but 365-day years in the relaxation timescales;
#: we keep both conventions so that results are identical.
YEAR = 360.0 * DAY
YEAR_365 = 365.0 * DAY

DiffusivityOption = Literal["constant diff", "constant energy", "N2 dependent"]
ReversalOption = Literal["allow", "stop", "clip"]


@dataclass
class Parameters:
    """All tunable parameters of the box model.

    Create one with a preset (:func:`ehlert_levermann_2014`,
    :func:`southern_sinking_aabw`) and modify it with :meth:`copy`::

        p = ehlert_levermann_2014().copy(tau=0.12, kappa_const=2e-5)
    """

    # ------------------------------------------------------------------
    # Switches
    # ------------------------------------------------------------------
    #: Evolve temperature [tempevl]. If False, T is held at its initial value
    #: and only salinity changes.
    evolve_temperature: bool = True
    #: Include the abyssal (AABW) layer below the deep layer [AADW]
    aabw: bool = False
    #: Closure for the diapycnal diffusivity at the base of the pycnocline
    #: [diffusivity]: ``'constant diff'``, ``'constant energy'`` or
    #: ``'N2 dependent'``.
    diffusivity: DiffusivityOption = "constant energy"
    #: What to do if the north-south density difference becomes negative
    #: (the overturning would reverse): ``'allow'`` lets phi_N go negative
    #: (original 4-box script), ``'stop'`` ends the run (original AABW
    #: script), ``'clip'`` sets phi_N = 0 (collapsed AMOC).
    on_reversal: ReversalOption = "allow"

    # ------------------------------------------------------------------
    # Geometry
    # ------------------------------------------------------------------
    H_topo: float = 4000.0  #: basin depth [Htopo], m
    width: float = 1.0e7  #: zonal width of the basin [Bwidth], m
    L_N: float = 3.34e6  #: meridional extent of the northern box [LN], m
    L_U: float = 8.9e6  #: meridional extent of the tropical box [LU], m
    L_S: float = 3.34e6  #: meridional extent of the southern box [LS], m
    L_yN: float = 1.5e6  #: northern outcropping length scale [LyN], m

    # ------------------------------------------------------------------
    # Physical constants and equation of state (linear)
    # ------------------------------------------------------------------
    g: float = 9.81  #: gravity [grav], m/s^2
    rho0: float = 1027.0  #: reference density [rho0], kg/m^3
    S0: float = 35.0  #: reference salinity for virtual salt fluxes [S0], psu
    alpha_T: float = 2.1e-4  #: thermal expansion coefficient [alpha_T], 1/degC
    beta_S: float = 8.0e-4  #: haline contraction coefficient [beta_S], 1/psu
    f0: float = 7.5e-5  #: Coriolis parameter in the Southern Ocean [f0], 1/s
    beta: float = 2.0e-11  #: meridional gradient of f [fbeta], 1/(m s)

    # ------------------------------------------------------------------
    # Mixing / transport closures
    # ------------------------------------------------------------------
    C_N: float = 0.1  #: nondimensional coefficient of the northern sinking [C1]
    #: GM thickness diffusivity [kappa_GM], m^2/s. Only used by the old
    #: (commented out) eddy closure; kept for reference.
    kappa_GM: float = 1000.0
    #: Coefficient of the eddy transport phi_GM = c_eddy * B * g' H^2/(f0 L_S).
    #: Hard-coded as 0.01 in MATLAB.
    c_eddy: float = 0.01
    kappa_const: float = 4.2e-5  #: constant vertical diffusivity [kappa_cnst], m^2/s
    #: Dissipation power per unit area for the 'constant energy' closure
    #: [epsilon], W/m^2 = kg/s^3
    epsilon: float = 1.0e-3
    N0: float = 8.0e-3  #: reference buoyancy frequency, 'N2 dependent' [N0], 1/s
    a0: float = 1.0e-5  #: reference diffusivity, 'N2 dependent' [a0], m^2/s
    tau: float = 0.085  #: Southern Ocean wind stress [tau], N/m^2

    # ------------------------------------------------------------------
    # Surface freshwater fluxes (applied as virtual salt fluxes)
    # ------------------------------------------------------------------
    F_N: float = 0.1 * SV  #: atmospheric freshwater transport U -> N [FN], m^3/s
    F_S: float = 0.1 * SV  #: atmospheric freshwater transport U -> S [FS], m^3/s
    #: Extra freshwater input ("hosing") into the northern box, m^3/s, as a
    #: function of model time in years [FNFW]. See :mod:`pycno.forcing`.
    hosing: Callable[[float], float] = field(default=lambda t_years: 0.0)

    # ------------------------------------------------------------------
    # Surface temperature restoring
    # ------------------------------------------------------------------
    gamma_U: float = 1.0 / (5 * YEAR_365)  #: restoring rate, upper box [gammau], 1/s
    gamma_N: float = 1.0 / (5 * YEAR_365)  #: restoring rate, northern box [gamman], 1/s
    gamma_S: float = 1.0 / (5 * YEAR_365)  #: restoring rate, southern box [gammas], 1/s
    T_U_relax: float = 20.0  #: restoring temperature, upper box [TUrelax], degC
    T_N_relax: float = 3.0  #: restoring temperature, northern box [TNrelax], degC
    T_S_relax: float = 7.0  #: restoring temperature, southern box [TSrelax], degC

    # ------------------------------------------------------------------
    # Initial conditions
    # ------------------------------------------------------------------
    S_U_init: float = 35.0  #: [SU]
    S_N_init: float = 35.0  #: [SN]
    S_S_init: float = 35.0  #: [SS]
    S_D_init: float = 35.0  #: [SD]
    T_U_init: float = 12.5  #: [TU]
    T_N_init: float = 5.0  #: [TN]
    T_S_init: float = 7.0  #: [TS]
    T_D_init: float = 2.0  #: [TD]
    H_pyc_init: float = 500.0  #: pycnocline depth [H_pyc], m
    H_aabw_init: float = 1000.0  #: abyssal layer thickness (aabw only) [H_AADW], m

    # ------------------------------------------------------------------
    # Time stepping
    # ------------------------------------------------------------------
    dt: float = 15.0 * DAY  #: time step [deltat], s
    run_years: float = 1000.0  #: length of the run, years (360-day)

    def copy(self, **changes) -> "Parameters":
        """Return a copy with some fields changed."""
        return replace(self, **changes)

    @property
    def steps_per_year(self) -> int:
        """Number of time steps per (360-day) model year."""
        n = YEAR / self.dt
        if not np.isclose(n, round(n)):
            raise ValueError("dt must divide the 360-day year exactly")
        return int(round(n))

    @property
    def area_U(self) -> float:
        """Horizontal area of the tropical/upper box, m^2."""
        return self.L_U * self.width


# ----------------------------------------------------------------------
# Presets
# ----------------------------------------------------------------------
def ehlert_levermann_2014() -> Parameters:
    """4-box model as in ``compute_analytic_solution_Ehlert_and_Leverman_temp.m``.

    1000-year run with one 2 Sv hosing pulse into the northern box
    in model years 501-549.
    """
    from .forcing import PulseHosing

    return Parameters(
        hosing=PulseHosing([(501, 550)], amplitude=2.0 * SV),
    )


def southern_sinking_aabw() -> Parameters:
    """AABW variant as in ``..._temp_SOsinking.m``.

    Deeper basin, abyssal layer switched on, constant diffusivity in the
    pycnocline, different restoring temperatures and two hosing pulses
    (years 501-649 and 1601-1749) in a 3000-year run.
    """
    from .forcing import PulseHosing

    return Parameters(
        aabw=True,
        diffusivity="constant diff",
        on_reversal="stop",
        H_topo=5000.0,
        kappa_GM=600.0,
        tau=0.1,
        F_N=0.2 * SV,
        F_S=0.2 * SV,
        T_U_relax=20.5,
        T_N_relax=5.0,
        T_S_relax=0.5,
        T_N_init=7.0,
        T_S_init=1.0,
        T_D_init=3.0,
        H_aabw_init=1000.0,
        run_years=3000.0,
        hosing=PulseHosing([(501, 650), (1601, 1750)], amplitude=2.0 * SV),
    )
