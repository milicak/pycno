r"""
Physical closures of the box model: equation of state, diapycnal
diffusivity and the volume transports between boxes.

Notation (MATLAB names in square brackets)
------------------------------------------
Boxes:

* ``U`` - upper (tropical) box, above the pycnocline, thickness ``H_pyc``
* ``N`` - northern box (North Atlantic deep-water formation), full depth
* ``S`` - southern box (Southern Ocean), full depth
* ``D`` - deep tropical box, below the pycnocline
* (``aabw=True`` only) an abyssal layer of thickness ``H_aabw`` below ``D``.
  It has the *same* T and S as box ``S``: the S box and the abyssal layer
  are treated as a single well-mixed water mass ("AABW").

Transports (all in m^3/s, positive in the direction listed):

==============  ===========  =================================================
Python          MATLAB       meaning
==============  ===========  =================================================
``phi_N``       phi_N        northern sinking, U -> N -> D
``phi_up``      phi_Up       diffusive upwelling through the pycnocline, D -> U
``phi_ek``      phi_Ek       Southern Ocean Ekman transport, S -> U
``phi_gm``      phi_GM1      Southern Ocean eddy (GM) return flow, U -> S
``phi_gm_deep`` phi_GM2      eddy transport at the D/AABW interface, D -> S
``phi_itu``     phi_ITU      abyssal upwelling ("internal tide"), S/AABW -> D
==============  ===========  =================================================

The closures are those of Gnanadesikan (1999), Johnson et al. (2007) and
Ehlert & Levermann (2014):

.. math::

    \phi_N  &= \frac{C_N\, g\, \Delta\rho_N\, H^2}{\rho_0\, \beta\, L_{yN}}

    \phi_{up} &= \frac{A_U\, \kappa_v}{H}

    \phi_{Ek} &= \frac{B\, \tau}{\rho_0 f_0}

    \phi_{GM} &= c_{eddy}\, B\, \frac{g\, \Delta\rho_S/\rho_0\; H^2}{f_0 L_S}

with :math:`\Delta\rho_N = \rho_N - \rho_U` and
:math:`\Delta\rho_S = \rho_S - \rho_U`.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass

from .parameters import Parameters


def density_difference(p: Parameters, S_a, T_a, S_b, T_b):
    r"""Density difference :math:`\rho_a - \rho_b` from the linear equation of state.

    .. math:: \rho_a - \rho_b = \rho_0 \left[\beta_S (S_a - S_b) - \alpha_T (T_a - T_b)\right]
    """
    return p.rho0 * (p.beta_S * (S_a - S_b) - p.alpha_T * (T_a - T_b))


def _ratio(num: float, den: float) -> float:
    """num/den, giving +-inf instead of an exception when den == 0 (as MATLAB does)."""
    if den == 0.0:
        return math.copysign(math.inf, num) if num != 0.0 else math.nan
    return num / den


def pycnocline_diffusivity(p: Parameters, drho_N: float, H_pyc: float) -> float:
    r"""Diapycnal diffusivity at the base of the pycnocline, m^2/s.

    Options (``p.diffusivity``):

    ``'constant diff'``
        :math:`\kappa_v = \kappa_{const}`
    ``'constant energy'``
        Fixed mixing energy (Ehlert & Levermann 2014):
        :math:`\kappa_v = \epsilon / (g\, \Delta\rho_N)`
    ``'N2 dependent'``
        :math:`\kappa_v = a_0\, N_0 / N`, with
        :math:`N^2 = g\, \Delta\rho_N / (\rho_0 H)`

    The stratification is taken from the north-upper density difference
    ``drho_N``, as in the MATLAB code.
    """
    if p.diffusivity == "constant diff":
        return p.kappa_const
    if p.diffusivity == "constant energy":
        return _ratio(p.epsilon, p.g * drho_N)
    if p.diffusivity == "N2 dependent":
        N2 = p.g * drho_N / (p.rho0 * H_pyc)
        if N2 <= 0.0:
            # MATLAB would give a complex/infinite number here
            warnings.warn("N^2 <= 0: 'N2 dependent' diffusivity undefined", RuntimeWarning)
            return math.nan
        return p.a0 * p.N0 / math.sqrt(N2)
    raise ValueError(f"Unknown diffusivity option: {p.diffusivity!r}")


def abyssal_diffusivity(p: Parameters, drho_SD: float) -> float:
    r"""Diffusivity at the deep/abyssal interface (AABW mode only), m^2/s.

    Always the fixed-energy form :math:`\kappa = \epsilon / (g\, \Delta\rho_{SD})`
    with :math:`\Delta\rho_{SD} = \rho_S - \rho_D`.

    In MATLAB this was only defined inside the ``'constant diff'`` branch, so
    the AABW script crashed with the other diffusivity options; here it is
    used with every option.
    """
    return _ratio(p.epsilon, p.g * drho_SD)


@dataclass
class Diagnostics:
    """Density differences, diffusivities and transports for one model state."""

    drho_N: float  #: rho_N - rho_U [delta_rho], kg/m^3
    drho_S: float  #: rho_S - rho_U [delta_rho_SO], kg/m^3
    drho_ND: float  #: rho_N - rho_D [delta_rho_D], kg/m^3 (diagnostic only)
    drho_SD: float  #: rho_S - rho_D [delta_rho_SO2], kg/m^3 (AABW only)
    kappa_v: float  #: pycnocline diffusivity, m^2/s
    kappa_abyss: float  #: abyssal diffusivity [kappa_v2], m^2/s (AABW only)
    phi_N: float  #: northern sinking, m^3/s
    phi_up: float  #: upwelling through the pycnocline, m^3/s
    phi_ek: float  #: Ekman transport, m^3/s
    phi_gm: float  #: upper eddy transport, m^3/s
    phi_gm_deep: float  #: deep eddy transport, m^3/s (AABW only)
    phi_itu: float  #: abyssal upwelling, m^3/s (AABW only)


def compute_diagnostics(p: Parameters, state) -> Diagnostics:
    """Compute all transports for the current ``state`` (a :class:`pycno.model.State`)."""
    s = state
    drho_N = density_difference(p, s.S_N, s.T_N, s.S_U, s.T_U)
    drho_S = density_difference(p, s.S_S, s.T_S, s.S_U, s.T_U)
    drho_ND = density_difference(p, s.S_N, s.T_N, s.S_D, s.T_D)

    kappa_v = pycnocline_diffusivity(p, drho_N, s.H_pyc)
    H = s.H_pyc

    # Northern sinking (geostrophic scaling with thermal wind over L_yN)
    phi_N = p.C_N * p.g * drho_N * H * H / (p.rho0 * p.beta * p.L_yN)
    # Diffusive upwelling through the base of the pycnocline
    phi_up = p.area_U * kappa_v / H
    # Southern Ocean Ekman transport (independent of the state)
    phi_ek = p.width * p.tau / (p.f0 * p.rho0)
    # Southern Ocean eddy return flow. The older closure used in MATLAB was
    #   (1 - exp(-tau/0.02)) * B * kappa_GM * (drho_S/rho0) * H / H_topo
    phi_gm = p.c_eddy * p.width * (p.g * drho_S / p.rho0) * H * H / (p.f0 * p.L_S)

    drho_SD = math.nan
    kappa_abyss = math.nan
    phi_gm_deep = 0.0
    phi_itu = 0.0
    if p.aabw:
        drho_SD = density_difference(p, s.S_S, s.T_S, s.S_D, s.T_D)
        kappa_abyss = abyssal_diffusivity(p, drho_SD)
        Hd = s.H_deep
        # Eddy transport across the deep/abyssal interface, same scaling as phi_gm
        phi_gm_deep = p.c_eddy * p.width * (p.g * drho_SD / p.rho0) * Hd * Hd / (p.f0 * p.L_S)
        # Abyssal upwelling. NOTE: as in MATLAB, this uses the thickness of
        # the deep layer H_deep (not of the abyssal layer, H_aabw).
        phi_itu = p.area_U * kappa_abyss / Hd
        if not math.isfinite(phi_itu):
            warnings.warn("phi_itu is not finite; set to 0", RuntimeWarning)
            phi_itu = 0.0

    return Diagnostics(
        drho_N=drho_N,
        drho_S=drho_S,
        drho_ND=drho_ND,
        drho_SD=drho_SD,
        kappa_v=kappa_v,
        kappa_abyss=kappa_abyss,
        phi_N=phi_N,
        phi_up=phi_up,
        phi_ek=phi_ek,
        phi_gm=phi_gm,
        phi_gm_deep=phi_gm_deep,
        phi_itu=phi_itu,
    )
