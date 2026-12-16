r"""
Overturning streamfunctions at the southern and northern edges of the basin.

Sign convention
---------------
Both streamfunctions are the **northward volume transport above depth z**
(m^3/s), evaluated at the grid faces, and vanish at the surface and the
bottom. Positive values mean a clockwise cell in a latitude-depth plot
(northward at the top, southward below):

* ``psi_N > 0``: AMOC / NADW cell (sinking in the north)
* ``psi_S > 0``: upper cell in the Southern Ocean (deep water upwelled in
  the channel, returned northward as light water)
* ``psi_S < 0`` at depth: abyssal cell (AABW flowing north into the basin)

Southern Ocean channel (Nikurashin & Vallis 2011, 2012)
------------------------------------------------------
The residual circulation along an isopycnal is the wind-driven Ekman
transport minus the eddy-induced (GM) transport:

.. math::

    \psi_S = W_c \left( \frac{\tau}{\rho_0 |f|} - K_{gm}\, s \right)

The isopycnal slope is estimated from the depth ``z`` of the isopycnal
``b(z)`` at the northern edge of the channel (= in the basin) and from the
latitude ``y_o`` where it outcrops at the channel surface:

.. math::

    s = \frac{|z|}{L_c - y_o(b)}, \qquad b_s(y_o) = b

with a linear surface buoyancy ``b_s(y)`` from ``b_south`` (y = 0) to
``b_north`` (y = L_c). Isopycnals denser than ``b_south`` do not outcrop,
so they carry no residual flow (psi_S = 0). The level where psi_S drops to
zero is where newly formed AABW enters the basin.

Northern sinking (thermal wind)
-------------------------------
Following Nikurashin & Vallis (2012) and Jansen & Nadeau (2016), the
zonally integrated thermal-wind balance between the basin and the northern
column gives

.. math::

    \frac{\partial^2 \psi_N}{\partial z^2} = -\frac{c_{tw}}{f_N}\,(b_{basin} - b_{north}),
    \qquad \psi_N(0) = \psi_N(-H) = 0

so a light basin next to a dense northern column drives a positive (NADW)
overturning.
"""

from __future__ import annotations

import numpy as np
from scipy.linalg import solve_banded

from .column import Grid

_trapezoid = getattr(np, "trapezoid", None) or np.trapz  # NumPy 2 name, NumPy 1 fallback


def isopycnal_slope(
    grid: Grid,
    b_basin: np.ndarray,
    *,
    length: float,
    b_south: float,
    b_north: float,
    min_outcrop_distance: float = 0.05,
    surface: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """Channel isopycnal slope s = |z| / (L_c - y_o) at the faces (dimensionless).

    The outcrop latitude y_o of each isopycnal is found on the channel surface
    buoyancy: the linear profile from ``b_south`` to ``b_north``, or, if
    ``surface = (y, b_s)`` is given, that (non-decreasing) profile.
    """
    y_o = outcrop_latitude(grid, b_basin, length=length, b_south=b_south, b_north=b_north, surface=surface)
    dist = np.maximum(length - y_o, min_outcrop_distance * length)
    return -grid.z_f / dist


def outcrop_latitude(
    grid: Grid,
    b_basin: np.ndarray,
    *,
    length: float,
    b_south: float,
    b_north: float,
    surface: tuple[np.ndarray, np.ndarray] | None = None,
) -> np.ndarray:
    """Latitude y_o (m, 0 <= y_o <= L_c) where the isopycnal at each basin face outcrops."""
    b_f = grid.centres_to_faces(b_basin)
    if surface is None:
        return length * np.clip((b_f - b_south) / (b_north - b_south), 0.0, 1.0)
    y_s, b_s = surface
    return np.interp(b_f, b_s, y_s)  # clamps to the channel ends


def mean_wind_stress(tau: float, profile, y_outcrop: np.ndarray, length: float, n: int = 401) -> np.ndarray:
    """Wind stress averaged from each outcrop latitude to the northern edge of the channel.

    ``profile(eta)`` gives the meridional shape of the wind stress, eta = y/L_c in
    [0, 1]. It is normalized to a channel mean of 1, so ``tau`` is the channel-mean
    stress. Each isopycnal feels the stress averaged over [y_o, L_c], as in
    PyMOC's Psi_SO (the Ekman transport across the northern edge of the part of
    the channel where that isopycnal is present).
    """
    eta = np.linspace(0.0, 1.0, n)
    shape = np.asarray(profile(eta), dtype=float) * np.ones(n)
    shape = shape / _trapezoid(shape, eta)
    tail = np.concatenate([np.cumsum(((shape[1:] + shape[:-1]) / 2 * np.diff(eta))[::-1])[::-1], [0.0]])
    eta_o = np.clip(y_outcrop / length, 0.0, 1.0)
    width = 1.0 - eta_o
    mean = np.where(width > 1e-12, np.interp(eta_o, eta, tail) / np.maximum(width, 1e-12), shape[-1])
    return tau * mean


def ekman_taper(z_f: np.ndarray, H: float, *, top_depth: float | None = None, sill_height: float | None = None):
    """Quadratic tapers of the Ekman transport (PyMOC's Psi_SO forms).

    top: 1 - max(z + H_Ek, 0)^2 / H_Ek^2, i.e. zero at the surface and one below H_Ek;
    sill: 1 - max(-H + H_sill - z, 0)^2 / H_sill^2, i.e. zero at the bottom and one
    above H_sill: below a topographic sill the Ekman transport can be returned by a
    geostrophic flow, so it does not reach the deepest isopycnals.
    """
    taper = np.ones_like(z_f)
    if top_depth is not None:
        taper *= 1.0 - np.maximum(z_f + top_depth, 0.0) ** 2 / top_depth**2
    if sill_height is not None:
        taper *= 1.0 - np.maximum(-H + sill_height - z_f, 0.0) ** 2 / sill_height**2
    return taper


def outcrop_transport(grid: Grid, b_basin: np.ndarray, psi_S: np.ndarray, b_surface: np.ndarray) -> np.ndarray:
    """Residual transport (m^3/s) of the isopycnals that outcrop with buoyancy ``b_surface``.

    psi_S is interpolated in buoyancy over the interior faces of the basin
    (the surface and bottom faces, where psi_S is set to zero, are left out).
    Values outside the basin range take the end values: water denser than the
    densest basin water carries the AABW transport, the lightest carries the
    transport of the top interior face.
    """
    # bottom-to-top, so that a stable sort keeps tied faces (mixed layers) in depth
    # order: the clamped ends are then the deepest face of an abyssal mixed layer
    # and the top face of a surface mixed layer
    b_f = grid.centres_to_faces(b_basin)[1:-1][::-1]
    psi = psi_S[1:-1][::-1]
    order = np.argsort(b_f, kind="stable")
    return np.interp(b_surface, b_f[order], psi[order])


def channel_surface_step(
    b_s: np.ndarray,
    transport: np.ndarray,
    target: np.ndarray,
    *,
    dt: float,
    dy: float,
    b_south: float,
    b_north: float,
    width: float,
    mixed_layer_depth: float,
    restore_time: float,
) -> np.ndarray:
    r"""One implicit (backward Euler, upwind) step of the channel surface buoyancy.

    .. math::
        \frac{\partial b_s}{\partial t} = -v\,\frac{\partial b_s}{\partial y}
            + \frac{b^* - b_s}{\tau_s}, \qquad v = \frac{\psi_{res}(y)}{W_c\, h_m}

    on cell centres between the fixed end values ``b_south`` (y = 0) and
    ``b_north`` (y = L_c). In a steady state the residual flow across the
    outcrops balances the surface buoyancy flux h_m (b* - b_s)/tau_s, i.e.
    psi_res db_s/dy = W_c B (Marshall & Radko 2003; Nikurashin & Vallis 2011).
    """
    n = b_s.size
    v = transport / (width * mixed_layer_depth)
    cp = dt * np.maximum(v, 0.0) / dy  # inflow from the south (upwind)
    cm = dt * np.maximum(-v, 0.0) / dy  # inflow from the north
    r = dt / restore_time
    ab = np.zeros((3, n))
    ab[1] = 1.0 + cp + cm + r
    ab[0, 1:] = -cm[:-1]  # coefficient of b_{j+1} in row j
    ab[2, :-1] = -cp[1:]  # coefficient of b_{j-1} in row j
    rhs = b_s + r * target
    rhs[0] += cp[0] * b_south
    rhs[-1] += cm[-1] * b_north
    return solve_banded((1, 1), ab, rhs)


def visbeck_diffusivity(
    grid: Grid,
    b_basin: np.ndarray,
    slope: np.ndarray,
    *,
    alpha: float,
    length: float,
    K_min: float,
    K_max: float,
    depth: float | None = None,
) -> np.ndarray:
    r"""Visbeck et al. (1997) eddy diffusivity at the faces, m^2/s.

    .. math::
        K = \alpha\, l^2\, \langle N |s| \rangle, \qquad N^2 = \partial_z b_{basin}

    ``N |s|`` is the Eady growth rate ``f / sqrt(Ri)``. N is taken from the
    basin stratification at the interior faces (the end faces copy their
    neighbour). With ``depth`` given, the growth rate is averaged over the
    faces in the upper ``depth`` metres, as in Visbeck et al. (1997), and K is
    uniform in the vertical; with ``depth=None`` K follows the local growth
    rate at each face. The result is limited to ``[K_min, K_max]``.
    """
    N2 = np.empty(grid.nz + 1)
    N2[1:-1] = (b_basin[:-1] - b_basin[1:]) / grid.dz
    N2[0], N2[-1] = N2[1], N2[-2]
    growth = np.sqrt(np.maximum(N2, 0.0)) * np.abs(slope)
    if depth is not None:
        upper = (-grid.z_f > 0) & (-grid.z_f <= depth)
        growth = np.full_like(growth, growth[upper].mean())
    return np.clip(alpha * length**2 * growth, K_min, K_max)


def channel_streamfunction(
    grid: Grid,
    b_basin: np.ndarray,
    *,
    tau: float,
    rho0: float,
    f: float,
    K_gm,
    width: float,
    length: float,
    b_south: float,
    b_north: float,
    min_outcrop_distance: float = 0.05,
    slope: np.ndarray | None = None,
    surface: tuple[np.ndarray, np.ndarray] | None = None,
    tau_profile=None,
    ekman_taper_depth: float | None = None,
    sill_height: float | None = None,
) -> np.ndarray:
    """Residual overturning psi_S at the faces (m^3/s); see the module docstring.

    ``K_gm`` is a number or an array at the faces (e.g. from
    :func:`visbeck_diffusivity`). ``slope`` can be passed if already computed;
    ``surface = (y, b_s)`` is the channel surface buoyancy if not linear.
    ``tau_profile(y/L_c)`` gives a meridional wind-stress shape (see
    :func:`mean_wind_stress`; ``tau`` is then the channel mean), and
    ``ekman_taper_depth`` / ``sill_height`` taper the Ekman transport near the
    surface / bottom (see :func:`ekman_taper`).
    """
    b_f = grid.centres_to_faces(b_basin)
    if slope is None:
        slope = isopycnal_slope(grid, b_basin, length=length, b_south=b_south, b_north=b_north,
                                min_outcrop_distance=min_outcrop_distance, surface=surface)
    if tau_profile is not None:
        y_o = outcrop_latitude(grid, b_basin, length=length, b_south=b_south, b_north=b_north, surface=surface)
        tau = mean_wind_stress(tau, tau_profile, y_o, length)
    ekman = tau / (rho0 * abs(f)) * ekman_taper(grid.z_f, grid.H, top_depth=ekman_taper_depth, sill_height=sill_height)

    psi = width * (ekman - K_gm * slope)
    psi[b_f < b_south] = 0.0  # denser than any surface water: does not outcrop
    psi[0] = psi[-1] = 0.0
    return psi


def aabw_entry_cell(grid: Grid, b_basin: np.ndarray, b_south: float) -> int:
    """Index of the cell where psi_S drops to zero at depth (AABW entry level).

    It is the cell just above the first face (from the top) that does not
    outcrop, or the bottom cell if every face outcrops.
    """
    b_f = grid.centres_to_faces(b_basin)
    below = np.nonzero(b_f[1:] < b_south)[0]
    j = below[0] + 1 if below.size else grid.nz
    return max(j - 1, 0)


class ThermalWind:
    """Solver for psi_zz = -c (b_basin - b_north) / f with psi = 0 at top and bottom.

    The matrix is constant, so its inverse is computed once.
    """

    def __init__(self, grid: Grid, f: float, c: float = 1.0):
        self.grid = grid
        self.factor = c / f
        n = grid.nz - 1  # interior faces
        D2 = (np.diag(-2.0 * np.ones(n)) + np.diag(np.ones(n - 1), 1) + np.diag(np.ones(n - 1), -1)) / grid.dz**2
        self.inv = np.linalg.inv(D2)

    def __call__(self, b_basin: np.ndarray, b_north: np.ndarray) -> np.ndarray:
        db_f = self.grid.centres_to_faces(b_basin - b_north)
        psi = np.zeros(self.grid.nz + 1)
        psi[1:-1] = self.inv @ (-self.factor * db_f[1:-1])
        return psi
