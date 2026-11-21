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
    b_f = grid.centres_to_faces(b_basin)
    depth = -grid.z_f  # >= 0

    if surface is None:
        frac = (b_f - b_south) / (b_north - b_south)
        y_o = length * np.clip(frac, 0.0, 1.0)
    else:
        y_s, b_s = surface
        y_o = np.interp(b_f, b_s, y_s)  # clamps to the channel ends
    dist = np.maximum(length - y_o, min_outcrop_distance * length)
    return depth / dist


def outcrop_transport(grid: Grid, b_basin: np.ndarray, psi_S: np.ndarray, b_surface: np.ndarray) -> np.ndarray:
    """Residual transport (m^3/s) of the isopycnals that outcrop with buoyancy ``b_surface``.

    psi_S is interpolated in buoyancy over the interior faces of the basin
    (the surface and bottom faces, where psi_S is set to zero, are left out).
    Values outside the basin range take the end values: water denser than the
    densest basin water carries the AABW transport, the lightest carries the
    transport of the top interior face.
    """
    b_f = grid.centres_to_faces(b_basin)[1:-1]
    psi = psi_S[1:-1]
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
) -> np.ndarray:
    """Residual overturning psi_S at the faces (m^3/s); see the module docstring.

    ``K_gm`` is a number or an array at the faces (e.g. from
    :func:`visbeck_diffusivity`). ``slope`` can be passed if already computed.
    """
    b_f = grid.centres_to_faces(b_basin)
    if slope is None:
        slope = isopycnal_slope(grid, b_basin, length=length, b_south=b_south, b_north=b_north,
                                min_outcrop_distance=min_outcrop_distance)

    psi = width * (tau / (rho0 * abs(f)) - K_gm * slope)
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
