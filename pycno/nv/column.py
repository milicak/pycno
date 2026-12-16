r"""
Numerics of a single horizontally averaged water column.

Grid
----
Uniform finite-volume grid with ``nz`` cells, indexed from the *top*:

* cell centres ``z_c[k]``, k = 0 (top) ... nz-1 (bottom), ``z_c < 0``
* cell faces ``z_f[j]``, j = 0 ... nz, with ``z_f[0] = 0`` (surface) and
  ``z_f[nz] = -H`` (bottom); cell k lies between faces k (above) and k+1
  (below)

Tracers (buoyancy) are stored at cell centres; transports and
streamfunctions at faces.

Equation
--------
For a column of horizontal area ``A`` the buoyancy of cell k obeys

.. math::

    A\,\Delta z\, \frac{db_k}{dt} = F_{k+1} - F_k
        + \sum_{\text{lateral}} \left[ u^+ b_{in} - u^- b_k \right]
        + A\,\Delta z\,\frac{\partial}{\partial z}\Big(\kappa \frac{\partial b}{\partial z}\Big)

* ``W[j]`` is the upward volume transport through face j (m^3/s), and
  ``F_j = W_j b_{upwind}`` the upwind advective flux;
* ``u`` is the lateral volume transport *into* the cell (m^3/s); inflow
  (``u > 0``) brings water of buoyancy ``b_in``, outflow (``u < 0``) removes
  water of the cell's own buoyancy (upwind).

Volume conservation requires ``W[k+1] - W[k] + sum(u_k) = 0`` for every
cell, which the callers guarantee by building ``W`` and ``u`` from the same
streamfunctions. With this, the scheme conserves the total buoyancy content
of a set of coupled columns, and a uniform b stays uniform.

Advection is explicit (forward Euler); diffusion and surface restoring are
implicit (backward Euler), so they are unconditionally stable. Static
instabilities are then removed by convective adjustment
(:func:`convective_adjustment`).
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Iterable, Tuple

import numpy as np
from scipy.linalg import solve_banded


@dataclass
class Grid:
    """Uniform vertical grid."""

    H: float
    nz: int

    def __post_init__(self):
        self.dz = self.H / self.nz
        self.z_f = -self.dz * np.arange(self.nz + 1)  # faces, 0 ... -H
        self.z_c = 0.5 * (self.z_f[:-1] + self.z_f[1:])  # centres

    def centres_to_faces(self, b: np.ndarray) -> np.ndarray:
        """Interpolate a cell-centre field to faces (end faces take the end cell value)."""
        bf = np.empty(self.nz + 1)
        bf[1:-1] = 0.5 * (b[:-1] + b[1:])
        bf[0], bf[-1] = b[0], b[-1]
        return bf


def advective_tendency(
    b: np.ndarray,
    W: np.ndarray,
    lateral: Iterable[Tuple[np.ndarray, np.ndarray]],
    volume_per_cell: float,
) -> np.ndarray:
    """Advective tendency db/dt (m/s^3) of one column.

    Parameters
    ----------
    b : (nz,) array
        Buoyancy at cell centres.
    W : (nz+1,) array
        Upward volume transport at faces, m^3/s. ``W[0]`` and ``W[nz]`` must be 0.
    lateral : iterable of (u, b_in)
        For each lateral boundary: ``u`` (nz,) transport into each cell (m^3/s)
        and ``b_in`` (nz,) buoyancy of the incoming water.
    volume_per_cell : float
        ``A * dz``, m^3.
    """
    nz = b.size
    # Upwind flux through interior faces j = 1..nz-1 (between cells j-1 above and j below)
    Wi = W[1:-1]
    b_up = np.where(Wi > 0.0, b[1:], b[:-1])
    F = np.zeros(nz + 1)
    F[1:-1] = Wi * b_up
    tend = F[1:] - F[:-1]  # flux in through the bottom face minus out through the top face
    for u, b_in in lateral:
        tend += np.where(u > 0.0, u * b_in, u * b)
    return tend / volume_per_cell


def implicit_mixing(
    b: np.ndarray,
    dt: float,
    dz: float,
    kappa_f: np.ndarray,
    restore_target: float | None = None,
    restore_time: float | None = None,
) -> np.ndarray:
    """One backward-Euler step of vertical diffusion and surface restoring.

    Parameters
    ----------
    b : (nz,) array
        Buoyancy after the advective step.
    kappa_f : (nz+1,) array
        Background diffusivity at faces, m^2/s. The surface and bottom faces
        are insulating (no flux); surface forcing enters through restoring.
    restore_target, restore_time : float, optional
        Relax the top cell towards ``restore_target`` with timescale
        ``restore_time`` (s).
    """
    nz = b.size
    k = kappa_f.copy()
    k[0] = k[-1] = 0.0

    r = dt / dz**2
    lower = -r * k[1:-1]  # coupling of cell k with cell k+1 (below)
    diag = 1.0 + r * (k[:-1] + k[1:])
    rhs = b.copy()
    if restore_time is not None:
        g = dt / restore_time
        diag[0] += g
        rhs[0] += g * restore_target

    ab = np.zeros((3, nz))
    ab[0, 1:] = lower  # superdiagonal
    ab[1] = diag
    ab[2, :-1] = lower  # subdiagonal
    return solve_banded((1, 1), ab, rhs)


def convective_blocks(b: np.ndarray) -> list:
    """Sizes of the well-mixed blocks after convective adjustment of ``b``.

    A column is stable when buoyancy does not increase with depth
    (``b[k] >= b[k+1]``, index 0 at the top). Adjacent cells that violate
    this are merged and replaced by their mean, and the merged block is
    compared with the block above it again, until no instability is left.
    For equal cell thicknesses this is the "pool adjacent violators"
    algorithm; it gives the same result as complete mixing of each unstable
    region. Returns the block sizes from top to bottom.
    """
    means = []  # block means, top to bottom
    sizes = []
    for value in b:
        means.append(float(value))
        sizes.append(1)
        # merge while the block above is denser (smaller b) than the one below
        while len(means) > 1 and means[-2] < means[-1]:
            m2, n2 = means.pop(), sizes.pop()
            m1, n1 = means.pop(), sizes.pop()
            means.append((m1 * n1 + m2 * n2) / (n1 + n2))
            sizes.append(n1 + n2)
    return sizes


def mix_blocks(x: np.ndarray, sizes: list) -> np.ndarray:
    """Replace ``x`` by its mean over each block (sizes from :func:`convective_blocks`)."""
    edges = np.cumsum([0] + list(sizes))
    means = np.add.reduceat(x, edges[:-1]) / np.asarray(sizes)
    return np.repeat(means, sizes)


def convective_adjustment(b: np.ndarray, *tracers: np.ndarray):
    """Mix statically unstable regions of a column until it is stable.

    The mixed blocks are found from the buoyancy ``b``; any extra
    ``tracers`` (e.g. T and S) are mixed over the same blocks. With a linear
    equation of state, mixing T and S gives exactly the mixed buoyancy.
    Conserves the column content of every tracer.

    Returns the adjusted ``b`` if no tracers are given, otherwise a tuple
    ``(b, tracer1, tracer2, ...)``.
    """
    sizes = convective_blocks(b)
    b_new = mix_blocks(b, sizes)
    if not tracers:
        return b_new
    return (b_new, *(mix_blocks(t, sizes) for t in tracers))


def convective_adjustment_ts(T: np.ndarray, S: np.ndarray, buoyancy, max_iter: int | None = None):
    """Convective adjustment of T and S with a nonlinear equation of state.

    :func:`convective_adjustment` finds the mixed blocks from the linear mean of
    ``b``. With a nonlinear equation of state, mixing T and S gives a block that
    can be denser than that mean (cabbeling), and so denser than the cell below
    it. This repeats the adjustment with the buoyancy recomputed from the mixed
    T and S (``buoyancy(T, S)``) until the column is stable. Each pass only
    merges blocks, so it ends after at most ``len(T)`` passes. Conserves T and S.

    Returns ``(b, T, S)``. ``max_iter`` defaults to ``len(T) + 1``.
    """
    for _ in range(len(T) + 1 if max_iter is None else max_iter):
        b = buoyancy(T, S)
        if not np.any(np.diff(b) > 0.0):
            return b, T, S
        _, T, S = convective_adjustment(b, T, S)
    return buoyancy(T, S), T, S
