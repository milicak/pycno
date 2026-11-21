"""
Time-dependent freshwater forcing ("hosing") of the northern box.

A hosing function is any callable ``F(t_years) -> m^3/s`` and is passed to
the model as ``Parameters.hosing``. The model evaluates it once per model
year, at the start of the year (year index ``floor(t)``), and keeps the
value constant during that year, the same way the MATLAB code did.

The freshwater is taken out of the northern box as a virtual salt flux
``-S0 * F``. No salt is added anywhere else, so total salt is *not*
conserved while hosing is on (same as the original code).

Extra forcing shapes (periodic, stochastic, ...) for Dansgaard-Oeschger-type
experiments can be added here.
"""

from __future__ import annotations

from dataclasses import dataclass
from typing import Sequence, Tuple


@dataclass
class PulseHosing:
    """Constant-amplitude freshwater pulses.

    Parameters
    ----------
    windows : sequence of (start, end)
        Model years, end exclusive: the pulse is on for
        ``start <= year < end``, with ``year = 0`` the first year of the run.
    amplitude : float
        Freshwater flux during a pulse, m^3/s.

    Notes
    -----
    In MATLAB, the hosing flux for the coming year was set at the end of each
    year with ``if iind > 500 & iind < 550`` (``iind`` = 1-based index of the
    year that just ended). So the pulse was on during 0-based years 501-549,
    i.e. ``windows=[(501, 550)]``.
    """

    windows: Sequence[Tuple[float, float]]
    amplitude: float

    def __call__(self, t_years: float) -> float:
        for start, end in self.windows:
            if start <= t_years < end:
                return self.amplitude
        return 0.0


def no_hosing(t_years: float) -> float:
    """No extra freshwater input."""
    return 0.0
