"""
Time-dependent forcing for the channel-basin model.

Any forcing parameter of :class:`pycno.nv.NVParameters` (surface buoyancies,
surface buoyancy flux, wind stress, ...) can be either a number or a
*forcing function* ``f(t_years) -> value``. This module provides building
blocks for forcing functions. They can be added together and scaled::

    from pycno.nv.forcing import Constant, Sinusoid, Pulses, RedNoise

    # mean northern surface buoyancy + 1500-year cycle + red noise
    b_north = Constant(0.004) + Sinusoid(amplitude=0.002, period=1500) \
              + RedNoise(std=5e-4, tau=50, seed=1)

The functions are evaluated at the start of every time step.

Units are those of the parameter they are used for (buoyancy: m/s^2,
buoyancy flux: m^2/s^3, wind stress: N/m^2). Use
:func:`pycno.nv.parameters.freshwater_to_buoyancy_flux` to turn a freshwater
flux in Sv into a buoyancy flux.
"""

from __future__ import annotations

import math
from typing import Callable, Sequence, Tuple, Union

import numpy as np

ForcingLike = Union[float, Callable[[float], float]]


def evaluate(x: ForcingLike, t_years: float) -> float:
    """Value of a forcing parameter: ``x(t_years)`` if callable, else ``x``."""
    return float(x(t_years)) if callable(x) else float(x)


class Forcing:
    """Base class: a function of time in years. Supports ``+``, ``-`` and ``*``."""

    def __call__(self, t_years: float) -> float:  # pragma: no cover - abstract
        raise NotImplementedError

    def __add__(self, other):
        return _Combined(self, _as_forcing(other), np.add)

    __radd__ = __add__

    def __sub__(self, other):
        return _Combined(self, _as_forcing(other), np.subtract)

    def __rsub__(self, other):
        return _Combined(_as_forcing(other), self, np.subtract)

    def __mul__(self, other):
        return _Combined(self, _as_forcing(other), np.multiply)

    __rmul__ = __mul__


class _Combined(Forcing):
    def __init__(self, a, b, op):
        self.a, self.b, self.op = a, b, op

    def __call__(self, t_years):
        return self.op(self.a(t_years), self.b(t_years))


class _FromCallable(Forcing):
    def __init__(self, f):
        self.f = f

    def __call__(self, t_years):
        return self.f(t_years)


def _as_forcing(x) -> Forcing:
    if isinstance(x, Forcing):
        return x
    if callable(x):
        return _FromCallable(x)
    return Constant(float(x))


class Constant(Forcing):
    """Constant value."""

    def __init__(self, value: float):
        self.value = value

    def __call__(self, t_years):
        return self.value


class Sinusoid(Forcing):
    """``amplitude * sin(2 pi (t - phase) / period)``. ``period`` and ``phase`` in years."""

    def __init__(self, amplitude: float, period: float, phase: float = 0.0):
        self.amplitude, self.period, self.phase = amplitude, period, phase

    def __call__(self, t_years):
        return self.amplitude * math.sin(2 * math.pi * (t_years - self.phase) / self.period)


class Pulses(Forcing):
    """Value ``amplitude`` for ``start <= t < end`` for each (start, end) window, 0 otherwise."""

    def __init__(self, windows: Sequence[Tuple[float, float]], amplitude: float):
        self.windows, self.amplitude = list(windows), amplitude

    def __call__(self, t_years):
        return self.amplitude if any(a <= t_years < b for a, b in self.windows) else 0.0


class Ramp(Forcing):
    """Linear change from ``start_value`` at ``t_start`` to ``end_value`` at ``t_end``.

    Constant outside that interval. Useful for slow hysteresis experiments.
    """

    def __init__(self, t_start: float, t_end: float, start_value: float, end_value: float):
        self.t0, self.t1, self.v0, self.v1 = t_start, t_end, start_value, end_value

    def __call__(self, t_years):
        if t_years <= self.t0:
            return self.v0
        if t_years >= self.t1:
            return self.v1
        return self.v0 + (self.v1 - self.v0) * (t_years - self.t0) / (self.t1 - self.t0)


class RedNoise(Forcing):
    """AR(1) red noise with standard deviation ``std`` and e-folding time ``tau`` (years).

    The noise is generated on a fixed time grid (``dt_years``) and held
    constant within each interval, so its statistics do not depend on the
    model time step. The sequence is reproducible for a given ``seed``.
    """

    def __init__(self, std: float, tau: float, dt_years: float = 1.0, seed: int | None = None, length_years: float = 1e5):
        self.std, self.tau, self.dt = std, tau, dt_years
        n = int(length_years / dt_years) + 1
        rng = np.random.default_rng(seed)
        a = math.exp(-dt_years / tau)
        x = np.empty(n)
        x[0] = rng.normal(0.0, std)
        innov = rng.normal(0.0, std * math.sqrt(1 - a * a), size=n)
        for i in range(1, n):
            x[i] = a * x[i - 1] + innov[i]
        self.series = x

    def __call__(self, t_years):
        i = int(t_years // self.dt)
        return float(self.series[min(max(i, 0), len(self.series) - 1)])
