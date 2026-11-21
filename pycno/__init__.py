"""
pycno - an idealized pycnocline box model of the Atlantic overturning.

Python port of the original MATLAB scripts (see ``matlab_legacy/``), based on
Gnanadesikan (1999) and Ehlert & Levermann (2014).

Quick start::

    from pycno import BoxModel, ehlert_levermann_2014, SV
    res = BoxModel(ehlert_levermann_2014()).run()
    print(res.phi_N[-1] / SV, "Sv")

Modules
-------
parameters  model parameters, units and presets
physics     equation of state, diffusivity closures, transports
model       state, tendencies, time stepping and output
forcing     freshwater (hosing) scenarios
plotting    standard figures
"""

from .forcing import PulseHosing, no_hosing
from .model import BoxModel, Results, State, run
from .parameters import DAY, SV, YEAR, Parameters, ehlert_levermann_2014, southern_sinking_aabw

__all__ = [
    "BoxModel",
    "Parameters",
    "PulseHosing",
    "Results",
    "State",
    "SV",
    "DAY",
    "YEAR",
    "ehlert_levermann_2014",
    "no_hosing",
    "run",
    "southern_sinking_aabw",
]
