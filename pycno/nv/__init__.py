"""
Channel-basin model of the overturning circulation (Nikurashin & Vallis type).

Quick start::

    from pycno.nv import ChannelBasinModel, NVParameters
    model = ChannelBasinModel(NVParameters())
    res = model.run(3000)
    print(res.amoc[-1] / 1e6, "Sv")

Modules
-------
parameters   parameters, units, buoyancy conversion helpers
forcing      time-dependent forcing building blocks (pulses, sinusoids, noise)
column       vertical grid and column numerics (advection, mixing)
overturning  Southern Ocean residual circulation and northern thermal wind
model        the coupled model, time stepping and output
plotting     standard figures
"""

from . import forcing
from .model import ChannelBasinModel, NVResults
from .parameters import (
    buoyancy_from_ts,
    thermal_expansion,
    NVParameters,
    buoyancy_from_salinity,
    buoyancy_from_temperature,
    freshwater_to_buoyancy_flux,
)

__all__ = [
    "ChannelBasinModel",
    "NVParameters",
    "NVResults",
    "buoyancy_from_salinity",
    "buoyancy_from_temperature",
    "buoyancy_from_ts",
    "thermal_expansion",
    "forcing",
    "freshwater_to_buoyancy_flux",
]
