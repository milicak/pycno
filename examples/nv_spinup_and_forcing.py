"""
Channel-basin model: spin-up, then two northern forcing experiments.

    python examples/nv_spinup_and_forcing.py [output_dir]

1. Spin up 3000 years with the default (steady) forcing.
2. Freshwater pulse: 0.1 Sv into the northern column for 500 years,
   applied as a surface buoyancy flux.
3. Periodic northern surface buoyancy: +-1 degC equivalent with a
   1500-year period, plus red noise. A first, simple step towards
   Dansgaard-Oeschger-type forcing.
"""

import copy
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

from pycno.nv import ChannelBasinModel, NVParameters, buoyancy_from_temperature, freshwater_to_buoyancy_flux  # noqa: E402
from pycno.nv.forcing import Constant, Pulses, RedNoise, Sinusoid  # noqa: E402
from pycno.nv.plotting import plot_overview  # noqa: E402

SV = 1e6
outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(".")
outdir.mkdir(parents=True, exist_ok=True)

# 1. Spin-up ------------------------------------------------------------------
p = NVParameters()
spun = ChannelBasinModel(p)
res = spun.run(3000)
print(f"spin-up : AMOC {res.amoc[-1] / SV:5.2f} Sv, SO upper cell {res.so_upper_cell[-1] / SV:5.2f} Sv, "
      f"AABW {res.aabw[-1] / SV:5.2f} Sv")
plot_overview(res, "Spin-up (default parameters)").savefig(outdir / "nv_spinup.png", dpi=120)

# 2. Freshwater pulse (times are model years since the start of the spin-up) ---
m = copy.deepcopy(spun)
B = freshwater_to_buoyancy_flux(0.1 * SV, p.north_area)
m.p = p.copy(north_buoyancy_flux=Pulses([(3500, 4000)], B))
res = m.run(2000)
print(f"hosing  : AMOC min {res.amoc.min() / SV:5.2f} Sv, end {res.amoc[-1] / SV:5.2f} Sv")
plot_overview(res, "0.1 Sv freshwater pulse into the north, years 3500-4000",
              profile_index=int(abs(res.time - 3999).argmin())).savefig(outdir / "nv_hosing.png", dpi=120)

# 3. Periodic + stochastic northern surface buoyancy ---------------------------
m = copy.deepcopy(spun)
b0 = p.b_north_surface
m.p = p.copy(b_north_surface=Constant(b0)
             + Sinusoid(buoyancy_from_temperature(1.0), period=1500, phase=3000)
             + RedNoise(std=buoyancy_from_temperature(0.2), tau=20, seed=42))
res = m.run(6000)
print(f"periodic: AMOC range {res.amoc.min() / SV:5.2f} - {res.amoc.max() / SV:5.2f} Sv")
plot_overview(res, "Periodic (1500 yr) + red-noise northern surface buoyancy").savefig(outdir / "nv_periodic.png", dpi=120)
