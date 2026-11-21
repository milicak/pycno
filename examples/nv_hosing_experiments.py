"""
Freshwater (hosing) experiments with the channel-basin model in T/S mode.

    python examples/nv_hosing_experiments.py OUTPUT_DIR [EXCHANGE_SV EXCHANGE_DEPTH_M]

Saves the results as .npz files in OUTPUT_DIR; make the figures with
``examples/nv_hosing_plots.py OUTPUT_DIR``. Takes about 15 minutes.

The optional arguments switch on the two-way basin-north exchange
(``north_exchange`` in Sv, ``north_exchange_depth`` in m), e.g. ``5 300``.

All hosing is compensated (``compensate_hosing=True``): the salt removed in
the north is added back over the basin, so total salt is conserved.

Experiments (model years; spin-up = years 0-3000)
1. spin-up      : 3000 years with T and S restored at the surface
2. control      : 3000 years under mixed boundary conditions (S flux fixed
                  to the flux diagnosed at the end of the spin-up)
3. pulses       : 500-year freshwater pulses (years 3100-3600) of
                  0.05-0.3 Sv into the northern column, 3000 years in total
4. hysteresis   : freshwater flux ramped slowly 0 -> 0.4 -> -0.3 Sv
                  (0.02 Sv per 1000 years, 55000 years)
5. noise        : red-noise freshwater flux centred in the bistable range
                  found in 4; noise-induced transitions between the "on"
                  and "off" states, a basic D-O-type mechanism
"""

import copy
import json
import sys
import time
from pathlib import Path

import numpy as np

from pycno.nv import ChannelBasinModel, NVParameters
from pycno.nv.forcing import Constant, Pulses, Ramp, RedNoise

SV = 1e6
outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("hosing_output")
exchange = float(sys.argv[2]) * SV if len(sys.argv) > 2 else 0.0
exchange_depth = float(sys.argv[3]) if len(sys.argv) > 3 else None
outdir.mkdir(parents=True, exist_ok=True)


def log(msg):
    print(f"[{time.strftime('%H:%M:%S')}] {msg}", flush=True)


# 1. Spin-up with restoring, then switch to mixed boundary conditions --------
params = NVParameters(tracers="ts", compensate_hosing=True,
                      north_exchange=exchange, north_exchange_depth=exchange_depth)
model = ChannelBasinModel(params)
model.run(3000).save(outdir / "spinup.npz")
flux = model.switch_to_mixed_boundary_conditions()
log(f"spin-up done, AMOC {model.overturning()[0].max() / SV:.2f} Sv; diagnosed salt flux {flux}")

# 2. Control ----------------------------------------------------------------
copy.deepcopy(model).run(3000).save(outdir / "control.npz")
log("control done")

# 3. Pulses -----------------------------------------------------------------
for F in [0.05, 0.1, 0.15, 0.2, 0.3]:
    m = copy.deepcopy(model)
    m.p = m.p.copy(freshwater_flux_north=Pulses([(3100, 3600)], F * SV))
    r = m.run(3000)
    r.save(outdir / f"pulse_{F:.2f}Sv.npz")
    log(f"pulse {F:.2f} Sv: AMOC min {r.amoc.min() / SV:.2f}, final {r.amoc[-1] / SV:.2f} Sv")

# 4. Hysteresis -------------------------------------------------------------
m = copy.deepcopy(model)
t0 = m.t_years
m.p = m.p.copy(freshwater_flux_north=Ramp(t0, t0 + 20000, 0.0, 0.4 * SV)
               + Ramp(t0 + 20000, t0 + 55000, 0.0, -0.7 * SV))
r = m.run(55000)
r.save(outdir / "hysteresis.npz")
fw, amoc = r.freshwater_flux_north / SV, r.amoc / SV
turn = int(np.argmax(fw))
off = np.nonzero(amoc[:turn] < 3)[0]
on = np.nonzero(amoc[turn:] > 8)[0]
F_collapse = float(fw[off[0]]) if off.size else None
F_recover = float(fw[turn + on[0]]) if on.size else None
log(f"hysteresis done: collapse at {F_collapse} Sv, recovery at {F_recover} Sv")

# 5. Noise in the bistable range ---------------------------------------------
if F_collapse is not None:
    lower = F_recover if F_recover is not None else F_collapse - 0.1
    mean, std = 0.5 * (F_collapse + lower), max(0.25 * (F_collapse - lower), 0.03)
    m = copy.deepcopy(model)
    m.p = m.p.copy(freshwater_flux_north=Constant(mean * SV)
                   + RedNoise(std=std * SV, tau=50, seed=7, length_years=30000))
    r = m.run(20000)
    r.save(outdir / "noise.npz")
    log(f"noise (mean {mean:.3f} Sv, std {std:.3f} Sv) done: AMOC range {r.amoc.min() / SV:.2f}-{r.amoc.max() / SV:.2f} Sv")
else:
    mean = std = None
json.dump(dict(exchange_Sv=exchange / SV, exchange_depth_m=exchange_depth, F_collapse=F_collapse,
               F_recover=F_recover, noise_mean=mean, noise_std=std), open(outdir / "summary.json", "w"), indent=1)
