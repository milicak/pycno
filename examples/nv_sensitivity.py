"""
Parameter sensitivity of the channel-basin model in T/S mode.

    python examples/nv_sensitivity.py [OUTPUT_DIR] [GROUP ...]

GROUP is ``kappa_basin``, ``tau``, ``tau_visbeck``, ``tau_flux``, ``tau_flux_720d``
(default: all). Each case repeats the protocol
of the reference run with one parameter changed:

1. spin-up : 3000 years with surface T and S restored;
2. switch to mixed boundary conditions (salt flux diagnosed at year 3000);
3. control : 3000 years with no freshwater forcing.

Cases (the default value is included in each group as the reference)
* kappa_basin : diapycnal diffusivity of the basin column 3e-6, 1e-5, 3e-5
          (default), 1e-4, 3e-4 m^2/s, i.e. one order of magnitude either side in
          half-decade steps; the northern column keeps kappa_north = 3e-5;
* tau   : Southern Ocean wind stress 0.05, 0.075, 0.1 (default), 0.125, 0.15 N/m^2,
          i.e. -50 % to +50 % in steps of 25 %, with constant K_gm = 800 m^2/s;
* tau_visbeck : the same wind stresses with the Visbeck eddy diffusivity
          (``eddy_closure='visbeck'``);
* tau_flux : the same wind stresses with a prognostic channel surface buoyancy
          (``channel_surface='flux'``, restoring time 120 days);
* tau_flux_720d : as tau_flux with a 720-day restoring time (weaker air-sea
          coupling).

Writes ``<group>_<value>.npz`` (spin-up + control joined) to
OUTPUT_DIR/<group>/; make the figures with ``examples/nv_sensitivity_plots.py``.
The cases run in parallel; each takes about a minute.
"""

import sys
import time
import warnings
from multiprocessing import Pool
from pathlib import Path

from pycno.nv import ChannelBasinModel, NVParameters
from pycno.nv.parameters import DAY

#: group -> (parameter varied, values, other parameters)
CASES = {
    "kappa_basin": ("kappa_basin", [3e-6, 1e-5, 3e-5, 1e-4, 3e-4], {}),
    "tau": ("tau", [0.05, 0.075, 0.1, 0.125, 0.15], {}),
    "tau_visbeck": ("tau", [0.05, 0.075, 0.1, 0.125, 0.15], {"eddy_closure": "visbeck"}),
    "tau_flux": ("tau", [0.05, 0.075, 0.1, 0.125, 0.15], {"channel_surface": "flux"}),
    "tau_flux_720d": ("tau", [0.05, 0.075, 0.1, 0.125, 0.15],
                      {"channel_surface": "flux", "channel_restore_time": 720 * DAY}),
}


def run_case(args):
    group, value, outdir = args
    name, _, extra = CASES[group]
    t0 = time.time()
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter("always")
        model = ChannelBasinModel(NVParameters(tracers="ts", **extra, **{name: value}))
        spinup = model.run(3000)
        model.switch_to_mixed_boundary_conditions()
        control = model.run(3000)
    res = spinup.concatenate(control)
    path = Path(outdir) / group / f"{group}_{value:g}.npz"
    res.save(path)
    msgs = sorted({str(w.message) for w in caught})
    return (f"{group}={value:g}: AMOC {res.amoc[-1] / 1e6:5.2f} Sv, SO upper {res.so_upper_cell[-1] / 1e6:5.2f} Sv, "
            f"AABW {res.aabw[-1] / 1e6:5.2f} Sv ({time.time() - t0:.0f} s)" + "".join(f"\n    warning: {m}" for m in msgs))


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures")
    groups = sys.argv[2:] or list(CASES)
    jobs = []
    for group in groups:
        (outdir / group).mkdir(parents=True, exist_ok=True)
        jobs += [(group, v, str(outdir)) for v in CASES[group][1]]
    with Pool(min(len(jobs), 6)) as pool:
        for line in pool.imap_unordered(run_case, jobs):
            print(line, flush=True)
