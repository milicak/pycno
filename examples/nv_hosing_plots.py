"""
Figures for the output of ``examples/nv_hosing_experiments.py``.

    python examples/nv_hosing_plots.py [output_dir]

Reads the .npz files in ``output_dir`` and writes PNG figures next to them.
"""

import json
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import numpy as np  # noqa: E402

from pycno.nv import NVResults  # noqa: E402
from pycno.nv.plotting import (  # noqa: E402
    plot_hysteresis,
    plot_noise,
    plot_overview,
    plot_pulse_sweep,
    plot_ts_profiles,
)

outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("hosing_output")
load = lambda name: NVResults.load(outdir / f"{name}.npz")  # noqa: E731
save = lambda fig, name: fig.savefig(outdir / f"{name}.png", dpi=120)  # noqa: E731

spinup = load("spinup")
control = load("control")
save(plot_overview(spinup.concatenate(control), "T/S mode: spin-up (restoring) + control (mixed BCs from year 3000)"), "fig_spinup_control")

pulses = {f"{p.stem.split('_')[1][:-2]} Sv": NVResults.load(p) for p in sorted(outdir.glob("pulse_*Sv.npz"))}
if pulses:
    pulses = {"control": control, **pulses}
    save(plot_pulse_sweep(pulses, window=(3100, 3600), title="500-year freshwater pulses into the north"), "fig_pulse_sweep")
    # details of the largest pulse that recovers and of the smallest that collapses
    for label, r in pulses.items():
        if label == "control":
            continue
        tag = label.replace(" ", "")
        save(plot_overview(r, f"Freshwater pulse {label}, years 3100-3600",
                           profile_index=int(np.abs(r.time - 3599).argmin())), f"fig_pulse_{tag}_overview")
        save(plot_ts_profiles(r, [3099, 3350, 3599, 4500, 6000],
                              ["before", "mid-pulse", "end of pulse", "+900 yr", "end"],
                              title=f"Profiles, freshwater pulse {label}"), f"fig_pulse_{tag}_profiles")

summary = json.load(open(outdir / "summary.json")) if (outdir / "summary.json").exists() else {}
if (outdir / "hysteresis.npz").exists():
    save(plot_hysteresis(load("hysteresis"), "Hysteresis: freshwater ramped 0 → 0.4 → −0.3 Sv (0.02 Sv/kyr)"), "fig_hysteresis")

if (outdir / "noise.npz").exists():
    save(plot_noise(load("noise"), f"Red-noise freshwater forcing: mean {summary.get('noise_mean', 0):.3f} Sv, "
                    f"std {summary.get('noise_std', 0):.3f} Sv, τ = 50 yr"), "fig_noise")

print("figures written to", outdir)
