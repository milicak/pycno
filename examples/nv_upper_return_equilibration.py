"""
Does the channel salt box equilibrate with the upper-cell box return?

    python examples/nv_upper_return_equilibration.py [OUTPUT_DIR] [YEARS] [--plot-only]

Two-column D-O configuration (Roquet EOS at the surface, AABW -1.8 degC, brine
0.2 psu/degC, salt box, flux channel surface, 5 Sv / 300 m basin-north and
basin-subpolar exchanges). For three box closures

* ``relax``: weak box relaxation only (``tau_relax_S_channel`` = 1000 yr),
* ``upper``: upper-cell return with the box salinity only (``channel_box_upper_return``),
* ``upper+relax``: both,

and three cooling levels: 8000-year spin-up with restoring, switch to mixed
boundary conditions, then YEARS (default 20000) without noise. Writes
``eq_<closure>_dT<value>.npz`` and ``fig_upper_return_equilibration.png``.
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_sweep import params  # noqa: E402

from pycno.nv import ChannelBasinModel, NVResults  # noqa: E402
from pycno.nv.parameters import YEAR  # noqa: E402

SV = 1e6
SPINUP = 8000.0
COOLING = [-5.0, -5.5, -6.0]
CLOSURES = {
    "relax": dict(channel_box_upper_return=False, tau_relax_S_channel=1000 * YEAR),  # upper return is the default
    "upper": dict(channel_box_upper_return=True),
    "upper+relax": dict(channel_box_upper_return=True, tau_relax_S_channel=1000 * YEAR),
}


def run_case(args):
    name, dT, outdir, years = args
    t0 = time.time()
    p = params(dT, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True)
    m = ChannelBasinModel(p.copy(subpolar_exchange=5e6, subpolar_exchange_depth=300.0, **CLOSURES[name]))
    spin = m.run(SPINUP)
    m.switch_to_mixed_boundary_conditions()
    res = spin.concatenate(m.run(years))
    res.save(Path(outdir) / f"eq_{name}_dT{dT:+.2f}.npz")
    return name, dT, time.time() - t0


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/upper_return_eq")
    years = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 20000.0
    outdir.mkdir(parents=True, exist_ok=True)
    cases = [(n, c) for n in CLOSURES for c in COOLING]
    if "--plot-only" not in sys.argv:
        with Pool(6) as pool:
            for name, dT, dt in pool.imap_unordered(run_case, [(n, c, str(outdir), years) for n, c in cases]):
                print(f"{name:12s} dT {dT:+.2f}: {dt:.0f} s", flush=True)

    fig, axs = plt.subplots(4, len(COOLING), figsize=(13, 9), sharex=True, squeeze=False)
    colors = {"relax": "tab:blue", "upper": "tab:red", "upper+relax": "tab:green"}
    print(f"{'closure':12s} {'dT':>6s} {'Nordic':>7s} {'subpol':>7s} {'AABW':>6s} {'S_box end':>9s} "
          f"{'dS_box':>7s} {'dS_box/dt last 5kyr':>20s} {'dS_basin':>8s}")
    for j, c in enumerate(COOLING):
        for name in CLOSURES:
            r = NVResults.load(outdir / f"eq_{name}_dT{c:+.2f}.npz")
            m = r.time >= SPINUP
            t, Sb = r.time[m], r.S_channel_box[m]
            Sbas = r.S_basin[m].mean(axis=1)
            late = t >= t[-1] - 5000
            rate = np.polyfit(t[late], Sb[late], 1)[0] * 1000
            print(f"{name:12s} {c:+6.2f} {r.amoc_north[m][-1] / SV:7.2f} {r.amoc_subpolar[m][-1] / SV:7.2f} "
                  f"{r.aabw[m][-1] / SV:6.2f} {Sb[-1]:9.3f} {Sb[-1] - Sb[0]:+7.3f} {rate:+17.4f}/kyr {Sbas[-1] - Sbas[0]:+8.4f}")
            kw = dict(color=colors[name], lw=1, label=name)
            axs[0, j].plot(t, r.amoc_north[m] / SV, **kw)
            axs[1, j].plot(t, r.aabw[m] / SV, **kw)
            axs[2, j].plot(t, Sb, **kw)
            axs[3, j].plot(t, Sbas, **kw)
        axs[0, j].set_title(f"$\\Delta T$ = {c:+.2f} °C", fontsize=10)
    for i, lab in enumerate(["Nordic cell (Sv)", "AABW cell (Sv)", "box salinity (psu)", "basin mean S (psu)"]):
        axs[i, 0].set_ylabel(lab)
    for a in axs[-1]:
        a.set_xlabel("time (years)")
    axs[0, 0].legend(fontsize=8)
    fig.suptitle("Channel salt box closures, no noise (8000-yr restored spin-up, then mixed BCs)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(outdir / "fig_upper_return_equilibration.png", dpi=120)
