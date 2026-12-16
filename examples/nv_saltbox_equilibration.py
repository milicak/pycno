"""
Does the channel salt box equilibrate under mixed boundary conditions?

    python examples/nv_saltbox_equilibration.py [OUTPUT_DIR] [YEARS] [--eos-ref Z] [--brine B] [--plot-only]

Configuration of the D-O sweeps (``examples/nv_do_sweep.py``: nonlinear EOS, sea ice,
northern T restoring 125 days) with the channel salt box, the flux channel surface
and cold AABW (-1.8 degC, so that AABW is denser than the northern deep water). For
two basin-north exchanges (2 Sv, d = 100 m; 5 Sv, d = 300 m) and three cooling levels:
3000-year spin-up with restoring, switch to mixed boundary conditions, then YEARS
(default 20000) without noise. ``--eos-ref Z``: reference depth of the EOS (m);
``--brine B``: AABW brine excess per degree of cooling (psu/degC). Writes ``eq_<exchange>_dT<value>.npz`` and
``fig_saltbox_equilibration.png`` (AMOC, abyssal cell, box and basin salinity).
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

SV = 1e6
EXCHANGES = {"2Sv": (2.0, 100.0), "5Sv": (5.0, 300.0)}
COOLING = [0.0, -2.5, -3.0]


def run_case(args):
    name, dT, outdir, years, eos_ref, brine = args
    t0 = time.time()
    m = ChannelBasinModel(params(dT, "roquet", EXCHANGES[name], salt_box=True, flux_surface=True, aabw_T=-1.8,
                                 eos_ref=eos_ref, brine=brine).copy(channel_box_upper_return=False))  # the free box
    spin = m.run(3000)
    m.switch_to_mixed_boundary_conditions()
    res = spin.concatenate(m.run(years))
    res.save(Path(outdir) / f"eq_{name}_dT{dT:+.2f}.npz")
    return name, dT, time.time() - t0


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 and not sys.argv[1].startswith("--") else Path("figures/saltbox_eq")
    years = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 20000.0
    outdir.mkdir(parents=True, exist_ok=True)
    eos_ref = float(sys.argv[sys.argv.index("--eos-ref") + 1]) if "--eos-ref" in sys.argv else 0.0
    brine = float(sys.argv[sys.argv.index("--brine") + 1]) if "--brine" in sys.argv else 0.0
    cases = [(n, dT, str(outdir), years, eos_ref, brine) for n in EXCHANGES for dT in COOLING]
    if "--plot-only" not in sys.argv:
        with Pool(min(len(cases), 6)) as pool:
            for n, dT, dt in pool.imap_unordered(run_case, cases):
                print(f"{n} dT {dT:+.1f}: {dt:.0f} s", flush=True)

    fig, axs = plt.subplots(4, 1, figsize=(11, 10), sharex=True)
    colors = {0.0: "tab:green", -2.5: "tab:orange", -3.0: "tab:blue"}
    styles = {"2Sv": "-", "5Sv": "--"}
    print(f"{'case':>6s} {'dT':>5s} {'AMOC':>6s} {'AABW':>6s} {'S_box':>7s} {'dS_box/dt last 5 kyr':>21s} {'S_box drift':>11s}")
    for n, dT, *_ in cases:
        r = NVResults.load(outdir / f"eq_{n}_dT{dT:+.2f}.npz")
        kw = dict(color=colors[dT], ls=styles[n], lw=0.9, label=f"{n}, $\\Delta T$ = {dT:+.1f}")
        axs[0].plot(r.time, r.amoc / SV, **kw)
        axs[1].plot(r.time, r.aabw / SV, **kw)
        axs[2].plot(r.time, r.S_channel_box, **kw)
        axs[3].plot(r.time, r.S_basin.mean(axis=1), **kw)
        last = r.time >= r.time[-1] - 5000
        rate = np.polyfit(r.time[last], r.S_channel_box[last], 1)[0] * 1000
        i0 = np.argmin(abs(r.time - 3000))
        print(f"{n:>6s} {dT:+5.1f} {r.amoc[-1] / SV:6.2f} {r.aabw[-1] / SV:6.2f} {r.S_channel_box[-1]:7.3f} "
              f"{rate:+17.4f}/kyr {r.S_channel_box[-1] - r.S_channel_box[i0]:+11.3f}")
    for a, lab in zip(axs, ["AMOC (Sv)", "abyssal cell (Sv)", "box salinity $S_c$ (psu)", "basin mean S (psu)"]):
        a.set_ylabel(lab)
        a.axvline(3000, color="0.6", lw=0.6, ls=":")
        a.spines[["top", "right"]].set_visible(False)
    axs[0].legend(frameon=False, fontsize=8, ncol=2)
    axs[-1].set_xlabel("time (years); mixed boundary conditions after year 3000")
    fig.suptitle(f"Channel salt box under mixed boundary conditions (no noise, AABW at -1.8 °C, EOS reference {eos_ref:.0f} m, brine {brine} psu/°C)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(outdir / "fig_saltbox_equilibration.png", dpi=130)
