"""
Heinrich step 1: can freshwater into the subpolar column reach a full "off" AMOC?

    python examples/nv_heinrich_step1.py [OUTPUT_DIR] [--procs N] [--plot-only]

Base state: the baseline D-O configuration (two-column north, Roquet EOS, salt box with
the upper-cell return, flux channel surface, AABW -1.8 degC, brine 0.2 psu/degC, 5 Sv /
300 m exchanges) at Delta T = -6.5 degC, tau = 0.1 N/m^2, K_gm = 800 m^2/s, *without
noise*. Spin-up 8000 years restored, switch to mixed boundary conditions, then each case
is a deep copy of the spun-up model run for 3000 years with a compensated 500-year
freshwater pulse in years t0+100 ... t0+600 (t0 = end of the spin-up).

Cases (F in Sv):
  ctl          no hosing (spin-up A)
  H1a-H1e      subpolar column, F = 0.05, 0.10, 0.15, 0.20, 0.30
  H1f-H1g      Nordic column, F = 0.10, 0.20
  H1h-H1i      split 50/50 between the two, F = 0.10, 0.20 in total
  ctl_si       no hosing with subpolar sea ice (spin-up B)
  H1j-H1l      subpolar column, F = 0.10, 0.20, 0.30, with subpolar sea ice

The subpolar sea-ice cases need their own spin-up (B, ``subpolar_sea_ice=True``): at
Delta T = -6.5 degC the subpolar target (-0.5 degC) is already below the sea-ice
threshold, so turning the ice on in a copy of spin-up A would itself shock the state.

Each case writes ``<case>.npz`` with yearly series: total AMOC, Nordic and subpolar
cells, AABW cell, Nordic and subpolar mixed-layer depths, basin T(z), S(z), subpolar
surface T and S, box salinity. ``fig_heinrich_step1.png`` and a summary table follow.
"""

import copy
import pickle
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

from pycno.nv import ChannelBasinModel  # noqa: E402
from pycno.nv.forcing import Pulses  # noqa: E402

SV = 1e6
SPINUP, YEARS, DT = 8000.0, 3000.0, -6.5
PULSE = (SPINUP + 100.0, SPINUP + 600.0)
CASES = {  # name: (spin-up, subpolar F, Nordic F) in Sv
    "ctl": ("A", 0.0, 0.0),
    "H1a": ("A", 0.05, 0.0), "H1b": ("A", 0.10, 0.0), "H1c": ("A", 0.15, 0.0),
    "H1d": ("A", 0.20, 0.0), "H1e": ("A", 0.30, 0.0),
    "H1f": ("A", 0.0, 0.10), "H1g": ("A", 0.0, 0.20),
    "H1h": ("A", 0.05, 0.05), "H1i": ("A", 0.10, 0.10),
    "ctl_si": ("B", 0.0, 0.0),
    "H1j": ("B", 0.10, 0.0), "H1k": ("B", 0.20, 0.0), "H1l": ("B", 0.30, 0.0),
}


def base_params(spin):
    p = params(DT, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True)
    return p.copy(subpolar_exchange=5e6, subpolar_exchange_depth=300.0, compensate_hosing=True,
                  subpolar_sea_ice=(spin == "B"))


def mld(z_f, b, threshold=2e-5):
    return (np.abs(b - b[:, :1]) < threshold).sum(axis=1) * abs(z_f[1] - z_f[0])


def spin_up(args):
    spin, outdir = args
    t0 = time.time()
    m = ChannelBasinModel(base_params(spin))
    m.run(SPINUP)
    m.switch_to_mixed_boundary_conditions()
    with open(Path(outdir) / f"spinup_{spin}.pkl", "wb") as f:
        pickle.dump(m, f)
    return spin, time.time() - t0


def run_case(args):
    name, outdir = args
    spin, f_sp, f_n = CASES[name]
    t0 = time.time()
    with open(Path(outdir) / f"spinup_{spin}.pkl", "rb") as f:
        m = copy.deepcopy(pickle.load(f))
    m.p = m.p.copy(freshwater_flux_subpolar=Pulses([PULSE], f_sp * SV) if f_sp else 0.0,
                   freshwater_flux_north=Pulses([PULSE], f_n * SV) if f_n else 0.0)
    r = m.run(YEARS)
    np.savez_compressed(Path(outdir) / f"{name}.npz", time=r.time, z=r.z, F_subpolar=f_sp, F_north=f_n,
                        amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar, aabw=r.aabw,
                        mld_north=mld(r.z_f, r.b_north), mld_subpolar=mld(r.z_f, r.b_subpolar),
                        T_basin=r.T_basin, S_basin=r.S_basin, T_subpolar_top=r.T_subpolar[:, 0],
                        S_subpolar_top=r.S_subpolar[:, 0], S_channel_box=r.S_channel_box)
    return name, time.time() - t0


def summary(d):
    t = d["time"]
    pre = (t >= PULSE[0] - 100) & (t < PULSE[0])
    dur = (t >= PULSE[0]) & (t < PULSE[1])
    end = t >= t[-1] - 200
    mid = (d["z"] <= -500) & (d["z"] >= -1500)
    Tmid = d["T_basin"][:, mid].mean(axis=1)
    return dict(amoc_pre=d["amoc"][pre].mean() / SV, sub_pre=d["amoc_subpolar"][pre].mean() / SV,
                nor_pre=d["amoc_north"][pre].mean() / SV,
                amoc_min=d["amoc"][dur].min() / SV, sub_min=d["amoc_subpolar"][dur].min() / SV,
                nor_min=d["amoc_north"][dur].min() / SV,
                amoc_end=d["amoc"][end].mean() / SV, sub_end=d["amoc_subpolar"][end].mean() / SV,
                nor_end=d["amoc_north"][end].mean() / SV, aabw_max=d["aabw"][dur].max() / SV,
                dTmid=Tmid[dur].max() - Tmid[pre].mean(), dSbox=d["S_channel_box"][-1] - d["S_channel_box"][0])


if __name__ == "__main__":
    argv = sys.argv[1:]
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/heinrich_step1")
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 6
    outdir.mkdir(parents=True, exist_ok=True)
    if "--plot-only" not in argv:
        with Pool(min(procs, len(CASES))) as pool:
            for spin, dt in pool.imap_unordered(spin_up, [("A", str(outdir)), ("B", str(outdir))]):
                print(f"spin-up {spin}: {dt:.0f} s", flush=True)
            for name, dt in pool.imap_unordered(run_case, [(n, str(outdir)) for n in CASES]):
                print(f"{name}: {dt:.0f} s", flush=True)

    D = {n: np.load(outdir / f"{n}.npz") for n in CASES}
    print(f"\n{'case':7s} {'F_sp':>5s} {'F_N':>5s} | {'AMOC':>5s} {'subp':>5s} {'Nord':>5s} before | "
          f"{'AMOC':>5s} {'subp':>5s} {'Nord':>5s} min in pulse | {'AMOC':>5s} {'subp':>5s} {'Nord':>5s} last 200 yr | "
          f"{'AABW max':>8s} {'dT 500-1500 m':>13s} {'dS box':>7s}")
    for n, d in D.items():
        s = summary(d)
        print(f"{n:7s} {float(d['F_subpolar']):5.2f} {float(d['F_north']):5.2f} | {s['amoc_pre']:5.1f} {s['sub_pre']:5.1f} "
              f"{s['nor_pre']:5.1f}        | {s['amoc_min']:5.1f} {s['sub_min']:5.1f} {s['nor_min']:5.1f}              | "
              f"{s['amoc_end']:5.1f} {s['sub_end']:5.1f} {s['nor_end']:5.1f}             | {s['aabw_max']:8.1f} "
              f"{s['dTmid']:+13.2f} {s['dSbox']:+7.3f}")

    groups = [("Subpolar hosing", ["ctl", "H1a", "H1b", "H1c", "H1d", "H1e"]),
              ("Nordic and split hosing", ["ctl", "H1f", "H1g", "H1h", "H1i"]),
              ("Subpolar hosing, subpolar sea ice", ["ctl_si", "H1j", "H1k", "H1l"])]
    rows = [("amoc", "total AMOC (Sv)"), ("amoc_subpolar", "subpolar cell (Sv)"),
            ("amoc_north", "Nordic cell (Sv)"), ("aabw", "AABW cell (Sv)")]
    fig, axs = plt.subplots(len(rows) + 1, 3, figsize=(14, 11), sharex=True)
    for j, (title, names) in enumerate(groups):
        for k, n in enumerate(names):
            d = D[n]
            t = d["time"] - SPINUP
            label = n if n.startswith("ctl") else f"{n}: {float(d['F_subpolar']):.2f} / {float(d['F_north']):.2f} Sv"
            kw = dict(color=plt.cm.viridis(k / max(len(names) - 1, 1)), lw=1, label=label)
            for i, (key, _) in enumerate(rows):
                axs[i, j].plot(t, d[key] / SV, **kw)
            mid = (d["z"] <= -500) & (d["z"] >= -1500)
            axs[-1, j].plot(t, d["T_basin"][:, mid].mean(axis=1), **kw)
        axs[0, j].set_title(title, fontsize=10)
        axs[0, j].legend(fontsize=7, title="case: F subpolar / Nordic", title_fontsize=7)
        for a in axs[:, j]:
            a.axvspan(PULSE[0] - SPINUP, PULSE[1] - SPINUP, color="0.9", zorder=0)
        axs[-1, j].set_xlabel("years after the switch to mixed BCs")
    for i, (_, lab) in enumerate(rows):
        axs[i, 0].set_ylabel(lab)
    axs[-1, 0].set_ylabel("basin T, 500-1500 m (°C)")
    axs[1, 0].axhline(1.0, color="k", lw=0.5, ls=":")
    fig.suptitle(f"Heinrich step 1: 500-yr compensated pulses at ΔT = {DT:+.1f} °C, no noise (grey: pulse)",
                 x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(outdir / "fig_heinrich_step1.png", dpi=120)
