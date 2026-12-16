"""
Southern Ocean channel options: meridional wind-stress profile and Ekman tapers.

    python examples/nv_so_options.py [OUTPUT_DIR]

T/S mode, default parameters, the reference-run protocol (3000-year spin-up with
restoring, switch to mixed boundary conditions, 3000-year control), with:

* reference         : uniform tau, no tapers
* tau_sin2          : tau(y) = tau_mean * 2 sin^2(pi y/L_c) (same channel mean)
* ekman_taper_100m  : Ekman transport tapered to zero at the surface over 100 m
* sill_1500m        : Ekman transport tapered to zero at the bottom over 1500 m
                      (a sill at 2500 m depth)
* all               : the three combined

Writes ``so_<case>.npz`` and ``fig_so_options.png`` to OUTPUT_DIR
(default figures/so_options).
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import ChannelBasinModel, NVParameters, NVResults  # noqa: E402
from pycno.nv.overturning import ekman_taper, mean_wind_stress  # noqa: E402
from pycno.nv.parameters import ALPHA_T, G  # noqa: E402

SV = 1e6


def sin2(eta):
    """Wind-stress shape peaking mid-channel, zero at both ends."""
    return np.sin(np.pi * eta) ** 2


CASES = {
    "reference": {},
    "tau_sin2": {"tau_profile": sin2},
    "ekman_taper_100m": {"ekman_taper_depth": 100.0},
    "sill_1500m": {"sill_height": 1500.0},
    "all": {"tau_profile": sin2, "ekman_taper_depth": 100.0, "sill_height": 1500.0},
}
LABELS = {
    "reference": "reference (uniform $\\tau$)",
    "tau_sin2": r"$\tau \propto \sin^2(\pi y/L_c)$",
    "ekman_taper_100m": r"Ekman taper $H_{Ek}$ = 100 m",
    "sill_1500m": r"sill taper $H_{sill}$ = 1500 m",
    "all": "all three",
}
COLORS = {"reference": "0.2", "tau_sin2": "tab:blue", "ekman_taper_100m": "tab:orange",
          "sill_1500m": "tab:green", "all": "tab:red"}


def run_case(args):
    name, outdir = args
    t0 = time.time()
    model = ChannelBasinModel(NVParameters(tracers="ts", **CASES[name]))
    spinup = model.run(3000)
    model.switch_to_mixed_boundary_conditions()
    res = spinup.concatenate(model.run(3000))
    res.save(Path(outdir) / f"so_{name}.npz")
    return name, time.time() - t0


def upper_cell(psi, z_f, below=200.0):
    return psi[-z_f >= below].max()


def nadw_depth(psi, z_f):
    k = int(np.argmax(psi))
    j = k + int(np.argmax(psi[k:] <= 0))
    return np.interp(0.0, [psi[j], psi[j - 1]], [-z_f[j], -z_f[j - 1]])


def plot(outdir):
    runs = {n: NVResults.load(outdir / f"so_{n}.npz") for n in CASES}
    p = NVParameters()
    fig = plt.figure(figsize=(13, 8.5))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.3])
    # (a) wind stress felt by each outcrop latitude and (b) Ekman taper
    a0 = fig.add_subplot(gs[0, 0])
    eta = np.linspace(0, 1, 201)
    a0.plot(eta, np.full_like(eta, p.tau), color=COLORS["reference"], lw=1.6, label=r"uniform $\tau$")
    a0.plot(eta, p.tau * sin2(eta) / (getattr(np, "trapezoid", None) or np.trapz)(sin2(eta), eta), color=COLORS["tau_sin2"], lw=1.6, label=r"$\tau(y)$, sin$^2$")
    a0.plot(eta, mean_wind_stress(p.tau, sin2, eta * p.channel_length, p.channel_length), color=COLORS["tau_sin2"],
            lw=1.2, ls="--", label=r"mean from $y_o$ to $L_c$")
    a0.set_xlabel("$y/L_c$")
    a0.set_ylabel(r"wind stress (N m$^{-2}$)")
    a0.set_title("(a) channel wind stress", loc="left", fontsize=10)
    a0.legend(frameon=False, fontsize=8)
    a1 = fig.add_subplot(gs[0, 1])
    z_f = runs["reference"].z_f
    for name, kw in [("ekman_taper_100m", dict(top_depth=100.0)), ("sill_1500m", dict(sill_height=1500.0))]:
        a1.plot(ekman_taper(z_f, p.H, **kw), z_f / 1000, color=COLORS[name], lw=1.6, label=LABELS[name])
    a1.set_xlabel("Ekman taper factor")
    a1.set_ylabel("depth (km)")
    a1.set_title("(b) Ekman tapers", loc="left", fontsize=10)
    a1.legend(frameon=False, fontsize=8, loc="center left")
    # (c) AMOC time series
    a2 = fig.add_subplot(gs[0, 2:])
    for n, r in runs.items():
        a2.plot(r.time, r.amoc / SV, color=COLORS[n], lw=1.6, label=LABELS[n])
    a2.axvline(3000, color="0.6", lw=0.8, ls=":")
    a2.set_ylim(0, None)
    a2.set_xlabel("time (years)")
    a2.set_ylabel("AMOC (Sv)")
    a2.set_title("(c) AMOC; mixed boundary conditions from year 3000", loc="left", fontsize=10)
    a2.legend(frameon=False, fontsize=8, ncol=2, loc="lower right")
    # (d-g) final profiles
    ax = [fig.add_subplot(gs[1, k]) for k in range(4)]
    for n, r in runs.items():
        c, lw = COLORS[n], 2.2 if n == "reference" else 1.5
        ax[0].plot(r.psi_N[-1] / SV, r.z_f / 1000, color=c, lw=lw)
        ax[1].plot(r.psi_S[-1] / SV, r.z_f / 1000, color=c, lw=lw)
        ax[2].plot(r.b_basin[-1] / (G * ALPHA_T), r.z / 1000, color=c, lw=lw)
        ax[3].plot(r.S_basin[-1], r.z / 1000, color=c, lw=lw)
    for a, t in zip(ax, [r"(d) $\psi_N$ (Sv)", r"(e) $\psi_S$ (Sv)", "(f) basin buoyancy (°C equiv.)", "(g) basin salinity (psu)"]):
        a.set_title(t, loc="left", fontsize=10)
        a.set_ylim(-p.H / 1000, 0)
    for a in ax[:2]:
        a.axvline(0, color="0.6", lw=0.6)
    ax[0].set_ylabel("depth (km)")
    for a in ax[1:]:
        a.tick_params(labelleft=False)
    for a in [a0, a1, a2, *ax]:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Southern Ocean channel options: wind-stress profile and Ekman tapers (T/S mode, year 6000)",
                 x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(outdir / "fig_so_options.png", dpi=150)
    plt.close(fig)

    print(f"{'case':18s} {'AMOC':>6s} {'upper':>6s} {'AABW':>6s} {'AMOC-up':>8s} {'NADW z':>7s} {'drift':>7s}")
    for n, r in runs.items():
        psiS, zf = r.psi_S[-1], r.z_f
        up = upper_cell(psiS, zf)
        m = r.time >= r.time[-1] - 1000
        drift = np.polyfit(r.time[m], r.amoc[m] / SV, 1)[0] * 1000
        print(f"{n:18s} {r.amoc[-1] / SV:6.2f} {up / SV:6.2f} {-psiS.min() / SV:6.2f} {(r.amoc[-1] - up) / SV:8.2f} "
              f"{nadw_depth(r.psi_N[-1], zf):7.0f} {drift:7.3f}")


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/so_options")
    outdir.mkdir(parents=True, exist_ok=True)
    if "--plot-only" not in sys.argv:
        with Pool(len(CASES)) as pool:
            for name, dt in pool.imap_unordered(run_case, [(n, str(outdir)) for n in CASES]):
                print(f"{name} done ({dt:.0f} s)", flush=True)
    plot(outdir)
