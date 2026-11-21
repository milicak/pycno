"""
Figures for the output of ``examples/nv_sensitivity.py``.

    python examples/nv_sensitivity_plots.py [OUTPUT_DIR] [GROUP ...]

For each group (``kappa_basin``, ``tau``) writes to OUTPUT_DIR/<group>/:

* ``fig_<group>_overview.png``: AMOC time series and final profiles of
  psi_N, psi_S, basin/north buoyancy, basin T and S;
* ``fig_<group>_summary.png``: equilibrium metrics against the parameter.

and prints a table of the metrics (also saved as ``summary_<group>.csv``).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import NVResults  # noqa: E402
from pycno.nv.column import Grid  # noqa: E402
from pycno.nv.overturning import isopycnal_slope, visbeck_diffusivity  # noqa: E402
from pycno.nv.parameters import ALPHA_T, G, NVParameters, buoyancy_from_ts  # noqa: E402

SV = 1e6
DEFAULTS = {"kappa_basin": 3e-5, "tau": 0.1, "tau_visbeck": 0.1, "tau_flux": 0.1, "tau_flux_720d": 0.1}
LABELS = {
    "kappa_basin": (r"$\kappa_{basin}$", r"basin diffusivity $\kappa_{basin}$ (m$^2$ s$^{-1}$)",
                    lambda v: rf"$\kappa_{{basin}}$ = {v:.0e}".replace("e-0", "e-")),
    "tau": (r"$\tau$", r"Southern Ocean wind stress $\tau$ (N m$^{-2}$)", lambda v: rf"$\tau$ = {v:g}"),
    "tau_visbeck": (r"$\tau$ with Visbeck $K$", r"Southern Ocean wind stress $\tau$ (N m$^{-2}$)",
                    lambda v: rf"$\tau$ = {v:g}"),
    "tau_flux": (r"$\tau$ with flux channel surface ($\tau_s$ = 120 d)", r"Southern Ocean wind stress $\tau$ (N m$^{-2}$)",
                 lambda v: rf"$\tau$ = {v:g}"),
    "tau_flux_720d": (r"$\tau$ with flux channel surface ($\tau_s$ = 720 d)",
                      r"Southern Ocean wind stress $\tau$ (N m$^{-2}$)", lambda v: rf"$\tau$ = {v:g}"),
}
INK, MUTED = "0.15", "0.5"


def to_degC(b):
    return b / (G * ALPHA_T)


def nadw_depth(res, i=-1):
    """Depth (m) where psi_N changes sign below its maximum (base of the NADW cell)."""
    psi, z = res.psi_N[i], -res.z_f
    k = int(np.argmax(psi))
    below = np.nonzero(psi[k:] <= 0)[0]
    if not below.size:
        return np.nan
    j = k + below[0]
    return np.interp(0.0, [psi[j], psi[j - 1]], [z[j], z[j - 1]])


def upper_cell(res, i=-1, below=200.0):
    """Southern Ocean upper cell: maximum of psi_S below ``below`` m (m^3/s).

    The top one or two levels are left out because the outcrop mapping is
    least reliable there (isopycnals outcropping at the northern edge of the
    channel), which can give a spurious near-surface maximum.
    """
    return res.psi_S[i][-res.z_f >= below].max()


def pycnocline_depth(res, i=-1):
    """Buoyancy-weighted depth of the basin stratification, sum((b-b_bot)|z|)/sum(b-b_bot), m."""
    db = res.b_basin[i] - res.b_basin[i, -1]
    return float(np.sum(db * -res.z) / np.sum(db))


def drift(series, time, years=1000):
    """Linear trend over the last ``years`` years, per 1000 years."""
    m = time >= time[-1] - years
    return np.polyfit(time[m], series[m], 1)[0] * 1000


def metrics(res):
    return {
        "AMOC (Sv)": res.amoc[-1] / SV,
        "SO upper cell (Sv)": upper_cell(res) / SV,
        "AABW cell (Sv)": res.aabw[-1] / SV,
        "AMOC - SO upper cell (Sv)": (res.amoc[-1] - upper_cell(res)) / SV,
        "NADW cell depth (m)": nadw_depth(res),
        "pycnocline depth (m)": pycnocline_depth(res),
        "AMOC drift (Sv/kyr)": drift(res.amoc / SV, res.time),
    }


def load_group(group, outdir):
    files = sorted((outdir / group).glob(f"{group}_*.npz"), key=lambda p: float(p.stem.rsplit("_", 1)[1]))
    return [float(p.stem.rsplit("_", 1)[1]) for p in files], [NVResults.load(p) for p in files]


def visbeck_profile(res, i=-1):
    """Visbeck K(z) (m^2/s) at the faces for a T/S-mode result with default parameters."""
    p = NVParameters(tracers="ts", eddy_closure="visbeck")
    grid = Grid(p.H, p.nz)
    b = res.b_basin[i]
    slope = isopycnal_slope(grid, b, length=p.channel_length, b_south=buoyancy_from_ts(p.T_channel_south, p.S_channel_south),
                            b_north=b[0], min_outcrop_distance=p.min_outcrop_distance)
    return visbeck_diffusivity(grid, b, slope, alpha=p.visbeck_alpha, length=p.visbeck_length, K_min=p.K_gm_min,
                               K_max=p.K_gm_max, depth=p.visbeck_depth)


TAU_SETS = {  # group -> (label, colour); colours in fixed order
    "tau": ("constant $K_{gm}$, prescribed surface", "0.35"),
    "tau_visbeck": ("Visbeck $K$", "tab:blue"),
    "tau_flux": (r"flux surface, $\tau_s$ = 120 d", "tab:orange"),
    "tau_flux_720d": (r"flux surface, $\tau_s$ = 720 d", "tab:green"),
}


def plot_closure_comparison(outdir):
    """Wind-stress sensitivity for all available channel closures."""
    p = NVParameters()
    data = {g: load_group(g, outdir) for g in TAU_SETS if (outdir / g).is_dir() and any((outdir / g).glob("*.npz"))}
    fig, axs = plt.subplots(2, 3, figsize=(12.5, 7))
    keys = ["AMOC (Sv)", "SO upper cell (Sv)", "AABW cell (Sv)", "AMOC - SO upper cell (Sv)", "NADW cell depth (m)"]
    for g, (values, runs) in data.items():
        label, color = TAU_SETS[g]
        rows = [metrics(r) for r in runs]
        for a, key in zip(axs.flat, keys):
            a.plot(values, [row[key] for row in rows], color=color, lw=1.6, marker="o", ms=6, mec="white", mew=1.2,
                   label=label)
    tau = np.linspace(0.05, 0.15, 3)
    axs[0, 1].plot(tau, p.channel_width * tau / (p.rho0 * p.f_channel) / SV, color=MUTED, lw=1, ls="--",
                   label=r"Ekman $W_c\tau/(\rho_0 f)$")
    for a, key in zip(axs.flat, keys):
        a.set_title(key.replace("AMOC - SO upper cell", "AMOC $-$ SO upper cell"), loc="left", fontsize=10)
    axs[0, 0].legend(frameon=False, fontsize=8)
    axs[0, 1].legend(frameon=False, fontsize=8, handles=axs[0, 1].get_lines()[-1:])
    # sixth panel: upper-cell sensitivity relative to the Ekman change
    a = axs[1, 2]
    ek = p.channel_width / (p.rho0 * p.f_channel) / SV  # Sv per (N/m^2)
    names = []
    for i, (g, (values, runs)) in enumerate(data.items()):
        label, color = TAU_SETS[g]
        up = np.array([metrics(r)["SO upper cell (Sv)"] for r in runs])
        frac = np.polyfit(values, up, 1)[0] / ek
        a.bar(i, frac, color=color, width=0.6)
        a.text(i, frac + 0.01, f"{frac:.2f}", ha="center", va="bottom", fontsize=9, color=INK)
        names.append(label.replace(", ", ",\n"))
    a.set_xticks(range(len(names)), names, fontsize=7.5)
    a.set_ylim(0, 1.1)
    a.axhline(1, color=MUTED, lw=0.8, ls="--")
    a.set_title(r"d(upper cell)/d$\tau$ relative to Ekman", loc="left", fontsize=10)
    for a in axs[1, :2]:
        a.set_xlabel(r"Southern Ocean wind stress $\tau$ (N m$^{-2}$)")
    for a in axs.flat:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Wind-stress sensitivity for different channel closures (equilibrium at year 6000)",
                 x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    out = outdir / "tau_comparison"
    out.mkdir(exist_ok=True)
    fig.savefig(out / "fig_tau_closure_comparison.png", dpi=150)
    plt.close(fig)


def plot_group(group, outdir):
    values, runs = load_group(group, outdir)
    sym, axis_label, case_label = LABELS[group]
    colors = plt.cm.Blues(np.linspace(0.4, 1.0, len(runs)))
    style = lambda v: dict(lw=2.6 if np.isclose(v, DEFAULTS[group]) else 1.6)  # noqa: E731
    label = lambda v: case_label(v) + (" (default)" if np.isclose(v, DEFAULTS[group]) else "")  # noqa: E731

    # ---- overview ---------------------------------------------------------
    fig = plt.figure(figsize=(13, 8.5))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.35])
    a_t = fig.add_subplot(gs[0, :])
    prof = [fig.add_subplot(gs[1, k]) for k in range(4)]
    for v, r, c in zip(values, runs, colors):
        a_t.plot(r.time, r.amoc / SV, color=c, label=label(v), **style(v))
        zf, z = r.z_f / 1000, r.z / 1000
        prof[0].plot(r.psi_N[-1] / SV, zf, color=c, **style(v))
        prof[1].plot(r.psi_S[-1] / SV, zf, color=c, **style(v))
        prof[2].plot(to_degC(r.b_basin[-1]), z, color=c, **style(v))
        prof[2].plot(to_degC(r.b_north[-1]), z, color=c, ls="--", lw=1.2)
        prof[3].plot(r.S_basin[-1], z, color=c, **style(v))
    a_t.axvline(3000, color=MUTED, lw=0.8, ls=":")
    a_t.text(3040, 0.04, "mixed boundary conditions from here", transform=a_t.get_xaxis_transform(), va="bottom", fontsize=8, color=MUTED)
    a_t.set_ylim(0, None)
    a_t.set_xlabel("time (years)")
    a_t.set_ylabel("AMOC (Sv)")
    a_t.set_title(f"(a) AMOC (max $\\psi_N$): spin-up with restoring, control from year 3000", loc="left")
    a_t.legend(frameon=False, ncol=len(runs), fontsize=8.5, loc="upper right")
    titles = [r"(b) $\psi_N$ (Sv)", r"(c) $\psi_S$ (Sv)", "(d) buoyancy (°C equiv.)\nsolid: basin, dashed: north",
              "(e) basin salinity (psu)"]
    for k, (a, t) in enumerate(zip(prof, titles)):
        a.set_title(t, loc="left", fontsize=10)
        a.set_ylim(-4, 0)
        if k < 2:
            a.axvline(0, color=MUTED, lw=0.6)
        if k:
            a.tick_params(labelleft=False)
    prof[0].set_ylabel("depth (km)")
    for a in [a_t, *prof]:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle(f"Sensitivity to {sym}: final state at year 6000", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(outdir / group / f"fig_{group}_overview.png", dpi=150)
    plt.close(fig)

    # ---- summary ----------------------------------------------------------
    rows = [metrics(r) for r in runs]
    keys = list(rows[0])
    shown = [k for k in keys if not k.startswith("pycnocline")]  # pycnocline depth: table only
    fig, axs = plt.subplots(2, 3, figsize=(12, 6.6))
    x = np.array(values)
    for a, key in zip(axs.flat, shown):
        y = np.array([row[key] for row in rows])
        a.plot(x, y, color="tab:blue", lw=1.5, marker="o", ms=7, mec="white", mew=1.5)
        i0 = int(np.argmin(np.abs(x - DEFAULTS[group])))
        a.plot(x[i0], y[i0], marker="o", ms=10, mfc="none", mec=INK, mew=1.5)
        if group.startswith("kappa"):
            a.set_xscale("log")
            if key.startswith("AMOC - SO"):
                n = np.polyfit(np.log(x), np.log(y), 1)[0]
                a.text(0.03, 0.93, rf"fit $\propto\kappa_{{basin}}^{{{n:.2f}}}$", transform=a.transAxes, fontsize=9, color=INK)
        if "drift" in key:
            a.axhline(0, color=MUTED, lw=0.6)
        a.set_title(key.replace("AMOC - SO upper cell", "AMOC $-$ SO upper cell"), loc="left", fontsize=10)
        a.spines[["top", "right"]].set_visible(False)
    for a in axs[1]:
        a.set_xlabel(axis_label)
    fig.suptitle(f"Sensitivity to {sym}: equilibrium at year 6000 (open circle: default)", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(outdir / group / f"fig_{group}_summary.png", dpi=150)
    plt.close(fig)

    with open(outdir / group / f"summary_{group}.csv", "w") as f:
        f.write(",".join([group] + keys) + "\n")
        for v, row in zip(values, rows):
            f.write(",".join([f"{v:g}"] + [f"{row[k]:.4g}" for k in keys]) + "\n")
    print(f"\n{group}")
    print(f"{'value':>8s} " + " ".join(f"{k:>22s}" for k in keys))
    for v, row in zip(values, rows):
        print(f"{v:8.3g} " + " ".join(f"{row[k]:22.3f}" for k in keys))


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures")
    groups = sys.argv[2:] or ["kappa_basin", "tau", "tau_visbeck", "tau_flux", "tau_flux_720d"]
    for group in groups:
        plot_group(group, outdir)
    if any(g.startswith("tau") for g in groups):
        plot_closure_comparison(outdir)
