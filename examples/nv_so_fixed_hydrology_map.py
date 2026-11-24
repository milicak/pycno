"""
Plot the 5 x 5 Southern Ocean regime map with fixed hydrology.

    python examples/nv_so_fixed_hydrology_map.py [DIR]

Reads the ``fh_tau<..>_K<..>.npz`` (noisy part) and ``..._eq.npz`` (noise-free
re-equilibration) files of ``nv_so_fixed_hydrology.py --full`` (default DIR
``figures/so_fixed_hydrology``). Prints a table with the D-O statistics, the box
salinity at the end of the re-equilibration, its trend over the last 2000 years of it
(psu/kyr) and its change during the noisy run, and
writes ``fig_so_fixed_hydrology_map.png`` (stadial fraction, events, stadial and
interstadial lengths, mean AMOC, AABW cell).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from nv_so_fixed_hydrology import DT, K_FACTORS, SEED, TAU_FACTORS, name  # noqa: E402
from nv_so_regime_map import K0, TAU0, stats  # noqa: E402

SV = 1e6

if __name__ == "__main__":
    d = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/so_fixed_hydrology")
    S = {}
    print(f"{'tau':>6s} {'K_gm':>6s} {'st.frac':>7s} {'events':>6s} {'stadial':>7s} {'interst':>7s} {'AMOC':>5s} "
          f"{'AABW':>5s} {'T deep':>6s} {'eq AMOC':>7s} {'eq Nord':>7s} {'S_box eq':>8s} {'dS_box eq':>9s} {'last 2 kyr':>10s} {'dS_box noise':>12s}")
    for tf in TAU_FACTORS:
        for kf in K_FACTORS:
            f = d / f"{name(tf, kf)}.npz"
            if not f.exists():
                continue
            s = stats(f)
            r, eq = np.load(f), np.load(d / f"{name(tf, kf)}_eq.npz")
            s["amoc"] = r["amoc"].mean() / SV
            late = eq["time"] >= eq["time"][-1] - 2000
            s["eq_rate"] = np.polyfit(eq["time"][late], eq["S_box"][late], 1)[0] * 1000  # psu/kyr
            S[(tf, kf)] = s
            print(f"{TAU0 * tf:6.3f} {K0 * kf:6.0f} {s['frac']:7.2f} {s['events']:6d} {s['stadial']:7.0f} "
                  f"{s['interstadial']:7.0f} {s['amoc']:5.1f} {s['aabw']:5.1f} {s['T_deep']:6.2f} "
                  f"{eq['amoc'][-1] / SV:7.1f} {eq['amoc_north'][-1] / SV:7.1f} {eq['S_box'][-1]:8.3f} "
                  f"{eq['S_box'][-1] - eq['S_box'][0]:+9.3f} {s['eq_rate']:+7.4f}/ky {s['dS_box']:+12.3f}")

    panels = [("frac", "stadial fraction", "{:.2f}"), ("events", "events / 20 kyr", "{:.0f}"),
              ("stadial", "mean stadial (yr)", "{:.0f}"), ("interstadial", "mean interstadial (yr)", "{:.0f}"),
              ("amoc", "mean total AMOC (Sv)", "{:.1f}"), ("aabw", "AABW cell (Sv)", "{:.1f}")]
    log_panels = {"stadial", "interstadial"}
    vis, vdir = [], Path("figures/so_visbeck")
    for tf in TAU_FACTORS:
        fv = vdir / f"vis_tau{tf:.2f}_eq.npz"
        if fv.exists():
            K_eq = float(np.load(fv)["K"][-1])
            # K_FACTORS are steps of sqrt(2) from 0.5, TAU_FACTORS steps of 0.25 from 0.5; +0.5 = cell centre
            vis.append((2 * np.log2(K_eq / (K0 * K_FACTORS[0])) + 0.5, (tf - TAU_FACTORS[0]) / 0.25 + 0.5))
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for a, (key, label, fmt) in zip(axs.flat, panels):
        Z = np.full((len(TAU_FACTORS), len(K_FACTORS)), np.nan)
        for (tf, kf), s in S.items():
            Z[TAU_FACTORS.index(tf), K_FACTORS.index(kf)] = s[key]
        norm = matplotlib.colors.LogNorm() if key in log_panels else None
        im = a.pcolormesh(np.arange(len(K_FACTORS) + 1), np.arange(len(TAU_FACTORS) + 1), Z, cmap="viridis", norm=norm)
        lo, hi = np.nanmin(Z), np.nanmax(Z)
        for i in range(len(TAU_FACTORS)):
            for j in range(len(K_FACTORS)):
                if np.isfinite(Z[i, j]):
                    v = np.log(Z[i, j]) if key in log_panels else Z[i, j]
                    vlo, vhi = (np.log(lo), np.log(hi)) if key in log_panels else (lo, hi)
                    light = (v - vlo) / max(vhi - vlo, 1e-12) > 0.6
                    a.text(j + 0.5, i + 0.5, fmt.format(Z[i, j]), ha="center", va="center", fontsize=8,
                           color="k" if light else "w")
        a.set_xticks(np.arange(len(K_FACTORS)) + 0.5, [f"{K0 * k:.0f}" for k in K_FACTORS])
        a.set_yticks(np.arange(len(TAU_FACTORS)) + 0.5, [f"{TAU0 * t:.3f}" for t in TAU_FACTORS])
        a.set_xlabel("$K_{gm}$ (m$^2$/s)")
        a.set_ylabel(r"$\tau$ (N/m$^2$)")
        a.set_title(label, fontsize=10)
        fig.colorbar(im, ax=a, shrink=0.85)
        # Visbeck transect (nv_so_visbeck.py): equilibrated K(tau), in the cell coordinates of the map
        if vis:
            # full eddy compensation K / K0 = tau / tau0 (K = 400 ... 1200 for tau = 0.05 ... 0.15)
            tt = np.linspace(TAU_FACTORS[0], TAU_FACTORS[-1], 50)
            a.plot(2 * np.log2(tt / K_FACTORS[0]) + 0.5, (tt - TAU_FACTORS[0]) / 0.25 + 0.5, "--", color="tab:orange", lw=1.5,
                   label="K ∝ τ (full compensation)" if a is axs.flat[0] else None)
            a.plot(*zip(*vis), "o-", color="tab:red", mec="w", mew=1, lw=1.5, ms=6,
                   label="Visbeck K(τ), noise-free eq." if a is axs.flat[0] else None)
    if vis:  # outside the panels, next to the title, so no cell labels are hidden
        fig.legend(*axs.flat[0].get_legend_handles_labels(), fontsize=8, loc="upper right", frameon=False, ncol=2)
    fig.suptitle(f"Southern Ocean regime map with fixed (baseline) hydrology, ΔT = {DT:+.1f} °C "
                 f"(seed {SEED}, 20 kyr each)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(d / "fig_so_fixed_hydrology_map.png", dpi=130)

    # does one quantity control the regime? stadial fraction against the noise-free cells
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.3), sharey=True)
    cmap = plt.cm.viridis
    for a, (key, xlabel) in zip(axs, [("amoc_north", "noise-free Nordic cell (Sv)"), ("amoc", "noise-free total AMOC (Sv)")]):
        for (tf, kf), s in S.items():
            eq = np.load(d / f"{name(tf, kf)}_eq.npz")
            a.scatter(eq[key][-1] / SV, s["frac"], s=20 + 60 * K_FACTORS.index(kf), edgecolor="k", lw=0.5,
                      color=cmap(TAU_FACTORS.index(tf) / (len(TAU_FACTORS) - 1)), zorder=3)
        a.set_xlabel(xlabel)
        a.grid(alpha=0.3)
    axs[0].set_ylabel("stadial fraction")
    for tf in TAU_FACTORS:
        axs[1].scatter([], [], color=cmap(TAU_FACTORS.index(tf) / (len(TAU_FACTORS) - 1)), edgecolor="k", lw=0.5,
                       label=f"τ = {TAU0 * tf:.3f}")
    axs[1].legend(fontsize=8, title="colour: wind stress\nsize: $K_{gm}$ (400 → 1600)", title_fontsize=8)
    fig.suptitle("Fixed-hydrology map: stadial fraction against the noise-free overturning", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(d / "fig_so_fixed_hydrology_collapse.png", dpi=130)
