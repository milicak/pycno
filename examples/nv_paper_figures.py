"""
Paper figures for the Southern Ocean wind/eddy control of glacial D-O variability.

    python examples/nv_paper_figures.py [OUTDIR]

Reads the ensemble of ``nv_so_ensemble.py`` (``figures/so_ensemble``: 25-point constant-K map
and Visbeck transect, 10 seeds x 50 kyr, Delta T = -6.5 degC) and the southern heat-reservoir
runs (``figures/seesaw``), and writes ``fig1`` ... ``fig5`` as PNG (300 dpi) and PDF to OUTDIR
(default ``figures/paper``):

1. D-O behaviour: AMOC and Nordic cell against time for weak, reference and strong winds
2. regime map in (tau, K_gm): stadial fraction, mean interstadial and stadial length
3. collapse of the stadial fraction onto tau/K_gm and onto the noise-free Nordic cell
4. eddy compensation: constant K against the Visbeck closure along the wind transect
5. bipolar-seesaw null test with the diagnostic southern heat reservoir (``nv_seesaw.py`` null runs,
   10 seeds x 50 kyr at Delta T = -6.5 and -7, referenced to the ensemble-mean transports)
"""

import csv
import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402
from matplotlib.colors import LogNorm, TwoSlopeNorm  # noqa: E402
from scipy.stats import spearmanr  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_twocol_stats import mld_stadials  # noqa: E402
from nv_so_fixed_hydrology import K_FACTORS, TAU_FACTORS, name  # noqa: E402
from nv_so_regime_map import K0, TAU0  # noqa: E402

ENS = Path("figures/so_ensemble")
SEESAW = Path("figures/seesaw")
SV = 1e6
W2 = 7.0  # double-column width, inches

# colours: one accent for the Visbeck closure, grey for constant K, a fixed pair for the AMOC lines
C_AMOC, C_NORDIC, C_STADIAL = "#1f3b73", "#d9822b", "#d3dce9"
C_CONST, C_VIS, C_SOUTH = "0.35", "#c0392b", "#b22222"

plt.rcParams.update({"font.size": 8, "axes.titlesize": 8.5, "axes.labelsize": 8, "xtick.labelsize": 7,
                     "ytick.labelsize": 7, "legend.fontsize": 7, "axes.linewidth": 0.6, "lines.linewidth": 1.0,
                     "savefig.bbox": "tight", "font.family": "sans-serif"})


def stadial_mask(mld):
    """Stadial years as in nv_so_regime_map.stats (25-yr mean of the Nordic mixed layer, 100/300 m)."""
    return mld_stadials(np.convolve(np.pad(mld, 12, mode="edge"), np.ones(25) / 25, mode="valid"))


def shade(ax, t, st):
    edges = np.flatnonzero(np.diff(np.r_[0, st.astype(int), 0]))
    for x0, x1 in zip(edges[::2], edges[1::2]):
        ax.axvspan(t[x0], t[x1 - 1], color=C_STADIAL, lw=0, zorder=0)


def load_stats():
    with open(ENS / "summary" / "ensemble_stats.csv") as f:
        rows = list(csv.DictReader(f))
    for r in rows:
        for k, v in r.items():
            if k not in ("config", "family"):
                r[k] = float(v) if v not in ("", "nan") else np.nan
    return {r["config"]: r for r in rows}


def save(fig, out, stem):
    for ext in ("png", "pdf"):
        fig.savefig(out / f"{stem}.{ext}", dpi=300)
    plt.close(fig)


# ----------------------------------------------------------------------
def fig1(out, S):
    """AMOC against time at three wind stresses (constant K = 800), seed 0, first 3 kyr of noise."""
    cases = [(1.5, "strong wind"), (1.0, "reference"), (0.5, "weak wind")]
    fig, axs = plt.subplots(len(cases), 1, figsize=(W2, 5.0), sharex=True, sharey=True)
    for i, (ax, (tf, lab)) in enumerate(zip(axs, cases)):
        d = np.load(ENS / "runs" / f"{name(tf, 1.0)}_s0.npz")
        t = d["time"] - d["time"][0]
        w = t <= 3000
        shade(ax, t[w], stadial_mask(d["mld"])[w])
        ax.plot(t[w], d["amoc"][w] / SV, color=C_AMOC, lw=0.8, label="total AMOC")
        ax.plot(t[w], d["amoc_north"][w] / SV, color=C_NORDIC, lw=0.6, label="Nordic cell")
        s = S[name(tf, 1.0)]
        ax.set_title(f"({'abc'[i]}) {lab}, τ = {TAU0 * tf:.3f} N m⁻²", loc="left")
        ax.text(0.995, 0.95, f"stadial fraction {s['frac']:.2f} [{s['frac_lo']:.2f}–{s['frac_hi']:.2f}]\n"
                f"mean interstadial {s['interstadial']:.0f} yr, mean stadial {s['stadial']:.0f} yr",
                transform=ax.transAxes, ha="right", va="top", fontsize=6.8,
                bbox=dict(boxstyle="round,pad=0.25", fc="white", ec="none", alpha=0.85))
        ax.set_ylabel("Sv")
        ax.set_ylim(-0.3, 15.8)
        ax.grid(alpha=0.25, lw=0.5)
    axs[0].plot([], [], color=C_STADIAL, lw=6, label="stadial (Nordic convection ≤ 100 m)")
    fig.legend(*axs[0].get_legend_handles_labels(), loc="lower center", ncol=3, frameon=False,
               bbox_to_anchor=(0.5, -0.04))
    axs[-1].set_xlabel("years after the noise starts")
    axs[-1].set_xlim(0, 3000)
    fig.tight_layout(rect=(0, 0.03, 1, 1))
    save(fig, out, "fig1_amoc_timeseries")


# ----------------------------------------------------------------------
def fig2(out, S):
    """5 x 5 regime map of ensemble means, with the Visbeck K(tau) path and the K proportional to tau line."""
    keys = [("frac", "stadial fraction", TwoSlopeNorm(vmin=0, vcenter=0.5, vmax=1), "RdBu_r", "{:.2f}"),
            ("interstadial", "mean interstadial (yr)", LogNorm(40, 2000), "viridis", "{:.0f}"),
            ("stadial", "mean stadial (yr)", LogNorm(15, 1500), "viridis", "{:.0f}")]
    nT, nK = len(TAU_FACTORS), len(K_FACTORS)
    # Visbeck path in cell coordinates: K factors are steps of sqrt(2) from 0.5, tau factors steps of 0.25
    vis = [(2 * np.log2(S[f"vis_tau{tf:.2f}"]["K_mean"] / (K0 * K_FACTORS[0])) + 0.5,
            (tf - TAU_FACTORS[0]) / 0.25 + 0.5) for tf in TAU_FACTORS if f"vis_tau{tf:.2f}" in S]
    tt = np.linspace(TAU_FACTORS[0], TAU_FACTORS[-1], 50)
    fig, axs = plt.subplots(1, 3, figsize=(W2, 2.7))
    for i, (ax, (k, title, norm, cmap, fmt)) in enumerate(zip(axs, keys)):
        Z = np.array([[S[name(tf, kf)][k] for kf in K_FACTORS] for tf in TAU_FACTORS])
        im = ax.pcolormesh(np.arange(nK + 1), np.arange(nT + 1), Z, cmap=cmap, norm=norm)
        for a in range(nT):
            for b in range(nK):
                v = Z[a, b]
                rgba = im.cmap(im.norm(v))
                lum = 0.299 * rgba[0] + 0.587 * rgba[1] + 0.114 * rgba[2]
                txt = f"{v / 1000:.1f}k" if k != "frac" and v >= 1000 else fmt.format(v)
                r = S[name(TAU_FACTORS[a], K_FACTORS[b])]
                if k != "frac" and (r[f"{k}_hi"] - r[f"{k}_lo"]) > 0.3 * v:
                    txt += "*"  # 95 % interval wider than 30 % of the mean (few events)
                if r["n_collapsed"] > 0:
                    txt += "†"  # runs with a sustained subpolar collapse (statistics use the years before it)
                # lower part of the cell, clear of the Visbeck markers on the cell centre line
                ax.text(b + 0.5, a + 0.27, txt, ha="center", va="center", fontsize=6.3,
                        color="k" if lum > 0.55 else "w")
        ax.plot(2 * np.log2(tt / K_FACTORS[0]) + 0.5, (tt - TAU_FACTORS[0]) / 0.25 + 0.5, ls="--", color="0.15",
                lw=1.0, label="K$_{gm}$ ∝ τ (constant τ/K$_{gm}$)")
        ax.plot(*zip(*vis), "o-", color=C_VIS, mec="w", mew=0.6, ms=3.8, lw=1.2, label="Visbeck closure, mean K(τ)")
        ax.set_xticks(np.arange(nK) + 0.5, [f"{K0 * k:.0f}" for k in K_FACTORS])
        ax.set_yticks(np.arange(nT) + 0.5, [f"{TAU0 * t:.3f}" for t in TAU_FACTORS])
        ax.set_xlabel("K$_{gm}$ (m² s⁻¹)")
        if i == 0:
            ax.set_ylabel("τ (N m⁻²)")
        ax.set_title(f"({'abc'[i]}) {title}", loc="left")
        ax.set_xlim(0, nK)
        ax.set_ylim(0, nT)
        cb = fig.colorbar(im, ax=ax, fraction=0.06, pad=0.03)
        cb.ax.tick_params(labelsize=6)
    fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False,
               bbox_to_anchor=(0.5, 1.03))
    fig.subplots_adjust(left=0.08, right=0.98, top=0.82, bottom=0.2, wspace=0.42)
    save(fig, out, "fig2_regime_map")


# ----------------------------------------------------------------------
def fig3(out, S):
    """Stadial fraction against tau/K_gm and against the noise-free Nordic cell, ensemble 95 % intervals."""
    fig, axs = plt.subplots(1, 2, figsize=(W2, 2.8), sharey=True)
    cmap = plt.cm.viridis
    for tf in TAU_FACTORS:
        col = cmap(TAU_FACTORS.index(tf) / (len(TAU_FACTORS) - 1))
        for kf in K_FACTORS:
            s = S[name(tf, kf)]
            err = [[s["frac"] - s["frac_lo"]], [s["frac_hi"] - s["frac"]]]
            for ax, x in ((axs[0], tf / kf), (axs[1], s["eq_nordic"])):
                ax.errorbar(x, s["frac"], yerr=err, fmt="o", ms=3 + 2.2 * K_FACTORS.index(kf), color=col, mec="k",
                            mew=0.4, elinewidth=0.8, capsize=0, zorder=3)
    for tf in TAU_FACTORS:  # Visbeck: tau / mean K
        s = S.get(f"vis_tau{tf:.2f}")
        if s:
            for ax, x in ((axs[0], tf / (s["K_mean"] / K0)), (axs[1], s["eq_nordic"])):
                ax.plot(x, s["frac"], marker="D", ms=5, mfc="none", mec=C_VIS, mew=1.2, ls="none", zorder=4)
    axs[0].set_xscale("log")
    axs[0].set_xticks([0.25, 0.5, 1, 2, 4], ["0.25", "0.5", "1", "2", "4"])
    axs[0].set_xlabel("(τ/τ₀) / (K$_{gm}$/K₀)   (τ₀ = 0.1 N m⁻², K₀ = 800 m² s⁻¹)")
    axs[1].set_xlabel("noise-free Nordic cell (Sv)")
    axs[0].set_ylabel("stadial fraction")
    axs[0].set_title("(a) against τ/K$_{gm}$", loc="left")
    axs[1].set_title("(b) against the noise-free Nordic cell", loc="left")
    for ax in axs:
        ax.grid(alpha=0.25, lw=0.5)
    for tf in TAU_FACTORS:
        axs[1].plot([], [], "o", color=cmap(TAU_FACTORS.index(tf) / (len(TAU_FACTORS) - 1)), mec="k", mew=0.4,
                    label=f"τ = {TAU0 * tf:.3f}")
    axs[1].plot([], [], "D", mfc="none", mec=C_VIS, mew=1.2, label="Visbeck")
    axs[1].legend(title="colour: τ (N m⁻²); size: K$_{gm}$", title_fontsize=7, loc="upper right", frameon=False)
    fig.tight_layout()
    save(fig, out, "fig3_collapse")


# ----------------------------------------------------------------------
def fig4(out, S):
    """Constant K = 800 against the Visbeck closure along the wind transect (ensemble means, 95 % intervals)."""
    A = [S[name(tf, 1.0)] for tf in TAU_FACTORS]
    B = [S[f"vis_tau{tf:.2f}"] for tf in TAU_FACTORS]
    tau = np.array([TAU0 * tf for tf in TAU_FACTORS])
    import re

    nums = [re.search(r"=\s+([0-9.]+)\s+\(95% CI ([0-9.]+)-([0-9.]+)", line).groups()
            for line in (ENS / "summary" / "headline.txt").read_text().splitlines()[:3]]
    ratio = {k: f"{float(v[0]):.1f} [{float(v[1]):.1f}–{float(v[2]):.1f}]" for k, v in zip(("const", "vis", "red"), nums)}
    fig, axs = plt.subplots(1, 4, figsize=(W2, 2.4))
    ax = axs[0]
    ax.plot(tau, [r["K_mean"] for r in B], "o-", color=C_VIS, ms=4, label="Visbeck (mean)")
    ax.plot(tau, [r["eq_K"] for r in B], "s", color=C_VIS, mfc="none", ms=4, label="Visbeck (noise-free)")
    ax.axhline(K0, color=C_CONST, ls="--", lw=1, label="constant K")
    ax.plot(tau, K0 * tau / TAU0, ":", color="0.15", lw=1, label="K ∝ τ")
    ax.set_ylabel("K (m² s⁻¹)")
    ax.set_title("(a) eddy diffusivity", loc="left")
    ax.legend(frameon=False, fontsize=6, loc="upper left")
    panels = [("frac", "(b) stadial fraction", False), ("interstadial", "(c) mean interstadial (yr)", True),
              ("aabw", "(d) AABW cell (Sv)", False)]
    for ax, (k, title, logy) in zip(axs[1:], panels):
        for rows, col, ls, lab in ((A, C_CONST, "--", "constant K = 800"), (B, C_VIS, "-", "Visbeck")):
            y = np.array([r[k] for r in rows])
            err = np.array([[r[k] - r[f"{k}_lo"] for r in rows], [r[f"{k}_hi"] - r[k] for r in rows]])
            ax.errorbar(tau, y, yerr=err, color=col, ls=ls, marker="o", ms=3.5, capsize=2, lw=1.2, elinewidth=0.8,
                        label=lab)
        ax.set_yscale("log" if logy else "linear")
        ax.set_title(title, loc="left")
    axs[1].legend(frameon=False, fontsize=6, loc="lower left")
    lev = [float(v[0]) for v in nums]  # full intervals go to fig4_numbers.txt and the caption
    axs[2].text(0.04, 0.97, f"IS(0.15) / IS(0.05)\nconstant K: {lev[0]:.0f}×\nVisbeck: {lev[1]:.0f}×",
                transform=axs[2].transAxes, va="top", ha="left", fontsize=6.3)
    for ax in axs:
        ax.set_xlabel("τ (N m⁻²)")
        ax.set_xticks([0.05, 0.10, 0.15])
        ax.grid(alpha=0.25, lw=0.5)
    fig.tight_layout(w_pad=1.2)
    (out / "fig4_numbers.txt").write_text(f"wind leverage IS(0.15)/IS(0.05): constant K {ratio['const']}, "
                                         f"Visbeck {ratio['vis']}, reduction {ratio['red']}\n")
    save(fig, out, "fig4_eddy_compensation")


# ----------------------------------------------------------------------
def seesaw_events(d, T):
    """Per run: (stadial length, T_S' change over it) for stadials >= 50 yr, and
    (T_S' at onset, length) for every interstadial that follows a stadial."""
    st = stadial_mask(d["mld"])
    e = np.r_[0, np.flatnonzero(np.diff(st.astype(int))) + 1, st.size]
    seg = [(x, y, bool(st[x])) for x, y in zip(e[:-1], e[1:]) if x > 0 and y < st.size]
    warm = [(y - x, T[y - 1] - T[x]) for x, y, s in seg if s and y - x >= 50]
    IS = [(T[x], y - x) for i, (x, y, s) in enumerate(seg) if not s and i > 0 and seg[i - 1][2]]
    return np.array(warm), np.array(IS)


def fig5(out):
    """Seesaw null test: diagnostic southern heat reservoir (no compensation, no feedback), 10 seeds x 50 kyr."""
    from nv_seesaw import mean_reference, rereference

    cols = {-6.5: "#4c72b0", -7.0: "#2a2a2a"}
    runs = {}
    for dT in cols:
        files = sorted(SEESAW.glob(f"null_dT{dT:+.2f}_s*.npz"), key=lambda f: int(f.stem.split("_s")[-1]))
        ref = mean_reference(SEESAW, dT)
        runs[dT] = [(np.load(f), rereference(np.load(f), ref)) for f in files]
    fig = plt.figure(figsize=(W2, 4.7))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.5, wspace=0.3)
    top = gs[0, :].subgridspec(2, 1, hspace=0.08)
    a1, a2 = fig.add_subplot(top[0]), fig.add_subplot(top[1])
    d, T = runs[-7.0][0]
    t = d["time"] - d["time"][0]
    w = (t >= 4000) & (t <= 10000)
    st = stadial_mask(d["mld"])
    for ax in (a1, a2):
        shade(ax, t[w], st[w])
        ax.grid(alpha=0.25, lw=0.5)
        ax.set_xlim(4000, 10000)
    a1.plot(t[w], d["amoc"][w] / SV, color=C_AMOC, lw=0.7)
    a1.set_ylabel("AMOC (Sv)")
    a1.tick_params(labelbottom=False)
    a2.plot(t[w], T[w], color=C_SOUTH, lw=1.3)
    a2.axhline(0, color="0.5", lw=0.6)
    a2.set_ylabel("T$_S$′ (K)")
    a2.set_xlabel("years after the noise starts (ΔT = −7 °C, one of 10 realisations)")
    a1.set_title("(a) AMOC and southern heat reservoir (stadials shaded)", loc="left")
    b, c = fig.add_subplot(gs[1, 0]), fig.add_subplot(gs[1, 1])
    summary = []
    for k, (dT, rs) in enumerate(runs.items()):
        warm = np.concatenate([seesaw_events(dd, TT)[0] for dd, TT in rs])
        r_w = np.corrcoef(warm[:, 0], warm[:, 1])[0, 1]
        slope = np.polyfit(warm[:, 0], warm[:, 1], 1)[0] * 100
        b.plot(warm[:, 0], warm[:, 1], "o", ms=2.2, color=cols[dT], alpha=0.35, mec="none")
        b.plot([], [], "o", ms=4, color=cols[dT], label=f"ΔT = {dT:+.1f} °C: {slope:.2f} K/century (r = {r_w:.2f})")
        rho = np.array([spearmanr(*seesaw_events(dd, TT)[1].T)[0] for dd, TT in rs])
        rng = np.random.default_rng(1)
        boot = [rho[rng.integers(0, rho.size, rho.size)].mean() for _ in range(4000)]
        lo, hi = np.percentile(boot, [2.5, 97.5])
        x = k + 0.08 * (rng.random(rho.size) - 0.5)
        c.plot(x, rho, "o", ms=4, color=cols[dT], alpha=0.6, mec="none")
        c.errorbar(k + 0.25, rho.mean(), yerr=[[rho.mean() - lo], [hi - rho.mean()]], fmt="s", color=cols[dT],
                   ms=6, capsize=3, lw=1.4)
        summary.append(f"ΔT = {dT:+.1f}: warming {slope:.2f} K/century (r = {r_w:.2f}, {len(warm)} stadials); "
                       f"Spearman(T_S' at onset, interstadial length) per seed mean {rho.mean():+.2f} "
                       f"[{lo:+.2f}, {hi:+.2f}], range {rho.min():+.2f} to {rho.max():+.2f}")
    b.axhline(0, color="0.5", lw=0.6)
    b.set_xlabel("stadial length (yr)")
    b.set_ylabel("T$_S$′ change over the stadial (K)")
    b.legend(frameon=False, loc="upper left", fontsize=6.5)
    b.set_title("(b) warming against stadial length (10 seeds)", loc="left")
    c.axhline(0, color="0.5", lw=0.6)
    c.set_xticks([0, 1], ["ΔT = −6.5 °C", "ΔT = −7 °C"])
    c.set_xlim(-0.5, 1.6)
    c.set_ylabel("Spearman correlation")
    c.set_title("(c) T$_S$′ at onset vs interstadial length", loc="left")
    c.text(0.98, 0.04, "dots: realisations\nsquare: mean, 95 % interval", transform=c.transAxes, ha="right",
           va="bottom", fontsize=6.3, color="0.3")
    for ax in (b, c):
        ax.grid(alpha=0.25, lw=0.5)
    save(fig, out, "fig5_seesaw_null")
    (out / "fig5_numbers.txt").write_text("\n".join(summary) + "\n")
    print("\n".join(summary))


if __name__ == "__main__":
    out = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/paper")
    out.mkdir(parents=True, exist_ok=True)
    S = load_stats()
    fig1(out, S)
    fig2(out, S)
    fig3(out, S)
    fig4(out, S)
    fig5(out)
    print(f"written to {out}")
