"""
Southern Ocean regime map of the D-O oscillations: channel wind stress x eddy diffusivity.

    python examples/nv_so_regime_map.py [OUTPUT_DIR] [--dT DT] [--seed S] [--procs N] [--plot-only]

Baseline D-O configuration (two-column north, Roquet EOS, salt box with the upper-cell
return, flux channel surface, AABW -1.8 degC, brine 0.2 psu/degC, 5 Sv / 300 m exchanges)
at the reference cooling ``--dT`` (default -6.5 degC). For each pair of the channel-mean
wind stress ``tau`` (x0.5 ... x1.5 of 0.1 N/m^2) and the GM diffusivity ``K_gm``
(x0.5 ... x2 of 800 m^2/s, log spaced): 8000-year restored spin-up, switch to mixed
boundary conditions, then 20 000 years with the same noise realization as the
baseline (seed ``--seed``, default 0). The noise amplitude depends only on Delta T, so
it is identical across the map.

To save disk space each case writes a compact ``map_tau<..>_K<..>.npz`` with yearly
series after the spin-up: total AMOC, Nordic and subpolar cells, AABW cell, Nordic
mixed-layer depth, deep-basin T and S (below 3000 m), box salinity and basin-mean S.
The plot ``fig_so_regime_map.png`` shows the stadial fraction, event count, mean
stadial and interstadial lengths, AMOC and AABW, using the convection-depth stadial
definition of ``nv_do_twocol_stats.py``.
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
from nv_do_sweep import noise_seed, params  # noqa: E402
from nv_do_twocol_stats import mixed_layer_depth, mld_stadials  # noqa: E402

from pycno.nv import ChannelBasinModel  # noqa: E402
from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.parameters import G, thermal_expansion  # noqa: E402

SV = 1e6
SPINUP, YEARS = 8000.0, 20000.0
TAU0, K0 = 0.1, 800.0
TAU_FACTORS = [0.5, 0.75, 1.0, 1.25, 1.5]
K_FACTORS = [0.5, 0.71, 1.0, 1.41, 2.0]


def case_name(tf, kf):
    return f"map_tau{tf:.2f}_K{kf:.2f}"


def run_case(args):
    tf, kf, dT, seed, outdir = args
    t0 = time.time()
    p = params(dT, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True)
    m = ChannelBasinModel(p.copy(subpolar_exchange=5e6, subpolar_exchange_depth=300.0, tau=TAU0 * tf, K_gm=K0 * kf))
    m.run(SPINUP)
    m.switch_to_mixed_boundary_conditions()
    std = 4.5e-4 * (0.23 + abs(dT)) / (G * thermal_expansion(3.0, 35.0, "roquet"))
    m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=std, tau=15, seed=noise_seed(dT, seed),
                                                            length_years=SPINUP + YEARS + 100))
    r = m.run(YEARS)
    deep = r.z < -3000.0
    np.savez_compressed(Path(outdir) / f"{case_name(tf, kf)}.npz", tau=TAU0 * tf, K_gm=K0 * kf, dT=dT, seed=seed,
                        time=r.time, amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar,
                        aabw=r.aabw, mld=mixed_layer_depth(r), T_deep=r.T_basin[:, deep].mean(axis=1),
                        S_deep=r.S_basin[:, deep].mean(axis=1), S_box=r.S_channel_box,
                        S_basin=r.S_basin.mean(axis=1))
    return tf, kf, time.time() - t0


def stats(f):
    d = np.load(f)
    h = np.convolve(np.pad(d["mld"], 12, mode="edge"), np.ones(25) / 25, mode="valid")
    st, t = mld_stadials(h), d["time"]
    e = np.flatnonzero(np.diff(st.astype(int))) + 1
    b = np.r_[0, e, st.size]
    dur = {True: [], False: []}
    for x, y in zip(b[:-1], b[1:]):
        if x > 0 and y < st.size:
            dur[bool(st[x])].append(t[y] - t[x])  # y is the first index of the next segment
    mean = lambda v: np.mean(v) if len(v) else np.nan  # noqa: E731
    return dict(frac=st.mean(), events=int(np.sum(np.diff(st.astype(int)) == 1)),
                stadial=mean(dur[True]), interstadial=mean(dur[False]),
                amoc_st=mean(d["amoc"][st]) / SV, amoc_is=mean(d["amoc"][~st]) / SV,
                nordic_is=mean(d["amoc_north"][~st]) / SV, aabw=d["aabw"].mean() / SV,
                T_deep=d["T_deep"].mean(), dS_box=d["S_box"][-1] - d["S_box"][0],
                dS_basin=d["S_basin"][-1] - d["S_basin"][0])


if __name__ == "__main__":
    argv = sys.argv[1:]
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/so_map")
    opt = lambda k, default: type(default)(argv[argv.index(k) + 1]) if k in argv else default  # noqa: E731
    dT, seed, procs = opt("--dT", -6.5), opt("--seed", 0), opt("--procs", 6)
    outdir.mkdir(parents=True, exist_ok=True)
    cases = [(tf, kf) for tf in TAU_FACTORS for kf in K_FACTORS]
    if "--plot-only" not in argv:
        todo = [(tf, kf, dT, seed, str(outdir)) for tf, kf in cases if not (outdir / f"{case_name(tf, kf)}.npz").exists()]
        todo.sort(key=lambda c: (c[0], c[1]) != (1.0, 1.0))  # reference case first: checks against the baseline
        with Pool(procs) as pool:
            for tf, kf, dt in pool.imap_unordered(run_case, todo):
                print(f"tau x{tf:.2f} K x{kf:.2f}: {dt:.0f} s", flush=True)

    S = {c: stats(outdir / f"{case_name(*c)}.npz") for c in cases if (outdir / f"{case_name(*c)}.npz").exists()}
    print(f"{'tau':>6s} {'K_gm':>6s} {'st.frac':>7s} {'events':>6s} {'stadial':>7s} {'interst':>7s} {'AMOC st':>7s} "
          f"{'AMOC is':>7s} {'Nord is':>7s} {'AABW':>6s} {'T deep':>6s} {'dS box':>7s} {'dS bas':>7s}")
    for (tf, kf), s in S.items():
        print(f"{TAU0 * tf:6.3f} {K0 * kf:6.0f} {s['frac']:7.2f} {s['events']:6d} {s['stadial']:7.0f} {s['interstadial']:7.0f} "
              f"{s['amoc_st']:7.1f} {s['amoc_is']:7.1f} {s['nordic_is']:7.1f} {s['aabw']:6.1f} {s['T_deep']:6.2f} "
              f"{s['dS_box']:+7.3f} {s['dS_basin']:+7.3f}")

    panels = [("frac", "stadial fraction", "viridis"), ("events", "events / 20 kyr", "viridis"),
              ("stadial", "mean stadial (yr)", "viridis"), ("interstadial", "mean interstadial (yr)", "viridis"),
              ("amoc_is", "AMOC, interstadial (Sv)", "viridis"), ("aabw", "AABW cell (Sv)", "viridis")]
    fig, axs = plt.subplots(2, 3, figsize=(13, 7.5))
    for a, (key, label, cmap) in zip(axs.flat, panels):
        Z = np.full((len(TAU_FACTORS), len(K_FACTORS)), np.nan)
        for (tf, kf), s in S.items():
            Z[TAU_FACTORS.index(tf), K_FACTORS.index(kf)] = s[key]
        im = a.pcolormesh(np.arange(len(K_FACTORS) + 1), np.arange(len(TAU_FACTORS) + 1), Z, cmap=cmap)
        for i in range(len(TAU_FACTORS)):
            for j in range(len(K_FACTORS)):
                if np.isfinite(Z[i, j]):
                    a.text(j + 0.5, i + 0.5, f"{Z[i, j]:.2f}" if key == "frac" else f"{Z[i, j]:.0f}" if abs(Z[i, j]) >= 10
                           else f"{Z[i, j]:.1f}", ha="center", va="center", fontsize=8, color="w")
        a.set_xticks(np.arange(len(K_FACTORS)) + 0.5, [f"{K0 * k:.0f}" for k in K_FACTORS])
        a.set_yticks(np.arange(len(TAU_FACTORS)) + 0.5, [f"{TAU0 * t:.3f}" for t in TAU_FACTORS])
        a.set_xlabel("$K_{gm}$ (m$^2$/s)")
        a.set_ylabel(r"$\tau$ (N/m$^2$)")
        a.set_title(label, fontsize=10)
        fig.colorbar(im, ax=a, shrink=0.85)
    fig.suptitle(f"Southern Ocean regime map at $\\Delta T$ = {dT:+.2f} °C (seed {seed}, 20 kyr each)", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(outdir / "fig_so_regime_map.png", dpi=130)
