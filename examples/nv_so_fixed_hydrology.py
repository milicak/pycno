"""
Test 0 of the Southern Ocean regime map: is the map shaped by the surface freshwater fluxes?

    python examples/nv_so_fixed_hydrology.py [OUTPUT_DIR] [--procs N] [--plot-only]

In ``nv_so_regime_map.py`` every (tau, K_gm) point has its own restored spin-up, so the
surface salt fluxes frozen at the switch to mixed boundary conditions differ between
points (a stronger restored AMOC carries more salt north and gives a larger diagnosed
northern freshwater input). Here the hydrology is fixed instead:

1. spin up the baseline point (tau = 0.1 N/m^2, K_gm = 800 m^2/s, Delta T = -6.5 degC) for
   8000 years with restoring and switch to mixed boundary conditions;
2. for each test point copy that model and change only tau or K_gm, keeping the
   baseline salt fluxes (basin, Nordic, subpolar, channel box);
3. 8000 years without noise (re-equilibration; shows whether the state is steady);
4. 20 000 years with the noise of the map (seed 0).

It also spins up every test point with its own restoring and records the salt fluxes it
would have diagnosed (``fluxes.json``), to show how far the hydrology of the map differs.
Each case writes ``fh_tau<..>_K<..>.npz`` in the format of the regime map (noise part),
plus the noise-free re-equilibration series ``fh_tau<..>_K<..>_eq.npz``.
"""

import copy
import json
import pickle
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_sweep import noise_seed, params  # noqa: E402
from nv_do_twocol_stats import mixed_layer_depth  # noqa: E402
from nv_so_regime_map import K0, TAU0, stats  # noqa: E402

from pycno.nv import ChannelBasinModel  # noqa: E402
from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.parameters import G, thermal_expansion  # noqa: E402

SV = 1e6
SPINUP, EQUIL, YEARS, DT, SEED = 8000.0, 8000.0, 20000.0, -6.5, 0
POINTS = [(0.5, 1.0), (0.75, 1.0), (1.0, 1.0), (1.25, 1.0), (1.5, 1.0),
          (1.0, 0.5), (1.0, 0.71), (1.0, 1.41), (1.0, 2.0), (1.5, 0.5)]  # the two transects + one corner
TAU_FACTORS = [0.5, 0.75, 1.0, 1.25, 1.5]
K_FACTORS = [0.5, 0.71, 1.0, 1.41, 2.0]
GRID = [(tf, kf) for tf in TAU_FACTORS for kf in K_FACTORS]  # --full: the whole 5x5 map
FLUXES = ["salt_flux_basin", "salt_flux_north", "salt_flux_subpolar", "salt_flux_channel"]


def name(tf, kf):
    return f"fh_tau{tf:.2f}_K{kf:.2f}"


def base_params(tf=1.0, kf=1.0):
    p = params(DT, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True)
    return p.copy(subpolar_exchange=5e6, subpolar_exchange_depth=300.0, tau=TAU0 * tf, K_gm=K0 * kf)


def own_fluxes(args):
    """Salt fluxes a point diagnoses from its own restored spin-up (the map protocol)."""
    tf, kf = args
    m = ChannelBasinModel(base_params(tf, kf))
    m.run(SPINUP)
    m.switch_to_mixed_boundary_conditions()
    return tf, kf, {f: float(getattr(m.p, f)) for f in FLUXES}, float(m.run(1).amoc[-1] / SV)


def run_point(args):
    tf, kf, outdir = args
    t0 = time.time()
    with open(Path(outdir) / "spinup_base.pkl", "rb") as f:
        m = copy.deepcopy(pickle.load(f))
    m.p = m.p.copy(tau=TAU0 * tf, K_gm=K0 * kf)  # baseline salt fluxes stay
    eq = m.run(EQUIL)
    np.savez_compressed(Path(outdir) / f"{name(tf, kf)}_eq.npz", time=eq.time, amoc=eq.amoc,
                        amoc_north=eq.amoc_north, amoc_subpolar=eq.amoc_subpolar, aabw=eq.aabw,
                        mld=mixed_layer_depth(eq), S_box=eq.S_channel_box, S_basin=eq.S_basin.mean(axis=1))
    std = 4.5e-4 * (0.23 + abs(DT)) / (G * thermal_expansion(3.0, 35.0, "roquet"))
    m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=std, tau=15, seed=noise_seed(DT, SEED),
                                                            length_years=SPINUP + EQUIL + YEARS + 100))
    r = m.run(YEARS)
    deep = r.z < -3000.0
    np.savez_compressed(Path(outdir) / f"{name(tf, kf)}.npz", tau=TAU0 * tf, K_gm=K0 * kf, dT=DT, seed=SEED,
                        time=r.time, amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar,
                        aabw=r.aabw, mld=mixed_layer_depth(r), T_deep=r.T_basin[:, deep].mean(axis=1),
                        S_deep=r.S_basin[:, deep].mean(axis=1), S_box=r.S_channel_box,
                        S_basin=r.S_basin.mean(axis=1))
    return tf, kf, time.time() - t0


if __name__ == "__main__":
    argv = sys.argv[1:]
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/so_fixed_hydrology")
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 6
    outdir.mkdir(parents=True, exist_ok=True)
    if "--full" in argv:
        POINTS = GRID
    if "--plot-only" not in argv:
        spin = outdir / "spinup_base.pkl"
        if spin.exists():  # reuse: every point starts from the same state and fluxes
            with open(spin, "rb") as f:
                m = pickle.load(f)
        else:
            t0 = time.time()
            m = ChannelBasinModel(base_params())
            m.run(SPINUP)
            m.switch_to_mixed_boundary_conditions()
            with open(spin, "wb") as f:
                pickle.dump(m, f)
            print(f"baseline spin-up: {time.time() - t0:.0f} s", flush=True)
        fjson = outdir / "fluxes.json"
        own = json.loads(fjson.read_text()) if fjson.exists() else {}
        todo = [(tf, kf, str(outdir)) for tf, kf in POINTS if not (outdir / f"{name(tf, kf)}.npz").exists()]
        todo_flux = [pt for pt in POINTS if name(*pt) not in own]
        with Pool(procs) as pool:
            for tf, kf, dt in pool.imap_unordered(run_point, todo):
                print(f"tau x{tf:.2f} K x{kf:.2f}: {dt:.0f} s", flush=True)
            for tf, kf, fl, a in pool.imap_unordered(own_fluxes, todo_flux):
                own[name(tf, kf)] = dict(fluxes=fl, amoc=a)
        own["baseline_used"] = {f: float(getattr(m.p, f)) for f in FLUXES}
        fjson.write_text(json.dumps(own, indent=1))

    own = json.loads((outdir / "fluxes.json").read_text())
    base = own["baseline_used"]
    print("\nOwn diagnosed salt fluxes (map protocol) relative to the baseline fluxes used here, "
          "as Sv of freshwater (-flux*area/S_ref; positive = freshwater input):")
    from pycno.nv import NVParameters
    p0, S_REF = NVParameters(), 35.0
    area = dict(salt_flux_basin=p0.basin_area, salt_flux_north=p0.north_area, salt_flux_subpolar=p0.subpolar_area,
                salt_flux_channel=1.0)
    print(f"{'point':20s} {'restored AMOC':>13s} " + " ".join(f"{f[10:]:>9s}" for f in FLUXES[:3]))
    for tf, kf in POINTS:
        o = own[name(tf, kf)]
        fw = [-(o["fluxes"][f] - base[f]) * area[f] / S_REF / SV for f in FLUXES[:3]]
        print(f"{name(tf, kf)[3:]:20s} {o['amoc']:13.1f} " + " ".join(f"{x:+9.3f}" for x in fw))

    map_dir = Path("figures/so_map")
    print(f"\n{'point':20s} | {'own fluxes (map, seed 0)':^34s} | {'fixed baseline fluxes':^52s}")
    print(f"{'':20s} | {'st.frac':>7s} {'events':>6s} {'stad':>5s} {'inter':>5s} {'AMOC':>5s} | {'eq AMOC':>7s} "
          f"{'eq Nord':>7s} {'eq drift':>8s} | {'st.frac':>7s} {'events':>6s} {'stad':>5s} {'inter':>5s} {'AMOC':>5s} {'dS box':>6s}")
    for tf, kf in POINTS:
        f_map = map_dir / f"map_tau{tf:.2f}_K{kf:.2f}.npz"
        a = stats(f_map) if f_map.exists() else None
        b = stats(outdir / f"{name(tf, kf)}.npz")
        eq = np.load(outdir / f"{name(tf, kf)}_eq.npz")
        late = eq["time"] >= eq["time"][-1] - 1000
        drift = (eq["amoc"][late][-1] - eq["amoc"][late][0]) / SV
        amoc = lambda s: s["amoc_mean"]  # noqa: E731
        if a:
            a["amoc_mean"] = np.load(f_map)["amoc"].mean() / SV
        b["amoc_mean"] = np.load(outdir / f"{name(tf, kf)}.npz")["amoc"].mean() / SV
        left = (f"{a['frac']:7.2f} {a['events']:6d} {a['stadial']:5.0f} {a['interstadial']:5.0f} {amoc(a):5.1f}"
                if a else " " * 34)
        print(f"{name(tf, kf)[3:]:20s} | {left} | {eq['amoc'][-1] / SV:7.1f} {eq['amoc_north'][-1] / SV:7.1f} "
              f"{drift:+8.2f} | {b['frac']:7.2f} {b['events']:6d} {b['stadial']:5.0f} {b['interstadial']:5.0f} "
              f"{amoc(b):5.1f} {b['dS_box']:+6.3f}")

    # transects: map protocol (own fluxes) against fixed baseline hydrology
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    transects = [("wind stress $\\tau$ (N/m$^2$), $K_{gm}$ = 800 m$^2$/s", [p for p in POINTS if p[1] == 1.0], 0, TAU0),
                 ("$K_{gm}$ (m$^2$/s), $\\tau$ = 0.1 N/m$^2$", [p for p in POINTS if p[0] == 1.0], 1, K0)]
    rows = [("frac", "stadial fraction", False), ("interstadial", "mean interstadial (yr)", True),
            ("stadial", "mean stadial (yr)", True)]
    fig, axs = plt.subplots(len(rows), 2, figsize=(10, 8.5), sharex="col")
    for j, (xlabel, pts, idx, scale) in enumerate(transects):
        pts = sorted(pts, key=lambda p: p[idx])
        x = [p[idx] * scale for p in pts]
        for i, (key, ylabel, logy) in enumerate(rows):
            own_v = [stats(map_dir / f"map_tau{p[0]:.2f}_K{p[1]:.2f}.npz")[key] for p in pts]
            fix_v = [stats(outdir / f"{name(*p)}.npz")[key] for p in pts]
            axs[i, j].plot(x, own_v, "o--", color="0.5", lw=1.5, ms=8, label="own fluxes (map protocol)")
            axs[i, j].plot(x, fix_v, "o-", color="tab:blue", lw=2, ms=8, label="fixed baseline fluxes")
            if logy:
                axs[i, j].set_yscale("log")
            axs[i, 0].set_ylabel(ylabel)
        if idx == 1:
            axs[0, j].set_xscale("log")
            axs[-1, j].set_xticks(x, [f"{v:.0f}" for v in x])
            axs[-1, j].minorticks_off()
        axs[-1, j].set_xlabel(xlabel)
    axs[0, 0].legend(fontsize=8)
    fig.suptitle(f"Test 0: Southern Ocean transects at ΔT = {DT:+.1f} °C with and without fixed hydrology (seed {SEED})",
                 x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir / "fig_so_fixed_hydrology.png", dpi=130)
