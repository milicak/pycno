"""
Wind-stress transect of the fixed-hydrology SO experiment with the Visbeck eddy closure.

    python examples/nv_so_visbeck.py [OUTPUT_DIR] [--procs N] [--plot-only]

Same protocol as ``nv_so_fixed_hydrology.py`` (baseline spin-up tau = 0.1, K_gm = 800,
Delta T = -6.5 degC, mixed BCs with the baseline salt fluxes; each point 8000 yr
noise-free, then 20 kyr with noise, seed 0), but the copy runs with
``eddy_closure="visbeck"``, so K follows the isopycnal slope and stratification.

The Visbeck length is recalibrated once on the baseline spin-up
(``figures/so_fixed_hydrology/spinup_base.pkl``) so that Visbeck gives exactly
K = 800 m^2/s there: l_cal = l_default * sqrt(800 / K_vis(l_default)). The default
182.9 km was calibrated for the warm linear-EOS control. At tau = 0.1 the Visbeck run
therefore starts from the same state as the constant-K reference point.

Writes ``vis_tau<..>.npz`` / ``vis_tau<..>_eq.npz`` (same fields as the
fixed-hydrology files plus the yearly Visbeck K), ``calibration.json`` and
``fig_so_visbeck.png`` (Visbeck against constant K = 800 along the tau transect).

``--restore-days D`` sets channel_restore_time = D days in the copies (weaker air-sea
coupling for D > 120; default OUTPUT_DIR ``figures/so_visbeck_<D>d``). The Visbeck
length stays the one calibrated on the baseline (120-day) spin-up.
"""

import copy
import json
import math
import pickle
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_sweep import noise_seed  # noqa: E402
from nv_do_twocol_stats import mixed_layer_depth, mld_stadials  # noqa: E402
from nv_so_fixed_hydrology import DT, EQUIL, SEED, SPINUP, TAU_FACTORS, YEARS, name  # noqa: E402
from nv_so_regime_map import K0, TAU0, stats  # noqa: E402

from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.overturning import isopycnal_slope  # noqa: E402
from pycno.nv.parameters import DAY, G, thermal_expansion  # noqa: E402

SV = 1e6
FH_DIR = Path("figures/so_fixed_hydrology")


def vname(tf):
    return f"vis_tau{tf:.2f}"


def channel_slope(m):
    F = m.forcing(m.t_years)
    return isopycnal_slope(m.grid, m.b_basin, length=m.p.channel_length, b_south=F["b_channel_south"],
                           b_north=F["b_channel_north"], min_outcrop_distance=m.p.min_outcrop_distance,
                           surface=m.channel_surface_profile(F))


def calibrate(m):
    """Visbeck length that gives K = K0 on the state of ``m`` (no K bounds)."""
    c = copy.deepcopy(m)
    c.p = c.p.copy(eddy_closure="visbeck", K_gm_min=0.0, K_gm_max=1e9)
    K_def = float(c.eddy_diffusivity(c.b_basin, channel_slope(c))[0])
    return K_def, c.p.visbeck_length * math.sqrt(K0 / K_def)


def record_K(m):
    """Wrap m.eddy_diffusivity to keep one K sample per model year."""
    log, orig = {}, m.eddy_diffusivity

    def wrapped(b, s):
        K = orig(b, s)
        log.setdefault(int(m.t_years), float(np.atleast_1d(K)[0]))
        return K

    m.eddy_diffusivity = wrapped
    return log


def run_point(args):
    tf, l_cal, restore_days, outdir = args
    t0 = time.time()
    with open(FH_DIR / "spinup_base.pkl", "rb") as f:
        m = copy.deepcopy(pickle.load(f))
    m.p = m.p.copy(tau=TAU0 * tf, eddy_closure="visbeck", visbeck_length=l_cal)  # baseline salt fluxes stay
    if restore_days is not None:
        m.p = m.p.copy(channel_restore_time=restore_days * DAY)
    K_start = float(m.eddy_diffusivity(m.b_basin, channel_slope(m))[0])
    log = record_K(m)
    eq = m.run(EQUIL)
    yrs = np.array(sorted(log))
    np.savez_compressed(Path(outdir) / f"{vname(tf)}_eq.npz", time=eq.time, amoc=eq.amoc,
                        amoc_north=eq.amoc_north, amoc_subpolar=eq.amoc_subpolar, aabw=eq.aabw,
                        mld=mixed_layer_depth(eq), S_box=eq.S_channel_box, S_basin=eq.S_basin.mean(axis=1),
                        K_time=yrs, K=np.array([log[y] for y in yrs]), K_start=K_start)
    log.clear()
    std = 4.5e-4 * (0.23 + abs(DT)) / (G * thermal_expansion(3.0, 35.0, "roquet"))
    m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=std, tau=15, seed=noise_seed(DT, SEED),
                                                            length_years=SPINUP + EQUIL + YEARS + 100))
    r = m.run(YEARS)
    yrs = np.array(sorted(log))
    deep = r.z < -3000.0
    np.savez_compressed(Path(outdir) / f"{vname(tf)}.npz", tau=TAU0 * tf, dT=DT, seed=SEED, visbeck_length=l_cal,
                        time=r.time, amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar,
                        aabw=r.aabw, mld=mixed_layer_depth(r), T_deep=r.T_basin[:, deep].mean(axis=1),
                        S_deep=r.S_basin[:, deep].mean(axis=1), S_box=r.S_channel_box,
                        S_basin=r.S_basin.mean(axis=1), K_time=yrs, K=np.array([log[y] for y in yrs]))
    return tf, time.time() - t0


if __name__ == "__main__":
    argv = sys.argv[1:]
    restore_days = float(argv[argv.index("--restore-days") + 1]) if "--restore-days" in argv else None
    default = Path(f"figures/so_visbeck_{restore_days:.0f}d") if restore_days else Path("figures/so_visbeck")
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else default
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 6
    outdir.mkdir(parents=True, exist_ok=True)
    cal_file = outdir / "calibration.json"
    if "--plot-only" not in argv:
        with open(FH_DIR / "spinup_base.pkl", "rb") as f:
            base = pickle.load(f)
        K_def, l_cal = calibrate(base)
        cal = dict(restore_days=restore_days, visbeck_length_default=base.p.visbeck_length, K_default_length=K_def, visbeck_length_cal=l_cal,
                   K_target=K0, visbeck_depth=base.p.visbeck_depth, visbeck_alpha=base.p.visbeck_alpha)
        cal_file.write_text(json.dumps(cal, indent=1))
        print(f"Visbeck K with the default l = {base.p.visbeck_length / 1e3:.1f} km: {K_def:.0f} m^2/s "
              f"-> l_cal = {l_cal / 1e3:.1f} km", flush=True)
        todo = [(tf, l_cal, restore_days, str(outdir)) for tf in TAU_FACTORS if not (outdir / f"{vname(tf)}.npz").exists()]
        with Pool(min(procs, max(len(todo), 1))) as pool:
            for tf, dt in pool.imap_unordered(run_point, todo):
                print(f"tau x{tf:.2f}: {dt:.0f} s", flush=True)

    cal = json.loads(cal_file.read_text())
    print(f"\nl_cal = {cal['visbeck_length_cal'] / 1e3:.1f} km (default {cal['visbeck_length_default'] / 1e3:.1f} km "
          f"gave K = {cal['K_default_length']:.0f} m^2/s on the baseline state)")
    print(f"{'tau':>6s} | {'K start':>7s} {'K eq':>6s} {'eq AMOC':>7s} {'eq Nord':>7s} | {'st.frac':>7s} {'events':>6s} "
          f"{'stad':>5s} {'inter':>5s} {'AMOC':>5s} {'AABW':>5s} {'K mean':>6s} {'K st':>5s} {'K is':>5s} | "
          f"{'const K: st.frac':>16s} {'inter':>5s} {'AABW':>5s}")
    rows = {}
    for tf in TAU_FACTORS:
        f = outdir / f"{vname(tf)}.npz"
        if not f.exists():
            continue
        s, r, eq = stats(f), np.load(f), np.load(outdir / f"{vname(tf)}_eq.npz")
        c = stats(FH_DIR / f"{name(tf, 1.0)}.npz")
        # K in stadial / interstadial years (same definition as stats: edge-padded 25-yr mean, 100/300 m)
        st = mld_stadials(np.convolve(np.pad(r["mld"], 12, mode="edge"), np.ones(25) / 25, mode="valid"))
        Ky = np.interp(r["time"], r["K_time"], r["K"])
        K_st = Ky[st].mean() if st.any() else np.nan
        K_is = Ky[~st].mean() if (~st).any() else np.nan
        s.update(amoc=r["amoc"].mean() / SV, K=Ky.mean(), K_eq=eq["K"][-1])
        rows[tf] = (s, c)
        print(f"{TAU0 * tf:6.3f} | {float(eq['K_start']):7.0f} {eq['K'][-1]:6.0f} {eq['amoc'][-1] / SV:7.1f} "
              f"{eq['amoc_north'][-1] / SV:7.1f} | {s['frac']:7.2f} {s['events']:6d} {s['stadial']:5.0f} "
              f"{s['interstadial']:5.0f} {s['amoc']:5.1f} {s['aabw']:5.1f} {s['K']:6.0f} {K_st:5.0f} {K_is:5.0f} | "
              f"{c['frac']:16.2f} {c['interstadial']:5.0f} {c['aabw']:5.1f}")

    if rows:
        import matplotlib

        matplotlib.use("Agg")
        import matplotlib.pyplot as plt

        x = [TAU0 * tf for tf in rows]
        panels = [("frac", "stadial fraction", False), ("interstadial", "mean interstadial (yr)", True),
                  ("stadial", "mean stadial (yr)", True), ("aabw", "AABW cell (Sv)", False)]
        fig, axs = plt.subplots(1, len(panels) + 1, figsize=(17, 3.6))
        for a, (key, label, logy) in zip(axs, panels):
            a.plot(x, [c[key] for _, c in rows.values()], "o--", color="0.5", lw=1.5, ms=7, label="constant K = 800")
            a.plot(x, [s[key] for s, _ in rows.values()], "o-", color="tab:red", lw=2, ms=7, label="Visbeck (l_cal)")
            a.set_yscale("log" if logy else "linear")
            a.set_title(label, fontsize=10)
            a.set_xlabel(r"$\tau$ (N/m$^2$)")
        axs[-1].plot(x, [s["K"] for s, _ in rows.values()], "o-", color="tab:red", lw=2, ms=7)
        axs[-1].axhline(K0, color="0.5", ls="--", lw=1.5)
        axs[-1].set_title("mean Visbeck K (m$^2$/s)", fontsize=10)
        axs[-1].set_xlabel(r"$\tau$ (N/m$^2$)")
        axs[0].legend(fontsize=8)
        rd = cal.get("restore_days")
        extra = f", channel restoring {rd:.0f} d" if rd else ""
        fig.suptitle(f"Fixed-hydrology wind transect with the Visbeck closure, ΔT = {DT:+.1f} °C, "
                     f"l = {cal['visbeck_length_cal'] / 1e3:.1f} km{extra} (seed {SEED}, 20 kyr)", x=0.01, ha="left",
                     fontsize=11)
        fig.tight_layout()
        fig.savefig(outdir / "fig_so_visbeck.png", dpi=130)
