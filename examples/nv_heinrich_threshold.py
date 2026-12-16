"""
Heinrich stage 1: freshwater threshold for a full AMOC collapse along the wind transect.

    python examples/nv_heinrich_threshold.py [OUTDIR] [--procs 8] [--refine 3] [--plot-only]

Starting states: the noise-free re-equilibrated states of the ensemble
(``figures/so_ensemble/equil``): tau = 0.05 ... 0.15 N/m^2 with constant K_gm = 800 m^2/s
(``fh_tau<..>_K1.00``) and with the calibrated Visbeck closure (``vis_tau<..>``); Delta T =
-6.5 degC, fixed baseline hydrology. Forcing: the same freshwater flux F into the subpolar and
the Nordic column (``nv_heinrich_step1.py`` showed that hosing one column only strengthens the
other), a 500-yr pulse from year 100 to 600, compensated by adding the salt back over the basin
surface; no noise; 3000 yr per run.

Pass 1 scans F = 0, 0.002, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05 Sv per column. Pass 2
halves the bracket between the largest F without and the smallest F with a full collapse
``--refine`` times (default 3).

Outcome during the pulse: ``full`` = total AMOC below 1 Sv at some time (both cells are then
small); ``partial`` = one cell below 0.5 Sv but the AMOC stays above 1 Sv; ``none`` otherwise.
After the pulse: overshoot (peak AMOC minus the pre-pulse value), recovery time (years after the
pulse until the AMOC stays within 10 % of its pre-pulse value), and the final state over the last
200 yr (``original``, ``rearranged`` = one cell dominant, ``collapsed``).

Writes ``<state>_F<F>.npz`` per run, ``summary.csv``, ``thresholds.csv`` and
``fig_heinrich_threshold.png``/``.pdf``.
"""

import copy
import csv
import pickle
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_twocol_stats import mixed_layer_depth  # noqa: E402
from nv_so_fixed_hydrology import TAU_FACTORS, name  # noqa: E402
from nv_so_visbeck import vname  # noqa: E402

from pycno.nv.forcing import Pulses  # noqa: E402

SV = 1e6
EQUIL = Path("figures/so_ensemble/equil")
F_SCAN = [0.0, 0.002, 0.005, 0.01, 0.015, 0.02, 0.03, 0.04, 0.05]
PULSE, YEARS = (100.0, 600.0), 3000.0
STATES = {**{name(tf, 1.0): ("constant K", 0.1 * tf) for tf in TAU_FACTORS},
          **{vname(tf): ("Visbeck", 0.1 * tf) for tf in TAU_FACTORS}}


def fname(state, F):
    return f"{state}_F{F:.5f}.npz"


def run(args):
    state, F, outdir = args
    t0w = time.time()
    with open(EQUIL / f"{state}.pkl", "rb") as f:
        m = copy.deepcopy(pickle.load(f))
    t0 = m.t_years
    pulse = Pulses([(t0 + PULSE[0], t0 + PULSE[1])], F * SV) if F > 0 else 0.0
    m.p = m.p.copy(freshwater_flux_subpolar=pulse, freshwater_flux_north=pulse, compensate_hosing=True)
    r = m.run(YEARS)
    z = r.z
    mid = (z <= -500) & (z >= -1500)
    out = Path(outdir) / fname(state, F)
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "wb") as fh:
        np.savez_compressed(fh, time=r.time - t0, F=F, amoc=r.amoc, amoc_north=r.amoc_north,
                            amoc_subpolar=r.amoc_subpolar, aabw=r.aabw, so_upper=r.psi_S[:, 1:].max(axis=1),
                            T_mid=r.T_basin[:, mid].mean(axis=1), mld_north=mixed_layer_depth(r),
                            S_box=r.S_channel_box)
    tmp.replace(out)
    return state, F, time.time() - t0w


def metrics(path):
    d = np.load(path)
    t, A, Ap, An = d["time"], d["amoc"] / SV, d["amoc_subpolar"] / SV, d["amoc_north"] / SV
    pre = t < PULSE[0]
    dur = (t >= PULSE[0]) & (t < PULSE[1])
    aft = t >= PULSE[1]
    last = t >= t[-1] - 200
    A0, Ap0, An0 = A[pre].mean(), Ap[pre].mean(), An[pre].mean()
    if A[dur].min() < 1.0:
        outcome = "full"
    elif min(Ap[dur].min(), An[dur].min()) < 0.5:
        outcome = "partial"
    else:
        outcome = "none"
    below = np.flatnonzero(dur & (A < 1.0))
    collapse_time = float(t[below[0]] - PULSE[0]) if below.size else np.nan
    outside = np.flatnonzero(aft & (np.abs(A - A0) > 0.1 * A0))
    if not outside.size:
        recovery = 0.0
    elif outside[-1] == t.size - 1:
        recovery = np.nan  # still outside the band at the end
    else:
        recovery = float(t[outside[-1] + 1] - PULSE[1])
    Al, Apl, Anl = A[last].mean(), Ap[last].mean(), An[last].mean()
    if Al < 1.0:
        final = "collapsed"
    elif abs(Al - A0) < 0.1 * A0 and abs(Apl - Ap0) < 0.5 and abs(Anl - An0) < 0.5:
        final = "original"
    else:
        final = "rearranged"
    return dict(F=float(d["F"]), outcome=outcome, amoc_pre=A0, amoc_min=A[dur].min(), sub_min=Ap[dur].min(),
                nordic_min=An[dur].min(), collapse_time=collapse_time, overshoot=A[aft].max() - A0,
                recovery=recovery, final=final, amoc_final=Al, sub_final=Apl, nordic_final=Anl,
                dT_mid=d["T_mid"].max() - d["T_mid"][pre].mean(),
                aabw_change=np.abs(d["aabw"] / SV - d["aabw"][pre].mean() / SV).max(),
                so_upper_change=np.abs(d["so_upper"] / SV - d["so_upper"][pre].mean() / SV).max())


def bracket(outdir, state):
    """(largest F without, smallest F with a full collapse) among the runs done so far."""
    res = sorted((metrics(f) for f in Path(outdir).glob(f"{state}_F*.npz")), key=lambda m: m["F"])
    full = [m["F"] for m in res if m["outcome"] == "full"]
    if not full:
        return None
    hi = min(full)
    lo = max([m["F"] for m in res if m["F"] < hi], default=0.0)
    nonmono = [m["F"] for m in res if m["F"] > hi and m["outcome"] != "full"]
    return lo, hi, nonmono


def run_all(outdir, todo, procs):
    todo = [(s, F, str(outdir)) for s, F in todo if not (Path(outdir) / fname(s, F)).exists()]
    if not todo:
        return
    with Pool(min(procs, len(todo))) as pool:
        for s, F, dt in pool.imap_unordered(run, todo):
            print(f"{time.strftime('%H:%M:%S')} {s} F = {F:.4f} Sv: {dt:.0f} s", flush=True)


def summarize(outdir):
    rows, th = [], []
    for state, (closure, tau) in STATES.items():
        res = sorted((metrics(f) for f in Path(outdir).glob(f"{state}_F*.npz")), key=lambda m: m["F"])
        rows += [dict(state=state, closure=closure, tau=tau, **m) for m in res]
        b = bracket(outdir, state)
        th.append(dict(state=state, closure=closure, tau=tau, F_lo=b[0] if b else np.nan,
                       F_crit=b[1] if b else np.nan, non_monotonic=";".join(f"{x:.4f}" for x in b[2]) if b else ""))
    for path, data in ((Path(outdir) / "summary.csv", rows), (Path(outdir) / "thresholds.csv", th)):
        with open(path, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(data[0]))
            w.writeheader()
            w.writerows(data)
    return rows, th


def plot(outdir, rows, th):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    cols = {"constant K": ("0.35", "--", "o"), "Visbeck": ("#c0392b", "-", "s")}
    fig, axs = plt.subplots(1, 3, figsize=(10.5, 3.2))
    for closure, (col, ls, mk) in cols.items():
        T = [r for r in th if r["closure"] == closure]
        tau = np.array([r["tau"] for r in T])
        hi = np.array([r["F_crit"] for r in T])
        lo = np.array([r["F_lo"] for r in T])
        axs[0].errorbar(tau, 0.5 * (lo + hi), yerr=0.5 * (hi - lo), color=col, ls=ls, marker=mk, capsize=3,
                        label=closure)
        for k, key in ((1, "overshoot"), (2, "recovery")):
            sel = [r for r in rows if r["closure"] == closure and abs(r["F"] - 0.05) < 1e-9]
            sel.sort(key=lambda r: r["tau"])
            axs[k].plot([r["tau"] for r in sel], [r[key] for r in sel], color=col, ls=ls, marker=mk, label=closure)
    axs[0].set_ylabel("F per column (Sv)")
    axs[0].set_title("(a) threshold for a full collapse", loc="left", fontsize=9)
    axs[1].set_ylabel("Sv")
    axs[1].set_title("(b) overshoot after a 0.05-Sv pulse", loc="left", fontsize=9)
    axs[2].set_ylabel("yr")
    axs[2].set_title("(c) recovery time after a 0.05-Sv pulse", loc="left", fontsize=9)
    for a in axs:
        a.set_xlabel("τ (N m⁻²)")
        a.set_xticks([0.05, 0.1, 0.15])
        a.grid(alpha=0.25)
    axs[0].legend(frameon=False, fontsize=8)
    fig.tight_layout()
    for ext in ("png", "pdf"):
        fig.savefig(Path(outdir) / f"fig_heinrich_threshold.{ext}", dpi=200)


if __name__ == "__main__":
    argv = sys.argv[1:]
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/heinrich_stage1")
    procs = int(argv[argv.index("--procs") + 1]) if "--procs" in argv else 8
    n_refine = int(argv[argv.index("--refine") + 1]) if "--refine" in argv else 3
    outdir.mkdir(parents=True, exist_ok=True)
    if "--plot-only" not in argv:
        print(f"pass 1: {len(STATES)} states x {len(F_SCAN)} fluxes", flush=True)
        run_all(outdir, [(s, F) for s in STATES for F in F_SCAN], procs)
        for k in range(n_refine):
            todo = []
            for s in STATES:
                b = bracket(outdir, s)
                if b and b[1] - b[0] > 1e-6:
                    todo.append((s, round(0.5 * (b[0] + b[1]), 6)))
            print(f"refinement {k + 1}: {len(todo)} runs", flush=True)
            run_all(outdir, todo, procs)
    rows, th = summarize(outdir)
    plot(outdir, rows, th)
    print(f"\n{'state':18s} {'closure':10s} {'tau':>5s} {'F_crit (Sv per column)':>24s} non-monotonic")
    for r in th:
        print(f"{r['state']:18s} {r['closure']:10s} {r['tau']:5.3f} {r['F_lo']:10.4f} < F <= {r['F_crit']:.4f}   "
              f"{r['non_monotonic']}")
