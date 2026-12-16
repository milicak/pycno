"""
Multi-seed, long-noise ensemble of the fixed-hydrology Southern Ocean experiments.

    python examples/nv_so_ensemble.py [OUTDIR] [--seeds 0-9] [--years 50000] [--procs 8]
                                      [--family A|B|AB] [--configs NAME,...] [--chunk YEARS]
                                      [--phase spinup|equil|noise|analyze|all]

See ``docs/ensemble_plan.md``. Family A is the 5 x 5 (tau, K_gm) map with constant K
(``nv_so_fixed_hydrology.py --full``), family B the Visbeck wind transect
(``nv_so_visbeck.py``). Protocol, per configuration:

1. spin-up (shared): baseline tau = 0.1, K_gm = 800, Delta T = -6.5 degC, 8000 yr restored,
   then mixed boundary conditions; reuses ``figures/so_fixed_hydrology/spinup_base.pkl``;
2. re-equilibration (shared by all seeds): copy, set tau and K_gm (A) or tau and the
   calibrated Visbeck length (B), 8000 yr without noise; the state is pickled;
3. noise: copy the phase-2 state, add the red noise of the map with
   ``noise_seed(-6.5, seed)``, run ``--years``.

The noise series is indexed by absolute model time and its first values do not depend on
its length, so the first 20 kyr of seed 0 repeat the single-seed 20-kyr runs exactly.

Every file is written to ``<name>.tmp`` and renamed when complete; existing outputs are
skipped, so a stopped run resumes where it stopped. Files:

    OUTDIR/spinup_base.pkl, calibration.json
    OUTDIR/equil/<config>.pkl, OUTDIR/equil/<config>_eq.npz
    OUTDIR/runs/<config>_s<seed>.npz
    OUTDIR/summary/ensemble_runs.csv, ensemble_stats.csv, headline.txt, *.png

with <config> = fh_tau<t>_K<k> (A) or vis_tau<t> (B).
"""

import copy
import csv
import json
import os
import pickle
import shutil
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_sweep import noise_seed  # noqa: E402
from nv_do_twocol_stats import mixed_layer_depth, mld_stadials  # noqa: E402
from nv_so_fixed_hydrology import DT, EQUIL, GRID, SPINUP, TAU_FACTORS, base_params, name  # noqa: E402
from nv_so_regime_map import K0, TAU0, stats  # noqa: E402
from nv_so_visbeck import calibrate, record_K, vname  # noqa: E402

from pycno.nv import ChannelBasinModel  # noqa: E402
from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.parameters import G, thermal_expansion  # noqa: E402

SV = 1e6
CHUNK = 10000.0  # years per call of model.run in phase 3 (keeps the memory per worker small)
FH_SPINUP = Path("figures/so_fixed_hydrology/spinup_base.pkl")
NOISE_STD = 4.5e-4 * (0.23 + abs(DT)) / (G * thermal_expansion(3.0, 35.0, "roquet"))


# ----------------------------------------------------------------------
# configurations
# ----------------------------------------------------------------------
def configs(family):
    """{config name: (family, tau factor, K factor or None)}."""
    out = {}
    if "A" in family:
        out.update({name(tf, kf): ("A", tf, kf) for tf, kf in GRID})
    if "B" in family:
        out.update({vname(tf): ("B", tf, None) for tf in TAU_FACTORS})
    return out


def apply_config(m, fam, tf, kf, l_cal):
    """Set tau and the eddy closure of a configuration; the baseline salt fluxes stay."""
    if fam == "A":
        m.p = m.p.copy(tau=TAU0 * tf, K_gm=K0 * kf)
    else:
        m.p = m.p.copy(tau=TAU0 * tf, eddy_closure="visbeck", visbeck_length=l_cal)


def write_atomic(path, save):
    """Call save(tmp_path) and rename to path."""
    path = Path(path)
    tmp = path.with_name(path.name + ".tmp")
    save(tmp)
    os.replace(tmp, path)


def savez(path, **data):
    # np.savez_compressed appends .npz to names without it, so write through a file object
    def save(tmp):
        with open(tmp, "wb") as f:
            np.savez_compressed(f, **data)
    write_atomic(path, save)


def pickle_dump(path, obj):
    def save(tmp):
        with open(tmp, "wb") as f:
            pickle.dump(obj, f)
    write_atomic(path, save)


def load_pickle(path):
    with open(path, "rb") as f:
        return pickle.load(f)


# ----------------------------------------------------------------------
# phases
# ----------------------------------------------------------------------
def phase_spinup(outdir):
    spin = outdir / "spinup_base.pkl"
    if not spin.exists():
        if FH_SPINUP.exists():
            shutil.copyfile(FH_SPINUP, spin.with_name(spin.name + ".tmp"))
            os.replace(spin.with_name(spin.name + ".tmp"), spin)
            print(f"spin-up: copied {FH_SPINUP}", flush=True)
        else:
            t0 = time.time()
            m = ChannelBasinModel(base_params())
            m.run(SPINUP)
            m.switch_to_mixed_boundary_conditions()
            pickle_dump(spin, m)
            print(f"spin-up: {time.time() - t0:.0f} s", flush=True)
    m = load_pickle(spin)
    cal_file = outdir / "calibration.json"
    if not cal_file.exists():
        K_def, l_cal = calibrate(m)
        cal = dict(visbeck_length_default=m.p.visbeck_length, K_default_length=K_def, visbeck_length_cal=l_cal,
                   K_target=K0, visbeck_alpha=m.p.visbeck_alpha, visbeck_depth=m.p.visbeck_depth)
        write_atomic(cal_file, lambda tmp: Path(tmp).write_text(json.dumps(cal, indent=1)))
    cal = json.loads(cal_file.read_text())
    F = m.forcing(m.t_years)
    psi_parts, psi_S = m.overturning(F, parts=True)
    gate = dict(t=m.t_years, amoc=sum(psi_parts.values()).max() / SV, nordic=psi_parts["north"].max() / SV,
                subpolar=psi_parts["subpolar"].max() / SV, so_upper=psi_S.max() / SV,
                aabw=max(-psi_S.min(), 0.0) / SV, S_box=m.S_channel, l_cal_km=cal["visbeck_length_cal"] / 1e3,
                K_default=cal["K_default_length"])
    print("G1/G2 spin-up state: " + ", ".join(f"{k} {v:.3f}" for k, v in gate.items()), flush=True)
    return cal["visbeck_length_cal"]


def equil_worker(args):
    cname, fam, tf, kf, l_cal, outdir = args
    t0 = time.time()
    m = copy.deepcopy(load_pickle(Path(outdir) / "spinup_base.pkl"))
    apply_config(m, fam, tf, kf, l_cal)
    K_start = float(np.atleast_1d(m.eddy_diffusivity(m.b_basin, _slope(m)))[0])
    eq = m.run(EQUIL)
    K_end = float(np.atleast_1d(m.eddy_diffusivity(m.b_basin, _slope(m)))[0])
    savez(Path(outdir) / "equil" / f"{cname}_eq.npz", time=eq.time, amoc=eq.amoc, amoc_north=eq.amoc_north,
          amoc_subpolar=eq.amoc_subpolar, aabw=eq.aabw, mld=mixed_layer_depth(eq), S_box=eq.S_channel_box,
          S_basin=eq.S_basin.mean(axis=1), K_start=K_start, K_end=K_end)
    pickle_dump(Path(outdir) / "equil" / f"{cname}.pkl", m)  # before any wrapping of eddy_diffusivity
    return cname, time.time() - t0


def _slope(m):
    from nv_so_visbeck import channel_slope
    return channel_slope(m)


def noise_worker(args):
    cname, fam, tf, kf, l_cal, seed, years, outdir, chunk = args
    t0 = time.time()
    m = copy.deepcopy(load_pickle(Path(outdir) / "equil" / f"{cname}.pkl"))
    t_start = m.t_years
    m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=NOISE_STD, tau=15, seed=noise_seed(DT, seed),
                                                            length_years=t_start + years + 100))
    log = record_K(m) if fam == "B" else None
    keys = ["time", "amoc", "amoc_north", "amoc_subpolar", "aabw", "mld", "T_deep", "S_deep", "S_box", "S_basin"]
    acc = {k: [] for k in keys}
    done = 0.0
    while done < years - 1e-9:
        n = min(chunk, years - done)
        r = m.run(n)
        deep = r.z < -3000.0
        part = dict(time=r.time, amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar, aabw=r.aabw,
                    mld=mixed_layer_depth(r), T_deep=r.T_basin[:, deep].mean(axis=1),
                    S_deep=r.S_basin[:, deep].mean(axis=1), S_box=r.S_channel_box, S_basin=r.S_basin.mean(axis=1))
        for k in keys:
            acc[k].append(part[k])
        done += n
    data = {k: np.concatenate(v) for k, v in acc.items()}
    extra = dict(tau=TAU0 * tf, dT=DT, seed=seed, noise_seed=noise_seed(DT, seed), years=years)
    if fam == "A":
        extra["K_gm"] = K0 * kf
    else:
        yrs = np.array(sorted(log))
        extra.update(visbeck_length=l_cal, K_time=yrs, K=np.array([log[y] for y in yrs]))
    out = Path(outdir) / "runs" / f"{cname}_s{seed}.npz"
    savez(out, **data, **extra)
    s = stats(out)
    return cname, seed, time.time() - t0, s["frac"], s["events"]


# ----------------------------------------------------------------------
# analysis
# ----------------------------------------------------------------------
#: a run is in the "subpolar-collapsed" regime from the first year of a period of at least
#: SUBPOLAR_MIN_YEARS with the subpolar cell below SUBPOLAR_OFF Sv (the rearranged northern state
#: of examples/nv_heinrich_step1.py: the Nordic cell takes over); D-O statistics use only the
#: years before it
SUBPOLAR_OFF, SUBPOLAR_MIN_YEARS = 1.0, 500
STAT_KEYS = ("frac", "events", "stadial", "interstadial", "amoc", "aabw", "K")


def sustained_collapse(amoc_subpolar):
    """Index of the first year of the first period of >= SUBPOLAR_MIN_YEARS with the subpolar cell
    below SUBPOLAR_OFF Sv, or None."""
    off = np.r_[False, amoc_subpolar / SV < SUBPOLAR_OFF, False].astype(int)
    starts, ends = np.flatnonzero(np.diff(off) == 1), np.flatnonzero(np.diff(off) == -1)
    for a, b in zip(starts, ends):
        if b - a >= SUBPOLAR_MIN_YEARS:
            return int(a)
    return None


def run_record(f, kf):
    """Per-run record: valid years (before a subpolar collapse), stadial years, events, the complete
    stadial and interstadial durations (yr), and sums of AMOC, AABW and K over the valid years."""
    d = np.load(f)
    n = d["time"].size
    c = sustained_collapse(d["amoc_subpolar"])
    v = n if c is None else c
    rec = dict(years=n, valid=v, collapse_year=np.nan if c is None else float(c),
               dS_box=float(d["S_box"][-1] - d["S_box"][0]), dS_basin=float(d["S_basin"][-1] - d["S_basin"][0]),
               st_years=0, events=0, IS=[], ST=[], amoc=0.0, aabw=0.0, K=0.0)
    if v < 100:
        return rec
    t = d["time"][:v]
    st = mld_stadials(np.convolve(np.pad(d["mld"][:v], 12, mode="edge"), np.ones(25) / 25, mode="valid"))
    e = np.r_[0, np.flatnonzero(np.diff(st.astype(int))) + 1, st.size]
    for x, y in zip(e[:-1], e[1:]):
        if x > 0 and y < st.size:  # complete segments only; y is the first index of the next segment
            (rec["ST"] if st[x] else rec["IS"]).append(float(t[y] - t[x]))
    K = d["K"][:v] if "K" in d else np.full(v, K0 * kf)
    rec.update(st_years=int(st.sum()), events=int(np.sum(np.diff(st.astype(int)) == 1)),
               amoc=float(d["amoc"][:v].sum() / SV), aabw=float(d["aabw"][:v].sum() / SV), K=float(np.sum(K)))
    return rec


def pooled(recs):
    """Statistics pooled over runs: fractions and means weighted by valid years, durations by events."""
    use = [r for r in recs if r["valid"] >= 100]
    if not use:
        return None
    V = sum(r["valid"] for r in use)
    IS = [x for r in use for x in r["IS"]]
    ST = [x for r in use for x in r["ST"]]
    return dict(frac=sum(r["st_years"] for r in use) / V, events=sum(r["events"] for r in use) / V * 50000.0,
                interstadial=np.mean(IS) if IS else np.nan, stadial=np.mean(ST) if ST else np.nan,
                amoc=sum(r["amoc"] for r in use) / V, aabw=sum(r["aabw"] for r in use) / V,
                K=sum(r["K"] for r in use) / V, n_interstadials=len(IS), n_stadials=len(ST), valid_kyr=V / 1000.0)


def pooled_ci(recs, n=4000):
    """Pooled estimate and 95 % interval from a bootstrap over runs (seeds)."""
    est = pooled(recs)
    rng = np.random.default_rng(12345)
    boots = [pooled([recs[i] for i in rng.integers(0, len(recs), len(recs))]) for _ in range(n)]
    out = dict(est)
    for k in STAT_KEYS:
        vals = np.array([b[k] for b in boots if b is not None and np.isfinite(b[k])])
        out[f"{k}_lo"], out[f"{k}_hi"] = np.percentile(vals, [2.5, 97.5]) if vals.size else (np.nan, np.nan)
    return out


def phase_analyze(outdir, cfgs, seeds):
    summ = outdir / "summary"
    summ.mkdir(exist_ok=True)
    per_run, table, recs_by_cfg, collapsed = [], [], {}, []
    for cname, (fam, tf, kf) in cfgs.items():
        recs = []
        for s in seeds:
            f = outdir / "runs" / f"{cname}_s{s}.npz"
            if not f.exists():
                continue
            r = run_record(f, kf)
            r["seed"] = s
            recs.append(r)
            one = pooled([r]) or dict.fromkeys(STAT_KEYS, np.nan)
            per_run.append(dict(config=cname, family=fam, tau=TAU0 * tf, seed=s, valid_years=r["valid"],
                                collapse_year=r["collapse_year"], **{k: one[k] for k in STAT_KEYS},
                                dS_box=r["dS_box"], dS_basin=r["dS_basin"]))
            if np.isfinite(r["collapse_year"]):
                collapsed.append(f"{cname} seed {s} (from year {int(r['collapse_year'])})")
        if not recs:
            continue
        recs_by_cfg[cname] = recs
        eq = np.load(outdir / "equil" / f"{cname}_eq.npz")
        st = pooled_ci(recs)
        line = dict(config=cname, family=fam, tau=TAU0 * tf, K_gm=(K0 * kf if kf else np.nan), K_mean=st["K"],
                    n_seeds=len(recs), n_collapsed=sum(np.isfinite(r["collapse_year"]) for r in recs),
                    valid_kyr=st["valid_kyr"], n_interstadials=st["n_interstadials"], n_stadials=st["n_stadials"],
                    eq_amoc=eq["amoc"][-1] / SV, eq_nordic=eq["amoc_north"][-1] / SV, eq_K=float(eq["K_end"]))
        for k in STAT_KEYS:
            line.update({k: st[k], f"{k}_lo": st[f"{k}_lo"], f"{k}_hi": st[f"{k}_hi"]})
        table.append(line)

    for path, rows in [(summ / "ensemble_runs.csv", per_run), (summ / "ensemble_stats.csv", table)]:
        if rows:
            with open(path, "w", newline="") as f:
                w = csv.DictWriter(f, fieldnames=list(rows[0]))
                w.writeheader()
                w.writerows(rows)

    # headline: wind leverage on interstadials, R = IS(tau x1.5) / IS(tau x0.5) (pooled durations), constant
    # K = 800 and Visbeck, with a bootstrap over seeds paired between the two ends and the two closures
    lines = []
    pairs = {"constant K = 800": (name(1.5, 1.0), name(0.5, 1.0)), "Visbeck": (vname(1.5), vname(0.5))}
    pairs = {k: v for k, v in pairs.items() if all(c in recs_by_cfg for c in v)}
    if pairs:
        common = sorted(set.intersection(*[{r["seed"] for r in recs_by_cfg[c]} for v in pairs.values() for c in v]))
        get = {c: {r["seed"]: r for r in recs_by_cfg[c]} for v in pairs.values() for c in v}
        ratio = lambda hi, lo, idx: (pooled([get[hi][common[i]] for i in idx])["interstadial"]  # noqa: E731
                                     / pooled([get[lo][common[i]] for i in idx])["interstadial"])
        rng = np.random.default_rng(12345)
        boot_idx = [rng.integers(0, len(common), len(common)) for _ in range(4000)]
        boots = {}
        for label, (hi, lo) in pairs.items():
            R = ratio(hi, lo, range(len(common)))
            boots[label] = np.array([ratio(hi, lo, idx) for idx in boot_idx])
            a, b = np.percentile(boots[label], [2.5, 97.5])
            lines.append(f"{label:17s} R = IS(0.15)/IS(0.05) = {R:6.1f}  (95% CI {a:.1f}-{b:.1f}, {len(common)} seeds)")
        if len(pairs) == 2:
            (l1, (h1, o1)), (l2, (h2, o2)) = pairs.items()
            q = boots[l1] / boots[l2]
            red = ratio(h1, o1, range(len(common))) / ratio(h2, o2, range(len(common)))
            lines.append(f"reduction factor R_const / R_visbeck = {red:.2f}  (95% CI {np.percentile(q, 2.5):.2f}-"
                         f"{np.percentile(q, 97.5):.2f})")
    lines.append(f"runs with a sustained subpolar collapse (statistics use the years before it): {len(collapsed)}"
                 + "".join(f"\n  {c}" for c in collapsed))
    lines += gate_checks(outdir, cfgs, per_run)
    (summ / "headline.txt").write_text("\n".join(lines) + "\n")
    print("\n".join(lines), flush=True)
    _plots(summ, table)


def gate_checks(outdir, cfgs, per_run):
    """G4: seed 0 must repeat the single-seed 20-kyr runs (same years); G5: salt drift."""
    lines = []
    refdir = {"A": Path("figures/so_fixed_hydrology"), "B": Path("figures/so_visbeck")}
    same = differ = 0
    for cname, (fam, tf, kf) in cfgs.items():
        f, ref = outdir / "runs" / f"{cname}_s0.npz", refdir[fam] / f"{cname}.npz"
        if not (f.exists() and ref.exists()):
            continue
        a, b = np.load(f), np.load(ref)
        n = min(a["time"].size, b["time"].size)
        ok = all(np.array_equal(a[k][:n], b[k][:n]) for k in ("time", "amoc", "amoc_north", "mld", "S_box"))
        same, differ = same + ok, differ + (not ok)
        if not ok:
            lines.append(f"G4 MISMATCH {cname}: seed 0 differs from {ref} in the first {n} years")
    lines.append(f"G4 seed 0 against the single-seed runs: {same} identical, {differ} different")
    if per_run:
        worst = max(per_run, key=lambda r: max(abs(r["dS_box"]), abs(r["dS_basin"])))
        w = max(abs(worst["dS_box"]), abs(worst["dS_basin"]))
        lines.append(f"G5 largest salt drift {w:.3f} psu ({worst['config']} seed {worst['seed']}): "
                     f"{'pass' if w < 0.05 else 'FAIL'} (limit 0.05)")
    return lines


def _plots(summ, table):
    import matplotlib

    matplotlib.use("Agg")
    import matplotlib.pyplot as plt

    A = [r for r in table if r["family"] == "A" and abs(r["K_gm"] - K0) < 1]
    B = [r for r in table if r["family"] == "B"]
    if not (A or B):
        return
    panels = [("frac", "stadial fraction", False), ("interstadial", "mean interstadial (yr)", True),
              ("stadial", "mean stadial (yr)", True), ("aabw", "AABW cell (Sv)", False)]
    fig, axs = plt.subplots(1, len(panels), figsize=(16, 3.8))
    for a, (k, label, logy) in zip(axs, panels):
        for rows, kw in [(A, dict(color="0.45", ls="--", label="constant K = 800")),
                         (B, dict(color="tab:red", ls="-", label="Visbeck"))]:
            if rows:
                x = np.array([r["tau"] for r in rows])
                y = np.array([r[k] for r in rows])
                err = np.array([[r[k] - r[f"{k}_lo"] for r in rows], [r[f"{k}_hi"] - r[k] for r in rows]])
                a.errorbar(x, y, yerr=err, marker="o", ms=6, capsize=3, lw=1.8, **kw)
        a.set_yscale("log" if logy else "linear")
        a.set_title(label, fontsize=10)
        a.set_xlabel(r"$\tau$ (N/m$^2$)")
    axs[0].legend(fontsize=8)
    n = max(r["n_seeds"] for r in A + B)
    fig.suptitle(f"Wind transect, constant K vs Visbeck: ensemble mean and 95% bootstrap interval over seeds "
                 f"(up to {n} seeds), ΔT = {DT:+.1f} °C", x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(summ / "fig_transect_const_vs_visbeck.png", dpi=130)


# ----------------------------------------------------------------------
def parse_seeds(text):
    out = []
    for part in text.split(","):
        if "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(int(part))
    return out


if __name__ == "__main__":
    argv = sys.argv[1:]
    opt = lambda k, default: argv[argv.index(k) + 1] if k in argv else default  # noqa: E731
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/so_ensemble")
    seeds = parse_seeds(opt("--seeds", "0-9"))
    years = float(opt("--years", "50000"))
    procs = int(opt("--procs", "8"))
    family = opt("--family", "AB")
    phase = opt("--phase", "all")
    cfgs = configs(family)
    if "--configs" in argv:
        wanted = opt("--configs", "").split(",")
        cfgs = {k: v for k, v in cfgs.items() if k in wanted}
    for sub in ("equil", "runs", "summary"):
        (outdir / sub).mkdir(parents=True, exist_ok=True)
    print(f"{len(cfgs)} configurations x {len(seeds)} seeds x {years:.0f} yr -> {outdir}", flush=True)

    l_cal = phase_spinup(outdir) if phase in ("spinup", "equil", "noise", "all") else None
    if phase in ("equil", "all"):
        todo = [(c, *v, l_cal, str(outdir)) for c, v in cfgs.items() if not (outdir / "equil" / f"{c}.pkl").exists()]
        with Pool(max(1, min(procs, len(todo)))) as pool:
            for c, dt in pool.imap_unordered(equil_worker, todo):
                print(f"equil {c}: {dt:.0f} s", flush=True)
    if phase in ("noise", "all"):
        chunk = float(opt("--chunk", CHUNK))
        todo = [(c, *v, l_cal, s, years, str(outdir), chunk) for c, v in cfgs.items() for s in seeds
                if not (outdir / "runs" / f"{c}_s{s}.npz").exists()]
        # headline comparison first: Visbeck (B) and the constant-K row K = 800 of A
        todo.sort(key=lambda a: 0 if a[1] == "B" or a[3] == 1.0 else 1)
        print(f"noise: {len(todo)} runs to do", flush=True)
        with Pool(max(1, min(procs, len(todo)))) as pool:
            for c, s, dt, frac, ev in pool.imap_unordered(noise_worker, todo):
                print(f"{time.strftime('%H:%M:%S')} {c} seed {s}: {dt:.0f} s, stadial fraction {frac:.2f}, "
                      f"{ev} events", flush=True)
    if phase in ("analyze", "all"):
        phase_analyze(outdir, cfgs, seeds)
