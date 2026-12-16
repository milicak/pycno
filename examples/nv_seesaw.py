"""
Southern heat-reservoir (bipolar seesaw) runs: the null test and the feedback screening.

    python examples/nv_seesaw.py OUTDIR --dT -6.5,-7 [--seeds 0-9] [--years 50000] [--procs 8]
                                 [--feedback null|brine|surface|aabwT|wind+|wind-|brine+surface,...]

Protocol (as for the ensemble, ``docs/ensemble_plan.md``): D-O configuration of
``nv_so_fixed_hydrology.base_params`` at the given cooling, tau = 0.1 N/m^2, K_gm = 800 m^2/s;
8000-yr restored spin-up, switch to mixed boundary conditions, 8000 yr without noise
(``equil_dT<..>.pkl``; for Delta T = -6.5 the ensemble's ``figures/so_ensemble/equil/
fh_tau1.00_K1.00.pkl`` is the same state and is reused when present); then the reservoir is
started (f_s = 1, tau_h = 1000 yr) and the red noise of the map is added (seed s).

``null``: ``seesaw_compensate=False`` and no feedbacks, so the ocean is exactly that of a run
without the reservoir (at Delta T = -6.5 it repeats the ensemble run of the same seed bit for
bit). The reservoir is referenced to the state at its start; ``rereference`` moves it to any
other reference exactly (the reservoir equation is linear and the ocean does not depend on it),
e.g. to the ensemble-mean transports of the noisy climate.

Feedback runs (``brine``, ``surface``, ...): compensated, with the feedback of ``FEEDBACKS``,
referenced to the mean transports of the null runs of the same cooling (run those first).

Each run writes ``<feedback>_dT<..>_s<seed>.npz``.
"""

import copy
import pickle
import sys
import time
from multiprocessing import Pool
from pathlib import Path

import numpy as np

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_sweep import noise_seed, params  # noqa: E402
from nv_do_twocol_stats import mixed_layer_depth  # noqa: E402

from pycno.nv import ChannelBasinModel  # noqa: E402
from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.parameters import G, YEAR, thermal_expansion  # noqa: E402

FS, TAU_H, CHUNK = 1.0, 1000 * YEAR, 10000.0
ENSEMBLE_STATE = Path("figures/so_ensemble/equil/fh_tau1.00_K1.00.pkl")
FEEDBACKS = {"null": {}, "brine": dict(brine_per_south_degree=0.1),
             "surface": dict(channel_surface_per_south_degree=1.0), "aabwT": dict(aabw_T_per_south_degree=0.5),
             "wind+": dict(wind_per_south_degree=0.1), "wind-": dict(wind_per_south_degree=-0.1),
             "brine+surface": dict(brine_per_south_degree=0.1, channel_surface_per_south_degree=1.0)}


def state_path(outdir, dT):
    if abs(dT + 6.5) < 1e-9 and ENSEMBLE_STATE.exists():
        return ENSEMBLE_STATE
    return Path(outdir) / f"equil_dT{dT:+.2f}.pkl"


def make_state(outdir, dT):
    path = state_path(outdir, dT)
    if path.exists():
        return path
    p = params(dT, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True).copy(
        subpolar_exchange=5e6, subpolar_exchange_depth=300.0)
    m = ChannelBasinModel(p)
    m.run(8000)
    m.switch_to_mixed_boundary_conditions()
    m.run(8000)
    tmp = path.with_name(path.name + ".tmp")
    with open(tmp, "wb") as f:
        pickle.dump(m, f)
    tmp.replace(path)
    return path


def mean_reference(outdir, dT):
    """Mean (H_N, H_S) over all null runs of this cooling: the reference of the noisy climate."""
    files = sorted(Path(outdir).glob(f"null_dT{dT:+.2f}_s*.npz"))
    if not files:
        raise FileNotFoundError(f"run the null case at Delta T = {dT} first")
    H = [np.load(f) for f in files]
    return float(np.mean(np.concatenate([h["H_N"] for h in H]))), float(np.mean(np.concatenate([h["H_S"] for h in H])))


def rereference(d, reference):
    """T_S' of a null run (``d``, an npz) for another reference (H_N, H_S), exactly.

    The source changes by c = f_s dH_N_ref - dH_S_ref; with the implicit damping
    T_{k+1} = (T_k + dt s_k / V) / (1 + dt/tau) the difference after k steps is
    (c tau / V)(1 - a^k), a = 1 / (1 + dt/tau). Valid only for runs without compensation and
    feedbacks (the ocean does not depend on the reservoir).
    """
    if bool(d["compensate"]) or str(d["feedback"]) != "null":
        raise ValueError("rereference needs a null run (no compensation, no feedback)")
    dN, dS = reference[0] - float(d["H_ref"][0]), reference[1] - float(d["H_ref"][1])
    c = float(d["fs"]) * dN - dS
    dt, tau, V = float(d["dt"]), float(d["tau_h"]), float(d["volume"])
    k = np.round((d["time"] - float(d["t_start"])) * YEAR / dt)
    return d["T_south"] + c * tau / V * (1.0 - (1.0 / (1.0 + dt / tau)) ** k)


def run(args):
    outdir, dT, fb, seed, years, reference = args
    t0 = time.time()
    with open(state_path(outdir, dT), "rb") as f:
        m = copy.deepcopy(pickle.load(f))
    compensate = fb != "null"
    m.p = m.p.copy(southern_heat_reservoir=True, seesaw_fraction=FS, tau_south_heat=TAU_H,
                   seesaw_compensate=compensate, **FEEDBACKS[fb])
    ref = m.start_south_heat_reservoir(reference=reference)
    t_start = m.t_years
    std = 4.5e-4 * (0.23 + abs(dT)) / (G * thermal_expansion(3.0, 35.0, "roquet"))
    m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=std, tau=15, seed=noise_seed(dT, seed),
                                                            length_years=t_start + years + 100))
    keys = ["time", "amoc", "amoc_north", "amoc_subpolar", "aabw", "mld", "T_south", "H_N", "H_S", "tau",
            "S_aabw", "so_upper"]
    acc = {k: [] for k in keys}
    done = 0.0
    while done < years - 1e-9:
        n = min(CHUNK, years - done)
        r = m.run(n)
        part = dict(time=r.time, amoc=r.amoc, amoc_north=r.amoc_north, amoc_subpolar=r.amoc_subpolar, aabw=r.aabw,
                    mld=mixed_layer_depth(r), T_south=r.T_south, H_N=r.H_N, H_S=r.H_S, tau=r.tau, S_aabw=r.S_aabw,
                    so_upper=r.psi_S[:, 1:].max(axis=1))
        for k in keys:
            acc[k].append(part[k])
        done += n
    out = Path(outdir) / f"{fb}_dT{dT:+.2f}_s{seed}.npz"
    tmp = out.with_name(out.name + ".tmp")
    with open(tmp, "wb") as f:
        np.savez_compressed(f, **{k: np.concatenate(v) for k, v in acc.items()}, H_ref=np.array(ref), dT=dT,
                            seed=seed, noise_seed=noise_seed(dT, seed), fs=FS, tau_h=TAU_H, dt=m.p.dt,
                            volume=m.south_reservoir_volume, t_start=t_start, compensate=compensate, feedback=fb)
    tmp.replace(out)
    return fb, dT, seed, time.time() - t0


def parse_list(text, conv):
    out = []
    for part in text.split(","):
        if conv is int and "-" in part:
            a, b = part.split("-")
            out += list(range(int(a), int(b) + 1))
        else:
            out.append(conv(part))
    return out


if __name__ == "__main__":
    argv = sys.argv[1:]
    opt = lambda k, default: argv[argv.index(k) + 1] if k in argv else default  # noqa: E731
    outdir = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/seesaw")
    dTs = parse_list(opt("--dT", "-6.5,-7"), float)
    seeds = parse_list(opt("--seeds", "0-9"), int)
    years = float(opt("--years", "50000"))
    procs = int(opt("--procs", "8"))
    feedbacks = opt("--feedback", "null").split(",")
    outdir.mkdir(parents=True, exist_ok=True)
    with Pool(min(procs, len(dTs))) as pool:
        for path in pool.starmap(make_state, [(outdir, d) for d in dTs]):
            print("state", path, flush=True)
    todo = []
    for fb in feedbacks:
        for dT in dTs:
            ref = None if fb == "null" else mean_reference(outdir, dT)
            todo += [(outdir, dT, fb, s, years, ref) for s in seeds
                     if not (outdir / f"{fb}_dT{dT:+.2f}_s{s}.npz").exists()]
    with Pool(max(1, min(procs, len(todo)))) as pool:
        for fb, dT, s, dt in pool.imap_unordered(run, todo):
            print(f"{time.strftime('%H:%M:%S')} {fb} dT {dT:+.2f} seed {s}: {dt:.0f} s", flush=True)
