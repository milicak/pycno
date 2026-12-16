"""
Summary of the global-cooling sweeps of ``examples/nv_do_sweep.py``.

    python examples/nv_do_summary.py [--spinup N] OUT_FIG LABEL1=DIR1 LABEL2=DIR2a,DIR2b ...

A label may list several comma-separated directories (noise seeds of the same
configuration); their statistics are pooled for every Delta T present in any of them.

For every sweep directory (``do_dT<value>.npz`` files) and cooling level, the
AMOC after the spin-up (``--spinup``, default year 3000; use the value given to
nv_do_sweep.py) is classified with two thresholds: a stadial starts when it falls
below 3 Sv and ends when it rises above 8 Sv. With the two-column north
(``--subpolar`` runs) the Nordic cell alone is used, with 2 and 5 Sv. Prints the
stadial fraction, the number of events and the mean stadial and interstadial
lengths (with the seed spread when there are several seeds), and plots the
stadial fraction and the number of events per 10 kyr against Delta T.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import NVResults  # noqa: E402

SV = 1e6


def stadial_state(amoc, off_below=3.0, on_above=8.0):
    state = np.zeros(amoc.size, dtype=bool)
    cur = amoc[0] < off_below
    for i, a in enumerate(amoc):
        if a < off_below:
            cur = True
        elif a > on_above:
            cur = False
        state[i] = cur
    return state


def durations(res, spinup=3000):
    """Stadial flags and completed stadial / interstadial lengths after the spin-up."""
    m = res.time >= spinup
    if res.psi_subpolar is not None:  # two-column north: Nordic cell, 2 / 5 Sv
        t, st = res.time[m], stadial_state(res.amoc_north[m] / SV, off_below=2.0, on_above=5.0)
    else:
        t, st = res.time[m], stadial_state(res.amoc[m] / SV)
    edges = np.flatnonzero(np.diff(st.astype(int))) + 1
    bounds = np.concatenate([[0], edges, [st.size]])
    dur = {True: [], False: []}
    for a, b in zip(bounds[:-1], bounds[1:]):
        if a > 0 and b < st.size:
            dur[bool(st[a])].append(t[b] - t[a])  # b is the first index of the next segment
    n_events = int(np.sum(np.diff(st.astype(int)) == 1))
    return st, n_events, dur, t[-1] - t[0]


def stats(runs, spinup=3000):
    """Pooled statistics over one or more runs (noise seeds) of the same configuration."""
    fr, ev, stad, inter, years, perm = [], [], [], [], 0.0, []
    for res in runs:
        st, n, dur, length = durations(res, spinup)
        fr.append(st.mean())
        ev.append(n)
        stad += dur[True]
        inter += dur[False]
        years += length
        perm.append(bool(st[-1] and n <= 1 and st.mean() > 0.5))
    return dict(frac=np.mean(fr), frac_min=np.min(fr), frac_max=np.max(fr), events=int(np.sum(ev)),
                events_per_10kyr=np.sum(ev) / years * 1e4, seeds=len(runs),
                stadial=np.mean(stad) if stad else np.nan, interstadial=np.mean(inter) if inter else np.nan,
                permanent_off=all(perm))


if __name__ == "__main__":
    args = sys.argv[1:]
    spinup = 3000.0
    if "--spinup" in args:
        i = args.index("--spinup")
        spinup = float(args[i + 1])
        del args[i:i + 2]
    out = Path(args[0])
    sets = [arg.rsplit("=", 1) for arg in args[1:]]
    fig, axs = plt.subplots(1, 2, figsize=(11, 4))
    colors = plt.cm.viridis(np.linspace(0, 0.85, len(sets)))
    for (label, dirs), c in zip(sets, colors):
        groups = {}
        for d in dirs.split(","):
            for f in Path(d).glob("do_dT*.npz"):
                groups.setdefault(round(float(f.stem[5:]), 2), []).append(NVResults.load(f))
        rows = [(dT, stats(groups[dT], spinup)) for dT in sorted(groups, reverse=True)]
        print(f"\n{label}  ({dirs})")
        print(f"{'dT':>6s} {'seeds':>5s} {'stadial frac':>12s} {'(range)':>11s} {'events':>7s} {'/10kyr':>7s} "
              f"{'mean stadial':>13s} {'mean interst.':>14s}")
        for dT, s in rows:
            note = "  (permanent off)" if s["permanent_off"] else ""
            print(f"{dT:+6.2f} {s['seeds']:5d} {s['frac']:12.2f} {s['frac_min']:5.2f}-{s['frac_max']:4.2f} "
                  f"{s['events']:7d} {s['events_per_10kyr']:7.1f} {s['stadial']:13.0f} {s['interstadial']:14.0f}{note}")
        x = [dT for dT, _ in rows]
        f = np.array([[s["frac"], s["frac_min"], s["frac_max"]] for _, s in rows])
        axs[0].errorbar(x, f[:, 0], yerr=[f[:, 0] - f[:, 1], f[:, 2] - f[:, 0]], fmt="o-", color=c, capsize=3,
                        label=label)
        axs[1].plot(x, [s["events_per_10kyr"] for _, s in rows], "o-", color=c, label=label)
    axs[0].set_ylabel("stadial fraction (AMOC < 3 Sv)")
    axs[1].set_ylabel("collapse events per 10 kyr")
    for a in axs:
        a.set_xlabel(r"global temperature anomaly $\Delta T$ (°C)")
        a.spines[["top", "right"]].set_visible(False)
    axs[0].legend(frameon=False, fontsize=8, title="basin-north exchange", title_fontsize=8)
    fig.suptitle("pycno.nv, nonlinear EOS + sea ice: D-O statistics against global cooling", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(out, dpi=150)
