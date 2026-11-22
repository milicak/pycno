"""
D-O statistics for runs with the two-column north (``subpolar_column=True``).

    python examples/nv_do_twocol_stats.py [--spinup N] DIR [DIR ...]

Stadials are defined by the northern (Nordic) cell alone: a stadial starts when it
falls below 2 Sv and ends when it rises above 5 Sv. For each ``do_dT*.npz`` after the
spin-up (``--spinup``, default year 3000) prints the stadial fraction, the number of events, the mean
stadial and interstadial lengths, the mean total AMOC in stadials and interstadials,
the mean subpolar cell in stadials, and the drift of the channel-box and basin salinity.
"""

import sys
from pathlib import Path

import numpy as np

from pycno.nv import NVResults

SV = 1e6


def nordic_stadials(amoc_north, off_below=2.0, on_above=5.0):
    st = np.zeros(amoc_north.size, dtype=bool)
    cur = amoc_north[0] < off_below
    for i, a in enumerate(amoc_north):
        if a < off_below:
            cur = True
        elif a > on_above:
            cur = False
        st[i] = cur
    return st


def stats(r, spinup=3000):
    m = r.time >= spinup
    t, st = r.time[m], nordic_stadials(r.amoc_north[m] / SV)
    a, ap = r.amoc[m] / SV, r.amoc_subpolar[m] / SV
    e = np.flatnonzero(np.diff(st.astype(int))) + 1
    b = np.r_[0, e, st.size]
    dur = {True: [], False: []}
    for x, y in zip(b[:-1], b[1:]):
        if x > 0 and y < st.size:
            dur[bool(st[x])].append(t[y - 1] - t[x])
    mean = lambda v: np.mean(v) if len(v) else np.nan  # noqa: E731
    out = dict(frac=st.mean(), events=int(np.sum(np.diff(st.astype(int)) == 1)),
               stadial=mean(dur[True]), interstadial=mean(dur[False]),
               amoc_st=mean(a[st]), amoc_is=mean(a[~st]), sub_st=mean(ap[st]), sub_min=ap.min(),
               dS_basin=r.S_basin[m][-1].mean() - r.S_basin[m][0].mean())
    if r.forcing.get("S_channel_box") is not None:
        out["dS_box"] = r.S_channel_box[m][-1] - r.S_channel_box[m][0]
    return out


if __name__ == "__main__":
    args = sys.argv[1:]
    spinup = 3000.0
    if "--spinup" in args:
        i = args.index("--spinup")
        spinup = float(args[i + 1])
        del args[i:i + 2]
    for d in args:
        print(f"\n{d}")
        print(f"{'dT':>6s} {'stad.frac':>9s} {'events':>6s} {'stadial':>8s} {'interst.':>8s} {'AMOC st':>8s} "
              f"{'AMOC is':>8s} {'subpol st':>9s} {'subpol min':>10s} {'dS box':>7s} {'dS basin':>8s}")
        for f in sorted(Path(d).glob("do_dT*.npz"), key=lambda p: -float(p.stem[5:])):
            s = stats(NVResults.load(f), spinup)
            print(f"{float(f.stem[5:]):+6.2f} {s['frac']:9.2f} {s['events']:6d} {s['stadial']:8.0f} {s['interstadial']:8.0f} "
                  f"{s['amoc_st']:8.1f} {s['amoc_is']:8.1f} {s['sub_st']:9.1f} {s['sub_min']:10.1f} "
                  f"{s.get('dS_box', np.nan):+7.2f} {s['dS_basin']:+8.3f}")
