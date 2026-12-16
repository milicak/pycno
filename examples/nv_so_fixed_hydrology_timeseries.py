"""
AMOC time series of the 25 fixed-hydrology Southern Ocean runs.

    python examples/nv_so_fixed_hydrology_timeseries.py [DIR] [--years Y]

Reads the ``fh_tau<..>_K<..>.npz`` files of ``nv_so_fixed_hydrology.py --full``
(default DIR ``figures/so_fixed_hydrology``) and plots, in a 5 x 5 grid laid out like
the regime map (wind stress up, K_gm to the right), the total AMOC and the Nordic cell
against time over the 20-kyr noisy runs. Stadial years (25-yr running mean of the
Nordic mixed layer <= 100 m) are shaded. Writes ``fig_so_fixed_hydrology_amoc.png``
and, for the first Y years (default 3000), ``fig_so_fixed_hydrology_amoc_zoom.png``.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

sys.path.insert(0, str(Path(__file__).parent))
from nv_do_twocol_stats import mld_stadials  # noqa: E402
from nv_so_fixed_hydrology import DT, K_FACTORS, SEED, TAU_FACTORS, name  # noqa: E402
from nv_so_regime_map import K0, TAU0, stats  # noqa: E402

SV = 1e6


def plot(d, years, fname):
    fig, axs = plt.subplots(len(TAU_FACTORS), len(K_FACTORS), figsize=(16, 11), sharex=True, sharey=True)
    for i, tf in enumerate(TAU_FACTORS[::-1]):
        for j, kf in enumerate(K_FACTORS):
            a = axs[i, j]
            f = d / f"{name(tf, kf)}.npz"
            if not f.exists():
                a.set_visible(False)
                continue
            r = np.load(f)
            t = (r["time"] - r["time"][0]) / 1000.0
            keep = t <= years / 1000.0
            # same stadial definition as stats: edge-padded 25-yr mean, 100/300 m hysteresis
            st = mld_stadials(np.convolve(np.pad(r["mld"], 12, mode="edge"), np.ones(25) / 25, mode="valid"))
            a.fill_between(t[keep], 0, 1, where=st[keep], color="0.88", lw=0,
                           transform=a.get_xaxis_transform())
            a.plot(t[keep], r["amoc"][keep] / SV, color="k", lw=0.5, label="total AMOC")
            a.plot(t[keep], r["amoc_north"][keep] / SV, color="tab:blue", lw=0.5, label="Nordic cell")
            s = stats(f)
            a.set_title(f"τ = {TAU0 * tf:.3f}, K = {K0 * kf:.0f}: st.frac {s['frac']:.2f}", fontsize=8)
            a.tick_params(labelsize=7)
        axs[i, 0].set_ylabel("Sv", fontsize=8)
    for a in axs[-1]:
        a.set_xlabel("years after the noise starts (kyr)", fontsize=8)
    axs[0, 0].legend(fontsize=7, loc="upper right")
    fig.suptitle(f"AMOC with fixed (baseline) hydrology, ΔT = {DT:+.1f} °C, seed {SEED}; "
                 "wind stress increases upwards, K_gm to the right; grey: stadial", x=0.01, ha="left")
    fig.tight_layout()
    fig.savefig(d / fname, dpi=120)


if __name__ == "__main__":
    argv = sys.argv[1:]
    d = Path(argv[0]) if argv and not argv[0].startswith("--") else Path("figures/so_fixed_hydrology")
    zoom = float(argv[argv.index("--years") + 1]) if "--years" in argv else 3000.0
    plot(d, 1e9, "fig_so_fixed_hydrology_amoc.png")
    plot(d, zoom, "fig_so_fixed_hydrology_amoc_zoom.png")
