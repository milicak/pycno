"""
Figure of the Heinrich step-1 experiments (``nv_heinrich_step1.py``), one colour per hosing type.

    python examples/nv_heinrich_step1_figure.py [DIR]

Reads ``<case>.npz`` from DIR (default ``figures/heinrich_step1``) and writes
``fig_heinrich_step1_types.png`` and ``.pdf``. Shown: control, subpolar-only hosing (0.10 Sv;
the band spans 0.05-0.30 Sv), Nordic-only hosing (0.10 Sv) and hosing of both columns
(0.05 + 0.05 and 0.10 + 0.10 Sv). Colours are from the Okabe-Ito colour-blind-safe set, and
every series also has its own line style. The subpolar sea-ice cases (H1j-H1l) are not drawn:
they follow the subpolar-only curves to within 0.1 Sv.
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

SV, SPINUP, PULSE = 1e6, 8000.0, (100.0, 600.0)
d = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/heinrich_step1")
D = {c: np.load(d / f"{c}.npz") for c in ["ctl", "H1a", "H1b", "H1c", "H1d", "H1e", "H1f", "H1h", "H1i"]}

SERIES = [  # case, label, colour, line style, width
    ("ctl", "no hosing", "#000000", "-", 1.0),
    ("H1b", "subpolar only, 0.10 Sv (band: 0.05–0.30 Sv)", "#0072B2", "-", 1.6),
    ("H1f", "Nordic only, 0.10 Sv", "#009E73", "-.", 1.6),
    ("H1h", "both columns, 0.05 + 0.05 Sv", "#D55E00", "--", 1.6),
    ("H1i", "both columns, 0.10 + 0.10 Sv", "#D55E00", "-", 1.6),
]


def series(c, key):
    x = D[c]
    if key == "T_mid":
        z = x["z"]
        return x["T_basin"][:, (z <= -500) & (z >= -1500)].mean(axis=1)
    return x[key] / SV


ROWS = [("amoc", "total AMOC (Sv)", (0, 16)), ("amoc_subpolar", "subpolar cell (Sv)", (0, 9)),
        ("amoc_north", "Nordic cell (Sv)", (0, 8)), ("aabw", "AABW (Sv)", (0, 8)),
        ("T_mid", "basin T, 500–1500 m (°C)", (1.5, 5.0))]

plt.rcParams.update({"font.size": 8, "axes.labelsize": 8, "xtick.labelsize": 7, "ytick.labelsize": 7,
                     "legend.fontsize": 7.5, "axes.linewidth": 0.6})
fig, axs = plt.subplots(len(ROWS), 1, figsize=(7.0, 7.6), sharex=True,
                        gridspec_kw=dict(height_ratios=[1, 1, 1, 0.5, 1]))
t = D["ctl"]["time"] - SPINUP
for i, (ax, (key, ylabel, ylim)) in enumerate(zip(axs, ROWS)):
    ax.axvspan(*PULSE, color="0.9", lw=0, zorder=0)
    band = np.array([series(c, key) for c in ["H1a", "H1b", "H1c", "H1d", "H1e"]])
    ax.fill_between(t, band.min(axis=0), band.max(axis=0), color="#0072B2", alpha=0.18, lw=0, zorder=1)
    for c, label, col, ls, lw in SERIES:
        ax.plot(t, series(c, key), color=col, ls=ls, lw=lw, label=label, zorder=3 if c != "ctl" else 2)
    ax.set_ylabel(ylabel)
    ax.set_ylim(*ylim)
    ax.grid(alpha=0.25, lw=0.5)
    ax.text(-0.085, 1.0, f"({'abcde'[i]})", transform=ax.transAxes, fontweight="bold", va="top")
axs[0].text(np.mean(PULSE), 2.4, "500-yr\nfreshwater pulse", ha="center", va="center", fontsize=7, color="0.3")
axs[3].text(1500, 2.0, "unchanged within 0.05 Sv in all cases", ha="center", fontsize=7, color="0.3")
axs[-1].set_xlabel("years after the switch to mixed boundary conditions (ΔT = −6.5 °C, no noise)")
axs[-1].set_xlim(0, 3000)
fig.legend(*axs[0].get_legend_handles_labels(), loc="upper center", ncol=2, frameon=False, bbox_to_anchor=(0.5, 1.0))
fig.tight_layout(rect=(0, 0, 1, 0.94))
for ext in ("png", "pdf"):
    fig.savefig(d / f"fig_heinrich_step1_types.{ext}", dpi=300)
print("written", d / "fig_heinrich_step1_types.png")
