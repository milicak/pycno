"""Standard figures for :class:`pycno.model.Results` (needs matplotlib)."""

from __future__ import annotations

import matplotlib.pyplot as plt

from .parameters import SV

BOX_STYLE = {
    "U": dict(color="k", label="Upper"),
    "D": dict(color="tab:blue", label="Deep"),
    "N": dict(color="tab:red", label="North"),
    "S": dict(color="tab:green", label="South"),
}


def plot_overview(res, title: str | None = None):
    """Salinity, temperature, transports and layer depths against time.

    The first three panels are the figure of the MATLAB scripts; the fourth
    shows the layer thicknesses and the hosing flux.
    """
    fig, axes = plt.subplots(2, 2, figsize=(11, 7), sharex=True, constrained_layout=True)
    ax_S, ax_T, ax_phi, ax_H = axes.ravel()
    t = res.time

    for box, style in BOX_STYLE.items():
        ax_S.plot(t, getattr(res, f"S_{box}"), lw=1.8, **style)
        ax_T.plot(t, getattr(res, f"T_{box}"), lw=1.8, **style)
    ax_S.set_ylabel("Salinity (psu)")
    ax_T.set_ylabel("Temperature (°C)")
    ax_T.legend(loc="best", frameon=False)

    ax_phi.plot(t, res.phi_up / SV, "k", lw=1.8, label=r"$\phi_{up}$")
    ax_phi.plot(t, res.phi_ek / SV, color="tab:blue", lw=1.8, label=r"$\phi_{Ek}$")
    ax_phi.plot(t, res.phi_N / SV, color="tab:red", lw=1.8, label=r"$\phi_N$")
    ax_phi.plot(t, res.phi_gm / SV, color="tab:green", lw=1.8, label=r"$\phi_{GM}$")
    if res.H_aabw.any():
        ax_phi.plot(t, res.phi_gm_deep / SV, color="tab:olive", lw=1.4, ls="--", label=r"$\phi_{GM,deep}$")
        ax_phi.plot(t, res.phi_itu / SV, color="tab:purple", lw=1.4, ls="--", label=r"$\phi_{ITU}$")
    ax_phi.set_ylabel("Transport (Sv)")
    ax_phi.legend(loc="best", frameon=False, ncol=2)

    ax_H.plot(t, res.H_pyc, "k", lw=1.8, label=r"$H_{pyc}$")
    if res.H_aabw.any():
        ax_H.plot(t, res.H_pyc + res.H_deep, color="tab:purple", lw=1.8, label=r"$H_{pyc}+H_{deep}$")
    ax_H.invert_yaxis()
    ax_H.set_ylabel("Depth (m)")
    ax_H.legend(loc="center left", frameon=False)
    ax_F = ax_H.twinx()
    ax_F.fill_between(t, res.hosing / SV, step="pre", color="tab:cyan", alpha=0.3)
    ax_F.set_ylabel("Hosing (Sv)", color="tab:cyan")

    for ax in (ax_phi, ax_H):
        ax.set_xlabel("Time (years)")
    if title:
        fig.suptitle(title)
    return fig
