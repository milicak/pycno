"""
Standard figures for :class:`pycno.nv.NVResults` (needs matplotlib).

* :func:`plot_overview` - overturning time series, profiles, Hovmöller of psi_N
* :func:`plot_ts_profiles` - T, S and buoyancy profiles at chosen times (T/S mode)
* :func:`plot_pulse_sweep` - AMOC response to freshwater pulses of different size
* :func:`plot_hysteresis` - AMOC against a slowly varying freshwater flux
* :func:`plot_noise` - stochastic forcing: time series and AMOC histogram

Buoyancy is shown as an "equivalent temperature" above new AABW,
``(b - b_channel_south) / (g alpha_T)``, in degC.
"""

from __future__ import annotations

import matplotlib.pyplot as plt
import numpy as np

from .parameters import ALPHA_T, G

SV = 1e6
COLUMN_STYLE = {"basin": dict(color="k"), "north": dict(color="tab:red")}


def _to_temperature(b, b_ref=0.0):
    """Buoyancy (m/s^2) -> equivalent temperature above ``b_ref`` (degC)."""
    return (b - b_ref) / (G * ALPHA_T)


def _b_ref(res, i):
    f = res.forcing.get("b_channel_south")
    return 0.0 if f is None else f[i]


def _forcing_axis(ax, res):
    """Twin axis with the time-varying northern forcing, if there is any."""
    t = res.time
    fw = res.forcing.get("freshwater_flux_north")
    bflux = res.forcing.get("north_buoyancy_flux")
    bn = res.forcing.get("b_north_surface")
    if fw is not None and np.ptp(fw) > 0:
        ax_f = ax.twinx()
        ax_f.fill_between(t, fw / SV, color="tab:cyan", alpha=0.3, step="pre", lw=0)
        ax_f.set_ylabel("Freshwater into north (Sv)", color="tab:cyan")
        return ax_f
    if bflux is not None and np.ptp(bflux) > 0:
        ax_f = ax.twinx()
        ax_f.fill_between(t, bflux, color="tab:cyan", alpha=0.3, step="pre", lw=0)
        ax_f.set_ylabel("Northern buoyancy flux (m²/s³)", color="tab:cyan")
        return ax_f
    if bn is not None and np.ptp(bn) > 0:
        ax_f = ax.twinx()
        ax_f.plot(t, _to_temperature(bn - bn.mean()), color="0.5", lw=1)
        ax_f.set_ylabel("$b_{north}$ anomaly (°C equiv.)", color="0.4")
        return ax_f
    return None


def plot_overview(res, title: str | None = None, profile_index: int = -1):
    """Time series of the overturning cells, profiles at one time and a Hovmöller of psi_N."""
    fig = plt.figure(figsize=(12, 8), constrained_layout=True)
    gs = fig.add_gridspec(2, 3, height_ratios=[1, 1.3])
    ax_t = fig.add_subplot(gs[0, :])
    ax_b = fig.add_subplot(gs[1, 0])
    ax_p = fig.add_subplot(gs[1, 1], sharey=ax_b)
    ax_h = fig.add_subplot(gs[1, 2], sharey=ax_b)
    t = res.time

    # --- time series ---------------------------------------------------------
    ax_t.plot(t, res.amoc / SV, color="tab:red", lw=1.8, label="AMOC (max $\\psi_N$)")
    ax_t.plot(t, res.so_upper_cell / SV, color="tab:blue", lw=1.8, label="SO upper cell (max $\\psi_S$)")
    ax_t.plot(t, res.aabw / SV, color="tab:purple", lw=1.8, label="AABW (−min $\\psi_S$)")
    ax_t.set_ylabel("Transport (Sv)")
    ax_t.set_xlabel("Time (years)")
    ax_t.legend(loc="upper left", frameon=False, ncol=3)
    ax_t.set_zorder(2)
    ax_t.patch.set_visible(False)
    _forcing_axis(ax_t, res)

    # --- profiles ------------------------------------------------------------
    i = profile_index
    z = res.z / 1000
    bref = _b_ref(res, i)
    ax_b.plot(_to_temperature(res.b_basin[i], bref), z, lw=1.8, label="basin", **COLUMN_STYLE["basin"])
    ax_b.plot(_to_temperature(res.b_north[i], bref), z, lw=1.8, label="north", **COLUMN_STYLE["north"])
    ax_b.set_xlabel("Buoyancy (°C equiv. above AABW)")
    ax_b.set_ylabel("Depth (km)")
    ax_b.legend(frameon=False, loc="lower right")
    ax_b.set_title(f"t = {res.time[i]:.0f} yr", fontsize=10)

    zf = res.z_f / 1000
    ax_p.plot(res.psi_N[i] / SV, zf, color="tab:red", lw=1.8, label="$\\psi_N$ (north)")
    ax_p.plot(res.psi_S[i] / SV, zf, color="tab:blue", lw=1.8, label="$\\psi_S$ (channel)")
    ax_p.axvline(0, color="0.7", lw=0.8)
    ax_p.set_xlabel("Overturning (Sv)")
    ax_p.legend(frameon=False, loc="lower right")
    plt.setp(ax_p.get_yticklabels(), visible=False)

    # --- Hovmöller of psi_N --------------------------------------------------
    vmax = max(np.percentile(np.abs(res.psi_N), 99.5) / SV, 1.0)
    pcm = ax_h.pcolormesh(t, zf, res.psi_N.T / SV, cmap="RdBu_r", vmin=-vmax, vmax=vmax, shading="auto")
    fig.colorbar(pcm, ax=ax_h, label="$\\psi_N$ (Sv)", extend="both")
    ax_h.set_xlabel("Time (years)")
    plt.setp(ax_h.get_yticklabels(), visible=False)

    if title:
        fig.suptitle(title)
    return fig


def plot_ts_profiles(res, times, labels=None, title: str | None = None):
    """Temperature, salinity, buoyancy and psi_N profiles at the given times (T/S mode).

    Basin profiles are solid, northern-column profiles dashed; one colour per time.
    """
    if not res.has_ts:
        raise ValueError("results have no T/S profiles (run with tracers='ts')")
    fig, axes = plt.subplots(1, 4, figsize=(13, 5), sharey=True, constrained_layout=True)
    z, zf = res.z / 1000, res.z_f / 1000
    colors = plt.cm.viridis(np.linspace(0, 0.9, len(times)))
    labels = labels or [f"{t:.0f} yr" for t in times]
    for t, lab, col in zip(times, labels, colors):
        i = int(np.abs(res.time - t).argmin())
        bref = _b_ref(res, i)
        for column, ls in (("basin", "-"), ("north", "--")):
            T = getattr(res, f"T_{column}")[i]
            S = getattr(res, f"S_{column}")[i]
            b = getattr(res, f"b_{column}")[i]
            kw = dict(color=col, ls=ls, lw=1.6, label=lab if column == "basin" else None)
            axes[0].plot(T, z, **kw)
            axes[1].plot(S, z, **kw)
            axes[2].plot(_to_temperature(b, bref), z, **kw)
        axes[3].plot(res.psi_N[i] / SV, zf, color=col, lw=1.6)
    axes[0].set_xlabel("Temperature (°C)")
    axes[1].set_xlabel("Salinity (psu)")
    axes[2].set_xlabel("Buoyancy (°C equiv. above AABW)")
    axes[3].set_xlabel("$\\psi_N$ (Sv)")
    axes[3].axvline(0, color="0.7", lw=0.8)
    axes[0].set_ylabel("Depth (km)")
    axes[0].legend(frameon=False, loc="lower right", title="solid: basin\ndashed: north", title_fontsize=8)
    if title:
        fig.suptitle(title)
    return fig


def plot_pulse_sweep(results: dict, window=None, title: str | None = None, legend_title: str = "freshwater pulse"):
    """AMOC and northern surface salinity for a set of hosing runs.

    ``results`` maps a label (e.g. the pulse amplitude) to an :class:`NVResults`.
    ``window = (start, end)`` shades the pulse.
    """
    has_ts = all(r.has_ts for r in results.values())
    fig, axes = plt.subplots(2 if has_ts else 1, 1, figsize=(10, 7 if has_ts else 4), sharex=True,
                             constrained_layout=True, squeeze=False)
    colors = plt.cm.plasma(np.linspace(0, 0.85, len(results)))
    for (label, r), col in zip(results.items(), colors):
        axes[0, 0].plot(r.time, r.amoc / SV, color=col, lw=1.6, label=label)
        if has_ts:
            axes[1, 0].plot(r.time, r.S_north[:, 0], color=col, lw=1.6)
    axes[0, 0].set_ylabel("AMOC (Sv)")
    axes[0, 0].legend(frameon=False, ncol=3, title=legend_title)
    if has_ts:
        axes[1, 0].set_ylabel("Northern surface S (psu)")
    axes[-1, 0].set_xlabel("Time (years)")
    for ax in axes[:, 0]:
        if window:
            ax.axvspan(*window, color="tab:cyan", alpha=0.15, lw=0)
    if title:
        fig.suptitle(title)
    return fig


def plot_hysteresis(res, title: str | None = None):
    """AMOC against the northern freshwater flux for a slow up-and-down ramp.

    The first half of the record (increasing flux) is drawn in blue, the second
    half (decreasing flux) in red.
    """
    fw = res.forcing["freshwater_flux_north"] / SV
    amoc = res.amoc / SV
    turn = int(np.argmax(fw))
    fig, (ax_h, ax_t) = plt.subplots(1, 2, figsize=(12, 4.5), constrained_layout=True,
                                     gridspec_kw=dict(width_ratios=[1, 1.4]))
    ax_h.plot(fw[: turn + 1], amoc[: turn + 1], color="tab:blue", lw=1.8, label="increasing $F$")
    ax_h.plot(fw[turn:], amoc[turn:], color="tab:red", lw=1.8, label="decreasing $F$")
    for seg, col in ((slice(0, turn + 1), "tab:blue"), (slice(turn, None), "tab:red")):
        x, y = fw[seg], amoc[seg]
        k = len(x) // 2
        if len(x) > 2:
            ax_h.annotate("", xy=(x[k + 1], y[k + 1]), xytext=(x[k], y[k]),
                          arrowprops=dict(arrowstyle="-|>", color=col, lw=1.5))
    ax_h.set_xlabel("Freshwater into north (Sv)")
    ax_h.set_ylabel("AMOC (Sv)")
    ax_h.legend(frameon=False)
    ax_h.axvline(0, color="0.8", lw=0.8)

    ax_t.plot(res.time, amoc, color="tab:red", lw=1.6)
    ax_t.set_ylabel("AMOC (Sv)")
    ax_t.set_xlabel("Time (years)")
    ax_f = ax_t.twinx()
    ax_f.plot(res.time, fw, color="tab:cyan", lw=1.2)
    ax_f.set_ylabel("Freshwater into north (Sv)", color="tab:cyan")
    if title:
        fig.suptitle(title)
    return fig


def count_transitions(amoc_sv, on_above: float = 8.0, off_below: float = 3.0):
    """Count on->off and off->on transitions of an AMOC series (Sv).

    Uses two thresholds so that short dips do not count: the state becomes
    "off" when the AMOC falls below ``off_below`` and "on" again only when it
    rises above ``on_above``. Returns ``(n_on_to_off, n_off_to_on)``.
    """
    state = amoc_sv[0] > off_below
    n_off = n_on = 0
    for a in amoc_sv[1:]:
        if state and a < off_below:
            state, n_off = False, n_off + 1
        elif not state and a > on_above:
            state, n_on = True, n_on + 1
    return n_off, n_on


def plot_noise(res, title: str | None = None):
    """Stochastic forcing run: AMOC and forcing time series, and the AMOC histogram.

    The number of on -> off and off -> on transitions (see
    :func:`count_transitions`) is written above the histogram.
    """
    amoc = res.amoc / SV
    fw = res.forcing["freshwater_flux_north"] / SV
    fig, (ax_t, ax_h) = plt.subplots(1, 2, figsize=(13, 4.5), constrained_layout=True,
                                     gridspec_kw=dict(width_ratios=[3, 1]))
    ax_t.plot(res.time, amoc, color="tab:red", lw=1.0)
    ax_t.set_ylabel("AMOC (Sv)")
    ax_t.set_xlabel("Time (years)")
    ax_t.set_zorder(2)
    ax_t.patch.set_visible(False)
    ax_f = ax_t.twinx()
    ax_f.plot(res.time, fw, color="tab:cyan", lw=0.6, alpha=0.7)
    ax_f.set_ylabel("Freshwater into north (Sv)", color="tab:cyan")

    n_off, n_on = count_transitions(amoc)
    ax_h.hist(amoc, bins=40, orientation="horizontal", color="tab:red", alpha=0.7)
    ax_h.set_ylim(ax_t.get_ylim())
    ax_h.set_xlabel("Years")
    ax_h.set_title(f"{n_off} on→off, {n_on} off→on", fontsize=10)
    if title:
        fig.suptitle(title)
    return fig
