"""
Set-up figure for the channel-basin model in T/S mode: diffusivity profile and
surface forcing of the spin-up.

    python examples/nv_setup_plots.py [output_dir]

Runs the default 3000-year T/S spin-up (about 30 s) and writes
``fig_setup.png`` to ``output_dir`` (default: figures/ts_spinup_control).

Panels
(a) diapycnal diffusivity kappa(z) of the basin and northern columns (and, dashed, an example of
    the optional bottom-intensified form, which is off by default);
(b) surface buoyancy seen by the three regions: the prescribed linear channel
    profile b_s(y) and the restoring targets of the basin and northern columns;
(c) surface heat flux and (d) freshwater-equivalent flux supplied by the
    restoring at the end of the spin-up (the salt flux that is then frozen
    when switching to mixed boundary conditions).
"""

import sys
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import ChannelBasinModel, NVParameters  # noqa: E402
from pycno.nv.parameters import ALPHA_T, G, S_REF, YEAR, buoyancy_from_ts  # noqa: E402

CP = 3990.0  # specific heat of sea water, J/(kg K)

outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/ts_spinup_control")
outdir.mkdir(parents=True, exist_ok=True)

p = NVParameters(tracers="ts")
model = ChannelBasinModel(p)
model.run(3000)
F = model.forcing(model.t_years)
flux = model.restoring_flux

to_degC = lambda b: b / (G * ALPHA_T)  # noqa: E731  buoyancy as degC equivalent
z_f = model.grid.z_f / 1000.0

fig, ax = plt.subplots(2, 2, figsize=(11, 8.2), gridspec_kw=dict(width_ratios=[1, 2]))
ink, muted = "0.15", "0.45"
colors = {"channel": "tab:blue", "basin": "black", "north": "tab:red"}

# (a) diffusivity ------------------------------------------------------------
a = ax[0, 0]
a.semilogx(model.kappa_f["basin"], z_f, color=ink, lw=2.5, label=r"basin: $\kappa_{basin} = 3\times10^{-5}$ m$^2$ s$^{-1}$")
a.semilogx(model.kappa_f["north"], z_f, color="tab:red", lw=1.2, ls=(0, (4, 3)),
           label=r"north: $\kappa_{north} = 3\times10^{-5}$ m$^2$ s$^{-1}$")
example = p.kappa_basin + 1e-4 * np.exp(-(model.grid.z_f + p.H) / p.h_bottom)
a.semilogx(example, z_f, color=muted, lw=1.5, ls="--",
           label=r"option: $+\kappa_{bot}e^{-(z+H)/h_{bot}}$" "\n" r"($\kappa_{bot}=10^{-4}$, $h_{bot}=500$ m; off)")
a.set_xlim(1e-5, 3e-4)
a.set_ylim(-p.H / 1000, 0)
a.set_xlabel(r"diapycnal diffusivity $\kappa$ (m$^2$ s$^{-1}$)")
a.set_ylabel("depth (km)")
a.set_title("(a) diffusivity", loc="left")
a.legend(frameon=False, fontsize=8, loc="upper right")

# (b) surface buoyancy targets ------------------------------------------------
a = ax[0, 1]
b_south, b_north = F["b_channel_south"], F["b_channel_north"]
bB = buoyancy_from_ts(F["T_basin_surface"], F["S_basin_surface"])
bN = buoyancy_from_ts(F["T_north_surface"], F["S_north_surface"])
a.axvspan(0, 1, color="tab:blue", alpha=0.06)
a.axvspan(2, 3, color="tab:red", alpha=0.06)
a.plot([0, 1], to_degC(np.array([b_south, b_north])), color=colors["channel"], lw=2)
a.plot([1, 2], [to_degC(bB)] * 2, color=colors["basin"], lw=2)
a.plot([2, 3], [to_degC(bN)] * 2, color=colors["north"], lw=2)
a.plot(1, to_degC(b_north), "o", color=colors["channel"], ms=6)
a.annotate(r"channel $b_s(y)$, prescribed (no restoring)" "\n"
           rf"$b_{{south}}$: $T_s$={F['T_channel_south']:.0f} °C, $S_s$={F['S_channel_south']:.1f}"
           "\n" r"$b_{north}$ = top basin cell (end of spin-up)",
           (0.04, to_degC(b_north) * 0.62), fontsize=8.5, color=ink)
a.annotate(rf"basin target: $T^*_B$={F['T_basin_surface']:.0f} °C, $S^*_B$={F['S_basin_surface']:.1f}",
           (1.04, to_degC(bB) + 0.6), fontsize=8.5, color=ink)
a.annotate(rf"north target:" "\n" rf"$T^*_N$={F['T_north_surface']:.0f} °C, $S^*_N$={F['S_north_surface']:.1f}",
           (2.04, to_degC(bN) + 1.0), fontsize=8.5, color=ink)
a.set_xticks([0, 1, 2, 3], ["$y=0$", "$y=L_c$", "", ""])
for x, name in [(0.5, "Southern Ocean channel"), (1.5, "basin column"), (2.5, "northern column")]:
    a.text(x, -0.13, name, transform=a.get_xaxis_transform(), ha="center", fontsize=9, color=ink)
a.set_xlim(0, 3)
a.set_ylim(-1, to_degC(bB) + 3)
a.set_ylabel(r"surface buoyancy $b/(g\alpha_T)$ (°C equiv.)")
a.set_title(r"(b) surface buoyancy during spin-up ($T$, $S$ restored, $\tau_r$ = 30 days)", loc="left")

# (c), (d) restoring fluxes at the end of the spin-up --------------------------
cols = ["basin", "north"]
heat = [p.rho0 * CP * flux[c]["T"] for c in cols]  # W/m^2, positive = into the ocean
fresh = [-flux[c]["S"] / S_REF * YEAR for c in cols]  # m/yr, positive = freshwater into the ocean
for a, vals, label, title, fmt in [
    (ax[1, 0], heat, r"heat flux into the ocean (W m$^{-2}$)", "(c) surface heat flux", "{:+.1f}"),
    (ax[1, 1], fresh, r"freshwater flux into the ocean (m yr$^{-1}$)", "(d) freshwater-equivalent of the salt flux", "{:+.2f}"),
]:
    bars = a.bar(cols, vals, color=[colors[c] for c in cols], width=0.5)
    a.axhline(0, color=muted, lw=0.8)
    for bar, v in zip(bars, vals):
        a.annotate(fmt.format(v), (bar.get_x() + bar.get_width() / 2, v), ha="center",
                   va="bottom" if v >= 0 else "top", fontsize=9, color=ink,
                   xytext=(0, 3 if v >= 0 else -3), textcoords="offset points")
    lo, hi = min(vals + [0]), max(vals + [0])
    pad = 0.18 * (hi - lo)
    a.set_ylim(lo - pad, hi + pad)
    a.set_ylabel(label)
    a.set_title(title + ", end of spin-up", loc="left")
ax[1, 1].text(0.99, 0.03, "frozen as the salt flux of the mixed boundary conditions",
              transform=ax[1, 1].transAxes, ha="right", fontsize=8, color=muted)

for a in ax.flat:
    a.spines[["top", "right"]].set_visible(False)
fig.tight_layout(h_pad=2.5)
fig.savefig(outdir / "fig_setup.png", dpi=150)
print(f"heat flux (W/m2): basin {heat[0]:.1f}, north {heat[1]:.1f}; "
      f"freshwater (m/yr): basin {fresh[0]:.3f}, north {fresh[1]:.3f}; "
      f"b_channel_north = {to_degC(b_north):.2f} degC equiv")
