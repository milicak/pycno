"""
Single-basin comparison of pycno.nv with PyMOC (https://github.com/pymoc/PyMOC).

    python examples/compare_pymoc.py [OUTPUT_DIR]

Needs PyMOC installed (``pip install -e /path/to/PyMOC``).

Configuration: PyMOC's ``examples/example_twocol_plusSO.py`` (roughly the control
run of Nikurashin & Vallis 2012), a basin column, a northern sinking column and a
Southern Ocean channel, buoyancy only. Two changes to make it comparable:

* channel surface buoyancy linear in y (as in pycno.nv) instead of quadratic;
* no GM smoother (``c=None``), no tapers.

PyMOC is run twice: with the z-coordinate thermal-wind transport (as in
pycno.nv) and with its default isopycnal remap (``Psibz``). pycno.nv is run in
buoyancy mode with the same areas, diffusivity, wind stress, K_GM, f, rho and
surface buoyancies, once with the default 30-day surface restoring and once with
1-day restoring (close to the fixed surface buoyancy of PyMOC), and once more with
1-day restoring and PyMOC-like lateral inflow (inflow keeps the receiving
column's buoyancy, see IsopycnalInflowModel). All runs cover
3000 years with a 30-day time step.

Writes ``fig_pymoc_comparison.png`` and ``pymoc_comparison.npz``.
"""

import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import ChannelBasinModel, NVParameters  # noqa: E402
from pycno.nv.column import advective_tendency  # noqa: E402
from pycno.nv.overturning import aabw_entry_cell  # noqa: E402

outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/pymoc_comparison")
outdir.mkdir(parents=True, exist_ok=True)

# ---- shared configuration (PyMOC example_twocol_plusSO.py) ---------------------
H, NZ = 4000.0, 80
BS, BS_NORTH, BMIN = 0.03, 0.004, 0.0  # basin surface, northern surface, AABW buoyancy
LY, LX = 2.0e6, 5.0e6  # channel length and zonal width
TAU, KGM, F, RHO = 0.13, 1000.0, 1.0e-4, 1030.0
A_BASIN = 6.0e13
A_NORTH = A_BASIN / 50.0
KAPPA = 2.0e-5
YEARS = 3000
DT = 86400.0 * 30
SV = 1e6


def run_pymoc(isopycnal: bool):
    from pymoc.modules import Column, Psi_SO, Psi_Thermwind

    z = np.linspace(-H, 0.0, NZ)
    y = np.linspace(0.0, LY, 40)
    bs_SO = BMIN + (BS - BMIN) * y / LY  # linear, as in pycno.nv
    b_basin0 = BS * np.exp(z / 300.0)
    b_north0 = BS_NORTH * np.exp(z / 300.0)
    amoc = Psi_Thermwind(z=z, b1=b_basin0, b2=b_north0, f=F)
    amoc.solve()
    psi_b, psi_n = amoc.Psibz()
    so = Psi_SO(z=z, y=y, b=b_basin0, bs=bs_SO, tau=TAU, f=F, rho=RHO, L=LX, KGM=KGM)
    so.solve()
    basin = Column(z=z, kappa=KAPPA, Area=A_BASIN, b=b_basin0, bs=BS, bbot=BMIN)
    north = Column(z=z, kappa=KAPPA, Area=A_NORTH, b=b_north0, bs=BS_NORTH, bbot=BMIN)
    up_iters = int(np.floor(2 * 360 * 86400 / DT))  # MOC updated every 2 years, as in the example
    n_iters = int(np.ceil(YEARS * 360 * 86400 / DT))
    amoc_ts = []
    for ii in range(n_iters):
        if isopycnal:
            wAb, wAN = (psi_b - so.Psi) * SV, -psi_n * SV
        else:
            wAb, wAN = (amoc.Psi - so.Psi) * SV, -amoc.Psi * SV
        basin.timestep(wA=wAb, dt=DT)
        north.timestep(wA=wAN, dt=DT, do_conv=True)
        if ii % up_iters == 0:
            amoc.update(b1=basin.b, b2=north.b)
            amoc.solve()
            psi_b, psi_n = amoc.Psibz()
            so.update(b=basin.b)
            so.solve()
            amoc_ts.append((ii * DT / (360 * 86400), amoc.Psi.max(), so.Psi.max(), -so.Psi.min()))
    return dict(z=z, b_basin=basin.b.copy(), b_north=north.b.copy(), psi_N=amoc.Psi.copy(),
                psi_N_iso=psi_b.copy(), psi_S=so.Psi.copy(), psi_Ek=so.Psi_Ek.copy(), psi_GM=so.Psi_GM.copy(),
                ts=np.array(amoc_ts))


class IsopycnalInflowModel(ChannelBasinModel):
    """pycno.nv with PyMOC-like lateral inflow (buoyancy mode only).

    PyMOC's column equation is in advective form, db/dt = -w db/dz + ..., with no
    lateral inflow term: water entering a column is assumed to arrive on its own
    isopycnal. Here lateral inflow therefore carries the receiving column's own
    b; only new AABW entering from the channel keeps b_south. This is used only to
    explain the difference between the two codes.
    """

    def tendencies(self, psi_N, psi_S, F, psi_parts=None):
        p, dz = self.p, self.grid.dz
        cB, cN = self.state["basin"]["b"], self.state["north"]["b"]
        u_south = psi_S[1:] - psi_S[:-1]
        c_south = cB.copy()
        k = aabw_entry_cell(self.grid, cB, F["b_channel_south"])
        if k > 0 and u_south[k] > 0:
            c_south[k] = F["b_channel_south"]
        tB = advective_tendency(cB, psi_N - psi_S, [(u_south, c_south), (-(psi_N[1:] - psi_N[:-1]), cB)],
                                p.basin_area * dz)
        tN = advective_tendency(cN, -psi_N, [(psi_N[1:] - psi_N[:-1], cN)], p.north_area * dz)
        return {"basin": {"b": tB}, "north": {"b": tN}}


def run_pycno(restore_days=30.0, model=ChannelBasinModel):
    p = NVParameters(
        tracers="buoyancy", H=H, nz=NZ, basin_area=A_BASIN, north_area=A_NORTH,
        kappa_basin=KAPPA, kappa_north=KAPPA, tau=TAU, K_gm=KGM, f_channel=F, f_north=F, rho0=RHO,
        channel_length=LY, channel_width=LX, b_basin_surface=BS, b_north_surface=BS_NORTH,
        b_channel_south=BMIN, init_scale_depth=300.0, dt=DT, output_every_years=2,
        tau_restore_basin=restore_days * 86400.0, tau_restore_north=restore_days * 86400.0,
    )
    m = model(p)
    r = m.run(YEARS)
    return dict(z=r.z, z_f=r.z_f, b_basin=r.b_basin[-1], b_north=r.b_north[-1], psi_N=r.psi_N[-1] / SV,
                psi_S=r.psi_S[-1] / SV, ts=np.column_stack([r.time, r.amoc / SV, r.so_upper_cell / SV, r.aabw / SV]))


if __name__ == "__main__":
    results = {}
    for name, fn in [("pycno.nv", run_pycno), ("pycno.nv (1-day restoring)", lambda: run_pycno(1.0)),
                     ("pycno.nv (1-day, PyMOC-like inflow)", lambda: run_pycno(1.0, IsopycnalInflowModel)),
                     ("PyMOC (z-coordinate)", lambda: run_pymoc(False)),
                     ("PyMOC (isopycnal remap)", lambda: run_pymoc(True))]:
        t0 = time.time()
        results[name] = fn()
        r = results[name]
        below = (r["z_f"] if "z_f" in r else r["z"]) <= -200
        print(f"{name:36s}: AMOC {r['psi_N'].max():6.2f} Sv, SO upper (below 200 m) {r['psi_S'][below].max():5.2f} Sv, "
              f"AABW {-r['psi_S'].min():5.2f} Sv, AMOC drift last 500 yr "
              f"{r['ts'][-1, 1] - r['ts'][np.searchsorted(r['ts'][:, 0], YEARS - 500), 1]:+.3f} Sv "
              f"({time.time() - t0:.0f} s)", flush=True)
    np.savez(outdir / "pymoc_comparison.npz",
             **{f"{k.replace('.', '_').replace(' ', '_').replace('(', '').replace(')', '')}_{var}": v
                for k, r in results.items() for var, v in r.items()})

    # ---- figure -------------------------------------------------------------
    colors = {"pycno.nv": "black", "pycno.nv (1-day restoring)": "0.55",
              "pycno.nv (1-day, PyMOC-like inflow)": "tab:green", "PyMOC (z-coordinate)": "tab:blue",
              "PyMOC (isopycnal remap)": "tab:orange"}
    fig = plt.figure(figsize=(13, 8.5))
    gs = fig.add_gridspec(2, 4, height_ratios=[1, 1.4])
    a_t = fig.add_subplot(gs[0, :])
    ax = [fig.add_subplot(gs[1, k]) for k in range(4)]
    to_c = lambda b: b / (9.81 * 2e-4)  # noqa: E731  degC equivalent
    for name, r in results.items():
        c = colors[name]
        a_t.plot(r["ts"][:, 0], r["ts"][:, 1], color=c, lw=1.8, label=name)
        zf = (r["z_f"] if "z_f" in r else r["z"]) / 1000
        ax[0].plot(r["psi_N"], zf, color=c, lw=1.8)
        ax[1].plot(r["psi_S"], zf, color=c, lw=1.8)
        ax[2].plot(to_c(r["b_basin"]), r["z"] / 1000, color=c, lw=1.8)
        ax[3].plot(to_c(r["b_north"]), r["z"] / 1000, color=c, lw=1.8)
    a_t.set_xlabel("time (years)")
    a_t.set_ylabel("AMOC (Sv)")
    a_t.set_ylim(0, None)
    a_t.legend(frameon=False, fontsize=9)
    a_t.set_title("(a) AMOC (max $\\psi_N$)", loc="left")
    for a, t in zip(ax, [r"(b) $\psi_N$ (Sv)", r"(c) $\psi_S$ (Sv)", "(d) basin buoyancy (°C equiv.)",
                         "(e) northern buoyancy (°C equiv.)"]):
        a.set_title(t, loc="left", fontsize=10)
        a.set_ylim(-H / 1000, 0)
    for a in ax[:2]:
        a.axvline(0, color="0.6", lw=0.6)
    ax[0].set_ylabel("depth (km)")
    for a in ax[1:]:
        a.tick_params(labelleft=False)
    for a in [a_t, *ax]:
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Single-basin comparison: pycno.nv against PyMOC (NV12-like configuration, year 3000)",
                 x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(outdir / "fig_pymoc_comparison.png", dpi=150)
