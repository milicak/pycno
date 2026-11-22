"""
Global-cooling sweep with northern sea ice: does pycno.nv show a D-O window?

    python examples/nv_do_sweep.py [OUTPUT_DIR] [NOISE_FACTOR] [EOS] [DT1,DT2,...] [EXCHANGE_SV,DEPTH_M] [SEED] [--salt-box] [--flux-surface] [--years N] [--aabw-T T] [--eos-ref Z] [--brine B] [--subpolar] [--set NAME=VALUE ...] [--spinup N] [--procs N]

Following Nadeau, Jansen & Gregorio (2025): the global surface temperature is
lowered by Delta T (basin and northern targets together), the northern heat loss is
damped by sea ice (``north_sea_ice=True``), and red noise (15-year memory) is added
to the northern surface temperature. For each Delta T:

1. spin-up 3000 years with T and S restored (no noise);
2. switch to mixed boundary conditions;
3. 10 000 years with noise.

Settings matched to the simple model: northern T restoring 125 days (their piston
velocity 100 m / 250 days applied to our 50 m top cell); noise matched in buoyancy to
theirs, std_b = NOISE_FACTOR * 4.5e-4 (0.23 + |Delta T|) m/s^2, converted to a
temperature noise with the thermal expansion of the chosen EOS at 3 degC. EOS is
``linear`` (default) or ``roquet`` (simplified nonlinear EOS).

SEED (default 0) shifts the noise seed; seed 0 reproduces the original runs.
``--salt-box`` turns on the prognostic channel salt box (``channel_salt_box``),
``--flux-surface`` the prognostic channel surface (``channel_surface="flux"``);
``--years N`` sets the length of the noise run (default 10000), ``--aabw-T T`` the
temperature of new AABW (default 0 degC), ``--eos-ref Z`` the reference depth (m) of the
Roquet EOS (default 0), ``--brine B`` the AABW brine excess per degree of cooling
(psu/degC, ``aabw_brine_per_degree``; needs ``--salt-box``), ``--subpolar`` adds the
subpolar sinking column (two-column north, ``subpolar_column=True``), and each
``--set NAME=VALUE`` sets any other NVParameters field (number, or ``None``;
transports in m^3/s, e.g. ``--set subpolar_exchange=5e6``). ``--spinup N`` sets the
length of the restored spin-up (default 3000 years; use a longer one with brine,
whose salty AABW takes several thousand years to fill the abyss). ``--procs N`` sets
the number of worker processes (default 5, leaving a core free).

Writes ``do_dT<value>.npz`` and ``fig_do_sweep.png``.
"""

import sys
import time
from multiprocessing import Pool
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

from pycno.nv import ChannelBasinModel, NVParameters, NVResults  # noqa: E402
from pycno.nv.forcing import Constant, RedNoise  # noqa: E402
from pycno.nv.parameters import DAY, G, thermal_expansion  # noqa: E402
from pycno.nv.plotting import count_transitions  # noqa: E402

COOLING = [0.0, -0.5, -1.0, -1.5, -2.0, -3.0, -4.0]
SV = 1e6


def params(dT, eos="linear", exchange=(0.0, None), salt_box=False, flux_surface=False, aabw_T=0.0, eos_ref=0.0, brine=0.0, subpolar=False):
    return NVParameters(tracers="ts", equation_of_state=eos, north_sea_ice=True, tau_restore_north=125 * DAY,
                        global_temperature_anomaly=dT, T_north_surface=Constant(2.0),
                        north_exchange=exchange[0] * SV, north_exchange_depth=exchange[1],
                        channel_salt_box=salt_box, channel_surface="flux" if flux_surface else "prescribed",
                        T_channel_south=aabw_T, eos_reference_depth=eos_ref,
                        aabw_brine_per_degree=brine, subpolar_column=subpolar)


def noise_seed(dT, seed):
    """Noise seed of one case (kept from the original runs for reproducibility)."""
    return int(10 * abs(dT)) + 1 + 1000 * seed


def run_case(args):
    dT, outdir, factor, eos, exchange, seed, salt_box, flux_surface, years, aabw_T, eos_ref, brine, subpolar, extra, spinup = args
    t0 = time.time()
    m = ChannelBasinModel(params(dT, eos, exchange, salt_box, flux_surface, aabw_T, eos_ref, brine, subpolar).copy(**extra))
    spin = m.run(spinup)
    m.switch_to_mixed_boundary_conditions()
    std = factor * 4.5e-4 * (0.23 + abs(dT)) / (G * thermal_expansion(3.0, 35.0, eos, reference_depth=eos_ref))
    base = m.p.T_north_surface  # Constant(2.0), or a --set T_north_surface=... value
    base = Constant(base) if isinstance(base, (int, float)) else base
    m.p = m.p.copy(T_north_surface=base + RedNoise(std=std, tau=15, seed=noise_seed(dT, seed),
                                                   length_years=spinup + years + 100))
    res = spin.concatenate(m.run(years))
    res.save(Path(outdir) / f"do_dT{dT:+.2f}.npz")
    return dT, std, time.time() - t0


def ice_factor(T_top, p=NVParameters()):
    return np.exp(-p.sea_ice_coefficient * np.maximum(p.sea_ice_freezing_temperature - T_top, 0) ** 4)


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/do_sweep")
    factor = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 1.0
    eos = sys.argv[3] if len(sys.argv) > 3 and not sys.argv[3].startswith("--") else "linear"
    if len(sys.argv) > 4 and not sys.argv[4].startswith("--"):
        COOLING = [float(x) for x in sys.argv[4].split(",")]  # e.g. -2.25,-2.5,-2.75
    exchange = (0.0, None)
    if len(sys.argv) > 5 and not sys.argv[5].startswith("--"):
        sv, depth = sys.argv[5].split(",")
        exchange = (float(sv), float(depth))
    seed = int(sys.argv[6]) if len(sys.argv) > 6 and not sys.argv[6].startswith("--") else 0
    salt_box, flux_surface = "--salt-box" in sys.argv, "--flux-surface" in sys.argv
    years = float(sys.argv[sys.argv.index("--years") + 1]) if "--years" in sys.argv else 10000.0
    aabw_T = float(sys.argv[sys.argv.index("--aabw-T") + 1]) if "--aabw-T" in sys.argv else 0.0
    eos_ref = float(sys.argv[sys.argv.index("--eos-ref") + 1]) if "--eos-ref" in sys.argv else 0.0
    brine = float(sys.argv[sys.argv.index("--brine") + 1]) if "--brine" in sys.argv else 0.0
    subpolar = "--subpolar" in sys.argv
    extra = {}
    for i, arg in enumerate(sys.argv):
        if arg == "--set":
            key, value = sys.argv[i + 1].split("=")
            extra[key] = None if value == "None" else float(value)
    spinup = float(sys.argv[sys.argv.index("--spinup") + 1]) if "--spinup" in sys.argv else 3000.0
    seeds = [noise_seed(c, seed) for c in COOLING]
    if len(set(seeds)) < len(seeds):
        sys.exit("Delta T values closer than 0.1 degC share a noise seed (int(10 |dT|)); run them separately with another SEED")
    outdir.mkdir(parents=True, exist_ok=True)
    if "--plot-only" not in sys.argv:
        procs = int(sys.argv[sys.argv.index("--procs") + 1]) if "--procs" in sys.argv else 5
        with Pool(min(len(COOLING), procs)) as pool:
            for dT, std, dt in pool.imap_unordered(run_case, [(c, str(outdir), factor, eos, exchange, seed, salt_box, flux_surface, years, aabw_T, eos_ref, brine, subpolar, extra, spinup) for c in COOLING]):
                print(f"dT {dT:+.1f}: noise std {std:.2f} C ({dt:.0f} s)", flush=True)

    runs = {c: NVResults.load(outdir / f"do_dT{c:+.2f}.npz") for c in COOLING}
    fig, axs = plt.subplots(len(COOLING), 1, squeeze=False, figsize=(12, 1.6 * len(COOLING) + 1), sharex=True)
    print(f"{'dT':>5s} {'AMOC mean':>9s} {'min':>6s} {'max':>6s} {'T_N top':>8s} {'ice f.':>6s} {'on->off':>8s} {'off->on':>8s} "
          f"{'drift':>6s}")
    axs = axs[:, 0]
    for a, (c, r) in zip(axs, runs.items()):
        m = r.time >= spinup
        amoc = r.amoc[m] / SV
        if r.psi_subpolar is not None:  # two-column north: transitions of the Nordic cell
            down, up = count_transitions(r.amoc_north[m] / SV, on_above=5, off_below=2)
        else:
            down, up = count_transitions(amoc, on_above=8, off_below=3)
        Ttop = r.T_north[m, 0]
        a.plot(r.time[m], amoc, color="tab:red", lw=0.8)
        if r.psi_subpolar is not None:
            a.plot(r.time[m], r.amoc_subpolar[m] / SV, color="0.3", lw=0.6)
        a.set_ylabel("AMOC (Sv)", fontsize=8)
        a2 = a.twinx()
        a2.plot(r.time[m], Ttop, color="tab:blue", lw=0.5, alpha=0.6)
        a2.axhline(NVParameters().copy(**extra).sea_ice_freezing_temperature, color="tab:blue", lw=0.6, ls=":")
        a2.set_ylabel("$T_N$ (°C)", fontsize=8, color="tab:blue")
        a.set_title(f"$\\Delta T$ = {c:+.1f} °C: {down} collapses, {up} recoveries", loc="left", fontsize=9)
        Smean = r.S_basin[m].mean(axis=1)
        print(f"{c:+5.2f} {amoc.mean():9.2f} {amoc.min():6.2f} {amoc.max():6.2f} {Ttop.mean():8.2f} "
              f"{ice_factor(Ttop, NVParameters().copy(**extra)).mean():6.2f} {down:8d} {up:8d} {Smean[-1] - Smean[0]:+6.3f}")
    axs[-1].set_xlabel("time (years)")
    fig.suptitle(f"pycno.nv with northern sea ice, {eos} EOS: global-cooling sweep (red: AMOC, grey: subpolar cell, blue: northern surface T)",
                 x=0.01, ha="left", fontsize=11)
    fig.tight_layout()
    fig.savefig(outdir / "fig_do_sweep.png", dpi=130)
