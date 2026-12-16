"""
Python port of the Nadeau, Jansen & Gregorio (2025) simple Dansgaard-Oeschger model.

    python examples/simple_do_model.py [OUTPUT_DIR] [YEARS]

Source: https://github.com/lpnadeau/Simple-DO-Model (Octave: mainOctave.m,
OctaveCore.m, rk4.m, densjmd95.m), described in Nadeau, Jansen & Gregorio (2025),
"A Simple Model for Global Temperature Control on Dansgaard-Oeschger Oscillations",
J. Climate, doi:10.1175/JCLI-D-24-0298.1.

Three prognostic variables: temperature and salinity of the northern surface volume
(T_N, S_N; 100 m over 6e12 m^2) and the deep-ocean temperature T_D. The overturning
follows a thermal-wind scaling with depth H set by where b_N meets an exponential
low-latitude buoyancy profile; deep convection is a tanh switch to a large
diffusivity; sea ice (V_ice ~ (T_N - 3.5)^4) damps the northern heat loss as
exp(-V_ice/V0); red noise is added to the northern buoyancy. All parameters as in
the Octave code. The global cooling is Tcool = 0.02 + 0.1 * Ncase (degC).

This script reproduces Fig. 7 of the paper (stadial fraction against cooling). All
cases are integrated together (vectorised), RK4 with dt = 10 days.

Writes ``fig_simple_do.png`` and ``simple_do.npz``.
"""

import sys
import time
from pathlib import Path

import matplotlib

matplotlib.use("Agg")

import matplotlib.pyplot as plt  # noqa: E402
import numpy as np  # noqa: E402

DAY = 86400.0
YEAR = 360 * DAY  # the Octave code uses 360-day years for the time axis


# ---- Jackett & McDougall (1995) equation of state (densjmd95.m) -----------------
def densjmd95(s, t, p):
    """In-situ density (kg/m^3) from salinity s, potential temperature t and pressure p (dbar)."""
    p = 0.1 * p
    t2, t3 = t * t, t * t * t
    t4 = t3 * t
    s3o2 = s * np.sqrt(s)
    rho = (999.842594 + 6.793952e-02 * t - 9.095290e-03 * t2 + 1.001685e-04 * t3 - 1.120083e-06 * t4
           + 6.536332e-09 * t4 * t)
    rho = (rho + s * (8.244930e-01 - 4.089900e-03 * t + 7.643800e-05 * t2 - 8.246700e-07 * t3 + 5.387500e-09 * t4)
           + s3o2 * (-5.724660e-03 + 1.022700e-04 * t - 1.654600e-06 * t2) + 4.831400e-04 * s * s)
    k = 1.965933e+04 + 1.444304e+02 * t - 1.706103e+00 * t2 + 9.648704e-03 * t3 - 4.190253e-05 * t4
    k = (k + s * (5.284855e+01 - 3.101089e-01 * t + 6.283263e-03 * t2 - 5.084188e-05 * t3)
         + s3o2 * (3.886640e-01 + 9.085835e-03 * t - 4.619924e-04 * t2))
    k = (k + p * (3.186519e+00 + 2.212276e-02 * t - 2.984642e-04 * t2 + 1.956415e-06 * t3)
         + p * s * (6.704388e-03 - 1.847318e-04 * t + 2.059331e-07 * t2) + p * s3o2 * 1.480266e-04
         + p * p * (2.102898e-04 - 1.202016e-05 * t + 1.394680e-07 * t2)
         + p * p * s * (-2.040237e-06 + 6.128773e-08 * t + 6.207323e-10 * t2))
    return rho / (1 - p / k)


# ---- parameters (mainOctave.m) ----------------------------------------------------
P = dict(
    NoiseLag=15 * 365.0 * DAY, T_00=14.5, Fs=-0.93 * 0.87e-08, FT=-3.57 * 1.4e-10, psibg=1.3e6,
    psiconst=0.34 * 0.052, kappa_LL=10.0e-5, kappa=4e-5, kappaconv=3.0e-2, freezPoint=3.5, Wtanh=1.0 / 5.0e-7,
    A_S=1.0e13 * 0.6, A_D=30.0e13, H_max=4000.0, h=600.0, delta=100.0, f0=1.0e-4,
    mu_ice=0.3e11, Vo=5.0e12, S_0=35.55, S_D=35.18, P_0=1000.0, rho_0=1035.1,
)
P["A_0"] = P["A_D"]
P["tauT"] = 2.5 * P["delta"] * DAY


def buoyancy(s, t):
    return -10 * (densjmd95(s, t, P["P_0"]) - P["rho_0"]) / P["rho_0"]


def run(ncases, years, dt=10 * DAY, seed=0, save_every=36):
    """Integrate all cases together. Returns time (yr) and arrays (nsave, ncase)."""
    p = P
    ncases = np.asarray(ncases, dtype=float)
    Tcool = 0.02 + 0.1 * ncases
    Tsurf = -2.5 - Tcool
    NoiseAmp = 4.5e-4 * (0.23 + Tcool)
    T0 = p["T_00"] - Tcool  # low-latitude surface temperature (fixed)
    rng = np.random.default_rng(seed)
    n = ncases.size
    TN, SN, TD = np.full(n, 1.1), np.full(n, 35.22), np.full(n, 1.2)
    red = np.zeros(n)
    b0 = buoyancy(np.full(n, p["S_0"]), T0)
    alpha, beta = 1 - np.exp(-1), np.exp(-1) - np.exp(-p["H_max"] / p["h"])
    nsteps = int(years * YEAR / dt)
    out = {k: [] for k in ("time", "T_N", "S_N", "T_D", "psi", "V_ice", "H")}

    def ice(T):
        return p["mu_ice"] * np.minimum(T - p["freezPoint"], 0.0) ** 4

    def rhs(TN, SN, TD, psi, k1):
        dTN = (psi / (p["A_S"] * p["delta"]) * (T0 - TN) + (Tsurf - TN) / p["tauT"] * np.exp(-ice(TN) / p["Vo"])
               + k1 / p["delta"] ** 2 * (TD - TN))
        dSN = psi / (p["A_S"] * p["delta"]) * (p["S_0"] - SN) + k1 / p["delta"] ** 2 * (p["S_D"] - SN) + p["Fs"]
        dTD = ((psi + p["A_S"] * k1 / p["delta"]) / (p["A_D"] * (p["H_max"] - p["h"])) * (TN - TD)
               + (p["A_0"] / p["A_D"]) * p["kappa_LL"] / (p["h"] * (p["H_max"] - p["h"])) * (T0 - TD) + p["FT"])
        return dTN, dSN, dTD

    for i in range(nsteps):
        if i > 0:
            red = (1 - dt / p["NoiseLag"]) * red + np.sqrt(dt / p["NoiseLag"]) * rng.standard_normal(n)
        bS = buoyancy(SN, TN)
        bD = buoyancy(np.full(n, p["S_D"]), TD)
        Db = (b0 - bD) / (alpha - p["h"] / (p["H_max"] - p["h"]) * beta)
        b_abyss = b0 - alpha * Db
        tmp_bS = bS + NoiseAmp * red
        with np.errstate(divide="ignore", invalid="ignore"):
            H = np.clip(-p["h"] * np.log(np.abs((tmp_bS - b_abyss) / Db)), p["delta"], p["H_max"])  # real(log(.))
        psi = (p["psiconst"] / p["f0"]) * np.maximum(b0 - tmp_bS, 0) / (H ** -2.0 + 0.073 * p["h"] ** -2.0) + p["psibg"]
        k1 = p["kappa"] + 0.5 * p["kappaconv"] * (1 + np.tanh(p["Wtanh"] * (bD - tmp_bS)))
        a = rhs(TN, SN, TD, psi, k1)
        b = rhs(TN + 0.5 * dt * a[0], SN + 0.5 * dt * a[1], TD + 0.5 * dt * a[2], psi, k1)
        c = rhs(TN + 0.5 * dt * b[0], SN + 0.5 * dt * b[1], TD + 0.5 * dt * b[2], psi, k1)
        d = rhs(TN + dt * c[0], SN + dt * c[1], TD + dt * c[2], psi, k1)
        TN = TN + dt / 6 * (a[0] + 2 * b[0] + 2 * c[0] + d[0])
        SN = SN + dt / 6 * (a[1] + 2 * b[1] + 2 * c[1] + d[1])
        TD = TD + dt / 6 * (a[2] + 2 * b[2] + 2 * c[2] + d[2])
        if i % save_every == 0:
            for k, v in (("time", np.full(n, i * dt / YEAR)), ("T_N", TN), ("S_N", SN), ("T_D", TD), ("psi", psi),
                         ("V_ice", ice(TN)), ("H", H)):
                out[k].append(np.copy(v))
    res = {k: np.array(v) for k, v in out.items()}
    res["time"] = res["time"][:, 0]
    res["Tcool"] = Tcool
    return res


def stadial_state(res, cold=1.0, warm=2.0):
    """Stadial (True) / interstadial (False) from T_N with two thresholds (hysteresis).

    A stadial starts when T_N drops below ``cold`` and ends when it rises above
    ``warm`` (degC), so short noise-driven dips during interstadials (or spikes
    during stadials) are not counted as transitions.
    """
    TN = res["T_N"]
    state = np.zeros_like(TN, dtype=bool)
    cur = TN[0] < cold
    for i in range(TN.shape[0]):
        cur = np.where(TN[i] < cold, True, np.where(TN[i] > warm, False, cur))
        state[i] = cur
    return state


def stadial_fraction(res, spinup_years=1000):
    """Fraction of time in stadials after the spin-up."""
    m = res["time"] >= spinup_years
    return stadial_state(res)[m].mean(axis=0)


def mean_periods(res, spinup_years=1000):
    """Mean stadial and interstadial durations (years) and number of stadials per case."""
    m = res["time"] >= spinup_years
    t = res["time"][m]
    st = stadial_state(res)[m]
    out = []
    for j in range(st.shape[1]):
        x = st[:, j].astype(int)
        edges = np.flatnonzero(np.diff(x)) + 1
        bounds = np.concatenate([[0], edges, [len(x)]])
        dur = {0: [], 1: []}
        for a, b in zip(bounds[:-1], bounds[1:]):
            if a > 0 and b < len(x):  # complete periods only
                dur[x[a]].append(t[b] - t[a])  # b is the first index of the next segment
        out.append((np.mean(dur[1]) if dur[1] else np.nan, np.mean(dur[0]) if dur[0] else np.nan, len(dur[1])))
    return np.array(out)


if __name__ == "__main__":
    outdir = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("figures/simple_do")
    years = float(sys.argv[2]) if len(sys.argv) > 2 and not sys.argv[2].startswith("--") else 20000
    outdir.mkdir(parents=True, exist_ok=True)
    ncases = np.arange(0, 21)  # Tcool = 0.02 ... 2.02 degC
    t0 = time.time()
    if "--plot-only" in sys.argv:
        res = dict(np.load(outdir / "simple_do.npz"))
    else:
        res = run(ncases, years)
        print(f"{len(ncases)} cases x {years:.0f} years in {time.time() - t0:.0f} s")
        np.savez(outdir / "simple_do.npz", **res)
    frac = stadial_fraction(res)
    per = mean_periods(res)
    for tc, f, (ps, pi, ns) in zip(res["Tcool"], frac, per):
        print(f"  Tcool {tc:4.2f} C: stadial fraction {f:4.2f}, mean stadial {ps:6.0f} yr, "
              f"mean interstadial {pi:6.0f} yr, {ns} stadials")

    fig = plt.figure(figsize=(12, 7.5))
    gs = fig.add_gridspec(2, 2, height_ratios=[1.3, 1])
    a0 = fig.add_subplot(gs[0, :])
    show = [3, 6, 8, 10, 13]
    m = res["time"] <= 6000
    for k, j in enumerate(show):
        a0.plot(res["time"][m], res["T_N"][m, j] - 6 * k, lw=1, color=plt.cm.viridis(k / (len(show) - 1)),
                label=f"$\\Delta T$ = $-${res['Tcool'][j]:.2f} °C")
    a0.set_xlabel("time (years)")
    a0.set_ylabel("$T_N$ (°C), offset by 6 °C per case")
    a0.set_title("(a) northern surface temperature (cf. paper Fig. 7b)", loc="left")
    a0.legend(frameon=False, fontsize=8, ncol=5, loc="upper right")
    a1 = fig.add_subplot(gs[1, 0])
    a1.plot(-res["Tcool"], frac, "o-", color="tab:blue")
    a1.set_xlabel(r"global temperature anomaly $\Delta T$ (°C)")
    a1.set_ylabel("stadial fraction")
    a1.set_title("(b) time fraction in stadials (cf. Fig. 7c)", loc="left")
    a2 = fig.add_subplot(gs[1, 1])
    a2.plot(-res["Tcool"], per[:, 0], "o-", color="tab:blue", label="stadial")
    a2.plot(-res["Tcool"], per[:, 1], "o-", color="tab:red", label="interstadial")
    a2.set_yscale("log")
    a2.set_xlabel(r"global temperature anomaly $\Delta T$ (°C)")
    a2.set_ylabel("mean duration (years)")
    a2.set_title("(c) mean stadial/interstadial length (cf. Fig. 7d)", loc="left")
    a2.legend(frameon=False, fontsize=9)
    for a in (a0, a1, a2):
        a.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Nadeau, Jansen & Gregorio (2025) simple D-O model, Python port", x=0.01, ha="left", fontsize=12)
    fig.tight_layout()
    fig.savefig(outdir / "fig_simple_do.png", dpi=150)
