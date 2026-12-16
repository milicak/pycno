# Ensemble plan: Southern Ocean regime map and Visbeck transect, 10 seeds × 50 kyr

Status (15 Dec 2026): driver `examples/nv_so_ensemble.py` written; smoke test passed gates
G1–G5 (5 configurations, seeds 0–1, 2000 yr, 700-yr chunks; seed 0 and the phase-2 states
bitwise identical to the single-seed runs); full run started 14:25 into `figures/so_ensemble`
(log: `figures/so_ensemble/run.log`). Code base: commit `659cf3e` (branch
`channel-basin-model`). The single-seed, 20-kyr versions of every experiment below were
reproduced exactly from this commit on 15 Dec 2026 (see "Validation gates").

## 1. Purpose

The draft report (`docs/eddy_compensation_report/so_eddy_do_report.tex`) rests on one noise
realisation (seed 0) of 20 kyr per point. Several key numbers come from few events, e.g.
10 events at τ = 0.15 N/m², K_gm = 800 m²/s. This plan repeats the same experiments with
10 noise seeds and 50 kyr of noise each, so that every statistic gets a confidence interval.

## 2. Experiments

Two families, 30 configurations in total. Everything not listed is identical to the
existing scripts.

| Family | Configurations | Eddy closure | Existing single-seed script |
|---|---|---|---|
| A. Regime map | 5 τ × 5 K_gm = 25 | constant K (K_gm fixed in time, different per point) | `examples/nv_so_fixed_hydrology.py --full` |
| B. Visbeck transect | 5 τ | Visbeck, K computed every step, l = l_cal | `examples/nv_so_visbeck.py` |

- τ = 0.1 × [0.5, 0.75, 1.0, 1.25, 1.5] = 0.05, 0.075, 0.1, 0.125, 0.15 N/m² (`TAU_FACTORS`).
- K_gm = 800 × [0.5, 0.71, 1.0, 1.41, 2.0] = 400, 568, 800, 1128, 1600 m²/s (`K_FACTORS`;
  keep these factors exactly, not √2, so the files match the existing ones).
- Family A is the constant-GM ensemble. Its K_gm = 800 row is the constant-K counterpart of
  family B (same τ values, same seeds), so A(τ, K = 800) against B(τ) is the closure comparison.

Runs: 30 configurations × 10 seeds = 300 noisy runs of 50 kyr.

## 3. Fixed configuration (do not change)

All runs use `base_params()` from `examples/nv_so_fixed_hydrology.py`, i.e.
`params(-6.5, "roquet", (5.0, 300.0), True, True, -1.8, 0.0, 0.2, True)` from
`examples/nv_do_sweep.py` plus `subpolar_exchange=5e6, subpolar_exchange_depth=300`:

- T/S tracers, Roquet EOS (surface reference), ΔT = −6.5 °C, northern sea ice, northern T restoring 125 days
- Nordic–basin exchange 5 Sv with depth scale 300 m; subpolar column with its own 5 Sv / 300 m exchange
- channel salt box with the upper-cell return (default), prognostic (`flux`) channel surface
- AABW −1.8 °C, brine 0.2 psu/K, nz = 80, dt = 30 days, yearly output
- spin-up point τ = 0.1 N/m², K_gm = 800 m²/s, `eddy_closure="constant"`

Visbeck (family B): `eddy_closure="visbeck"`, `visbeck_length = l_cal` where
`l_cal = l_default × sqrt(800 / K_vis(l_default))` on the spun-up baseline
(`calibrate()` in `nv_so_visbeck.py`; expected 162.7 km), α = 0.015, averaging depth 2000 m,
K_gm_min = 0, K_gm_max = 1e9 during calibration, the model defaults (50, 5000) in the runs.

## 4. Protocol and timeline (model years)

| Phase | Years | Shared by | What happens |
|---|---|---|---|
| 1. Spin-up | 0 – 8000 | all 300 runs | `ChannelBasinModel(base_params()).run(8000)` with S restored, then `switch_to_mixed_boundary_conditions()`. Pickle. Deterministic. |
| 2. Re-equilibration | 8000 – 16000 | the 10 seeds of one configuration | copy the spin-up, set τ and K_gm (A) or τ, Visbeck, l_cal (B); salt fluxes stay at the baseline values; run 8000 yr without noise. Pickle the state. Deterministic. |
| 3. Noise | 16000 – 66000 | one run | copy the phase-2 state, add noise, run 50 000 yr. |

Noise (identical to the existing scripts except `length_years`):

```python
std = 4.5e-4 * (0.23 + 6.5) / (G * thermal_expansion(3.0, 35.0, "roquet"))
m.p = m.p.copy(T_north_surface=Constant(2.0) + RedNoise(std=std, tau=15, seed=noise_seed(-6.5, s),
                                                        length_years=66100))
```

`noise_seed(-6.5, s) = 66 + 1000 s`, seeds s = 0 … 9. The noise series is indexed by
absolute model time, and a longer `length_years` reproduces the same values for the first
years (checked: `RedNoise(..., seed=66, length_years=36100).series` equals the first 36 101
values of the 66 100-year series). The first 20 kyr of every seed-0 run therefore repeat the
existing 20-kyr runs exactly (gate G4).

Phase 2 does not depend on the seed: run it once per configuration (30 runs of 8 kyr)
and reuse the pickled state for all 10 seeds. This gives the same result as rerunning it,
because the model is deterministic without noise.

## 5. Implementation

Write one driver, `examples/nv_so_ensemble.py`, that imports and reuses the existing code
instead of copying it:

- from `nv_so_fixed_hydrology`: `base_params`, `name`, `TAU_FACTORS`, `K_FACTORS`, `SPINUP`, `EQUIL`, `DT`
- from `nv_so_visbeck`: `calibrate`, `vname`, `record_K`, `channel_slope`
- from `nv_do_sweep`: `noise_seed`; from `nv_do_twocol_stats`: `mixed_layer_depth`, `mld_stadials`
- from `nv_so_regime_map`: `K0`, `TAU0`, `stats`

Command line:

```
python examples/nv_so_ensemble.py OUTDIR [--seeds 0-9] [--years 50000] [--procs 8]
                                         [--family A|B|AB] [--configs NAME,...] [--chunk 10000]
                                         [--phase spinup|equil|noise|analyze|all]
```

Rules:

1. Phases run in order; each skips outputs that already exist, so a stopped run resumes.
2. Write every file to `<name>.tmp` and rename when complete (no half-written files).
3. Spin-up: reuse `figures/so_fixed_hydrology/spinup_base.pkl` if present (it is the same
   deterministic state); otherwise create `OUTDIR/spinup_base.pkl`.
4. Visbeck: pickle the phase-2 model before `record_K` wraps `eddy_diffusivity`
   (a wrapped method does not pickle). Record K once per model year in phase 3, as now.
5. One worker per run (`multiprocessing.Pool(procs)`); each worker loads the pickle and
   `copy.deepcopy`s it.
6. Log one line per finished run: configuration, seed, wall time, stadial fraction.
7. Run phase 3 in chunks of `--chunk` years (default 10 000) and keep only the yearly
   diagnostics; this bounds the memory per worker and does not change the result (checked).
8. Start the noise runs in priority order: family B and the K = 800 row of family A first.
9. Phase 4 checks G4 (seed 0 against the 20-kyr files) and G5 automatically and writes them
   to `summary/headline.txt`.

Files (`OUTDIR` = `figures/so_ensemble`):

```
spinup_base.pkl                          phase 1 (or the existing one)
calibration.json                         l_default, K(l_default), l_cal, alpha, depth
equil/fh_tau<t>_K<k>.pkl  equil/vis_tau<t>.pkl          phase 2 states
equil/fh_tau<t>_K<k>_eq.npz  equil/vis_tau<t>_eq.npz    phase 2 series (as now)
runs/fh_tau<t>_K<k>_s<seed>.npz  runs/vis_tau<t>_s<seed>.npz   phase 3
summary/ensemble_stats.csv  summary/*.png               phase 4
```

Fields of each phase-3 file: exactly those of the existing `fh_*.npz` (tau, K_gm, dT, seed,
time, amoc, amoc_north, amoc_subpolar, aabw, mld, T_deep, S_deep, S_box, S_basin), plus
`noise_seed`, `years`, and for family B `visbeck_length`, `K_time`, `K`.

## 6. Analysis (phase 4)

Stadial definition, unchanged (`nv_so_regime_map.stats`): Nordic mixed-layer depth (cells
within 2e-5 m/s² of the top buoyancy), 25-yr running mean with edge padding; a stadial starts
at ≤ 100 m and ends at ≥ 300 m. Durations exclude the first and last (censored) segments.
A duration is the number of years in the segment, `t[y] - t[x]` with `y` the first index of the
next segment (the original scripts used `t[y - 1] - t[x]`, one year short; fixed 16 Dec 2026).

Subpolar collapse: a run enters the subpolar-collapsed regime at the first year of a period of
≥ 500 yr with the subpolar cell below 1 Sv (the rearranged northern state of
`nv_heinrich_step1.py`). Only the years before it enter the D-O statistics; the collapses are
listed in `summary/headline.txt` (4 of 300 runs).

Per run: valid years, stadial years, events, the list of complete stadial and interstadial
durations, and sums of AMOC, AABW and K over the valid years; salt drift over the whole run.

Per configuration, **pooled** over seeds (implemented 16 Dec 2026; the first analysis averaged
per-seed means, which gave a single 46-kyr interstadial the weight of ten intervals at
τ = 0.15, K_gm = 400):

- stadial fraction = Σ stadial years / Σ valid years; events per 50 kyr likewise;
- mean stadial and interstadial length over all complete segments of all seeds;
- mean AMOC, AABW and K weighted by valid years;
- 95 % interval: bootstrap over **seeds** (4000 resamples; each resample pools the intervals of
  the drawn seeds). Events within a run are correlated, so runs, not events, are the unit.

Headline quantities, with a bootstrap over seeds paired between the two transect ends and the
two closures (they share the noise sequence):

- wind leverage on interstadials, R = IS(τ = 0.15) / IS(τ = 0.05), for A at K = 800 and for B:
  33.9 [31.3–37.1] and 10.0 [9.5–10.4];
- the reduction factor R_A / R_B: 3.39 [3.12–3.72];
- stadial fraction against τ/K_gm and against the noise-free Nordic cell (phase-2 end state).

Figures: the 5 × 5 map with means and interval widths; the τ transect for A(K = 800) and B
with error bars; the collapse plot (report Fig. 4) with error bars.

## 7. Validation gates (stop if one fails)

| Gate | Check | Expected (from the runs of 15 Dec 2026) |
|---|---|---|
| G1 | spin-up end state, year 8000 | AMOC 7.05, Nordic 3.35, subpolar 3.71, SO upper 5.74, AABW 6.14 Sv; S_box 34.700 psu |
| G2 | Visbeck calibration | K(l_default = 182.9 km) = 1011 m²/s; l_cal = 162.7 km |
| G3 | phase-2 end states | equal to the existing `figures/so_fixed_hydrology/*_eq.npz` and `figures/so_visbeck/*_eq.npz` (AMOC to 0.01 Sv); Visbeck K_eq = 512, 651, 800, 916, 977 m²/s |
| G4 | seed 0, first 20 kyr of phase 3 | `stats()` identical to the existing 20-kyr files, e.g. stadial fraction 0.41 (A, reference) and 0.47 (B, τ = 0.1) |
| G5 | salt conservation | \|ΔS_box\| and \|ΔS_basin\| < 0.05 psu per 50-kyr run |

Bitwise agreement (G3, G4) is expected only on the same platform and library versions.
The noisy runs are chaotic, so on another machine round-off can change individual
trajectories; there G3 should hold to about 0.01 Sv and G4 only statistically.

## 8. Environment

The code needs NumPy ≥ 2.0 (`np.trapezoid`). The reference environment:

```
Python 3.9.18, numpy 2.0.2, scipy 1.13.1, matplotlib 3.9.4, macOS x86_64

python -m venv .venv && .venv/bin/pip install "numpy==2.0.2" "scipy==1.13.1" "matplotlib==3.9.4" pytest pandas
PYTHONPATH=. .venv/bin/python -m pytest -q        # 40 passed, 1 skipped (PyMOC)
```

Run every command from the repository root with `PYTHONPATH=.`: the scripts read
`figures/...` relative to the working directory.

## 9. Cost

Measured: 9.4 s per model-kyr on one free core; 12.4–15.7 s per model-kyr per worker with
5–8 workers on the reference machine (8 cores: 4 performance + 4 efficiency).

| Phase | Model-kyr | Wall time with 8 workers |
|---|---|---|
| 1. spin-up (or reuse) | 8 | 1–2 min |
| 2. re-equilibration, 30 configs | 240 | about 8 min |
| 3. noise, 300 runs × 50 kyr | 15 000 | about 6.5–8 h |
| 4. analysis | – | minutes |

Disk: about 2.5 MB per 50-kyr run, about 0.8 GB in total. Run the 5 configurations of
family B and the K = 800 row of family A first: they hold the headline comparison and take
about 2.5 h.

## 10. Order of work for an agent

1. Create the environment (§8) and run the tests.
2. Write `examples/nv_so_ensemble.py` (§5).
3. Smoke test: `--seeds 0 --years 2000 --family AB` into a scratch OUTDIR, check gates G1–G3.
4. Run family B and A(K = 800) with `--seeds 0-9 --years 50000`; check G4 and G5.
5. Run the other 20 configurations of family A.
6. Run `--phase analyze`; report the headline numbers with their intervals.
