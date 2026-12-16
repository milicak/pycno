# Handoff: where the work stands (16 Dec 2026)

For a new session (human or agent) continuing on another computer. Branch
`channel-basin-model`; everything below is committed and pushed. Read this first, then the
documents it points to.

## 1. Set up

```
git clone https://github.com/milicak/pycno.git && cd pycno && git checkout channel-basin-model
python -m venv .venv && .venv/bin/pip install -e ".[dev]"     # NumPy >= 1.26
PYTHONPATH=. .venv/bin/python -m pytest -q                       # expect 45 passed, 1 skipped (PyMOC)
```

Run every script from the repository root with `PYTHONPATH=.`; scripts read and write
`figures/...` relative to it. `figures/` is gitignored.

## 2. Data (`figures/`, not in git)

The results were produced on the Mac mini and must be copied over or regenerated. Folders the
current work depends on, and how to regenerate each (wall times on 8 cores):

| Folder | Content | Regenerate |
|---|---|---|
| `so_fixed_hydrology/spinup_base.pkl` | baseline spin-up state (ΔT = −6.5 °C), start of everything below | created by the next line (about 2 min) |
| `so_ensemble/` | 300-run ensemble: `equil/` noise-free states (also the start of the Heinrich runs), `runs/`, `summary/` | `python examples/nv_so_ensemble.py figures/so_ensemble --seeds 0-9 --years 50000 --procs 8` (about 8.5 h; resumable) |
| `seesaw/` | seesaw null ensemble (Fig. 5) and the ΔT = −7 °C state | `python examples/nv_seesaw.py figures/seesaw --dT -6.5,-7 --seeds 0-9 --years 50000` (about 40 min; needs `so_ensemble/equil`) |
| `heinrich_step1/` | Heinrich stage 0 | `python examples/nv_heinrich_step1.py figures/heinrich_step1` (about 3 min) |
| `heinrich_stage1/` | Heinrich threshold scan | `python examples/nv_heinrich_threshold.py figures/heinrich_stage1` (about 15 min; needs `so_ensemble/equil`) |
| `so_visbeck/`, `so_fixed_hydrology/` (other files) | single-seed 20-kyr map and Visbeck transect (superseded by the ensemble, used by the old report figures) | `nv_so_fixed_hydrology.py --full`, `nv_so_visbeck.py` |
| `paper/` | the five paper figures | `python examples/nv_paper_figures.py` (seconds; needs `so_ensemble`, `seesaw`) |

Validation: `nv_so_ensemble.py` checks gates G1–G5 itself (`summary/headline.txt`); a rerun on
another machine should agree statistically, not bit for bit (chaotic noisy runs, see
`docs/ensemble_plan.md` §7).

## 3. Status

**Core study (paper): Southern Ocean wind and eddy control of glacial D-O variability**, ΔT =
−6.5 °C, fixed baseline hydrology, 10 noise realisations × 50 kyr per point, pooled statistics.
- Stronger wind or weaker eddies → fewer stadials, longer interstadials; switching only for
  (τ/τ₀)/(K/K₀) ≈ 0.71–1.06. Reference point stadial fraction 0.46 [0.45–0.47].
- Wind leverage on interstadials, IS(0.15)/IS(0.05): 33.9× [31.3–37.1] with constant K, 10.0×
  [9.5–10.4] with Visbeck: **eddy compensation reduces it 3.4× [3.1–3.7]**; Visbeck keeps the
  AABW cell at 5–7 Sv.
- 4 of 300 runs (τ = 0.05, K ≥ 1128) fall into a subpolar-collapsed state; statistics use the
  years before it.
- Figures and captions: `examples/nv_paper_figures.py`, `docs/paper_figures.md`.

**Bipolar-seesaw null test (Fig. 5)**: a passive southern heat reservoir (f_s = 1, τ_h = 1000 yr)
warms through stadials (0.55 K/century at −6.5 °C, 0.29 at −7 °C); its value at the start of an
interstadial correlates with the interstadial length (+0.20 [+0.15, +0.25], +0.19 [+0.16, +0.22])
although the south has no influence. So the ice-core correlation behind the Southern Ocean
hypothesis does not by itself show Southern Ocean control. Design and history:
`docs/channel_heat_box_design.md`.

**Heinrich events** (`docs/nv_model.md`, sections on Heinrich step 1 and the threshold):
- Stage 0: hosing one northern column only strengthens the other; a full collapse needs
  freshwater in both columns.
- Stage 1 (no noise): the collapse threshold per column rises with τ, 3.0-fold with constant K
  (0.013 → 0.041 Sv) and 1.9-fold with Visbeck (0.017 → 0.032 Sv). Every collapse recovers, with
  an overshoot of 5–13 Sv within 190–320 yr.

**Reports**: `docs/eddy_compensation_report/so_eddy_do_report.tex` (5-page paper draft),
`docs/report/so_eddy_compensation_results.tex`, `docs/report/pycno_report.tex` use the ensemble
values; **their PDFs are stale** (no LaTeX on the Mac mini).

## 4. Key documents

| File | Content |
|---|---|
| `docs/nv_model.md` | model description and all results so far |
| `docs/ensemble_plan.md` | ensemble protocol, analysis definitions, validation gates |
| `docs/paper_figures.md` | figure captions and caveats |
| `docs/channel_heat_box_design.md` | southern heat reservoir: design, results, corrections |
| `docs/literature_survey.md` | literature map with verification status |
| survey and publishability assessment | <https://claude.ai/artifact/Tpgo32zDSgYsU4NHfqPCE2> |

Conventions: stadial = 25-yr running mean of the Nordic convection depth ≤ 100 m (ends at ≥ 300 m);
durations = years in the segment; noise = red noise (15-yr memory, about 3.3 °C at −6.5 °C) on
`T_north_surface`, seed `66 + 1000 s` at −6.5 °C; all runs start from noise-free states.

## 5. Next steps (agreed or open)

1. **Heinrich stage 2**: the same two-column pulses on top of the noisy D-O runs (3 τ × constant K
   and Visbeck × 10 seeds), with the passive reservoir on; collapse probability below the
   noise-free threshold, post-Heinrich interstadials, seesaw warming.
2. Robustness of the threshold: pulse length (500 yr only so far) and the split between columns.
3. Structural tests from the survey: Visbeck constants and channel restoring time, ΔT = −6 and
   −7 °C, a second (energy-constrained) eddy closure, an Indo-Pacific basin.
4. Rerun the feedback screening rows (a) and (b) of `docs/channel_heat_box_design.md` §9 (they
   predate the fixes in §10).
5. Open audit items (an external audit on 16 Dec 2026; the others are fixed):
   - parameter changes through `model.p = model.p.copy(...)` silently ignore grid, diffusivity,
     thermal-wind and channel settings computed in `__init__`;
   - `_check_cfl` omits the two-way exchanges and double-counts face transports;
   - edge cases: no guard for `b_north == b_south` in `outcrop_latitude`; Visbeck averages
     non-outcropping faces above 2000 m; `ROQUET["rho0"]` 1026 against `rho0` 1027;
   - box model: `on_reversal="clip"` with the constant-energy diffusivity gives a negative κ;
   - `nadw_depth` in `nv_so_options.py` and `nv_sensitivity_plots.py` wraps to `psi[-1]`;
     `box_presets.py` docstring name; `docs/model_description.md` test path;
   - noise amplitude: the RedNoise standard deviation is √2 larger than the stationary noise of
     the NJG25 recursion (a calibration choice to state or change).
6. Rebuild the report PDFs on a machine with LaTeX.
