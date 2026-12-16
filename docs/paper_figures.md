# Paper figures: Southern Ocean wind and eddy control of glacial D-O variability

Regenerate all five (PNG at 300 dpi and PDF, in `figures/paper/`):

```
PYTHONPATH=. python examples/nv_paper_figures.py
```

Inputs: the ensemble `figures/so_ensemble` (`examples/nv_so_ensemble.py`, see
`docs/ensemble_plan.md`) and the southern heat-reservoir runs in `figures/seesaw`
(`examples/nv_seesaw.py`, `docs/channel_heat_box_design.md`). Unless stated otherwise:
ΔT = −6.5 °C, fixed baseline hydrology, 10 noise seeds × 50 kyr per configuration.
Stadials: 25-yr running mean of the Nordic convection depth ≤ 100 m (ending at ≥ 300 m).
Statistics are pooled over seeds: fractions and means weighted by years, mean durations over all
complete stadials or interstadials of all seeds (each duration = number of years in the segment);
95 % intervals from a bootstrap over seeds. Runs whose subpolar cell collapses for ≥ 500 yr
(the rearranged northern state of the Heinrich step-1 experiments) contribute only the years
before the collapse; this happened in 4 of 300 runs (τ = 0.05 N m⁻², K_gm = 1128 and 1600).

## Draft captions

**Figure 1.** D-O variability for three Southern Ocean wind stresses at constant
K_gm = 800 m² s⁻¹: (a) τ = 0.15, (b) 0.10 (reference), (c) 0.05 N m⁻². Total AMOC (dark blue)
and Nordic cell (orange) over the first 3 kyr of one realisation (seed 0); stadials shaded.
The boxes give the ensemble statistics (stadial fraction with 95 % interval, mean interstadial
and stadial length). Strong winds keep the Nordic convection on (stadial fraction 0.01);
weak winds lock the system into long stadials with short sawtooth interstadials (0.90).

**Figure 2.** Regime map in (τ, K_gm) with constant eddy diffusivity: pooled ensemble values of
(a) the stadial fraction, (b) the mean interstadial and (c) the mean stadial length. Dashed:
constant τ/K_gm through the reference point. Red: the Visbeck closure along the wind transect,
plotted at its mean diffusivity. Asterisk: 95 % interval wider than 30 % of the mean (few
events; 6.0 kyr [4.8–8.6 kyr] from 59 interstadials at τ = 0.15, K_gm = 400). Dagger: 2 of the
10 runs entered the subpolar-collapsed state, and only the years before it are used.

**Figure 3.** Stadial fraction against (a) (τ/τ₀)/(K_gm/K₀) and (b) the noise-free Nordic
overturning of each configuration (end of the 8000-yr re-equilibration). Circles: constant K
(colour: τ; size: K_gm); diamonds: Visbeck at its mean K. Bars: 95 % intervals over 10 seeds
(smaller than the markers). The switching regime (stadial fraction 0.2–0.8) is confined to
(τ/τ₀)/(K_gm/K₀) = 0.71–1.06 and to a noise-free Nordic cell of 2.7–3.5 Sv. Weak-wind,
weak-eddy points are more stadial than their τ/K_gm suggests (0.78 at τ = 0.05, K_gm = 400,
against 0.46 at the reference with the same ratio).

**Figure 4.** Eddy compensation along the wind transect: constant K_gm = 800 m² s⁻¹ (grey,
dashed) against the Visbeck closure (red; length scale calibrated to K = 800 m² s⁻¹ at
τ = 0.1 N m⁻²). (a) Eddy diffusivity (Visbeck: mean over the noisy runs and noise-free
value; dotted: K ∝ τ, full compensation); (b) stadial fraction; (c) mean interstadial length;
(d) AABW cell. Over the threefold wind range, interstadials lengthen 33.9× [31.3–37.1] with
constant K and 10.0× [9.5–10.4] with Visbeck: eddy compensation reduces the wind leverage
by a factor 3.4 [3.1–3.7] (pooled durations, bootstrap over seeds paired between the transect
ends and the closures). With Visbeck the AABW cell stays at 5–7 Sv.

**Figure 5.** Bipolar-seesaw null test with a diagnostic southern heat reservoir (f_s = 1,
τ_h = 1000 yr; no compensation and no feedback, so the reservoir does not act on the ocean, whose
runs at ΔT = −6.5 °C are identical to the ensemble's). T_S′ is referenced to the ensemble-mean
heat transports of each cooling. 10 realisations × 50 kyr per ΔT (`examples/nv_seesaw.py`).
(a) AMOC and T_S′ at ΔT = −7 °C (one realisation): warming through stadials (shaded), cooling
after each restart. (b) Warming over each stadial (≥ 50 yr) against its length, all realisations:
0.55 K per century (r = 0.95, 919 stadials) at −6.5 °C and 0.29 K per century (r = 0.93, 1272
stadials) at −7 °C. (c) Spearman correlation between T_S′ at the onset of an interstadial and its
length, one value per realisation, with the mean and its 95 % bootstrap interval: +0.20
[+0.15, +0.25] at −6.5 °C and +0.19 [+0.16, +0.22] at −7 °C, positive in all 20 realisations,
although the south has no influence on the circulation.

## Caveats to carry into the text

- All intervals are over noise realisations only; they do not include the structural
  choices (Visbeck constants, channel restoring time, ΔT, one basin, f_s, τ_h).
- Figure 5: the null correlation (+0.2) is a model result for f_s = 1 and τ_h = 1000 yr; its
  size depends on τ_h, and the warming rates in (b) depend on f_s and on the reference choice.
  An earlier single-realisation value (+0.39 at −7 °C, 10 kyr) was a high draw.
- The reference point's stadial fraction is 0.46 [0.45–0.47] in the ensemble (Visbeck 0.52
  [0.51–0.52]); the single-seed values 0.41 and 0.47 of the earlier drafts are replaced in the
  reports. The single-seed value differs because the 8000-yr re-equilibration shifts the slice
  of the (absolute-time) noise series, not because of a model difference.
- The subpolar-collapsed state is a genuine model regime (noise-driven entry into the
  rearranged two-column state), not a numerical artefact; it is reported, not discarded.
