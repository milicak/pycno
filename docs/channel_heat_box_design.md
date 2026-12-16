# Design sketch: Southern Ocean heat reservoir (bipolar seesaw) and its feedback on the overturning

Status (16 Dec 2026): steps 1 and 2 implemented (`southern_heat_reservoir` and the four
feedback parameters in `NVParameters`, `start_south_heat_reservoir()`, tests in
`tests/test_nv_model.py`).
Default runs are bitwise unchanged (checked against `figures/so_ensemble`). First results:
§8. Code base: commit `659cf3e` plus
`examples/nv_so_ensemble.py`.

## 1. Why the model has no seesaw now

The thermal bipolar seesaw (Stocker & Johnsen 2003) needs a southern heat reservoir that
gains the heat the AMOC stops carrying north during a stadial and loses it after the
restart. pycno.nv has none:

- The Southern Ocean channel is diagnostic. Water leaving the basin into the channel takes
  its heat with it, and water entering takes the basin temperature of its isopycnal; the
  channel is an infinite heat reservoir.
- New AABW has a fixed temperature (`T_channel_south`, −1.8 °C in the D-O runs).
- ψ_S is set by τ, K and the basin stratification. It does not see the AMOC directly:
  the upper-cell maximum stayed at 5.737 Sv through 2681 composited D-O warmings.
- The basin surface is restored to a fixed temperature (30 days), so heat the AMOC does not
  export during a stadial leaves through the basin surface instead of accumulating.

Measured in the existing runs: below 3000 m and in the AABW cell there is no D-O signal
with constant K. At 500–1500 m the basin cools by about 0.1 K within about 100 yr after
each abrupt warming and recovers through the stadial. A Stocker–Johnsen integral of the
Nordic surface temperature (300-yr memory) correlates with it at r = 0.48 (ΔT = −6.5) and
0.62 (ΔT = −7). That is a global interior recharge, not a southern reservoir.

## 2. Why not a full-depth heat box like the salt box

A box `V_c dT_c/dt = −Σ_k u_S,k T_in,k + V_c (T* − T_c)/τ_h` fails two ways:

1. **Mean budget.** The upper cell takes about 6 Sv of 2 °C deep water into the channel and
   returns it to the basin at 5–7 °C (the basin isopycnal temperature). In the ocean that
   heat comes from the atmosphere on a time scale of decades (h_m/τ_s ≈ 50 m / 120 d).
   With a slow, full-depth τ_h ≈ 1000 yr the box must supply it and settles far from
   reality: T_c ≈ T* − ψ ΔT τ_h / V_c ≈ T* − 6e6 · 4 · 3.2e10 / 8e16 ≈ T* − 10 K.
2. **No AMOC signal.** Its only time-dependent input would be the anomaly of Σ u T_basin at
   the channel boundary. With ψ_S fixed and the mid-depth basin changing by 0.1 K, that is
   about 6 Sv × 0.1 K. It warms an 8e16 m³ box by a few hundredths of a kelvin per
   stadial, against Antarctic warmings of 1–3 K.

Hence the design below: the mean water-mass transformation heat stays with the existing
(implicit, fast) channel atmosphere, and a separate southern reservoir integrates
**anomalies** only.

## 3. Step 1: southern heat-anomaly reservoir T_S′

One new state variable, `model.T_south` (K), the temperature anomaly of a Southern Ocean
reservoir of volume V_S:

```latex
V_S \frac{dT_S'}{dt} = f_s \,\big(H_N^{ref} - H_N(t)\big) + \big(H_S(t) - H_S^{ref}\big) - V_S \frac{T_S'}{\tau_h}
```

| Term | Meaning | How to compute (all in °C m³/s, i.e. heat / ρ c_p) |
|---|---|---|
| H_N(t) | heat the basin gives to the sinking columns this step | Σ over sinking columns c of the lateral advective term of that column (upwind: `where(u_in > 0, u_in · T_basin, u_in · T_c)` with `u_in = psi[1:] − psi[:-1]`) plus the exchanges Σ_k q_k (T_basin,k − T_c,k). Computed in `tendencies()` alongside `_channel_salt_to_basin`. |
| H_S(t) | heat the basin gives to the channel through ψ_S | Σ_k of `where(u_south > 0, −u_south · c_in_south, −u_south · T_basin)` for T, i.e. the T analogue of `_channel_salt_to_basin` with the sign flipped |
| H^ref | reference values | H_N and H_S at the moment of `switch_to_mixed_boundary_conditions()` (noise-free equilibrium) |
| f_s | seesaw fraction | share of the northward heat-transport anomaly drawn from the south (cross-equatorial part), 0 … 1 |
| τ_h | damping | air–sea exchange and mixing of the reservoir; Stocker & Johnsen fit about 1000–1500 yr |
| V_S | volume | default `channel_width × channel_length × H` = 8e16 m³ (same as the salt box) |

Heat conservation:

- The H_S anomaly is taken from the channel's existing infinite reservoir, so the ocean
  columns are unchanged by it.
- The f_s term moves heat. Add −f_s (H_N^ref − H_N) / (A_B Δz) to the top basin cell's
  T tendency, like the compensated box relaxation `_channel_relax_flux` for salt. The
  restored basin surface replaces it from the fixed atmosphere, as for every restored
  surface in the model.
- Without the feedbacks of step 2, T_S′ is diagnostic: the ocean state is bitwise unchanged.

Time stepping: in `step()`, after the column update, implicit in the damping, like
`_step_channel_salt`:

```python
T = (self.T_south + p.dt * forcing_term / V_S) / (1.0 + p.dt / p.tau_south_heat)
```

Scale check (f_s = 1): an AMOC change of 2 Sv across a vertical temperature contrast of
about 8 K gives H_N′ ≈ 1.6e7 °C m³/s (≈ 0.06 PW). That warms V_S = 8e16 m³ at about 6 K/kyr,
i.e. about 1–2 K over a 200–300-yr stadial before damping. That is the size of Antarctic
warming events, so f_s ≈ 0.3–1 is the plausible range.

New parameters (all off by default, so existing results stay bitwise identical):

| Parameter | Default | Meaning |
|---|---|---|
| `southern_heat_reservoir` | False | switch the reservoir on |
| `seesaw_fraction` (f_s) | 0.5 | share of the AMOC heat-transport anomaly drawn from the south |
| `tau_south_heat` (τ_h) | 1000 yr | damping time scale |
| `south_reservoir_volume` | None → W_c L_c H | V_S |

Outputs: `T_south`, `H_N`, `H_S` in the forcing record (as `S_channel_box` is now).

## 4. Step 2: feedback of T_S′ on the overturning

Each coupling acts on the anomaly T_S′ only, so the noise-free equilibrium is unchanged
(T_S′ = 0 there) and each can be switched on separately.

| Coupling | Equation | Physical basis | Where in the code |
|---|---|---|---|
| (a) Antarctic sea ice → brine (recommended) | ΔS_brine = S_excess + γ_g max(−ΔT_global, 0) − γ_ice T_S′, limited to ≥ 0 | warmer Southern Ocean → less sea ice → less brine → lighter AABW (Ferrari et al. 2014 mechanism) | `forcing()`, where `S_aabw` is computed; the salt still comes from the box, so salt stays conserved |
| (b) channel surface buoyancy (recommended, `channel_surface="flux"`) | b*(y) → b*(y) + g α_T,eff T_S′ w(y), w = 1 − y/L_c | warmer Southern Ocean surface → lighter outcrops → isopycnals move → ψ_S and AABW respond (the Buizert & Schmittner mechanism: SO warming strengthens and stabilises the AMOC) | `channel_target()` |
| (c) AABW temperature (optional) | T_AABW = max(T_f, T_AABW,0 + γ_T T_S′) | AABW forms near freezing, so the effect is small; included for completeness | `forcing()`, before `b_channel_south` is computed |

α_T,eff = `thermal_expansion(T_AABW, S_AABW, eos)` at the AABW state, so (b) uses the model's EOS.

New parameters (0 = off): `brine_per_south_degree` (γ_ice, psu/K), `channel_surface_per_south_degree`
(multiplier of T_S′ in b*, dimensionless, 1 = full), `aabw_T_per_south_degree` (γ_T).

Expected sign of the loop: stadial → less northward heat transport → T_S′ rises → less
brine and a lighter channel surface → (a) lighter AABW and (b) moving outcrops. Whether this
shortens stadials (negative feedback) or lengthens them is the experiment.

## 5. Tests (add to `tests/test_nv_model.py`)

1. Defaults off: a 200-yr run is bitwise identical to the current code.
2. Reservoir on with `seesaw_compensate=False`: the ocean state is bitwise identical; only
   `T_south` changes. (With compensation the top basin cell receives −f_s H_N′, which is
   nearly but not exactly neutral under the 30-day restoring.)
3. Noise-free equilibrium with the reservoir on: T_S′ stays at 0 to round-off after the switch.
4. Heat conservation with all T restoring off: Σ_columns A Σ_k T_k Δz + V_S T_S′ changes only
   through the H_S anomaly (which comes from the channel reservoir), checked to round-off.
5. Salt conservation with coupling (a) on: unchanged from the existing salt-box test.
6. Scale check: a prescribed 2 Sv AMOC drop for 300 yr warms T_S′ by about 1–2 K at f_s = 1.

## 6. Experiments, in order

| Run | Settings | Question | Cost (from the reference state, 10 seeds × 50 kyr) |
|---|---|---|---|
| S0 | reservoir on, couplings off, f_s = 0, 0.5, 1; τ_h = 500, 1000, 2000 yr | Does T_S′ show a seesaw? Phase and amplitude against Nordic T; compare with the Stocker–Johnsen convolution and with Antarctic records (AIM events) | post-processing of new runs at τ = 0.1, K = 800 only: 9 configs ≈ 2.5 h |
| S1 | coupling (a) with γ_ice = 0.05, 0.1, 0.2 psu/K | Does the Antarctic sea-ice feedback change stadial and interstadial lengths? | 3 configs ≈ 1 h |
| S2 | coupling (b), multiplier 0.5, 1 | Does a warmer channel surface terminate stadials (Buizert & Schmittner)? | 2 configs ≈ 45 min |
| S3 | best of S1/S2 on the constant-K and Visbeck wind transects | Does the southern feedback change the 3.5× reduction in wind leverage? | 10 configs ≈ 3 h |

Run them with `examples/nv_so_ensemble.py`, extended with a `--set key=value` option (as in
`nv_do_sweep.py`) and saving `T_south`, `H_N`, `H_S` and the 500–1500 m basin temperature.

## 7. Open choices for the user

- f_s and τ_h have no first-principles value in a one-basin model: sweep them (S0) and
  report the seesaw as conditional on them, or fix them by fitting the Stocker–Johnsen
  relation between Greenland and Antarctic ice-core temperatures.
- Where the f_s heat is taken from: the basin top cell (simplest, proposed) or the levels of
  the AMOC's upper branch.
- H^ref at the switch versus a running mean: the switch value is deterministic and keeps the
  noise-free state exact. The noisy mean AMOC differs from it, which biases T_S′ by
  f_s (H_N^ref − mean H_N) τ_h / V_S. τ_h bounds the bias; report it.

## 8. Step 1 results (16 Dec 2026)

Reference state (τ = 0.1, K_gm = 800, ΔT = −6.5 °C), seed 0, 10 kyr, τ_h = 1000 yr,
compensated; files and figure in `figures/seesaw/`.

- The heat the basin gives to the northern columns drops by 0.094 PW in stadials and rises
  by 0.009 PW in interstadials, relative to the noise-free state. It falls for 20–30 yr
  before each restart and recovers within about 10 yr after it, so T_S′ peaks at the abrupt
  warming. dT_S′/dt correlates with −H_N′ at r = 0.99 (by construction).
- Warming per stadial (≥ 50 yr): median 0.44 K at f_s = 0.5 and 0.96 K at f_s = 1; cooling per
  interstadial 0.19 and 0.38 K. Long stadials give ramps of 1–1.5 K. That is the size of
  Antarctic warming events.
- **Reference bias.** With the noise-free (switch) reference, T_S′ settles at +1.1 K
  (f_s = 0, from the H_S anomaly, mean +0.014 PW) and +4.5 K (f_s = 1, mean H_N′ = −0.034 PW).
  The noisy climate spends 40 % of the time in stadials, so its mean transports differ from
  the noise-free ones. Diagnostic use is unaffected (the reservoir is linear, so the offset is
  constant). For step 2 the reference must be the noisy climate's mean: run once with
  `seesaw_compensate=False`, then pass `reference=(mean H_N, mean H_S)` to
  `start_south_heat_reservoir()`. With that, T_S′ has mean −0.3 K, std 0.7 K, 5–95 %
  −1.4 … +1.0 K, and the stadial warming is unchanged (median 0.87 K at f_s = 1).
- The Nordic surface temperature is a poor driver proxy here (corr with dT_S′/dt = +0.12):
  the noise forces it directly. Use H_N, or the AMOC, as the "northern" series.

### Colder climate, ΔT = −7 °C (16 Dec 2026)

Same protocol (own 8000-yr spin-up, 8000 yr noise-free, diagnostic pass for the mean
transports, then f_s = 1 and 0.5 with the mean-climate reference; seed 0, 10 kyr). Script:
`seesaw_dT.py` (scratchpad; to be moved to `examples/`). Figure:
`figures/seesaw/fig_seesaw_dT65_vs_dT70.png`.

| | ΔT = −6.5 | ΔT = −7.0 |
|---|---|---|
| stadial fraction, events / 10 kyr | 0.40, 60 | 0.74, 39 |
| mean stadial / interstadial (yr) | 67 / 99 | 184 / 69 |
| H_N′ in stadials / interstadials (PW, mean-climate reference) | −0.060 / +0.043 | −0.028 / +0.078 |
| T_S′ std, 5–95 % (K, f_s = 1) | 0.72, −1.4 … +1.0 | 0.81, −1.2 … +1.5 |
| warming per stadial ≥ 50 yr, median / max (K, f_s = 1) | +0.87 / +2.9 | +0.46 / +3.5 |
| cooling per interstadial, median (K, f_s = 1) | −0.39 | −0.80 |
| warming against stadial duration: r, slope | 0.99, 0.78 K/century | 0.98, 0.34 K/century |

At −7 the reservoir forms a sawtooth: slow warming through long stadials, fast cooling in the
short interstadials, with the warming proportional to stadial duration (as for Antarctic
Isotope Maxima, EPICA Community Members 2006). The slope depends on the reference: with the
mean-climate reference the stadial is close to the mean state at −7, so its warming rate is
smaller than at −6.5. With the noise-free reference the median warming per stadial is
+0.67 K at −7. The choice of reference therefore sets the warming rate and must be justified
before comparing slopes with ice cores.

## 9. Step 2 implementation and screening (16 Dec 2026)

Feedbacks (all 0 by default; they act on T_S′ only, so a state with T_S′ = 0 is unchanged):
`brine_per_south_degree` (a), `channel_surface_per_south_degree` (b), `aabw_T_per_south_degree`
(c), `wind_per_south_degree` (d) with `wind_factor_bounds` = (0.5, 1.5). The bound is needed:
with a negative wind coefficient the loop "cold south → stronger winds → stronger AMOC → colder
south" runs away (τ reached 9 N/m² without it).

Regression: with the feedbacks off, runs are bitwise identical to the ensemble and to the
step-1 runs. A first version of `channel_target()` changed the operation order and broke this
at the 1e-15 level; the original order is restored and commented.

Screening (seed 0, 10 kyr, f_s = 1, mean-climate reference, τ_h = 1000 yr;
`figures/seesaw/feedback_screen/`):

| Feedback | ΔT = −6.5: stadial fraction, events, stadial / interstadial (yr) | ΔT = −7.0: same |
|---|---|---|
| none | 0.40, 60, 67 / 99 | 0.74, 39, 184 / 69 |
| (a) brine 0.1 psu/K | 0.43, 54, 80 / 105 | 0.74, 38, 190 / 69 |
| (b) surface c = 1 | 0.43, 58, 74 / 98 | 0.74, 39, 184 / 69 |
| (c) AABW T 0.5 K/K | 0.40, 60, 67 / 99 | 0.74, 39, 184 / 69 |
| (d) wind +0.1 /K | 0.44, 53, 83 / 105 | 0.74, 38, 189 / 70 |
| (d) wind −0.1 /K | 0.02, 6, 26 / 1080 (runaway to the bound, AMOC 10 Sv) | 0.04, 12, 35 / 624 |
| (a) + (b) | 0.44, 54, 82 / 103 | 0.74, 38, 190 / 70 |

- At these strengths the feedbacks change the stadial fraction by ≤ 0.04 at −6.5, the size of
  the seed-to-seed spread, and not at all at −7. Their clearest effect is on the reservoir
  itself: they damp T_S′ (std 0.79 → 0.52–0.73 K), i.e. they are negative feedbacks on the
  southern anomaly.
- The AABW transport hardly moves (6.14 → 6.00 Sv with brine): with constant K it is set by
  the channel closure (limitation 3), so the buoyancy pathways change water properties, not
  the abyssal transport. This structurally limits southern control in this model; the
  Visbeck closure, where K responds, should be tested next.
- wind −0.1 /K is the implausible sign (proxies favour stronger/poleward westerlies over the
  ACC when the south is warm, Buizert et al. 2018) and runs to the bound. Once a feedback moves
  the mean climate, the mean-climate reference no longer holds (T_S′ ≈ −26 K there).
- The correlation of T_S′ at interstadial onset with interstadial length rises at −6.5 from
  +0.20 (null) to +0.33–0.39 with (a), (a)+(b) and (d+); unchanged at −7 (+0.35 to +0.42).
  With about 55 events per run its standard error is about 0.13, so this needs the paired
  multi-seed ensemble.

## 10. Corrections after an external audit (16 Dec 2026)

- **The step-1 and screening runs were not a strict null.** They used the default
  `seesaw_compensate=True`, so the seesaw heat was taken from the top basin cell; their D-O
  statistics agree with the uncompensated runs (e.g. 0.74, 39 events, 184/69 yr at −7 °C), but
  the trajectories differ. The null test is now `examples/nv_seesaw.py` (feedback `null`):
  no compensation, no feedback, so the ocean repeats the ensemble run of the same seed bit for
  bit (checked at −6.5 °C). The reservoir is re-referenced to the ensemble-mean transports
  exactly afterwards (`rereference`, checked against a direct run to 1e-12 K). The scratchpad
  scripts of sections 8–9 are replaced by `examples/nv_seesaw.py`.
- **Feedback (a)** now acts on the whole AABW salinity excess (`aabw_salinity_excess` plus the
  brine term), so warming lowers a fixed excess as well; before, only the cooling-dependent brine
  term was reduced.
- **Feedback (b)** now uses the profile 4η(1−η), zero at both channel ends, so the fixed end
  values stay continuous (before, (1−η) put a jump at y = 0 that `np.maximum.accumulate` removed
  for T_S′ < 0), and α_T at the mean of the new-AABW and top-basin T, S (before, at cold AABW,
  where α_T is 3–4 times smaller). The screening of section 9 predates both changes; its (a) and
  (b) rows need rerunning.
- **Recorded H_N, H_S** are now those of the snapshot state (before, of the state before the
  last step); **`start_south_heat_reservoir`** sets T_S′ before evaluating the forcing.
- **Null ensemble result** (`nv_seesaw.py`, 10 seeds × 50 kyr, ensemble-mean reference): warming
  against stadial length 0.55 K/century (r = 0.95) at −6.5 °C and 0.29 K/century (r = 0.93) at
  −7 °C; Spearman(T_S′ at onset, interstadial length) +0.20 [+0.15, +0.25] and +0.19 [+0.16, +0.22],
  positive in all 20 runs. The single-seed values of section 8 (+0.20 at −6.5, +0.39 at −7) were
  one 10-kyr draw each; the −7 °C value was high.
