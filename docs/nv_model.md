# Channel-basin model (`pycno.nv`)

A vertically resolved model of the overturning circulation in the spirit of
Nikurashin & Vallis (2011, 2012, hereafter NV11/NV12) and Jansen & Nadeau (2016).
It replaces the pycnocline depth and the boxes of `pycno.box` with continuous
buoyancy profiles b(z).

```
 Southern Ocean channel          Basin column                 Northern column
 (diagnostic)                    b(z,t), area A_B             b_N(z,t), area A_N

 surface b_s(y):                 top level restored           top level restored
 b_south ... b_north             to b_basin_surface           to b_north_surface
                                                              + buoyancy flux B_N
        psi_S(z)  ------------->             <-------------  psi_N(z)
  Ekman - eddy residual              w = (psi_N - psi_S)/A_B     thermal wind
```

Buoyancy is `b = -g (rho - rho_ref)/rho0` (m/s²). With the linear equation of
state, 1 °C ≈ `g α_T` = 2×10⁻³ m/s². The reference b = 0 is the densest
channel surface water (new AABW).

## 1. Overturning streamfunctions

Both are the **northward transport above depth z** (m³/s), zero at the surface
and the bottom. Positive means a clockwise cell (northward on top).

**Southern Ocean channel** (NV11). The residual flow is Ekman minus eddy transport:

    psi_S(z) = W_c [ tau / (rho0 |f|) - K_gm s(z) ],     s(z) = |z| / (L_c - y_o)

`y_o` is where the isopycnal `b(z)` of the basin outcrops on the linear channel
surface profile `b_s(y)`, which runs from `b_south` (y = 0) to `b_north` (y = L_c).
Isopycnals denser than `b_south` do not outcrop and carry no flow. The slope is
capped by keeping `L_c - y_o >= min_outcrop_distance * L_c`.

The eddy diffusivity is `K_gm` (constant, default) or, with
`eddy_closure="visbeck"`, the Visbeck et al. (1997) form

    K = alpha l² <N |s|>,     N² = ∂b_basin/∂z

with `visbeck_alpha = 0.015`, `visbeck_length = 182.9 km` and the growth rate
averaged over the upper `visbeck_depth = 2000 m` (K uniform in depth). The
length is calibrated so that the default state has K = 800 m²/s with both
closures. `visbeck_depth=None` uses the local growth rate at each depth
instead; this makes K small in the weakly stratified abyss, removes the
eddy-driven AABW cell and lets NADW fill the basin, so it is not recommended.

The channel surface buoyancy b_s(y) is prescribed (linear, default) or, with
`channel_surface="flux"`, prognostic in a surface mixed layer of depth h_m:

    db_s/dt = -psi_res(y)/(W_c h_m) db_s/dy + (b*(y) - b_s)/tau_s

psi_res(y) is the residual transport of the isopycnal outcropping at y and
b*(y) the linear profile. The relaxation term is the surface buoyancy flux
B = h_m (b* - b_s)/tau_s; in steady state psi_res db_s/dy = W_c B (Marshall &
Radko 2003; Nikurashin & Vallis 2011), so the outcrops move and the isopycnal
slopes respond to the circulation. Parameters: `channel_mixed_layer_depth`
(50 m), `channel_restore_time` (120 days), `channel_ny` (40). b_s(0) =
b_channel_south is fixed; tau_s -> 0 recovers the prescribed case. Results store
b_s(y, t) as `b_channel` (with `y_channel`); `model.channel_buoyancy_flux` gives B.

Wind-stress profile and Ekman tapers (forms as in PyMOC's `Psi_SO`):

- `tau_profile(eta)`, eta = y/L_c: meridional shape of the wind stress, normalized
  to a channel mean of 1, so tau(y, t) = tau(t) shape(y/L_c). Each isopycnal feels
  the stress averaged from its outcrop to the northern edge,
  <tau>(b) = (1/(L_c - y_o)) ∫_{y_o}^{L_c} tau dy.
- `ekman_taper_depth` (H_Ek): Psi_Ek × (1 − max(z + H_Ek, 0)²/H_Ek²), zero at the surface.
- `sill_height` (H_sill): Psi_Ek × (1 − max(−H + H_sill − z, 0)²/H_sill²), zero at the
  bottom; below a topographic sill the Ekman transport can be returned
  geostrophically and does not reach the deepest isopycnals.

With identical inputs psi_S matches PyMOC to round-off for uniform tau and the tapers
(tested when PyMOC is installed). With a tau profile the two differ by about 1 %,
because PyMOC averages tau as the plain mean of 100 points (endpoints included).
`examples/nv_so_options.py` runs the options in the T/S reference configuration;
`examples/compare_pymoc.py` compares the full single-basin model with PyMOC.

Northern sea ice and global cooling (after Nadeau, Jansen & Gregorio 2025):

- `global_temperature_anomaly` (forcing, degC) is added to both `T_basin_surface`
  and `T_north_surface`.
- `north_sea_ice=True` weakens the T restoring of the top northern cell by
  exp(−c max(T_f − T, 0)⁴), with T_f = 3.5 °C and c = 0.006 K⁻⁴ (their
  V_ice = mu (T − T_f)⁴ and exp(−V_ice/V0)).

`examples/simple_do_model.py` is a Python port of their simple D-O model
(github.com/lpnadeau/Simple-DO-Model) and reproduces their Fig. 7.
`examples/nv_do_sweep.py` runs a global-cooling sweep of pycno.nv with sea ice. With
the linear equation of state no D-O window appears: cooling strengthens the thermal
drive of the AMOC and the northern surface stays above T_f. A temperature-dependent
thermal expansion (small at low T, as in the nonlinear EOS of the simple model) is
the most likely missing ingredient (Winton 1997).

**Nonlinear equation of state** (`equation_of_state="roquet"`): the simplified EOS
of Roquet et al. (2015) without thermobaricity (NEMO S-EOS coefficients),

    rho' = −a0 (1 + λ1 Ta/2) Ta + b0 (1 − λ2 Sa/2) Sa − ν Ta Sa,   Ta = T − 10, Sa = S − 35
    b = −g (rho'(T,S) − rho'(0,35)) / rho0

with a0 = 0.1655 kg m⁻³ K⁻¹, b0 = 0.76554 kg m⁻³ psu⁻¹, λ1 = 0.05952 K⁻¹,
λ2 = 7.4914e-4 psu⁻¹, ν = 2.4341e-3 kg m⁻³ K⁻¹ psu⁻¹, rho0 = 1026 kg m⁻³. The thermal
expansion is 6.5e-5 K⁻¹ at 0 °C, 9.9e-5 at 3.5 °C and 2.4e-4 at 18 °C (linear EOS:
2e-4 everywhere), so in cold water salinity dominates the buoyancy.
`eos_reference_depth` (m, default 0) evaluates the EOS, including the thermobaric
terms −a0 μ1 z Ta and −b0 μ2 z Sa (μ1 = 1.497e-4 m⁻¹, μ2 = 1.109e-5 m⁻¹), at a fixed
reference depth; 2000 m gives a σ₂-like potential buoyancy (α_T = 1.14e-4 K⁻¹ at 0 °C).

Cooling sweep results (`examples/nv_do_sweep.py`, sea ice on, 10 kyr with noise):

| EOS | exchange | behaviour |
|---|---|---|
| linear | none | no transitions down to ΔT = −4 °C; cooling strengthens the AMOC |
| roquet | none | strong variability to −2 °C; one-way collapse into an ice-covered off state for ΔT ≤ −2.25 °C (no recovery; fresh northern cap) |
| roquet | 5 Sv, d = 300 m | collapse–recovery (D-O-like) events, more frequent with cooling: 0, 1, 1, 4, 6 events at ΔT = −2.25, −2.5, −2.75, −3, −3.5 °C; stadials 100–250 years |

Both the nonlinear EOS (for the collapse) and a mechanism that erodes the fresh
northern cap in the off state (here the basin–north exchange, for the recovery) are
needed. Without the exchange the collapsed state also drifts in salinity
(about −1.2 psu in 10 kyr), because the open channel does not conserve salt.

- Near the surface, Ekman wins: psi_S > 0 (upper cell; deep water upwelled in
  the channel returns north as light water).
- At depth, eddies win: psi_S < 0 (AABW flows north into the basin).

**Northern sinking** (NV12; Jansen & Nadeau 2016). Thermal wind between the
basin and the northern column:

    d²psi_N/dz² = -(c_tw / f_N) (b_basin - b_north),    psi_N(0) = psi_N(-H) = 0

A light basin next to a dense northern column drives a positive (NADW)
overturning. Where the northern column is lighter than the basin (at depth), the
flow reverses.

**Subpolar sinking column (two-column north, `subpolar_column=True`).** Proxies show
a weakened, shallower but active AMOC in ordinary Greenland stadials and a near
collapse mainly in Heinrich stadials. With one northern column the AMOC falls to
~1 Sv once that column is capped. Following Rahmstorf's (2002) three modes (warm:
Nordic Seas convection; cold: convection south of the ice edge; off), a second,
ice-free sinking column ("subpolar") sits next to the northern (Nordic) column:

    psi_N = psi_north + psi_subpolar,
    psi_north'' = −(c/f_N)(b_basin − b_north),
    psi_subpolar'' = −(c_sp/f_sp)(b_basin − b_subpolar)

Each column exchanges with the basin through its own cell; the basin sees their sum.
The subpolar column has its own surface restoring (`T_subpolar_surface` = 6 °C plus
the global anomaly, `S_subpolar_surface` = 35.0), diffusivity, optional sea ice,
salt flux and hosing (`freshwater_flux_subpolar`, compensated like the northern
hosing), and optional two-way exchanges with the basin (`subpolar_exchange`) and
with the northern column (`nordic_exchange`). Results carry `psi_subpolar`,
`T/S/b_subpolar`, `amoc_subpolar` and `amoc_north`; `psi_N` and `amoc` are the totals.
In the D-O configuration (Roquet EOS, AABW −1.8 °C, brine 0.2 psu/°C) the restored
spin-up gives a subpolar cell of 4.3–5.1 Sv reaching ~1350 m, shallower than the
northern cell, for ΔT = 0 to −5 °C (total AMOC 13.5 Sv at ΔT = 0).
Under mixed boundary conditions the subpolar column needs its own basin exchange
(`subpolar_exchange=5e6`, `subpolar_exchange_depth=300`): without it, it caps and stays
off, as the northern column did. With brine the spin-up must be ~8000 years (salty AABW
fills the abyss slowly; after 3000 years the diagnosed fluxes still carry a global drift
of 0.011–0.017 psu/kyr). With both, a 10-kyr noise sweep (`examples/nv_do_sweep.py
... --subpolar --set subpolar_exchange=5e6 --set subpolar_exchange_depth=300 --spinup
8000`, statistics with `examples/nv_do_twocol_stats.py`) gives stadial AMOC 4–5 Sv
(subpolar cell) and interstadial restarts to 8–11 Sv; stadial fraction 0.02, 0.04, 0.20,
0.86, 0.98 at ΔT = −4, −4.5, −5, −5.5, −6 °C (at −5 °C: stadials ~150, interstadials
~580 years).

**Heinrich-type collapse needs both northern columns hosed** (`examples/nv_heinrich_step1.py`,
16 Dec 2026; ΔT = −6.5 °C, reference τ and K, no noise, compensated 500-yr pulses; output in
`figures/heinrich_step1`). Hosing only the subpolar column (0.05–0.3 Sv) shuts the subpolar
cell but strengthens the Nordic cell (3.4 → 5.3 Sv), so the AMOC falls only to about 4 Sv;
afterwards the north stays in a rearranged state (subpolar 0.5, Nordic 5.3 Sv) for at least
2400 yr. Hosing only the Nordic column does the reverse (subpolar 3.7 → 5.8 Sv, Nordic stays
off). Split hosing (0.05 + 0.05 Sv or more) collapses the AMOC to 0.1–0.2 Sv, warms the basin
at 500–1500 m by about 2.7 K, and is followed by a full recovery with an overshoot (AMOC about
15 Sv at the restart) within about 500 yr. All tested amplitudes give the same outcome, so the
threshold lies below 0.05 Sv per column. Subpolar sea ice makes no qualitative difference; the
AABW cell changes by less than 0.03 Sv.

**Heinrich collapse threshold along the wind transect** (`examples/nv_heinrich_threshold.py`,
16 Dec 2026; starting from the ensemble's noise-free states at ΔT = −6.5 °C, equal compensated
freshwater F into the subpolar and Nordic columns for 500 yr, no noise; output in
`figures/heinrich_stage1`). The flux per column needed for a full collapse (AMOC < 1 Sv) rises
with the wind stress, as Buizert & Schmittner (2015) proposed, but less with the Visbeck closure:

| τ (N/m²) | 0.05 | 0.075 | 0.10 | 0.125 | 0.15 |
|---|---|---|---|---|---|
| constant K_gm = 800: F_crit (Sv per column) | 0.0131–0.0138 | 0.0225–0.0238 | 0.0262–0.0275 | 0.0312–0.0325 | 0.0400–0.0413 |
| Visbeck: F_crit (Sv per column) | 0.0169–0.0175 | 0.0200–0.0213 | 0.0225–0.0238 | 0.0250–0.0262 | 0.0312–0.0325 |

Over the threefold wind range the threshold rises 3.0-fold with constant K and 1.9-fold with
Visbeck. At τ = 0.1 both runs start from the same state, yet the Visbeck threshold is lower, because
K rises as the pycnocline shoals during the collapse. Every full collapse recovers after the pulse
(no stable off state for 500-yr pulses), with an overshoot of 5–13 Sv and a recovery within
190–320 yr (faster with Visbeck); the basin warms by 2.2–3.6 K at 500–1500 m. Just below the
threshold one cell can shut down and leave the north in the rearranged state.

**EOS reference and the oscillations.** With `eos_reference_depth` = 1000 or 2000 m
no D-O events occur down to ΔT = −5 °C (larger thermal expansion of cold surface water).
The D-O configuration therefore uses the surface reference and keeps AABW dense with
brine (`aabw_brine_per_degree=0.2`).

## 2. Column equations

For each column, with area A and cell thickness Δz:

    A Δz db_k/dt = (vertical upwind advection) + Σ_lateral [u⁺ b_in − u⁻ b_k]
                   + A Δz ∂z(κ ∂z b) + surface restoring / flux

- Basin: upward transport `W = psi_N − psi_S`. Lateral inflow from the channel
  is `u_S = psi_S(z_bot) − psi_S(z_top)` per cell, and from the north
  `u_N = −[psi_N(z_bot) − psi_N(z_top)]`.
- Northern column: `W = −psi_N` (sinking), lateral inflow
  `psi_N(z_bot) − psi_N(z_top)` of basin water.
- Inflow carries the upstream buoyancy (upwind):
  - from the north: `b_N(z)`;
  - from the channel: the basin's own `b(z)`, since water moves along isopycnals
    (limited to `[b_south, b_north]`);
  - at the AABW entry level (where psi_S drops to zero at depth): `b_south`.
- Diffusivity: `κ(z) = κ_column + κ_bottom exp(−(z+H)/h_bottom)`, with separate
  `kappa_basin` and `kappa_north` (both 3e-5 m²/s by default). The channel is
  diagnostic and has no diffusivity.
- The top cell of each column is relaxed to its surface buoyancy with timescale
  `tau_restore_*`. The northern column can also get a surface buoyancy flux `B_N`.
- After each step, convective adjustment mixes unstable regions until the column
  is stable. This conserves buoyancy. In T/S mode T and S are mixed over the
  unstable blocks; with the nonlinear (Roquet) EOS the mixed water can be denser
  than the mean buoyancy (cabbeling), so the adjustment is repeated with the
  buoyancy recomputed from the mixed T and S until the column is stable
  (`convective_adjustment_ts`).

Time stepping: explicit upwind advection, then implicit (backward Euler)
diffusion and restoring, then convective adjustment. Δt = 30 days. A warning
is given if the advective CFL number exceeds 1.

Conservation: without channel exchange and surface forcing, the total
`A_B Σ b_B + A_N Σ b_N` is conserved to round-off (tested).

## 3. Default parameters and steady state

| Parameter | Default | |
|---|---|---|
| `H`, `nz` | 4000 m, 80 | |
| `basin_area` | 1e14 m² | 10⁴ km × 10⁴ km |
| `kappa_basin`, `kappa_north` | 3e-5 m²/s each | diffusivity of the basin and northern columns |
| `channel_length`, `channel_width` | 2000 km, 10⁴ km | |
| `tau`, `K_gm`, `f_channel` | 0.1 N/m², 800 m²/s, 1e-4 s⁻¹ | |
| `b_basin_surface` | 0.03 m/s² (≈ 15 °C above AABW) | |
| `b_north_surface` | 0.002 m/s² (≈ 1 °C above AABW) | |
| `b_channel_south` | 0 | |
| `north_area`, `f_north` | 1e13 m², 1.2e-4 s⁻¹ | |

After ~1000 years the model reaches a steady state with:

- AMOC ≈ 15 Sv, maximum at ~600 m, NADW cell reaching ~2600 m
- Southern Ocean upper cell ≈ 7 Sv
- AABW cell ≈ 6 Sv, filling the abyss

A 3000-year run takes about 15 s.

## 4. Temperature and salinity (`tracers="ts"`)

With `NVParameters(tracers="ts")` both columns carry T and S, and buoyancy follows
from a linear equation of state:

    b = g [ α_T T − β_S (S − S_ref) ],    α_T = 2e-4 /°C, β_S = 7.6e-4 /psu, S_ref = 35

- T and S use the same advection, diffusion and convection. Convective
  adjustment finds the unstable regions from b and mixes T and S together.
- Surface T is restored to `T_basin_surface` / `T_north_surface` with timescale
  `tau_restore_basin/north`.
- Surface S is restored to `S_*_surface` with `tau_restore_S_*`, plus fixed
  salt fluxes `salt_flux_basin/north` (psu m/s) and the hosing
  `freshwater_flux_north` (m³/s, applied as `−S_ref F / north_area`).
- New AABW enters with `T_channel_south`, `S_channel_south`. The channel's
  northern surface buoyancy defaults to the current top basin buoyancy.

**Mixed boundary conditions.** Spin up with S restored, then call
`model.switch_to_mixed_boundary_conditions()`. This replaces the S restoring by
the salt flux it was supplying at that moment (diagnosed before convective
adjustment), so the steady state is unchanged (drift < 0.02 Sv per 1000
years). Under this condition a freshwater anomaly is no longer damped, so the
salt-advection feedback works: a weaker AMOC brings less salt north, which
weakens the AMOC further. The model then has multiple equilibria, i.e.
AMOC "on" and "off" states.

```python
from pycno.nv import ChannelBasinModel, NVParameters
from pycno.nv.forcing import Pulses

m = ChannelBasinModel(NVParameters(tracers="ts"))
m.run(3000)                                   # spin-up, T and S restored
m.switch_to_mixed_boundary_conditions()
m.p = m.p.copy(freshwater_flux_north=Pulses([(3100, 3600)], 0.1e6))
res = m.run(3000)                             # res.T_basin, res.S_north, ...
```

**Compensated hosing (default).** With `compensate_hosing=True`, the salt
removed by `freshwater_flux_north` is added back over the basin surface. The
hosing then only redistributes salt. Without compensation, under mixed
boundary conditions every pulse permanently lowers the mean salinity: a
0.3 Sv, 500-year pulse lowers the basin mean by ~0.7 psu. A slow hysteresis
ramp or a non-zero mean noise forcing then drifts by several psu, which makes
the results meaningless.

**Channel salt box** (`channel_salt_box=True`). By default the channel is an
infinite salt reservoir: new AABW always enters with `S_channel_south`, and
channel water entering the basin along an isopycnal takes the salinity of the
receiving level, whatever salt left the basin at depth. Under mixed boundary
conditions basin + north salt therefore drifts (≈0.05 psu per 200 years after a
300-year spin-up; ≈ −1 psu per 10 kyr in a collapsed state). The box closes the
budget:

    V_c dS_c/dt = −Σ_k u_S,k S_in,k + F_c + V_c (S*_c − S_c)/τ_c,
    S_AABW = S_c + ΔS_brine

where Σ_k u_S,k S_in,k is the salt carried from the channel into the basin, using
the same upwind form as the basin advection (outflow with the basin salinity,
inflow with the along-isopycnal value or new AABW). V_c defaults to
`channel_width × channel_length × H` (8e16 m³; the basin holds 4e17 m³). During
the spin-up S_c is restored to `S_channel_south` (`tau_restore_S_channel`, 30 d).
`switch_to_mixed_boundary_conditions()` replaces that restoring by the fixed flux
F_c = `salt_flux_channel` it supplies, as for the two columns. Basin + north +
box salt then changes only through the fixed surface fluxes (exact to round-off,
tested). New AABW salinity follows the box: S_AABW = S_c + `aabw_salinity_excess`
(forcing, psu). A positive excess stands for Antarctic brine rejection: it makes
AABW denser, and the extra salt leaves the box with the AABW. `model.total_salt`
gives the salt content, and the results contain `S_channel_box` and `S_aabw`.

**AABW density and box equilibration.** With the surface-referenced Roquet EOS,
AABW at 0 °C / 34.7 psu is *lighter* than the northern deep water (~3 °C,
35.05 psu), so the D-O runs had no abyssal cell; at −1.8 °C it is denser by only
0.07 kg/m³. The free box then has a salt–AABW feedback (a southern analogue of the
Stommel feedback): the abyssal cell takes salty deep water (CDW) from the basin into
the box and returns fresher AABW, so it is a net salt source for the box
(ψ_AABW (S_CDW − S_AABW) > 0); a weaker abyssal cell supplies less salt, the box
freshens, AABW becomes lighter. Upper-cell water enters and leaves the basin with
basin salinities, so S_c enters the box budget only through the AABW: with the
abyssal cell off, nothing restores S_c and it drifts. In cold climates (ΔT = −2.5, −3 °C), where sea ice
keeps the northern deep water warm (1.3–2.6 °C), the abyssal cell then shuts down
within ~1 kyr of the switch to mixed boundary conditions and the box freshens by
~0.6 psu (`examples/nv_saltbox_equilibration.py`, no noise, 20 kyr).

With `eos_reference_depth=2000` (σ₂-like potential buoyancy, thermobaric terms of
Roquet et al. 2015 at 2000 m) AABW at −1.8 °C is denser than NADW by 0.32 kg/m³
(JMD95: 0.30). The abyssal cell then stays at 6.1 Sv for ΔT = 0, −2.5 and −3 °C,
and the free box is in equilibrium (≤ 0.024 psu change in 20 kyr, ≤ 0.001 psu/kyr).

**Brine rejection** (`aabw_brine_per_degree`, psu/°C): the AABW salinity excess
grows with cooling, ΔS_brine = `aabw_salinity_excess` + γ max(−ΔT, 0), standing for
more Antarctic sea-ice formation in a colder climate. The salt comes from the box,
so salt stays conserved. With γ = 0.1 psu/°C and the 2000 m reference the box stays
near equilibrium (+0.07 psu in 20 kyr) and the AMOC weakens by ~0.7 Sv at −3 °C; the
abyssal cell transport does not change (6.1 Sv), because in this model it is set by
the channel (K_gm H/L_c − τ/ρ0 f, limitation 3): brine changes the AABW density and
the stratification, not the abyssal transport.

**Weak box restoring** (`tau_relax_S_channel`, s; default `inf`): under mixed
boundary conditions the box is relaxed towards its salinity at the switch on this
time scale; the salt is taken from or returned to the basin surface, so salt stays
conserved. It stands for unresolved Southern Ocean salt exchange. In the
two-column D-O runs the free box drifts (+0.5 psu in 20 kyr, basin −0.08 psu) and
the D-O window moves with it; τ = 1000 yr keeps the drift ≤ 0.11 psu and moves the
window ~0.5 °C colder (stadial fraction 0.05, 0.13, 0.35, 0.77, 0.93, 0.97 at
ΔT = −5 … −6.25 °C, 3 seeds × 20 kyr).

**Upper-cell return with the box salinity** (`channel_box_upper_return`, default
on): channel water entering the basin carries S_c instead of the basin salinity
at that level (upwelled deep water returns north as fresher intermediate/mode
water). S_c then enters the box budget through the upper cell too, which gives
the box a restoring feedback with time scale ~V_c/ψ_upper (a 0.3 psu perturbation
decays to 0.05 psu in 500 yr even with the AABW entering only at mid depth).
Salinity only: T still follows the basin isopycnals.
In noisy two-column D-O runs (seed 0, 20 kyr) it removes the box drift entirely
(|ΔS_box| < 0.005 psu, basin 0.001 psu, without `tau_relax_S_channel`), whereas
the free box drifts by +0.5 psu and the 1000-yr restoring still allows +0.1 psu.
It also makes the Nordic cell more robust: at ΔT = −5.5 … −6 °C it stays near
4 Sv with short dips instead of long collapses, so the D-O window moves to
colder ΔT. The noise-free means hardly change (Nordic cell +0.05 Sv). It is the
default; `tau_relax_S_channel` is kept but off.

**Baseline D-O window with the upper-cell return** (two-column north, 8000-yr
spin-up, 3 seeds × 20 kyr, `examples/nv_do_twocol_stats.py`: stadial = smoothed
Nordic convection depth ≤ 100 m, interstadial ≥ 300 m):

| ΔT (°C) | stadial fraction | events / 20 kyr | stadial (yr) | interstadial (yr) | AMOC st / is (Sv) | Nordic st / is (Sv) |
|---|---|---|---|---|---|---|
| −6.00 | 0.07 | 56 | 23 | 330 | 6.2 / 7.7 | 2.1 / 3.9 |
| −6.25 | 0.17 | 99 | 33 | 166 | 6.0 / 7.5 | 1.7 / 3.7 |
| −6.50 | 0.44 | 109 | 79 | 102 | 5.7 / 7.5 | 1.1 / 3.4 |
| −6.75 | 0.63 | 100 | 124 | 75 | 5.6 / 7.5 | 0.9 / 3.3 |
| −7.00 | 0.74 | 75 | 196 | 68 | 5.4 / 7.4 | 0.8 / 3.1 |
| −7.25 | 0.80 | 70 | 228 | 57 | 5.2 / 7.2 | 0.7 / 2.9 |

The seeds agree to within ±0.03 in stadial fraction; box and basin salinity change
by ≤ 0.01 psu in 20 kyr. Compared with the restored-box runs the window lies ~1 °C
colder: with the box salinity in the return flow the upper basin keeps its
salinity, whereas before the noise-driven cycles moved salt from the upper to the
deep basin (upper −0.1 to −0.2 psu, Nordic surface −0.4 to −0.8 psu) and favoured
stadials.

**Ocean freezing point** (`ocean_freezing_point`, −1.8 °C): the ocean temperature
of every column is floored at the freezing point after each step. The restoring
targets are not floored, since they act as an effective atmospheric temperature
(2 °C + ΔT + noise ≈ −3.5 °C at ΔT = −5.5 °C); flooring the target removes most
of the noise and with it the D-O variability. In the D-O runs the ocean never
gets colder than about −1.55 °C, so the floor is inactive there.

**Southern Ocean experiments need fixed hydrology.** `switch_to_mixed_boundary_conditions`
freezes the salt fluxes diagnosed from the restored state, so runs with their own
spin-ups also have their own hydrology (a stronger restored AMOC gives a larger
northern freshwater input). In the τ × K_gm map at ΔT = −6.5 °C
(`examples/nv_so_regime_map.py`) this produced an apparent two-sided control:
stadial lock-in both at strong wind/weak eddies and at weak wind/strong eddies.
With the baseline salt fluxes kept fixed (`examples/nv_so_fixed_hydrology.py`:
copy the spun-up baseline, change only τ or K_gm, 8000 yr without noise, then
20 kyr with noise) the response is monotonic: stronger wind or weaker eddies give
more interstadial time and longer interstadials (seed 0, 20 kyr):

| τ (N/m²) | K_gm (m²/s) | stadial fraction, own fluxes | stadial fraction, fixed fluxes | interstadial (yr), fixed |
|---|---|---|---|---|
| 0.050 | 800 | 0.83 | 0.91 | 48 |
| 0.075 | 800 | 0.46 | 0.83 | 58 |
| 0.100 | 800 | 0.46 | 0.41 | 103 |
| 0.125 | 800 | 0.06 | 0.04 | 464 |
| 0.150 | 800 | 0.56 | 0.01 | 1510 |
| 0.100 | 400 | 0.93 | 0.01 | 1357 |
| 0.100 | 568 | 0.62 | 0.04 | 482 |
| 0.100 | 1128 | 0.41 | 0.80 | 56 |
| 0.100 | 1600 | 0.50 | 0.89 | 45 |
| 0.150 | 400 | 0.99 | 0.01 | 2180 |

The flux differences behind the artefact are only 0.01–0.03 Sv of freshwater per
northern column. Seeds 1 and 2 at four map points agree with seed 0 to ±0.04.

These are single realisations (seed 0, 20 kyr), with durations counted one year short by the
original analysis. **Ensemble (16 Dec 2026):** `examples/nv_so_ensemble.py` repeats the full map and
the Visbeck transect with 10 noise realisations × 50 kyr per point (`docs/ensemble_plan.md`;
statistics pooled over realisations, 95 % intervals over realisations). It confirms every result
here: wind transect stadial fraction 0.90 → 0.01, interstadials 52 → 1770 yr; reference point
0.46 [0.45–0.47] (Visbeck 0.52 [0.51–0.52]); interstadial lengthening over the threefold wind
range 33.9× [31.3–37.1] with constant K and 10.0× [9.5–10.4] with Visbeck, a reduction by 3.4
[3.1–3.7]. In 4 of 300 runs (τ = 0.05, K_gm = 1128 and 1600) the subpolar cell collapses for good
(the rearranged northern state of the Heinrich step-1 experiments); the analysis uses only the
years before the collapse. The single-seed reference value 0.41 differs from 0.46 because the
8000-yr re-equilibration shifts the slice of the noise series (indexed by absolute time). Paper
figures and captions: `examples/nv_paper_figures.py`, `docs/paper_figures.md`.

The full 5 × 5 fixed-hydrology map (`nv_so_fixed_hydrology.py --full`, plotted by
`examples/nv_so_fixed_hydrology_map.py`) is monotonic everywhere: the stadial fraction
rises with K_gm in every row and falls with τ in every column (0.01 in the strong-wind/
weak-eddy half with interstadials of 500–2200 yr; 0.8–0.96 in the weak-wind/strong-eddy
half with stadials of 300–900 yr). Frequent switching occurs only on a narrow diagonal
band through the reference. The stadial fraction nearly collapses onto the noise-free
Nordic cell strength (stadial below ~3 Sv, interstadial above ~4 Sv); weak-wind,
weak-eddy points are more stadial than that curve suggests. All 25 noise-free states
are steady; the box salinity settles within −0.42 … +0.59 psu of the baseline.

The same wind transect with the Visbeck closure (`examples/nv_so_visbeck.py`) uses
`visbeck_length` rescaled on the baseline spin-up to l_cal = 162.7 km (the default
182.9 km gives K = 1011 m²/s on the cold D-O baseline), so that K = 800 m²/s at τ = 0.1.
The equilibrated K rises with τ (512, 651, 800, 916, 977 m²/s for τ = 0.05 … 0.15), and
the stadial fraction falls from 0.86 to 0.03 (constant K: 0.91 to 0.01). The interstadials
lengthen from 64 to 633 yr (constant K: 48 to 1510 yr), and the AABW cell stays at 5–7 Sv.
The compensation is partial, and K differs by only ~2% between stadials and interstadials.

**Southern heat reservoir (thermal bipolar seesaw)** (`southern_heat_reservoir=True`, T/S
mode): a heat-anomaly reservoir T_S′ of volume V_S (default W_c L_c H) with
V_S dT_S′/dt = f_s (H_N_ref − H_N) + (H_S − H_S_ref) − V_S T_S′/τ_h, where H_N is the heat the
basin gives to the northern sinking columns and H_S the heat it gives to the channel.
`seesaw_fraction` f_s (0.5), `tau_south_heat` τ_h (1000 yr), `seesaw_compensate` (True: the
seesaw heat comes from the top basin cell, so heat is conserved). The references are set by
`start_south_heat_reservoir()` (called by `switch_to_mixed_boundary_conditions`), or passed
as `reference=(H_N, H_S)`, e.g. the means of a noisy run. T_S′ acts on the ocean only through
the compensation and through four optional feedbacks (all off by default): less AABW brine
(`brine_per_south_degree`), a lighter channel surface (`channel_surface_per_south_degree`, profile
4η(1−η), zero at both channel ends), warmer new AABW (`aabw_T_per_south_degree`) and stronger
winds (`wind_per_south_degree`, factor bounded by `wind_factor_bounds`). The null test and the
feedback runs: `examples/nv_seesaw.py`.
Results carry `T_south`, `H_N`, `H_S`. Design and first results:
`docs/channel_heat_box_design.md`.

**Basin–north exchange.** `north_exchange` (m³/s) is a two-way exchange
between each northern level and the same basin level, with no net overturning;
it stands for gyre/eddy exchange. `north_exchange_depth` concentrates it near
the surface with a profile ∝ exp(z/d); `None` spreads it uniformly. Without
it, the collapsed ("off") state develops an extreme fresh cap in the top
northern cell (~25–28 psu), and the off state stays stable even at zero
hosing. A surface-intensified exchange (e.g. 5 Sv, d = 300 m) flushes the cap,
and the AMOC recovers by itself once the hosing stops.

See `examples/nv_hosing_experiments.py` (simulations) and
`examples/nv_hosing_plots.py` (figures).

## 5. Forcing

Every *forcing* parameter (`b_basin_surface`, `b_north_surface`,
`north_buoyancy_flux`, `tau`, `b_channel_south`, `b_channel_north`, and in T/S
mode `T_*_surface`, `S_*_surface`, `T/S_channel_south`, `salt_flux_*`,
`freshwater_flux_north`, `global_temperature_anomaly`, `aabw_salinity_excess`) accepts a number or a function of time in years. `pycno.nv.forcing` provides `Constant`,
`Sinusoid`, `Pulses`, `Ramp` and `RedNoise`, which can be added and scaled.
`freshwater_to_buoyancy_flux(F, area)` converts m³/s to m²/s³.

## 6. Known limitations

1. **Use T/S mode for freshwater forcing.** In buoyancy mode the top northern
   cell is restored to a fixed buoyancy, so a surface flux mostly goes into the
   restoring term: anomaly ≈ `B τ_restore / Δz`. A 0.1 Sv freshwater pulse
   changes the AMOC by only ~0.3 Sv. Use `tracers="ts"` with mixed boundary
   conditions instead (§4).
2. The channel has no memory: psi_S responds instantly to the basin
   stratification. NV assume this too, but the real Southern Ocean adjusts over
   decades to centuries.
3. The AABW strength is set mostly by `K_gm H / L_c − τ / (ρ0 f)`, because the
   bottom isopycnal outcrops near y = 0.
4. Northern sinking uses the basin–north buoyancy difference for the zonal
   (east–west) difference in thermal wind; `c_thermal_wind` absorbs the
   uncertainty.
5. There is a single basin: no Indo-Pacific, and no separate Atlantic and
   Pacific overturning.
6. Results depend somewhat on resolution: the default AMOC is 15.3 Sv with
   nz = 80 and 16.6 Sv with nz = 40.
7. In T/S mode, the channel's northern surface buoyancy follows the top basin
   cell. In the collapsed state the basin surface freshens, which distorts the
   outcrop mapping and puts a kink in psi_S in the top ~200 m. Fixing
   `b_channel_north` (or tying it to the restoring T, S) is an alternative.
8. By default the channel is not salt-conserving: it is a reservoir with
   prescribed surface properties. Under mixed boundary conditions, total salt
   is only constrained through the AABW salinity. Use `channel_salt_box=True`
   (§4) for long runs under mixed boundary conditions.

## References

- Nikurashin, M., & Vallis, G. (2011). A theory of deep stratification and
  overturning circulation in the ocean. *J. Phys. Oceanogr.*, 41, 485–502.
- Nikurashin, M., & Vallis, G. (2012). A theory of the interhemispheric
  meridional overturning circulation and associated stratification.
  *J. Phys. Oceanogr.*, 42, 1652–1667.
- Jansen, M. F., & Nadeau, L.-P. (2016). The effect of Southern Ocean surface
  buoyancy loss on the deep-ocean circulation and stratification.
  *J. Phys. Oceanogr.*, 46, 3455–3470.
- Gnanadesikan, A. (1999). A simple predictive model for the structure of the
  oceanic pycnocline. *Science*, 283, 2077–2079.
