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

- Near the surface, Ekman wins: psi_S > 0 (upper cell; deep water upwelled in
  the channel returns north as light water).
- At depth, eddies win: psi_S < 0 (AABW flows north into the basin).

**Northern sinking** (NV12; Jansen & Nadeau 2016). Thermal wind between the
basin and the northern column:

    d²psi_N/dz² = -(c_tw / f_N) (b_basin - b_north),    psi_N(0) = psi_N(-H) = 0

A light basin next to a dense northern column drives a positive (NADW)
overturning. Where the northern column is lighter than the basin (at depth), the
flow reverses.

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
  is stable. This conserves buoyancy.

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
`freshwater_flux_north`) accepts a number or a function of time in years. `pycno.nv.forcing` provides `Constant`,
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
8. The channel is not salt-conserving by construction: it is a reservoir with
   prescribed surface properties. Under mixed boundary conditions, total salt
   is only constrained through the AABW salinity.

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
