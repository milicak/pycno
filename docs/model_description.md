# Model description

`pycno` is a conceptual model of the Atlantic meridional overturning circulation
(AMOC). It predicts the pycnocline depth and the salinity and temperature of a few
well-mixed boxes. It follows the Gnanadesikan (1999) pycnocline model in the form
used by Ehlert & Levermann (2014, hereafter EL14).

## 1. Geometry

```
        South (S)            Tropics / low latitudes            North (N)
     +-------------+----------------------------------------+-------------+
     |             |   U   (upper box, thickness H_pyc)      |             |
     |             |  ----------------------------------    |             |
     |   S box     |                                        |   N box     |
     |  (full      |   D   (deep box, thickness H_deep)      |  (full      |
     |   depth)    |                                        |   depth)    |
     |             |  - - - - - - - - - - - - - - - - - -   |             |
     |             |   abyssal layer H_aabw (aabw=True;      |             |
     |             |   same T, S as the S box)              |             |
     +-------------+----------------------------------------+-------------+
        L_S                      L_U                              L_N
```

All boxes have zonal width `B` (`width`). The tropical column has area
`A_U = L_U B` and depth `H_topo = H_pyc + H_deep (+ H_aabw)`.

## 2. Transports

| Python        | MATLAB    | Direction            | Closure |
|---------------|-----------|----------------------|---------|
| `phi_N`       | `phi_N`   | U → N → D            | `C_N g Δρ_N H² / (ρ0 β L_yN)` |
| `phi_up`      | `phi_Up`  | D → U                | `A_U κ_v / H` |
| `phi_ek`      | `phi_Ek`  | S → U                | `B τ / (ρ0 f0)` |
| `phi_gm`      | `phi_GM1` | U → S                | `c_eddy B (g Δρ_S/ρ0) H² / (f0 L_S)` |
| `phi_gm_deep` | `phi_GM2` | D → S (AABW only)    | `c_eddy B (g Δρ_SD/ρ0) H_deep² / (f0 L_S)` |
| `phi_itu`     | `phi_ITU` | S/AABW → D (AABW only) | `A_U κ_abyss / H_deep` |

Here `Δρ_N = ρ_N − ρ_U`, `Δρ_S = ρ_S − ρ_U` and `Δρ_SD = ρ_S − ρ_D`, from a
linear equation of state `ρ = ρ0 (1 − α_T (T − T0) + β_S (S − S0))`.

Options for the diapycnal diffusivity `κ_v` (`Parameters.diffusivity`):

* `'constant diff'`: `κ_v = κ_const`
* `'constant energy'`: `κ_v = ε / (g Δρ_N)` (fixed mixing energy, EL14)
* `'N2 dependent'`: `κ_v = a0 N0 / N`, with `N² = g Δρ_N / (ρ0 H)`

The abyssal diffusivity is always `κ_abyss = ε / (g Δρ_SD)`.

## 3. Equations

Pycnocline depth (volume budget of the upper box):

    A_U dH_pyc/dt = phi_up + phi_ek − phi_gm − phi_N

Deep-layer thickness (AABW only; otherwise `H_deep = H_topo − H_pyc`):

    A_U dH_deep/dt = phi_N − phi_up − phi_gm_deep + phi_itu

Salt content of each box (4-box version):

    d(V_U S_U)/dt = phi_up S_D + phi_ek S_S − (phi_N + phi_gm) S_U + S0 (F_N + F_S)
    d(V_N S_N)/dt = phi_N (S_U − S_N) − S0 (F_N + F_hosing)
    d(V_S S_S)/dt = phi_ek (S_D − S_S) + phi_gm (S_U − S_S) − S0 F_S
    d(V_D S_D)/dt = phi_N S_N + phi_gm S_S − (phi_up + phi_ek) S_D

With AABW, the Ekman flow is fed by the S box, and the S box sends water to D
through abyssal upwelling:

    d(V_S S_S)/dt = phi_gm S_U + phi_gm_deep S_D − (phi_ek + phi_itu) S_S − S0 F_S
    d(V_D S_D)/dt = phi_N S_N + phi_itu S_S − (phi_up + phi_gm_deep) S_D

Temperature follows the same advection, with the freshwater fluxes replaced by
restoring of the surface boxes: `+ γ_i V_i (T_i^relax − T_i)` for i = U, N, S.

Time stepping is forward Euler with Δt = 15 days and a 360-day model year.

## 4. MATLAB → Python name map

| MATLAB | Python (`Parameters` / `Results`) |
|---|---|
| `tempevl`, `AADW`, `diffusivity` | `evolve_temperature`, `aabw`, `diffusivity` |
| `Htopo`, `Bwidth`, `LN`, `LU`, `LS`, `LyN` | `H_topo`, `width`, `L_N`, `L_U`, `L_S`, `L_yN` |
| `C1`, `fbeta`, `kappa_cnst` | `C_N`, `beta`, `kappa_const` |
| `FN`, `FS`, `FNFW` | `F_N`, `F_S`, `hosing(t)` |
| `gammau/n/s`, `TUrelax/...` | `gamma_U/N/S`, `T_U_relax/...` |
| `deltat` | `dt` |
| `HUtime`, `hDEEPtime`, `hAADWtime` | `H_pyc`, `H_deep`, `H_aabw` |
| `SUtime ... TDtime` | `S_U ... T_D` |
| `TrN`, `TrU`, `TrW`, `TrE`, `TrI` | `phi_N`, `phi_up`, `phi_ek`, `phi_gm`, `phi_itu` |
| `drho`, `drhoSO`, `drhoD` | `drho_N`, `drho_S`, `drho_ND` |
| `Fwater` | `hosing` (shifted by one year, see below) |

## 5. Differences from the MATLAB code, and its issues

`tests/test_model.py` checks that the Python model reproduces a line-by-line
transliteration of both scripts (`tests/matlab_reference.py`) to a relative
error of 1e-10. Things that differ on purpose:

* `Fwater` in MATLAB stored the hosing for the *next* year. `Results.hosing`
  stores the hosing applied *during* that year.
* The hosing windows of the presets are written as the years in which hosing
  was actually on: MATLAB's `iind > 500 & iind < 550` means years 501–549.
* In the AABW script, `kappa_v2` was only defined for `'constant diff'`, so the
  other options crashed. Python uses the fixed-energy form with every option.

Issues found in the original code. They are kept as they were, so the results
are identical, and should be looked at in the next step:

1. **Hosing is not salt-conserving.** The hosing flux removes salt from N
   (`−S0 F_hosing`) and puts none back elsewhere, so every pulse lowers the
   salinity of the whole basin for good (visible in the salinity panels).
2. **The ramp in the forcing code is dead code.** `FNFW = FNd + FNFW_cap*mod(iind,100)/99`
   is overwritten straight away by the `if/else` that follows.
3. **The `H_AADW < 0` check has no effect.** It sets a variable that is never
   used (`H_AADW_new`), so the layer can become negative without anything
   stopping it. Python gives a warning.
4. `phi_ITU` uses `H_deep` (the deep layer) rather than `H_AADW`. This may be
   intentional (mixing across the D/AABW interface scaled by the D thickness),
   but needs checking.
5. In the 4-box script, nothing guards `Δρ_N < 0`: `phi_N` goes negative while the
   advection terms still assume flow U → N → D. Use `on_reversal='clip'`
   for a physically consistent collapsed state.
6. With `'constant energy'`, `κ_v → ∞` as `Δρ_N → 0`.
7. Two clocks: the model year is 360 days, but the restoring timescales use
   365-day years.
8. The comments say `FN`/`FS` are in Sv, but the values are in m³/s
   (0.1e6 m³/s = 0.1 Sv).

## References

* Gnanadesikan, A. (1999). A simple predictive model for the structure of the
  oceanic pycnocline. *Science*, 283, 2077–2079.
* Johnson, H. L., Marshall, D. P., & Sproson, D. A. J. (2007). Reconciling
  theories of a mechanically driven meridional overturning circulation with
  thermohaline forcing and multiple equilibria. *Climate Dynamics*, 29, 821–836.
* Ehlert, D., & Levermann, A. (2014). Mechanism for potential strengthening of
  Atlantic overturning prior to collapse. *Earth System Dynamics*, 5, 383–397.
* Nikurashin, M., & Vallis, G. (2011). A theory of deep stratification and
  overturning circulation in the ocean. *J. Phys. Oceanogr.*, 41, 485–502.
* Nikurashin, M., & Vallis, G. (2012). A theory of the interhemispheric
  meridional overturning circulation and associated stratification.
  *J. Phys. Oceanogr.*, 42, 1652–1667.
