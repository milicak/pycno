"""
Parameters of the channel-basin (Nikurashin & Vallis type) model.

Units are SI. Buoyancy ``b = -g (rho - rho_ref) / rho0`` is in m/s^2. With
a linear equation of state, a temperature difference of 1 degC corresponds to
``g * alpha_T ~ 2e-3 m/s^2``. Only buoyancy *differences* matter. The default
reference (b = 0) is the densest surface water in the Southern Ocean channel,
i.e. newly formed Antarctic Bottom Water.

Every field marked *forcing* can be a number or a function of time in years
(see :mod:`pycno.nv.forcing`).
"""

from __future__ import annotations

from dataclasses import dataclass, replace
from typing import Callable, Literal

from ..box.parameters import DAY, SV, YEAR  # noqa: F401  (re-exported)
from .forcing import ForcingLike

G = 9.81  #: gravity, m/s^2
ALPHA_T = 2.0e-4  #: thermal expansion coefficient, 1/degC
BETA_S = 7.6e-4  #: haline contraction coefficient, 1/psu
S_REF = 35.0  #: reference salinity for virtual salt fluxes, psu


#: Coefficients of the simplified equation of state of Roquet et al. (2015), as the
#: defaults of the NEMO S-EOS (thermobaric terms mu1, mu2 left out).
ROQUET = dict(rho0=1026.0, a0=1.6550e-1, b0=7.6554e-1, lambda1=5.9520e-2, lambda2=7.4914e-4, nu=2.4341e-3)


def _roquet_density_anomaly(T, S):
    """rho' = -a0 (1 + lambda1 Ta/2) Ta + b0 (1 - lambda2 Sa/2) Sa - nu Ta Sa, Ta = T - 10, Sa = S - 35 (kg/m^3)."""
    c = ROQUET
    Ta, Sa = T - 10.0, S - 35.0
    return -c["a0"] * (1 + 0.5 * c["lambda1"] * Ta) * Ta + c["b0"] * (1 - 0.5 * c["lambda2"] * Sa) * Sa - c["nu"] * Ta * Sa


def buoyancy_from_ts(T, S, eos: str = "linear"):
    """Buoyancy (m/s^2) from temperature (degC) and salinity (psu). Works on numbers and arrays.

    ``eos="linear"``: b = g (alpha_T T - beta_S (S - S_ref)), alpha_T = 2e-4 /K.
    ``eos="roquet"``: simplified nonlinear EOS of Roquet et al. (2015, J. Phys.
    Oceanogr., 45, 2564-2579) without thermobaricity, b = -g (rho'(T,S) - rho'(0,35)) / rho0.
    The thermal expansion grows with temperature (cabbeling): alpha_T ~ 6.5e-5 /K at
    0 degC, 9.5e-5 at 3.5 degC and 2.4e-4 at 18 degC, so in cold water salinity
    controls the buoyancy much more than with the linear EOS. Both forms give b = 0
    at T = 0 degC, S = 35.
    """
    if eos == "linear":
        return G * (ALPHA_T * T - BETA_S * (S - S_REF))
    if eos == "roquet":
        return -G * (_roquet_density_anomaly(T, S) - _roquet_density_anomaly(0.0, 35.0)) / ROQUET["rho0"]
    raise ValueError(f"Unknown equation of state {eos!r}")


def thermal_expansion(T, S, eos: str = "linear", dT: float = 1e-3):
    """Thermal expansion coefficient alpha_T (1/K) = (db/dT) / g of the chosen EOS."""
    return (buoyancy_from_ts(T + dT, S, eos) - buoyancy_from_ts(T - dT, S, eos)) / (2 * dT * G)


def buoyancy_from_temperature(dT: float) -> float:
    """Buoyancy difference (m/s^2) for a temperature difference ``dT`` (degC)."""
    return G * ALPHA_T * dT


def buoyancy_from_salinity(dS: float) -> float:
    """Buoyancy difference (m/s^2) for a salinity difference ``dS`` (psu)."""
    return -G * BETA_S * dS


def freshwater_to_buoyancy_flux(F: float, area: float) -> float:
    """Surface buoyancy flux (m^2/s^3) from a freshwater input ``F`` (m^3/s) over ``area`` (m^2).

    Freshwater makes the surface lighter, so the flux is positive:
    ``B = g * beta_S * S_ref * F / area``.
    Example: 0.1 Sv over the default northern area (1e13 m^2) gives
    B ~ 2.6e-9 m^2/s^3.
    """
    return G * BETA_S * S_REF * F / area


@dataclass
class NVParameters:
    """All parameters of :class:`pycno.nv.ChannelBasinModel`.

    Change values with :meth:`copy`::

        p = NVParameters().copy(tau=0.15, kappa_basin=1e-4)
    """

    # ------------------------------------------------------------------
    # Tracers
    # ------------------------------------------------------------------
    #: ``'buoyancy'``: a single tracer b with restoring surface conditions.
    #: ``'ts'``: separate temperature and salinity with a linear equation of
    #: state (:func:`buoyancy_from_ts`). Needed for freshwater forcing and the
    #: salt-advection feedback (see the "T/S mode" section below).
    tracers: Literal["buoyancy", "ts"] = "buoyancy"
    #: Equation of state in T/S mode (see :func:`buoyancy_from_ts`): ``'linear'``
    #: (constant alpha_T, beta_S) or ``'roquet'`` (simplified nonlinear EOS of Roquet
    #: et al. 2015: thermal expansion small in cold water, cabbeling).
    equation_of_state: Literal["linear", "roquet"] = "linear"

    # ------------------------------------------------------------------
    # Vertical grid
    # ------------------------------------------------------------------
    H: float = 4000.0  #: ocean depth, m
    nz: int = 80  #: number of vertical levels (uniform spacing H/nz)

    # ------------------------------------------------------------------
    # Basin
    # ------------------------------------------------------------------
    basin_area: float = 1.0e14  #: horizontal area of the basin column, m^2 (1e4 km x 1e4 km)
    #: Background diapycnal diffusivity of each column, m^2/s. The Southern
    #: Ocean channel is diagnostic (no tracers), so it has no diffusivity.
    kappa_basin: float = 3.0e-5
    kappa_north: float = 3.0e-5
    #: Extra bottom-intensified diffusivity, added in both columns:
    #: kappa(z) = kappa_<column> + kappa_bottom * exp(-(z + H)/h_bottom)
    kappa_bottom: float = 0.0
    h_bottom: float = 500.0  #: decay scale of the bottom-enhanced mixing, m
    #: Surface buoyancy of the basin (subtropics) - *forcing*, m/s^2.
    #: Default ~15 degC warmer than AABW.
    b_basin_surface: ForcingLike = 0.03
    tau_restore_basin: float = 30 * DAY  #: restoring time of the top basin level, s

    # ------------------------------------------------------------------
    # Southern Ocean channel (diagnostic, residual-mean)
    # ------------------------------------------------------------------
    channel_length: float = 2.0e6  #: meridional extent of the channel L_c, m
    channel_width: float = 1.0e7  #: zonal extent of the channel (= basin width), m
    tau: ForcingLike = 0.1  #: surface wind stress over the channel - *forcing*, N/m^2
    f_channel: float = 1.0e-4  #: |Coriolis parameter| in the channel, 1/s
    K_gm: float = 800.0  #: eddy (GM) thickness diffusivity in the channel, m^2/s (``eddy_closure='constant'``)
    #: Eddy diffusivity in the channel:
    #: ``'constant'``: K = K_gm everywhere.
    #: ``'visbeck'``: Visbeck et al. (1997), K = alpha * l^2 * <N |s|>, i.e. the eddy
    #: diffusivity scales with the Eady growth rate N|s| = f/sqrt(Ri). Steeper
    #: isopycnals give stronger eddies, so the eddy transport K*s grows faster
    #: than s. N is taken from the basin stratification.
    eddy_closure: Literal["constant", "visbeck"] = "constant"
    visbeck_alpha: float = 0.015  #: Visbeck coefficient alpha (Visbeck et al. 1997)
    #: Visbeck length scale l, m. 182.9 km (with visbeck_depth = 2000 m) is calibrated
    #: so that the default equilibrium (tau = 0.1) gives K = 800 m^2/s, i.e. the
    #: default state is the same with both closures.
    visbeck_length: float = 1.829e5
    #: Depth range (m) over which the growth rate is averaged, giving a K that is
    #: uniform in the vertical (Visbeck et al. 1997). ``None``: K follows the local
    #: growth rate at each depth. Note that the local form makes K small in the
    #: weakly stratified abyss, which removes the eddy-driven AABW cell.
    visbeck_depth: float | None = 2000.0
    K_gm_min: float = 50.0  #: lower bound of the Visbeck diffusivity, m^2/s
    K_gm_max: float = 5000.0  #: upper bound of the Visbeck diffusivity, m^2/s
    rho0: float = 1027.0  #: reference density, kg/m^3
    #: Surface buoyancy at the southern end of the channel (AABW formation) - *forcing*, m/s^2
    b_channel_south: ForcingLike = 0.0
    #: Surface buoyancy at the northern end of the channel - *forcing*. ``None`` means
    #: the same as the basin surface buoyancy (continuous surface b).
    b_channel_north: ForcingLike | None = None
    #: Smallest distance between an outcrop and the northern edge of the
    #: channel, as a fraction of L_c, used to keep the isopycnal slope finite.
    min_outcrop_distance: float = 0.05
    #: Channel surface buoyancy b_s(y):
    #: ``'prescribed'``: linear from b_channel_south to b_channel_north (NV11 with
    #: fixed surface buoyancy).
    #: ``'flux'``: prognostic b_s(y) in a surface mixed layer of depth h_m, advected
    #: by the residual flow across the outcrops and relaxed to the linear profile
    #: b*(y) with time scale channel_restore_time:
    #: db_s/dt = -psi_res(y)/(W_c h_m) db_s/dy + (b* - b_s)/tau_s.
    #: The relaxation term is the surface buoyancy flux B = h_m (b* - b_s)/tau_s, so
    #: the outcrops can move and the isopycnals can steepen in response to the
    #: circulation (Marshall & Radko 2003; Nikurashin & Vallis 2011). The end values
    #: b_s(0) = b_channel_south and b_s(L_c) = b_channel_north stay fixed.
    channel_surface: Literal["prescribed", "flux"] = "prescribed"
    #: Meridional shape of the channel wind stress, a function of eta = y/L_c in [0, 1]
    #: (``None``: uniform). It is normalized to a channel mean of 1, so ``tau`` stays
    #: the channel-mean stress: tau(y, t) = tau(t) * shape(y/L_c). Each isopycnal feels
    #: the stress averaged from its outcrop to the northern edge (as in PyMOC), e.g.
    #: ``lambda eta: np.sin(np.pi * eta)**2``.
    tau_profile: Callable | None = None
    #: Quadratic taper of the Ekman transport near the surface, depth H_Ek in m
    #: (``None``: no taper). Psi_Ek * (1 - max(z + H_Ek, 0)^2 / H_Ek^2), as in PyMOC.
    ekman_taper_depth: float | None = None
    #: Quadratic taper of the Ekman transport near the bottom, height H_sill in m above
    #: the bottom (``None``: no taper). Represents a topographic sill below which the
    #: Ekman transport is returned geostrophically: Psi_Ek * (1 - max(-H + H_sill - z, 0)^2 / H_sill^2).
    sill_height: float | None = None
    channel_ny: int = 40  #: number of grid cells of b_s(y) across the channel
    channel_mixed_layer_depth: float = 50.0  #: h_m, m
    #: tau_s, s. h_m/tau_s is the piston velocity of the air-sea buoyancy exchange;
    #: 50 m / 120 days ~ 5e-6 m/s corresponds to ~20 W/m^2/K for heat.
    channel_restore_time: float = 120 * DAY

    # ------------------------------------------------------------------
    # Northern sinking region
    # ------------------------------------------------------------------
    north_area: float = 1.0e13  #: horizontal area of the northern column, m^2
    f_north: float = 1.2e-4  #: Coriolis parameter in the north, 1/s
    #: Dimensionless factor in the thermal-wind relation psi_zz = -c (b_basin - b_north)/f
    c_thermal_wind: float = 1.0
    #: Surface buoyancy of the northern deep-water formation region - *forcing*, m/s^2.
    #: Default ~1 degC warmer than AABW.
    b_north_surface: ForcingLike = 0.002
    tau_restore_north: float = 30 * DAY  #: restoring time of the top northern level, s
    #: Two-way (gyre/eddy) exchange between the basin and the northern column,
    #: m^3/s, spread uniformly over depth. It mixes properties without a net
    #: overturning: each level of the northern column exchanges water with the
    #: same basin level (see ``north_exchange_depth`` for the profile). 0 = off.
    north_exchange: float = 0.0
    #: Vertical profile of the exchange: ``None`` = uniform over depth; a depth
    #: scale d (m) gives an exchange proportional to exp(z/d) (surface-intensified,
    #: like a wind-driven gyre exchange). The total stays ``north_exchange``.
    north_exchange_depth: float | None = None
    #: Additional surface buoyancy flux into the northern column - *forcing*, m^2/s^3
    #: (positive = lighter; see freshwater_to_buoyancy_flux). Buoyancy mode only;
    #: in T/S mode use freshwater_flux_north.
    north_buoyancy_flux: ForcingLike = 0.0

    # ------------------------------------------------------------------
    # T/S mode (tracers='ts'); the b_* surface parameters above are then unused,
    # except b_channel_north, which defaults to the buoyancy of the top basin level.
    # ------------------------------------------------------------------
    T_basin_surface: ForcingLike = 18.0  #: restoring temperature, basin - *forcing*, degC
    S_basin_surface: ForcingLike = 35.5  #: restoring salinity, basin - *forcing*, psu
    T_north_surface: ForcingLike = 2.0  #: restoring temperature, north - *forcing*, degC
    S_north_surface: ForcingLike = 35.0  #: restoring salinity, north - *forcing*, psu
    T_channel_south: ForcingLike = 0.0  #: temperature of new AABW - *forcing*, degC
    S_channel_south: ForcingLike = 34.7  #: salinity of new AABW - *forcing*, psu
    #: Salinity restoring times (s). Use math.inf for a pure flux condition;
    #: :meth:`ChannelBasinModel.switch_to_mixed_boundary_conditions` does this
    #: after a spin-up.
    tau_restore_S_basin: float = 30 * DAY
    tau_restore_S_north: float = 30 * DAY
    #: Surface virtual salt flux per unit area - *forcing*, psu m/s (positive = saltier)
    salt_flux_basin: ForcingLike = 0.0
    salt_flux_north: ForcingLike = 0.0
    #: Freshwater input ("hosing") into the northern column - *forcing*, m^3/s.
    #: Applied as the virtual salt flux -S_ref * F / north_area.
    freshwater_flux_north: ForcingLike = 0.0
    #: If True, the salt removed by the northern hosing is added back over the
    #: basin surface (``+S_ref * F / basin_area``), so the hosing redistributes
    #: salt instead of removing it ("compensated hosing"). Without
    #: compensation, every hosing permanently lowers the mean salinity under
    #: mixed boundary conditions, and a non-zero mean flux causes a steady drift.
    compensate_hosing: bool = True
    #: Prognostic channel salt box (T/S mode). By default the channel is an infinite
    #: reservoir: new AABW always has S_channel_south, and channel water entering the
    #: basin takes the salinity of the receiving level, so the basin + north salt
    #: content is not conserved. With the box, the channel has a salt content
    #: V_c S_c that gains exactly the salt the basin loses through psi_S (outflow
    #: with basin salinity, inflow with the along-isopycnal values and new AABW), plus
    #: a surface flux salt_flux_channel. New AABW has S_c + aabw_salinity_excess.
    #: S_channel_south is then the initial box salinity and its restoring target
    #: (time scale tau_restore_S_channel); switch_to_mixed_boundary_conditions
    #: replaces the restoring by the fixed flux it supplies, as for the columns.
    channel_salt_box: bool = False
    #: Volume of the channel salt box V_c, m^3. ``None``: channel_width * channel_length * H.
    channel_box_volume: float | None = None
    tau_restore_S_channel: float = 30 * DAY  #: restoring time of the box salinity, s
    #: Surface salt flux into the channel box - *forcing*, psu m^3/s (positive = saltier)
    salt_flux_channel: ForcingLike = 0.0
    #: Salinity of new AABW above the box salinity - *forcing*, psu (brine rejection;
    #: channel_salt_box only). The extra salt leaves the box with the AABW.
    aabw_salinity_excess: ForcingLike = 0.0
    #: Global surface temperature anomaly - *forcing*, degC. Added to both
    #: T_basin_surface and T_north_surface (negative = cooling), as the global
    #: cooling of Nadeau, Jansen & Gregorio (2025).
    global_temperature_anomaly: ForcingLike = 0.0
    #: Northern sea ice (T/S mode). Ice insulates the northern surface: the T
    #: restoring of the top northern cell is weakened by the factor
    #: exp(-c * max(T_f - T, 0)^4), with T the top-cell temperature. This is the
    #: sea-ice feedback of Nadeau, Jansen & Gregorio (2025), where
    #: V_ice = mu (T - T_f)^4 and the heat loss is damped by exp(-V_ice/V0);
    #: c = mu/V0 = 0.3e11/5e12 = 0.006 K^-4 and T_f = 3.5 degC.
    north_sea_ice: bool = False
    sea_ice_freezing_temperature: float = 3.5  #: T_f, degC
    sea_ice_coefficient: float = 0.006  #: c = mu_ice/V0, K^-4

    # ------------------------------------------------------------------
    # Initial conditions
    # ------------------------------------------------------------------
    #: e-folding depth of the initial exponential basin profile, m
    init_scale_depth: float = 800.0

    # ------------------------------------------------------------------
    # Time stepping and output
    # ------------------------------------------------------------------
    dt: float = YEAR / 12  #: time step, s (30 days)
    run_years: float = 5000.0  #: default run length, years (360-day years)
    output_every_years: float = 1.0  #: interval between saved snapshots, years

    def copy(self, **changes) -> "NVParameters":
        """Return a copy with some fields changed."""
        return replace(self, **changes)

    @property
    def dz(self) -> float:
        """Vertical grid spacing, m."""
        return self.H / self.nz
