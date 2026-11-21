r"""
Channel-basin model of the overturning circulation, in the spirit of
Nikurashin & Vallis (2011, 2012) and Jansen & Nadeau (2016).

Components
----------
::

     Southern Ocean channel          Basin column                Northern column
     (diagnostic)                    b(z, t)                     b_N(z, t)

     surface b_s(y):                 top level restored          top level restored
     b_south ... b_north             to surface values           to surface values
                                                                 + surface fluxes
            psi_S(z)  ------------->            <-------------  psi_N(z)
      Ekman - eddy residual             w(z) = (psi_N - psi_S)/A    thermal wind

* **Basin**: horizontally averaged tracer profiles. Vertical advection by
  ``w = (psi_N - psi_S) / A_basin``, lateral inflow/outflow through the
  southern and northern boundaries, vertical diffusion ``kappa_basin(z)``,
  surface restoring and convective adjustment.
* **Southern Ocean channel**: no storage; it gives the residual overturning
  psi_S(z) from the basin stratification and the channel surface buoyancy
  (:func:`pycno.nv.overturning.channel_streamfunction`). Water entering the
  basin from the channel along an isopycnal keeps its properties, except at
  the AABW entry level, where it has the properties of the densest channel
  surface water.
* **Northern column**: deep-water formation region with convection,
  vertical diffusion ``kappa_north(z)`` and surface forcing. Its exchange with the basin, psi_N(z), comes from thermal
  wind (:class:`pycno.nv.overturning.ThermalWind`).

Tracers
-------
``tracers='buoyancy'``
    A single tracer b; surface buoyancy restored to ``b_basin_surface`` and
    ``b_north_surface``; optional northern surface buoyancy flux.
``tracers='ts'``
    Temperature and salinity, ``b = g (alpha_T T - beta_S (S - S_ref))``.
    T is restored at the surface. S is restored during the spin-up and can
    then be switched to a fixed flux with
    :meth:`ChannelBasinModel.switch_to_mixed_boundary_conditions`
    (mixed boundary conditions). Under mixed boundary conditions a freshwater
    anomaly in the north is not damped, so the salt-advection feedback works:
    weaker overturning -> less salt brought north -> fresher, lighter north
    -> weaker overturning.

See :mod:`pycno.nv.column` for the discretisation and
:mod:`pycno.nv.overturning` for the sign conventions.
"""

from __future__ import annotations

import math
import warnings
from dataclasses import dataclass, field

import numpy as np

from .column import Grid, advective_tendency, convective_adjustment, implicit_mixing
from .forcing import evaluate
from .overturning import (
    ThermalWind,
    aabw_entry_cell,
    channel_streamfunction,
    channel_surface_step,
    isopycnal_slope,
    outcrop_transport,
    visbeck_diffusivity,
)
from .parameters import S_REF, YEAR, NVParameters, buoyancy_from_ts

#: Forcing parameters evaluated every time step (all modes)
FORCING_NAMES = (
    "b_basin_surface", "b_north_surface", "north_buoyancy_flux", "tau", "b_channel_south",
    "T_basin_surface", "S_basin_surface", "T_north_surface", "S_north_surface",
    "T_channel_south", "S_channel_south", "salt_flux_basin", "salt_flux_north", "freshwater_flux_north",
    "global_temperature_anomaly", "salt_flux_channel", "aabw_salinity_excess",
)


class ChannelBasinModel:
    """Basin column + Southern Ocean channel + northern convective column.

    Example
    -------
    >>> from pycno.nv import ChannelBasinModel, NVParameters
    >>> model = ChannelBasinModel(NVParameters())
    >>> spinup = model.run(3000)             # doctest: +SKIP
    >>> spinup.amoc[-1] / 1e6                # Sv  # doctest: +SKIP

    The model keeps its state, so a second ``run`` continues from where the
    first one stopped (e.g. after changing ``model.p``).

    The state is ``model.state[column][tracer]`` with column ``'basin'`` or
    ``'north'`` and tracer ``'b'`` (buoyancy mode) or ``'T'``, ``'S'``
    (T/S mode); ``model.b_basin`` and ``model.b_north`` give the buoyancy in
    both modes.
    """

    def __init__(self, params: NVParameters | None = None):
        self.p = params if params is not None else NVParameters()
        p = self.p
        if p.tracers not in ("buoyancy", "ts"):
            raise ValueError(f"Unknown tracers option {p.tracers!r}")
        self.grid = Grid(p.H, p.nz)
        self.time = 0.0  # s
        self.thermal_wind = ThermalWind(self.grid, p.f_north, p.c_thermal_wind)
        #: diffusivity at the faces of each column, m^2/s
        bottom = p.kappa_bottom * np.exp(-(self.grid.z_f + p.H) / p.h_bottom)
        self.kappa_f = {"basin": p.kappa_basin + bottom, "north": p.kappa_north + bottom}
        self._cfl_warned = False
        #: surface restoring flux applied in the last step, {column: {tracer: flux}},
        #: in tracer units * m/s (per unit area)
        self.restoring_flux = {"basin": {}, "north": {}}
        if p.channel_salt_box and p.tracers != "ts":
            raise ValueError("channel_salt_box needs tracers='ts'")
        #: salinity of the channel salt box (channel_salt_box), psu
        self.S_channel = None
        self.channel_box_volume = (p.channel_box_volume if p.channel_box_volume is not None
                                   else p.channel_width * p.channel_length * p.H)
        self._channel_salt_to_basin = 0.0  # psu m^3/s, set by tendencies()
        self._channel_restoring_flux = None

        # Initial state: exponential basin profiles between the AABW and the
        # surface values; well-mixed northern column.
        F = self.forcing(0.0, initial=True)
        if p.channel_salt_box:
            self.S_channel = F["S_channel_south"]
        if p.channel_surface not in ("prescribed", "flux"):
            raise ValueError(f"Unknown channel_surface option {p.channel_surface!r}")
        #: channel surface buoyancy b_s(y) at the cell centres (channel_surface='flux')
        self.channel_dy = p.channel_length / p.channel_ny
        self.channel_y = (np.arange(p.channel_ny) + 0.5) * self.channel_dy
        self.b_channel = self.channel_target(F) if p.channel_surface == "flux" else None
        shape = np.exp(self.grid.z_c / p.init_scale_depth)
        ones = np.ones(p.nz)
        if p.tracers == "buoyancy":
            self.state = {
                "basin": {"b": F["b_channel_south"] + (F["b_basin_surface"] - F["b_channel_south"]) * shape},
                "north": {"b": F["b_north_surface"] * ones},
            }
        else:
            self.state = {
                "basin": {
                    "T": F["T_channel_south"] + (F["T_basin_surface"] - F["T_channel_south"]) * shape,
                    "S": F["S_channel_south"] + (F["S_basin_surface"] - F["S_channel_south"]) * shape,
                },
                "north": {"T": F["T_north_surface"] * ones, "S": F["S_north_surface"] * ones},
            }

    # ------------------------------------------------------------------
    @property
    def tracer_names(self):
        return ("b",) if self.p.tracers == "buoyancy" else ("T", "S")

    def _buoyancy(self, column: str) -> np.ndarray:
        c = self.state[column]
        return c["b"] if "b" in c else self.buoyancy_ts(c["T"], c["S"])

    def buoyancy_ts(self, T, S):
        """Buoyancy from T and S with the model's equation of state."""
        return buoyancy_from_ts(T, S, self.p.equation_of_state)

    @property
    def b_basin(self) -> np.ndarray:
        """Basin buoyancy profile, m/s^2."""
        return self._buoyancy("basin")

    @property
    def b_north(self) -> np.ndarray:
        """Northern-column buoyancy profile, m/s^2."""
        return self._buoyancy("north")

    @property
    def exchange_per_level(self) -> np.ndarray:
        """Two-way basin-north exchange at each level (m^3/s); sums to ``north_exchange``."""
        p = self.p
        if p.north_exchange_depth is None:
            shape = np.ones(p.nz)
        else:
            shape = np.exp(self.grid.z_c / p.north_exchange_depth)
        return p.north_exchange * shape / shape.sum()

    @property
    def t_years(self) -> float:
        """Model time in (360-day) years."""
        return self.time / YEAR

    # ------------------------------------------------------------------
    def forcing(self, t_years: float, initial: bool = False) -> dict:
        """Values of all time-dependent forcing parameters at ``t_years``.

        Also contains the channel surface buoyancies ``b_channel_south`` and
        ``b_channel_north`` actually used (in T/S mode they follow from the
        AABW T, S and the top basin level).
        """
        p = self.p
        F = {name: evaluate(getattr(p, name), t_years) for name in FORCING_NAMES}
        F["T_basin_surface"] += F["global_temperature_anomaly"]
        F["T_north_surface"] += F["global_temperature_anomaly"]
        if p.tracers == "ts":
            # salinity of new AABW: fixed, or from the channel salt box
            if p.channel_salt_box:
                F["S_channel_box"] = F["S_channel_south"] if self.S_channel is None else self.S_channel
                F["S_aabw"] = F["S_channel_box"] + F["aabw_salinity_excess"]
            else:
                F["S_aabw"] = F["S_channel_south"]
            F["b_channel_south"] = float(self.buoyancy_ts(F["T_channel_south"], F["S_aabw"]))
        if p.b_channel_north is not None:
            F["b_channel_north"] = evaluate(p.b_channel_north, t_years)
        elif p.tracers == "buoyancy":
            F["b_channel_north"] = F["b_basin_surface"]
        elif initial:
            F["b_channel_north"] = float(self.buoyancy_ts(F["T_basin_surface"], F["S_basin_surface"]))
        else:
            F["b_channel_north"] = float(self.b_basin[0])
        return F

    def overturning(self, F: dict | None = None):
        """Return ``(psi_N, psi_S)`` at the faces for the current state, m^3/s."""
        p = self.p
        F = F if F is not None else self.forcing(self.t_years)
        b_basin = self.b_basin
        psi_N = self.thermal_wind(b_basin, self.b_north)
        slope = isopycnal_slope(self.grid, b_basin, length=p.channel_length, b_south=F["b_channel_south"],
                                b_north=F["b_channel_north"], min_outcrop_distance=p.min_outcrop_distance,
                                surface=self.channel_surface_profile(F))
        psi_S = channel_streamfunction(
            self.grid,
            b_basin,
            tau=F["tau"],
            rho0=p.rho0,
            f=p.f_channel,
            K_gm=self.eddy_diffusivity(b_basin, slope),
            width=p.channel_width,
            length=p.channel_length,
            b_south=F["b_channel_south"],
            b_north=F["b_channel_north"],
            min_outcrop_distance=p.min_outcrop_distance,
            slope=slope,
            surface=self.channel_surface_profile(F),
            tau_profile=p.tau_profile,
            ekman_taper_depth=p.ekman_taper_depth,
            sill_height=p.sill_height,
        )
        return psi_N, psi_S

    def sea_ice_factor(self) -> float:
        """Damping of the northern heat loss by sea ice, exp(-c max(T_f - T_top, 0)^4) (1 = no ice)."""
        p = self.p
        if not (p.north_sea_ice and p.tracers == "ts"):
            return 1.0
        cold = max(p.sea_ice_freezing_temperature - float(self.state["north"]["T"][0]), 0.0)
        return math.exp(-p.sea_ice_coefficient * cold**4)

    def channel_target(self, F: dict) -> np.ndarray:
        """Linear channel surface buoyancy b*(y) at the channel cell centres."""
        return F["b_channel_south"] + (F["b_channel_north"] - F["b_channel_south"]) * self.channel_y / self.p.channel_length

    def channel_surface_profile(self, F: dict):
        """``(y, b_s)`` used for the outcrop positions, made non-decreasing; ``None`` if prescribed.

        The southern end is b_channel_south (AABW formation). At the northern end
        the profile keeps the last interior value: the residual flow there is
        northward, so b_channel_north does not enter the channel, and appending it
        would put an artificial jump (and a spurious outcrop band) at y = L_c.
        """
        if self.b_channel is None:
            return None
        y = np.concatenate([[0.0], self.channel_y, [self.p.channel_length]])
        b = np.concatenate([[F["b_channel_south"]], self.b_channel, [self.b_channel[-1]]])
        return y, np.maximum.accumulate(b)

    @property
    def channel_buoyancy_flux(self) -> np.ndarray | None:
        """Surface buoyancy flux into the channel, h_m (b* - b_s)/tau_s, m^2/s^3 (positive = buoyancy gain)."""
        if self.b_channel is None:
            return None
        p = self.p
        return p.channel_mixed_layer_depth * (self.channel_target(self.forcing(self.t_years)) - self.b_channel) / p.channel_restore_time

    def eddy_diffusivity(self, b_basin, slope):
        """Channel eddy diffusivity (m^2/s): K_gm, or the Visbeck profile at the faces."""
        p = self.p
        if p.eddy_closure == "constant":
            return p.K_gm
        if p.eddy_closure == "visbeck":
            return visbeck_diffusivity(self.grid, b_basin, slope, alpha=p.visbeck_alpha, length=p.visbeck_length,
                                       K_min=p.K_gm_min, K_max=p.K_gm_max, depth=p.visbeck_depth)
        raise ValueError(f"Unknown eddy_closure {p.eddy_closure!r}")

    # ------------------------------------------------------------------
    def tendencies(self, psi_N, psi_S, F):
        """Advective and surface-flux tendencies.

        Returns ``{column: {tracer: d(tracer)/dt}}`` (tracer units per second).
        """
        p, dz = self.p, self.grid.dz
        bB = self.b_basin
        basin, north = self.state["basin"], self.state["north"]

        # Volume transports (shared by all tracers)
        W_basin = psi_N - psi_S  # upward transport at basin faces
        u_south = psi_S[1:] - psi_S[:-1]  # inflow from the channel into each basin cell
        u_from_north = -(psi_N[1:] - psi_N[:-1])  # inflow from the northern column
        W_north = -psi_N
        u_from_basin = psi_N[1:] - psi_N[:-1]  # inflow from the basin into each northern cell
        self._check_cfl(W_basin, W_north, u_south, u_from_north, u_from_basin)

        # AABW entry level: inflow there has the properties of new AABW
        k_aabw = aabw_entry_cell(self.grid, bB, F["b_channel_south"])
        aabw_inflow = k_aabw > 0 and u_south[k_aabw] > 0.0
        aabw_value = {"b": F["b_channel_south"], "T": F["T_channel_south"], "S": F.get("S_aabw")}

        tend = {"basin": {}, "north": {}}
        for name in self.tracer_names:
            cB, cN = basin[name], north[name]
            # Channel water keeps its properties along isopycnals. In buoyancy
            # mode b is limited to the range of channel surface buoyancies.
            if name == "b":
                c_in_south = np.clip(cB, F["b_channel_south"], F["b_channel_north"])
            else:
                c_in_south = cB.copy()
            if aabw_inflow:
                c_in_south[k_aabw] = aabw_value[name]
            tend["basin"][name] = advective_tendency(
                cB, W_basin, [(u_south, c_in_south), (u_from_north, cN)], p.basin_area * dz
            )
            tend["north"][name] = advective_tendency(cN, W_north, [(u_from_basin, cB)], p.north_area * dz)
            if name == "S":
                # salt carried from the channel into the basin (same upwind form as above)
                self._channel_salt_to_basin = float(np.sum(np.where(u_south > 0.0, u_south * c_in_south, u_south * cB)))
            if p.north_exchange > 0.0:
                # two-way exchange: equal volumes in both directions at every level
                q = self.exchange_per_level
                tend["basin"][name] += q * (cN - cB) / (p.basin_area * dz)
                tend["north"][name] += q * (cB - cN) / (p.north_area * dz)

        # Surface fluxes into the top cells
        if p.tracers == "buoyancy":
            tend["north"]["b"][0] += F["north_buoyancy_flux"] / dz
        else:
            hosing = -S_REF * F["freshwater_flux_north"] / p.north_area
            tend["north"]["S"][0] += (F["salt_flux_north"] + hosing) / dz
            compensation = S_REF * F["freshwater_flux_north"] / p.basin_area if p.compensate_hosing else 0.0
            tend["basin"]["S"][0] += (F["salt_flux_basin"] + compensation) / dz
        return tend

    def _check_cfl(self, W_basin, W_north, u_south, u_from_north, u_from_basin):
        if self._cfl_warned:
            return
        p, dz = self.p, self.grid.dz
        c_basin = (np.abs(W_basin[:-1]) + np.abs(W_basin[1:]) + np.abs(u_south) + np.abs(u_from_north)).max() / (p.basin_area * dz)
        c_north = (np.abs(W_north[:-1]) + np.abs(W_north[1:]) + np.abs(u_from_basin)).max() / (p.north_area * dz)
        cfl = p.dt * max(c_basin, c_north)
        if cfl > 1.0:
            warnings.warn(f"Advective CFL number {cfl:.2f} > 1 at t = {self.t_years:.0f} yr; reduce dt", RuntimeWarning)
            self._cfl_warned = True

    # ------------------------------------------------------------------
    def _restoring(self, column: str, name: str, F: dict):
        """(target, timescale) of the surface restoring of one tracer."""
        p = self.p
        if name == "b":
            return F[f"b_{column}_surface"], getattr(p, f"tau_restore_{column}")
        if name == "T":
            tau = getattr(p, f"tau_restore_{column}")
            if column == "north" and p.north_sea_ice:
                tau = tau / self.sea_ice_factor()
            return F[f"T_{column}_surface"], tau
        return F[f"S_{column}_surface"], getattr(p, f"tau_restore_S_{column}")

    def step(self):
        """Advance by one time step. Returns ``(psi_N, psi_S, F)`` used for the step."""
        p, dz = self.p, self.grid.dz
        F = self.forcing(self.t_years)
        psi_N, psi_S = self.overturning(F)
        tend = self.tendencies(psi_N, psi_S, F)
        b_basin_old = self.b_basin

        for column in ("basin", "north"):
            c = self.state[column]
            for name in self.tracer_names:
                target, tau = self._restoring(column, name, F)
                c[name] = implicit_mixing(c[name] + p.dt * tend[column][name], p.dt, dz, self.kappa_f[column], target, tau)
                # flux actually supplied by the (implicit) restoring in this step,
                # diagnosed before convective adjustment redistributes the top cell
                self.restoring_flux[column][name] = 0.0 if math.isinf(tau) else dz * (target - c[name][0]) / tau
            if p.tracers == "buoyancy":
                c["b"] = convective_adjustment(c["b"])
            else:
                _, c["T"], c["S"] = convective_adjustment(self.buoyancy_ts(c["T"], c["S"]), c["T"], c["S"])
        if self.S_channel is not None:
            self._step_channel_salt(F)
        if self.b_channel is not None:
            # channel surface buoyancy, advected by the residual flow of this step
            transport = outcrop_transport(self.grid, b_basin_old, psi_S, self.b_channel)
            self.b_channel = channel_surface_step(
                self.b_channel, transport, self.channel_target(F), dt=p.dt, dy=self.channel_dy,
                b_south=F["b_channel_south"], b_north=F["b_channel_north"], width=p.channel_width,
                mixed_layer_depth=p.channel_mixed_layer_depth, restore_time=p.channel_restore_time)
        self.time += p.dt
        return psi_N, psi_S, F

    def _step_channel_salt(self, F):
        """Channel salt box: V_c dS_c/dt = -(salt into the basin) + salt flux + restoring (implicit)."""
        p, V = self.p, self.channel_box_volume
        S = self.S_channel + p.dt * (F["salt_flux_channel"] - self._channel_salt_to_basin) / V
        tau = p.tau_restore_S_channel
        if math.isinf(tau):
            self._channel_restoring_flux = 0.0
        else:
            target = F["S_channel_south"]
            S = (S + p.dt / tau * target) / (1.0 + p.dt / tau)
            self._channel_restoring_flux = V * (target - S) / tau
        self.S_channel = float(S)

    @property
    def total_salt(self) -> float:
        """Salt content of basin + north (+ channel box), psu m^3 (T/S mode)."""
        dz = self.grid.dz
        total = (self.p.basin_area * self.state["basin"]["S"].sum() + self.p.north_area * self.state["north"]["S"].sum()) * dz
        if self.S_channel is not None:
            total += self.channel_box_volume * self.S_channel
        return float(total)

    def run(self, n_years: float | None = None) -> "NVResults":
        """Integrate for ``n_years`` (default ``p.run_years``) and return snapshots.

        A snapshot is saved every ``p.output_every_years``: the state at that
        time, with the overturning and forcing diagnosed from it.
        """
        p = self.p
        n_years = p.run_years if n_years is None else n_years
        nsteps = int(round(n_years * YEAR / p.dt))
        out_every = max(int(round(p.output_every_years * YEAR / p.dt)), 1)
        rec = _Recorder(self.grid)
        for i in range(1, nsteps + 1):
            self.step()
            if i % out_every == 0:
                F = self.forcing(self.t_years)
                psi_N, psi_S = self.overturning(F)
                rec.append(self, psi_N, psi_S, F)
        return rec.finish()

    # ------------------------------------------------------------------
    def surface_salt_restoring_flux(self) -> dict:
        """Salt flux (psu m/s, per unit area) supplied by the salinity restoring in the last step.

        For the implicit restoring used here it is
        ``dz * (S_target - S_top) / tau_restore_S``, with ``S_top`` taken
        right after the restoring (before convective adjustment).
        """
        if self.p.tracers != "ts":
            raise ValueError("only available with tracers='ts'")
        if not self.restoring_flux["basin"]:
            raise RuntimeError("run the model for at least one step first")
        flux = {column: float(self.restoring_flux[column]["S"]) for column in ("basin", "north")}
        if self.S_channel is not None:
            flux["channel"] = float(self._channel_restoring_flux)  # total, psu m^3/s
        return flux

    def switch_to_mixed_boundary_conditions(self) -> dict:
        """Replace salinity restoring by the fixed salt flux it supplies now.

        Call this after a spin-up to steady state (T/S mode). Temperature
        stays restored, salinity gets a fixed flux: the classic mixed
        boundary conditions used for hosing experiments. The diagnosed
        fluxes are added to ``salt_flux_basin`` / ``salt_flux_north`` (which
        must be plain numbers) and returned.
        """
        flux = self.surface_salt_restoring_flux()
        p = self.p
        if callable(p.salt_flux_basin) or callable(p.salt_flux_north) or callable(p.salt_flux_channel):
            raise ValueError("salt_flux_basin/north/channel must be numbers to switch boundary conditions")
        if "channel" in flux:
            p = p.copy(salt_flux_channel=p.salt_flux_channel + flux["channel"], tau_restore_S_channel=math.inf)
        self.p = p.copy(
            salt_flux_basin=p.salt_flux_basin + flux["basin"],
            salt_flux_north=p.salt_flux_north + flux["north"],
            tau_restore_S_basin=math.inf,
            tau_restore_S_north=math.inf,
        )
        return flux


# ----------------------------------------------------------------------
# Output
# ----------------------------------------------------------------------
@dataclass
class NVResults:
    """Snapshots from :meth:`ChannelBasinModel.run`.

    Profiles have shape ``(nt, nz)`` (cell centres, top to bottom) and
    streamfunctions ``(nt, nz+1)`` (faces). Transports in m^3/s.

    Forcing values are in ``forcing`` (a dict of arrays) and can also be read
    as attributes, e.g. ``res.b_north_surface`` or ``res.freshwater_flux_north``.
    """

    time: np.ndarray  #: years
    z: np.ndarray  #: cell-centre depths, m (negative)
    z_f: np.ndarray  #: face depths, m
    b_basin: np.ndarray  #: basin buoyancy, m/s^2
    b_north: np.ndarray  #: northern-column buoyancy, m/s^2
    psi_N: np.ndarray  #: northern overturning (AMOC), m^3/s
    psi_S: np.ndarray  #: Southern Ocean residual overturning, m^3/s
    T_basin: np.ndarray | None = None  #: degC (T/S mode only)
    S_basin: np.ndarray | None = None  #: psu (T/S mode only)
    T_north: np.ndarray | None = None
    S_north: np.ndarray | None = None
    forcing: dict = field(default_factory=dict)
    b_channel: np.ndarray | None = None  #: channel surface buoyancy (nt, ny), m/s^2 (channel_surface='flux')
    y_channel: np.ndarray | None = None  #: channel cell centres, m

    def __getattr__(self, name):
        forcing = self.__dict__.get("forcing", {})
        if name in forcing:
            return forcing[name]
        raise AttributeError(name)

    @property
    def amoc(self) -> np.ndarray:
        """Maximum of the northern overturning (NADW cell strength), m^3/s."""
        return self.psi_N.max(axis=1)

    @property
    def so_upper_cell(self) -> np.ndarray:
        """Maximum of psi_S (Southern Ocean upper cell), m^3/s."""
        return self.psi_S.max(axis=1)

    @property
    def aabw(self) -> np.ndarray:
        """Strength of the abyssal cell, ``-min(psi_S)``, m^3/s (>= 0)."""
        return np.maximum(-self.psi_S.min(axis=1), 0.0)

    @property
    def nadw_depth(self) -> np.ndarray:
        """Depth (m, positive) where psi_N is maximal."""
        return -self.z_f[np.argmax(self.psi_N, axis=1)]

    @property
    def has_ts(self) -> bool:
        return self.S_basin is not None

    def save(self, path: str) -> None:
        """Save to a ``.npz`` file (forcing arrays are stored as ``forcing_<name>``)."""
        data = {k: v for k, v in self.__dict__.items() if k != "forcing" and v is not None}
        data.update({f"forcing_{k}": v for k, v in self.forcing.items()})
        np.savez(path, **data)

    @classmethod
    def load(cls, path: str) -> "NVResults":
        """Read results written by :meth:`save`."""
        with np.load(path) as f:
            data = {k: f[k] for k in f.files}
        forcing = {k[len("forcing_"):]: data.pop(k) for k in list(data) if k.startswith("forcing_")}
        return cls(forcing=forcing, **data)

    def concatenate(self, other: "NVResults") -> "NVResults":
        """Join two consecutive runs into one record."""
        cat = lambda a, b: None if a is None else np.concatenate([a, b])  # noqa: E731
        kw = {k: cat(getattr(self, k), getattr(other, k)) for k in
              ("time", "b_basin", "b_north", "psi_N", "psi_S", "T_basin", "S_basin", "T_north", "S_north", "b_channel")}
        forcing = {k: np.concatenate([v, other.forcing[k]]) for k, v in self.forcing.items() if k in other.forcing}
        return NVResults(z=self.z, z_f=self.z_f, forcing=forcing, y_channel=self.y_channel, **kw)


class _Recorder:
    def __init__(self, grid: Grid):
        self.grid = grid
        self.data = {k: [] for k in ["time", "b_basin", "b_north", "psi_N", "psi_S"]}
        self.ts = {k: [] for k in ["T_basin", "S_basin", "T_north", "S_north"]}
        self.channel = []
        self.y_channel = None
        self.forcing = {}

    def append(self, model: ChannelBasinModel, psi_N, psi_S, F):
        self.data["time"].append(model.t_years)
        self.data["b_basin"].append(model.b_basin.copy())
        self.data["b_north"].append(model.b_north.copy())
        self.data["psi_N"].append(psi_N)
        self.data["psi_S"].append(psi_S)
        if model.p.tracers == "ts":
            for column in ("basin", "north"):
                for name in ("T", "S"):
                    self.ts[f"{name}_{column}"].append(model.state[column][name].copy())
        if model.b_channel is not None:
            self.channel.append(model.b_channel.copy())
            self.y_channel = model.channel_y.copy()
        for k, v in F.items():
            self.forcing.setdefault(k, []).append(v)

    def finish(self) -> NVResults:
        arrays = {k: np.asarray(v, dtype=float) for k, v in self.data.items()}
        ts = {k: (np.asarray(v) if v else None) for k, v in self.ts.items()}
        forcing = {k: np.asarray(v, dtype=float) for k, v in self.forcing.items()}
        channel = np.asarray(self.channel) if self.channel else None
        return NVResults(z=self.grid.z_c.copy(), z_f=self.grid.z_f.copy(), forcing=forcing,
                         b_channel=channel, y_channel=self.y_channel, **arrays, **ts)
