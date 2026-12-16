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

from .column import Grid, advective_tendency, convective_adjustment, convective_adjustment_ts, implicit_mixing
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
from .parameters import G, S_REF, YEAR, NVParameters, buoyancy_from_ts, thermal_expansion

#: Forcing parameters evaluated every time step (all modes)
FORCING_NAMES = (
    "b_basin_surface", "b_north_surface", "north_buoyancy_flux", "tau", "b_channel_south",
    "T_basin_surface", "S_basin_surface", "T_north_surface", "S_north_surface",
    "T_channel_south", "S_channel_south", "salt_flux_basin", "salt_flux_north", "freshwater_flux_north",
    "global_temperature_anomaly", "salt_flux_channel", "aabw_salinity_excess",
    "b_subpolar_surface", "T_subpolar_surface", "S_subpolar_surface", "salt_flux_subpolar",
    "freshwater_flux_subpolar",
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
        #: columns with tracers: basin, north and (optionally) subpolar
        self.columns = ("basin", "north") + (("subpolar",) if p.subpolar_column else ())
        self.thermal_wind_subpolar = (ThermalWind(self.grid, p.f_subpolar, p.c_thermal_wind_subpolar)
                                      if p.subpolar_column else None)
        #: diffusivity at the faces of each column, m^2/s
        bottom = p.kappa_bottom * np.exp(-(self.grid.z_f + p.H) / p.h_bottom)
        self.kappa_f = {"basin": p.kappa_basin + bottom, "north": p.kappa_north + bottom}
        if p.subpolar_column:
            self.kappa_f["subpolar"] = p.kappa_subpolar + bottom
        self._cfl_warned = False
        #: surface restoring flux applied in the last step, {column: {tracer: flux}},
        #: in tracer units * m/s (per unit area)
        self.restoring_flux = {column: {} for column in self.columns}
        if p.channel_salt_box and p.tracers != "ts":
            raise ValueError("channel_salt_box needs tracers='ts'")
        #: salinity of the channel salt box (channel_salt_box), psu
        self.S_channel = None
        self.channel_box_volume = (p.channel_box_volume if p.channel_box_volume is not None
                                   else p.channel_width * p.channel_length * p.H)
        self._channel_salt_to_basin = 0.0  # psu m^3/s, set by tendencies()
        self._channel_restoring_flux = None
        self._channel_relax_flux = 0.0  # compensated box relaxation, psu m^3/s (set by tendencies)
        self._channel_relax_target = None  # set by switch_to_mixed_boundary_conditions
        if p.southern_heat_reservoir and p.tracers != "ts":
            raise ValueError("southern_heat_reservoir needs tracers='ts'")
        feedbacks = ("brine_per_south_degree", "channel_surface_per_south_degree", "aabw_T_per_south_degree",
                     "wind_per_south_degree")
        if any(getattr(p, f) for f in feedbacks) and not p.southern_heat_reservoir:
            raise ValueError("the southern feedbacks need southern_heat_reservoir=True")
        if p.brine_per_south_degree and not p.channel_salt_box:
            raise ValueError("brine_per_south_degree needs channel_salt_box=True")
        if p.channel_surface_per_south_degree and p.channel_surface != "flux":
            raise ValueError("channel_surface_per_south_degree needs channel_surface='flux'")
        #: southern heat-anomaly reservoir T_S', K (southern_heat_reservoir); None when off
        self.T_south = 0.0 if p.southern_heat_reservoir else None
        self._heat_ref = None  # (H_N, H_S) reference transports, set by start_south_heat_reservoir
        self._H_N = self._H_S = 0.0  # heat given by the basin to the northern columns / the channel, degC m^3/s
        self._seesaw_flux = 0.0  # f_s (H_N_ref - H_N) of the last step, degC m^3/s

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
            if p.subpolar_column:
                self.state["subpolar"] = {"b": F["b_subpolar_surface"] * ones}
        else:
            self.state = {
                "basin": {
                    "T": F["T_channel_south"] + (F["T_basin_surface"] - F["T_channel_south"]) * shape,
                    "S": F["S_channel_south"] + (F["S_basin_surface"] - F["S_channel_south"]) * shape,
                },
                "north": {"T": F["T_north_surface"] * ones, "S": F["S_north_surface"] * ones},
            }
            if p.subpolar_column:
                self.state["subpolar"] = {"T": F["T_subpolar_surface"] * ones, "S": F["S_subpolar_surface"] * ones}

    # ------------------------------------------------------------------
    @property
    def tracer_names(self):
        return ("b",) if self.p.tracers == "buoyancy" else ("T", "S")

    def _buoyancy(self, column: str) -> np.ndarray:
        c = self.state[column]
        return c["b"] if "b" in c else self.buoyancy_ts(c["T"], c["S"])

    def buoyancy_ts(self, T, S):
        """Buoyancy from T and S with the model's equation of state."""
        return buoyancy_from_ts(T, S, self.p.equation_of_state, self.p.eos_reference_depth)

    @property
    def b_basin(self) -> np.ndarray:
        """Basin buoyancy profile, m/s^2."""
        return self._buoyancy("basin")

    @property
    def b_north(self) -> np.ndarray:
        """Northern-column buoyancy profile, m/s^2."""
        return self._buoyancy("north")

    @property
    def b_subpolar(self) -> np.ndarray | None:
        """Subpolar-column buoyancy profile, m/s^2 (None without the subpolar column)."""
        return self._buoyancy("subpolar") if "subpolar" in self.state else None

    def _exchange_profile(self, total: float, depth: float | None) -> np.ndarray:
        """Two-way exchange at each level (m^3/s), proportional to exp(z/depth) (uniform if None)."""
        shape = np.ones(self.p.nz) if depth is None else np.exp(self.grid.z_c / depth)
        return total * shape / shape.sum()

    @property
    def exchange_per_level(self) -> np.ndarray:
        """Two-way basin-north exchange at each level (m^3/s); sums to ``north_exchange``."""
        return self._exchange_profile(self.p.north_exchange, self.p.north_exchange_depth)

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
        F["T_subpolar_surface"] += F["global_temperature_anomaly"]
        T_south = getattr(self, "T_south", None)  # absent in models pickled before the reservoir existed
        dTs = T_south if T_south is not None else 0.0  # southern anomaly seen by the feedbacks
        if dTs and p.wind_per_south_degree:
            # (d) Southern Ocean winds follow the southern anomaly
            lo, hi = p.wind_factor_bounds
            F["tau"] = F["tau"] * min(max(1.0 + p.wind_per_south_degree * dTs, lo), hi)
        if p.tracers == "ts":
            if dTs and p.aabw_T_per_south_degree:
                # (c) temperature of new AABW, not below the freezing point
                T = F["T_channel_south"] + p.aabw_T_per_south_degree * dTs
                F["T_channel_south"] = T if p.ocean_freezing_point is None else max(T, p.ocean_freezing_point)
            # salinity of new AABW: fixed, or from the channel salt box
            if p.channel_salt_box:
                F["S_channel_box"] = F["S_channel_south"] if self.S_channel is None else self.S_channel
                brine = p.aabw_brine_per_degree * max(-F["global_temperature_anomaly"], 0.0)
                if dTs and p.brine_per_south_degree:
                    # (a) a warmer Southern Ocean has less sea ice, so less brine: the whole AABW
                    # salinity excess changes, and it never becomes negative
                    excess = F["aabw_salinity_excess"] + brine - p.brine_per_south_degree * dTs
                    F["S_aabw"] = F["S_channel_box"] + max(excess, 0.0)
                else:
                    F["S_aabw"] = F["S_channel_box"] + F["aabw_salinity_excess"] + brine
            else:
                F["S_aabw"] = F["S_channel_south"]
            F["b_channel_south"] = float(self.buoyancy_ts(F["T_channel_south"], F["S_aabw"]))
        if T_south is not None:
            F["T_south"] = T_south
        if p.b_channel_north is not None:
            F["b_channel_north"] = evaluate(p.b_channel_north, t_years)
        elif p.tracers == "buoyancy":
            F["b_channel_north"] = F["b_basin_surface"]
        elif initial:
            F["b_channel_north"] = float(self.buoyancy_ts(F["T_basin_surface"], F["S_basin_surface"]))
        else:
            F["b_channel_north"] = float(self.b_basin[0])
        return F

    def overturning(self, F: dict | None = None, parts: bool = False):
        """Return ``(psi_N, psi_S)`` at the faces for the current state, m^3/s.

        psi_N is the total northern overturning (northern + subpolar column). With
        ``parts=True`` the first item is instead ``{column: psi}`` for the northern
        sinking columns.
        """
        p = self.p
        F = F if F is not None else self.forcing(self.t_years)
        b_basin = self.b_basin
        psi_parts = {"north": self.thermal_wind(b_basin, self.b_north)}
        if self.thermal_wind_subpolar is not None:
            psi_parts["subpolar"] = self.thermal_wind_subpolar(b_basin, self.b_subpolar)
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
        if parts:
            return psi_parts, psi_S
        return sum(psi_parts.values()), psi_S

    def sea_ice_factor(self, column: str = "north") -> float:
        """Damping of the heat loss of a sinking column by sea ice, exp(-c max(T_f - T_top, 0)^4) (1 = no ice)."""
        p = self.p
        if not (getattr(p, f"{column}_sea_ice") and p.tracers == "ts"):
            return 1.0
        cold = max(p.sea_ice_freezing_temperature - float(self.state[column]["T"][0]), 0.0)
        return math.exp(-p.sea_ice_coefficient * cold**4)

    def channel_target(self, F: dict) -> np.ndarray:
        """Channel surface buoyancy target b*(y) at the channel cell centres.

        Linear from b_channel_south to b_channel_north; with ``channel_surface_per_south_degree``
        c the southern anomaly adds c g alpha_T T_S' w(y) (feedback (b)), with w = 4 eta (1 - eta),
        eta = y/L_c: largest at mid-channel and zero at both ends, so the fixed end values
        (new AABW in the south, the basin surface in the north) stay continuous. alpha_T is that
        of the model's EOS at the mean of the new-AABW and top-basin T and S.
        """
        p = self.p
        # keep this operation order: it fixes the rounding of all runs with the flux surface
        b = F["b_channel_south"] + (F["b_channel_north"] - F["b_channel_south"]) * self.channel_y / p.channel_length
        c, dTs = p.channel_surface_per_south_degree, F.get("T_south", 0.0)
        if c and dTs:
            T_mid = 0.5 * (F["T_channel_south"] + float(self.state["basin"]["T"][0]))
            S_mid = 0.5 * (F["S_aabw"] + float(self.state["basin"]["S"][0]))
            alpha = thermal_expansion(T_mid, S_mid, p.equation_of_state, reference_depth=p.eos_reference_depth)
            eta = self.channel_y / p.channel_length
            b = b + c * G * alpha * dTs * 4.0 * eta * (1.0 - eta)
        return b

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
    def tendencies(self, psi_N, psi_S, F, psi_parts: dict | None = None):
        """Advective and surface-flux tendencies.

        ``psi_parts`` gives the overturning of each northern sinking column
        (``{"north": ..., "subpolar": ...}``); without it all of psi_N belongs to
        the northern column. Returns ``{column: {tracer: d(tracer)/dt}}`` (tracer
        units per second).
        """
        p, dz = self.p, self.grid.dz
        bB = self.b_basin
        basin = self.state["basin"]
        psi_parts = psi_parts if psi_parts is not None else {"north": psi_N}
        area = {"basin": p.basin_area, "north": p.north_area, "subpolar": p.subpolar_area}

        # Volume transports (shared by all tracers)
        W_basin = sum(psi_parts.values()) - psi_S  # upward transport at basin faces
        u_south = psi_S[1:] - psi_S[:-1]  # inflow from the channel into each basin cell
        #: for each sinking column: inflow from it into the basin, its upward transport, inflow from the basin
        links = {c: (-(psi[1:] - psi[:-1]), -psi, psi[1:] - psi[:-1]) for c, psi in psi_parts.items()}
        self._check_cfl(W_basin, u_south, links)

        # AABW entry level: inflow there has the properties of new AABW
        k_aabw = aabw_entry_cell(self.grid, bB, F["b_channel_south"])
        aabw_inflow = k_aabw > 0 and u_south[k_aabw] > 0.0
        aabw_value = {"b": F["b_channel_south"], "T": F["T_channel_south"], "S": F.get("S_aabw")}

        # two-way exchanges (pairs of columns, profile)
        exchanges = []
        if p.north_exchange > 0.0:
            exchanges.append(("basin", "north", self.exchange_per_level))
        if "subpolar" in psi_parts and p.subpolar_exchange > 0.0:
            exchanges.append(("basin", "subpolar", self._exchange_profile(p.subpolar_exchange, p.subpolar_exchange_depth)))
        if "subpolar" in psi_parts and p.nordic_exchange > 0.0:
            exchanges.append(("north", "subpolar", self._exchange_profile(p.nordic_exchange, p.nordic_exchange_depth)))

        tend = {c: {} for c in self.columns}
        for name in self.tracer_names:
            cB = basin[name]
            # Channel water keeps its properties along isopycnals. In buoyancy
            # mode b is limited to the range of channel surface buoyancies.
            if name == "b":
                c_in_south = np.clip(cB, F["b_channel_south"], F["b_channel_north"])
            else:
                c_in_south = cB.copy()
            if name == "S" and self.S_channel is not None and p.channel_box_upper_return:
                c_in_south[:] = self.S_channel  # channel inflow leaves the box with S_c
            if aabw_inflow:
                c_in_south[k_aabw] = aabw_value[name]
            lateral = [(u_south, c_in_south)] + [(links[c][0], self.state[c][name]) for c in psi_parts]
            tend["basin"][name] = advective_tendency(cB, W_basin, lateral, p.basin_area * dz)
            for c in psi_parts:
                _, W_c, u_in = links[c]
                tend[c][name] = advective_tendency(self.state[c][name], W_c, [(u_in, cB)], area[c] * dz)
            if name == "S":
                # salt carried from the channel into the basin (same upwind form as above)
                self._channel_salt_to_basin = float(np.sum(np.where(u_south > 0.0, u_south * c_in_south, u_south * cB)))
            if name == "T" and p.southern_heat_reservoir:
                # heat the basin gives to the channel and to the northern sinking columns (same
                # upwind forms as above, plus the basin-column exchanges), degC m^3/s
                self._H_S = -float(np.sum(np.where(u_south > 0.0, u_south * c_in_south, u_south * cB)))
                H_N = 0.0
                for c in psi_parts:
                    u_in, cC = links[c][2], self.state[c][name]
                    H_N += float(np.sum(np.where(u_in > 0.0, u_in * cB, u_in * cC)))
                for a, b, q in exchanges:
                    if a == "basin":
                        H_N += float(np.sum(q * (cB - self.state[b][name])))
                self._H_N = H_N
            for a, b, q in exchanges:
                ca, cb = self.state[a][name], self.state[b][name]
                tend[a][name] += q * (cb - ca) / (area[a] * dz)
                tend[b][name] += q * (ca - cb) / (area[b] * dz)

        # Surface fluxes into the top cells
        if p.tracers == "buoyancy":
            tend["north"]["b"][0] += F["north_buoyancy_flux"] / dz
        else:
            for c in psi_parts:
                hosing = -S_REF * F[f"freshwater_flux_{c}"] / area[c]
                tend[c]["S"][0] += (F[f"salt_flux_{c}"] + hosing) / dz
                if p.compensate_hosing:
                    tend["basin"]["S"][0] += S_REF * F[f"freshwater_flux_{c}"] / p.basin_area / dz
            tend["basin"]["S"][0] += F["salt_flux_basin"] / dz
            # compensated weak relaxation of the channel salt box (mixed BCs)
            self._channel_relax_flux = 0.0
            if (self.S_channel is not None and self._channel_relax_target is not None
                    and not math.isinf(p.tau_relax_S_channel)):
                if p.tau_relax_S_channel < 10 * p.dt:
                    raise ValueError("tau_relax_S_channel must be at least 10 time steps (explicit relaxation)")
                self._channel_relax_flux = (self.channel_box_volume * (self._channel_relax_target - self.S_channel)
                                            / p.tau_relax_S_channel)
                tend["basin"]["S"][0] -= self._channel_relax_flux / p.basin_area / dz
            # thermal bipolar seesaw: the southern reservoir gains f_s (H_N_ref - H_N), taken
            # from the top basin cell when compensated
            self._seesaw_flux = 0.0
            if p.southern_heat_reservoir and getattr(self, "_heat_ref", None) is not None:
                self._seesaw_flux = p.seesaw_fraction * (self._heat_ref[0] - self._H_N)
                if p.seesaw_compensate:
                    tend["basin"]["T"][0] -= self._seesaw_flux / p.basin_area / dz
        return tend

    def _check_cfl(self, W_basin, u_south, links):
        if self._cfl_warned:
            return
        p, dz = self.p, self.grid.dz
        area = {"north": p.north_area, "subpolar": p.subpolar_area}
        c_basin = (np.abs(W_basin[:-1]) + np.abs(W_basin[1:]) + np.abs(u_south)
                   + sum(np.abs(u_out) for u_out, _, _ in links.values())).max() / (p.basin_area * dz)
        c_cols = [(np.abs(W[:-1]) + np.abs(W[1:]) + np.abs(u_in)).max() / (area[c] * dz) for c, (_, W, u_in) in links.items()]
        cfl = p.dt * max([c_basin] + c_cols)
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
            if column != "basin" and getattr(p, f"{column}_sea_ice"):
                tau = tau / self.sea_ice_factor(column)
            return F[f"T_{column}_surface"], tau
        return F[f"S_{column}_surface"], getattr(p, f"tau_restore_S_{column}")

    def step(self):
        """Advance by one time step. Returns ``(psi_N, psi_S, F)`` used for the step."""
        p, dz = self.p, self.grid.dz
        F = self.forcing(self.t_years)
        psi_parts, psi_S = self.overturning(F, parts=True)
        psi_N = sum(psi_parts.values())
        tend = self.tendencies(psi_N, psi_S, F, psi_parts)
        b_basin_old = self.b_basin

        for column in self.columns:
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
                if p.ocean_freezing_point is not None:
                    # sea water cannot cool below freezing (sea ice forms instead)
                    c["T"] = np.maximum(c["T"], p.ocean_freezing_point)
                # iterated: with the nonlinear EOS a mixed block can be denser than the
                # linear mean of b (cabbeling), see convective_adjustment_ts
                _, c["T"], c["S"] = convective_adjustment_ts(c["T"], c["S"], self.buoyancy_ts)
        if self.S_channel is not None:
            self._step_channel_salt(F)
        if p.southern_heat_reservoir and getattr(self, "_heat_ref", None) is not None:
            self._step_south_heat()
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
        S = self.S_channel + p.dt * (F["salt_flux_channel"] - self._channel_salt_to_basin + self._channel_relax_flux) / V
        tau = p.tau_restore_S_channel
        if math.isinf(tau):
            self._channel_restoring_flux = 0.0
        else:
            target = F["S_channel_south"]
            S = (S + p.dt / tau * target) / (1.0 + p.dt / tau)
            self._channel_restoring_flux = V * (target - S) / tau
        self.S_channel = float(S)

    @property
    def south_reservoir_volume(self) -> float:
        """Volume V_S of the southern heat reservoir, m^3."""
        p = self.p
        return p.south_reservoir_volume if p.south_reservoir_volume is not None else p.channel_width * p.channel_length * p.H

    def _step_south_heat(self):
        """V_S dT_S'/dt = f_s (H_N_ref - H_N) + (H_S - H_S_ref) - V_S T_S'/tau (damping implicit)."""
        p = self.p
        source = self._seesaw_flux + (self._H_S - self._heat_ref[1])
        self.T_south = float((self.T_south + p.dt * source / self.south_reservoir_volume)
                             / (1.0 + p.dt / p.tau_south_heat))

    def start_south_heat_reservoir(self, T_south: float = 0.0, reference: tuple | None = None) -> tuple:
        """Start the southern heat reservoir from the current state (southern_heat_reservoir=True).

        By default the reference transports (H_N, H_S) become those of the current state, so
        T_S' is driven only by later anomalies. In a noisy run the mean transports differ from
        those of the noise-free state (stadials lower H_N), which gives T_S' a constant offset
        of about f_s mean(H_N_ref - H_N) tau / V_S; pass ``reference = (H_N, H_S)``, e.g. the
        means of a diagnostic run, to measure anomalies from the noisy climate instead.
        Called by switch_to_mixed_boundary_conditions; call it directly for a model pickled
        before the reservoir existed. Returns the references.
        """
        if not self.p.southern_heat_reservoir:
            raise ValueError("set southern_heat_reservoir=True first")
        self.T_south = float(T_south)  # before the forcing, which the feedbacks read
        self._seesaw_flux = 0.0
        F = self.forcing(self.t_years)
        parts, psi_S = self.overturning(F, parts=True)
        self._heat_ref = None
        self.tendencies(sum(parts.values()), psi_S, F, parts)  # sets _H_N and _H_S for this state
        self._heat_ref = (self._H_N, self._H_S) if reference is None else (float(reference[0]), float(reference[1]))
        return self._heat_ref

    @property
    def total_heat(self) -> float:
        """Heat content of the columns (+ the southern reservoir), degC m^3 (T/S mode)."""
        dz, p = self.grid.dz, self.p
        area = {"basin": p.basin_area, "north": p.north_area, "subpolar": p.subpolar_area}
        total = sum(area[c] * self.state[c]["T"].sum() for c in self.columns) * dz
        if getattr(self, "T_south", None) is not None:
            total += self.south_reservoir_volume * self.T_south
        return float(total)

    @property
    def total_salt(self) -> float:
        """Salt content of basin + north (+ subpolar column, + channel box), psu m^3 (T/S mode)."""
        dz, p = self.grid.dz, self.p
        area = {"basin": p.basin_area, "north": p.north_area, "subpolar": p.subpolar_area}
        total = sum(area[c] * self.state[c]["S"].sum() for c in self.columns) * dz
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
                psi_parts, psi_S = self.overturning(F, parts=True)
                if getattr(self, "T_south", None) is not None:
                    # heat transports of this state (the values of the last step belong to the
                    # state before it); every quantity set here is recomputed by the next step
                    self.tendencies(sum(psi_parts.values()), psi_S, F, psi_parts)
                    F["H_N"], F["H_S"] = self._H_N, self._H_S
                rec.append(self, sum(psi_parts.values()), psi_S, F, psi_parts.get("subpolar"))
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
        flux = {column: float(self.restoring_flux[column]["S"]) for column in self.columns}
        if self.S_channel is not None:
            flux["channel"] = float(self._channel_restoring_flux)  # total, psu m^3/s
        return flux

    def switch_to_mixed_boundary_conditions(self) -> dict:
        """Replace salinity restoring by the fixed salt flux it supplies now.

        Call this after a spin-up to steady state (T/S mode). Temperature
        stays restored, salinity gets a fixed flux: the classic mixed
        boundary conditions used for hosing experiments. The diagnosed
        fluxes are added to ``salt_flux_basin`` / ``salt_flux_north`` (and
        ``salt_flux_subpolar``, ``salt_flux_channel`` when those are active; they
        must be plain numbers) and returned.
        """
        flux = self.surface_salt_restoring_flux()
        p = self.p
        names = ["salt_flux_basin", "salt_flux_north", "salt_flux_channel", "salt_flux_subpolar"]
        if any(callable(getattr(p, n)) for n in names):
            raise ValueError("salt_flux_basin/north/channel/subpolar must be numbers to switch boundary conditions")
        if "channel" in flux:
            p = p.copy(salt_flux_channel=p.salt_flux_channel + flux["channel"], tau_restore_S_channel=math.inf)
            # target of the optional weak relaxation (tau_relax_S_channel), which may
            # also be switched on later through m.p
            self._channel_relax_target = self.S_channel
        if "subpolar" in flux:
            p = p.copy(salt_flux_subpolar=p.salt_flux_subpolar + flux["subpolar"], tau_restore_S_subpolar=math.inf)
        self.p = p.copy(
            salt_flux_basin=p.salt_flux_basin + flux["basin"],
            salt_flux_north=p.salt_flux_north + flux["north"],
            tau_restore_S_basin=math.inf,
            tau_restore_S_north=math.inf,
        )
        if self.p.southern_heat_reservoir:
            self.start_south_heat_reservoir()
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
    #: subpolar column (subpolar_column=True): its overturning (part of psi_N) and profiles
    psi_subpolar: np.ndarray | None = None
    b_subpolar: np.ndarray | None = None
    T_subpolar: np.ndarray | None = None
    S_subpolar: np.ndarray | None = None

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
    def amoc_north(self) -> np.ndarray:
        """Maximum of the overturning of the northern (Nordic) column alone, m^3/s."""
        psi = self.psi_N if self.psi_subpolar is None else self.psi_N - self.psi_subpolar
        return psi.max(axis=1)

    @property
    def amoc_subpolar(self) -> np.ndarray | None:
        """Maximum of the subpolar overturning, m^3/s (None without the subpolar column)."""
        return None if self.psi_subpolar is None else self.psi_subpolar.max(axis=1)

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
              ("time", "b_basin", "b_north", "psi_N", "psi_S", "T_basin", "S_basin", "T_north", "S_north", "b_channel",
               "psi_subpolar", "b_subpolar", "T_subpolar", "S_subpolar")}
        forcing = {k: np.concatenate([v, other.forcing[k]]) for k, v in self.forcing.items() if k in other.forcing}
        return NVResults(z=self.z, z_f=self.z_f, forcing=forcing, y_channel=self.y_channel, **kw)


class _Recorder:
    def __init__(self, grid: Grid):
        self.grid = grid
        self.data = {k: [] for k in ["time", "b_basin", "b_north", "psi_N", "psi_S"]}
        self.ts = {k: [] for k in ["T_basin", "S_basin", "T_north", "S_north", "T_subpolar", "S_subpolar"]}
        self.subpolar = {k: [] for k in ["psi_subpolar", "b_subpolar"]}
        self.channel = []
        self.y_channel = None
        self.forcing = {}

    def append(self, model: ChannelBasinModel, psi_N, psi_S, F, psi_subpolar=None):
        self.data["time"].append(model.t_years)
        self.data["b_basin"].append(model.b_basin.copy())
        self.data["b_north"].append(model.b_north.copy())
        self.data["psi_N"].append(psi_N)
        self.data["psi_S"].append(psi_S)
        if psi_subpolar is not None:
            self.subpolar["psi_subpolar"].append(psi_subpolar)
            self.subpolar["b_subpolar"].append(model.b_subpolar.copy())
        if model.p.tracers == "ts":
            for column in model.columns:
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
        ts.update({k: (np.asarray(v) if v else None) for k, v in self.subpolar.items()})
        forcing = {k: np.asarray(v, dtype=float) for k, v in self.forcing.items()}
        channel = np.asarray(self.channel) if self.channel else None
        return NVResults(z=self.grid.z_c.copy(), z_f=self.grid.z_f.copy(), forcing=forcing,
                         b_channel=channel, y_channel=self.y_channel, **arrays, **ts)
