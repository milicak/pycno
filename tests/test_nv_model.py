"""Tests for the channel-basin model (pycno.nv). Run: python -m unittest discover tests"""

import math
import os
import sys
import unittest

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

from pycno.nv import ChannelBasinModel, NVParameters  # noqa: E402
from pycno.nv.column import Grid, advective_tendency, convective_adjustment, implicit_mixing  # noqa: E402
from pycno.nv.forcing import Constant, Pulses, Ramp, RedNoise, Sinusoid  # noqa: E402
from pycno.nv.overturning import (  # noqa: E402
    ThermalWind,
    channel_streamfunction,
    channel_surface_step,
    ekman_taper,
    isopycnal_slope,
    mean_wind_stress,
    visbeck_diffusivity,
)

SV = 1e6


class ColumnNumerics(unittest.TestCase):
    def setUp(self):
        self.grid = Grid(4000.0, 40)
        self.rng = np.random.default_rng(0)

    def _consistent_transports(self):
        """Random streamfunctions -> W and lateral transports satisfying continuity."""
        nz = self.grid.nz
        psi_S = np.r_[0.0, self.rng.normal(0, 5 * SV, nz - 1), 0.0]
        psi_N = np.r_[0.0, self.rng.normal(0, 5 * SV, nz - 1), 0.0]
        W = psi_N - psi_S
        u_S = psi_S[1:] - psi_S[:-1]
        u_N = -(psi_N[1:] - psi_N[:-1])
        return W, u_S, u_N

    def test_uniform_buoyancy_stays_uniform(self):
        W, u_S, u_N = self._consistent_transports()
        b = np.full(self.grid.nz, 0.01)
        tend = advective_tendency(b, W, [(u_S, b), (u_N, b)], 1e14 * self.grid.dz)
        np.testing.assert_allclose(tend, 0.0, atol=1e-25)

    def test_diffusion_conserves_and_restoring_relaxes(self):
        b = self.rng.random(self.grid.nz)
        kf = np.full(self.grid.nz + 1, 1e-4)
        b1 = implicit_mixing(b, 1e9, self.grid.dz, kf)
        self.assertAlmostEqual(b1.sum(), b.sum(), places=10)
        b2 = implicit_mixing(b, 1e12, self.grid.dz, 100 * kf, restore_target=2.0, restore_time=1e3)
        np.testing.assert_allclose(b2, 2.0, rtol=1e-3)

    def test_convective_adjustment(self):
        b = self.rng.random(self.grid.nz)
        out = convective_adjustment(b)
        self.assertAlmostEqual(out.sum(), b.sum(), places=12)
        self.assertTrue(np.all(np.diff(out) <= 1e-15))  # b non-increasing with depth
        stable = np.sort(b)[::-1]
        np.testing.assert_array_equal(convective_adjustment(stable), stable)


class Overturning(unittest.TestCase):
    def setUp(self):
        self.grid = Grid(4000.0, 80)

    def test_thermal_wind_analytic(self):
        """Constant db: psi = -(c db / 2f) z (z + H)."""
        f, c, db = 1.2e-4, 1.0, 0.005
        tw = ThermalWind(self.grid, f, c)
        psi = tw(np.full(self.grid.nz, db), np.zeros(self.grid.nz))
        z = self.grid.z_f
        exact = -(c * db / (2 * f)) * z * (z + self.grid.H)
        np.testing.assert_allclose(psi, exact, rtol=1e-8, atol=1e-3)
        self.assertGreater(psi.max(), 0)  # light basin -> positive AMOC

    def test_channel_signs(self):
        """Upper cell positive (Ekman wins), abyssal cell negative (eddies win)."""
        z = self.grid.z_c
        b = 0.03 * np.exp(z / 800.0)
        kw = dict(tau=0.1, rho0=1027.0, f=1e-4, K_gm=800.0, width=1e7, length=2e6, b_south=0.0, b_north=0.03)
        psi = channel_streamfunction(self.grid, b, **kw)
        self.assertEqual(psi[0], 0.0)
        self.assertEqual(psi[-1], 0.0)
        self.assertGreater(psi[1], 0.0)
        self.assertLess(psi[-2], 0.0)
        # isopycnals denser than any surface water carry no residual
        psi_dense = channel_streamfunction(self.grid, b - 0.01, **kw)
        self.assertTrue(np.all(psi_dense[1:-1][self.grid.centres_to_faces(b - 0.01)[1:-1] < 0] == 0.0))
        # no wind and no eddies -> no flow
        self.assertTrue(np.all(channel_streamfunction(self.grid, b, **dict(kw, tau=0.0, K_gm=0.0)) == 0.0))

    def test_visbeck_diffusivity(self):
        """K = alpha l^2 N |s|, bounded; reduces to a constant-K psi_S when K is uniform."""
        g = self.grid
        db = 1e-3  # buoyancy change per cell -> uniform N^2 = db/dz
        b = 0.05 - db * np.arange(g.nz)
        slope = np.full(g.nz + 1, 1e-3)
        K = visbeck_diffusivity(g, b, slope, alpha=0.015, length=1.5e5, K_min=0.0, K_max=1e9)
        np.testing.assert_allclose(K, 0.015 * 1.5e5**2 * np.sqrt(db / g.dz) * 1e-3)
        Kb = visbeck_diffusivity(g, b, slope, alpha=0.015, length=1.5e5, K_min=50.0, K_max=100.0)
        self.assertTrue(np.all(Kb == 100.0))
        # unstratified -> lower bound
        self.assertTrue(np.all(visbeck_diffusivity(g, np.zeros(g.nz), slope, alpha=0.015, length=1.5e5,
                                                   K_min=50.0, K_max=5000.0) == 50.0))
        # array K equal to the scalar gives the same psi_S
        z = g.z_c
        bb = 0.03 * np.exp(z / 800.0)
        kw = dict(tau=0.1, rho0=1027.0, f=1e-4, width=1e7, length=2e6, b_south=0.0, b_north=0.03)
        s = isopycnal_slope(g, bb, length=2e6, b_south=0.0, b_north=0.03)
        np.testing.assert_allclose(channel_streamfunction(g, bb, K_gm=np.full(g.nz + 1, 800.0), slope=s, **kw),
                                   channel_streamfunction(g, bb, K_gm=800.0, **kw))

    def test_channel_surface_step(self):
        """Implicit upwind step: fast restoring -> target; steady state balances advection and flux."""
        n, L = 40, 2e6
        dy = L / n
        y = (np.arange(n) + 0.5) * dy
        target = 0.03 * y / L
        kw = dict(dy=dy, b_south=0.0, b_north=0.03, width=1e7, mixed_layer_depth=50.0)
        transport = np.full(n, 5e6)  # northward everywhere
        b = channel_surface_step(np.zeros(n), transport, target, dt=1e9, restore_time=1.0, **kw)
        np.testing.assert_allclose(b, target, atol=1e-9)
        # iterate to a steady state with slow restoring: v db/dy = (b* - b)/tau_s
        b = target.copy()
        for _ in range(400):
            b = channel_surface_step(b, transport, target, dt=3e6, restore_time=1e7, **kw)
        v = 5e6 / (1e7 * 50.0)
        resid = -v * np.diff(np.concatenate([[0.0], b])) / dy + (target - b) / 1e7
        self.assertLess(np.abs(resid).max(), 1e-12)
        self.assertTrue(np.all(b <= target + 1e-12))  # northward flow brings denser water: b_s < b*

    def test_wind_profile_and_ekman_tapers(self):
        """Outcrop-to-edge mean wind stress and PyMOC-form Ekman tapers."""
        L = 2e6
        y_o = np.linspace(0, L, 11)
        np.testing.assert_allclose(mean_wind_stress(0.1, lambda e: np.ones_like(e), y_o, L), 0.1)
        # linear shape 2*eta (mean 1): mean over [eta_o, 1] = 1 + eta_o
        np.testing.assert_allclose(mean_wind_stress(0.1, lambda e: 2 * e, y_o, L), 0.1 * (1 + y_o / L), rtol=1e-6)
        z = self.grid.z_f
        top = ekman_taper(z, 4000.0, top_depth=100.0)
        self.assertEqual(top[0], 0.0)
        self.assertTrue(np.all(top[-z >= 100] == 1.0))
        sill = ekman_taper(z, 4000.0, sill_height=1500.0)
        self.assertAlmostEqual(sill[-1], 0.0)
        self.assertTrue(np.all(sill[-z <= 2500] == 1.0))
        # uniform profile and no tapers reproduce the plain closure
        b = 0.03 * np.exp(self.grid.z_c / 800.0)
        kw = dict(tau=0.1, rho0=1027.0, f=1e-4, K_gm=800.0, width=1e7, length=2e6, b_south=0.0, b_north=0.03)
        np.testing.assert_allclose(channel_streamfunction(self.grid, b, tau_profile=lambda e: 1 + 0 * e, **kw),
                                   channel_streamfunction(self.grid, b, **kw))

    def test_channel_matches_pymoc(self):
        """psi_S agrees with PyMOC's Psi_SO for identical inputs (uniform tau, Ekman tapers)."""
        try:
            from pymoc.modules import Psi_SO
        except ImportError:
            self.skipTest("PyMOC not installed")
        g = self.grid
        b = 0.03 * np.exp(g.z_c / 700.0)
        b_f = g.centres_to_faces(b)
        y = np.linspace(0, 2e6, 201)
        for HEk, Hs in [(None, None), (200.0, 1000.0)]:
            ours = channel_streamfunction(g, b, tau=0.1, rho0=1027.0, f=1e-4, K_gm=800.0, width=1e7, length=2e6,
                                          b_south=0.0, b_north=0.035, min_outcrop_distance=1e-9,
                                          ekman_taper_depth=HEk, sill_height=Hs)
            so = Psi_SO(z=g.z_f[::-1].copy(), y=y, b=b_f[::-1].copy(), bs=0.035 * y / 2e6, tau=0.1, f=1e-4, rho=1027.0,
                        L=1e7, KGM=800.0, smax=1e9, HEk=HEk, Hsill=Hs)
            so.solve()
            np.testing.assert_allclose(ours[1:-1] / 1e6, so.Psi[::-1][1:-1], atol=1e-6)


class TransitionCounting(unittest.TestCase):
    def test_two_thresholds_ignore_short_dips(self):
        from pycno.nv.plotting import count_transitions

        series = np.array([15, 12, 4, 12, 15, 1, 0, 2, 5, 0, 10, 14, 2])  # Sv
        self.assertEqual(count_transitions(series), (2, 1))


class Forcing(unittest.TestCase):
    def test_building_blocks(self):
        f = Constant(1.0) + Sinusoid(0.5, period=100.0) + Pulses([(10, 20)], 2.0)
        self.assertAlmostEqual(f(0.0), 1.0)
        self.assertAlmostEqual(f(25.0), 1.5)
        self.assertAlmostEqual(f(15.0), 1.0 + 0.5 * math.sin(2 * math.pi * 0.15) + 2.0)
        r = Ramp(0, 10, 0.0, 1.0)
        self.assertEqual([r(-1), r(5), r(20)], [0.0, 0.5, 1.0])
        n = RedNoise(std=1.0, tau=10.0, seed=3, length_years=20000)
        self.assertAlmostEqual(np.std(n.series), 1.0, delta=0.15)
        self.assertEqual(n(3.2), RedNoise(std=1.0, tau=10.0, seed=3, length_years=20000)(3.7))


class CoupledModel(unittest.TestCase):
    def test_buoyancy_conserved_without_surface_forcing(self):
        """No channel, no restoring, no flux: basin + north buoyancy content is conserved."""
        p = NVParameters(nz=40, tau=0.0, K_gm=0.0, tau_restore_basin=math.inf, tau_restore_north=math.inf,
                         north_exchange=5 * SV)
        m = ChannelBasinModel(p)
        total = lambda: p.basin_area * m.b_basin.sum() + p.north_area * m.b_north.sum()  # noqa: E731
        t0 = total()
        m.run(200)
        self.assertAlmostEqual(total() / t0, 1.0, places=10)

    def test_separate_column_diffusivities(self):
        """kappa_basin and kappa_north act on their own column; buoyancy stays conserved."""
        p = NVParameters(nz=40, tau=0.0, K_gm=0.0, tau_restore_basin=math.inf, tau_restore_north=math.inf,
                         kappa_basin=1e-4, kappa_north=1e-5)
        m = ChannelBasinModel(p)
        np.testing.assert_allclose(m.kappa_f["basin"], 1e-4)
        np.testing.assert_allclose(m.kappa_f["north"], 1e-5)
        total = lambda: p.basin_area * m.b_basin.sum() + p.north_area * m.b_north.sum()  # noqa: E731
        t0 = total()
        m.run(200)
        self.assertAlmostEqual(total() / t0, 1.0, places=10)

    def test_visbeck_closure_runs(self):
        """The Visbeck option gives a stable two-cell circulation."""
        res = ChannelBasinModel(NVParameters(nz=40, eddy_closure="visbeck")).run(800)
        self.assertTrue(5 * SV < res.amoc[-1] < 30 * SV)
        self.assertGreater(res.so_upper_cell[-1], 1 * SV)
        self.assertTrue(np.all(np.isfinite(res.psi_S)))

    def test_flux_channel_surface(self):
        """channel_surface='flux': fast coupling reproduces the prescribed case; results store b_s."""
        base = ChannelBasinModel(NVParameters(nz=40)).run(300)
        fast = ChannelBasinModel(NVParameters(nz=40, channel_surface="flux", channel_restore_time=3600.0)).run(300)
        self.assertLess(abs(fast.amoc[-1] - base.amoc[-1]), 0.02 * SV)
        slow = ChannelBasinModel(NVParameters(nz=40, channel_surface="flux", channel_restore_time=720 * 86400.0))
        res = slow.run(300)
        self.assertEqual(res.b_channel.shape, (len(res.time), 40))
        self.assertTrue(np.all(np.isfinite(res.psi_S)))
        self.assertLess(res.so_upper_cell[-1], base.so_upper_cell[-1] + 1 * SV)

    def test_sea_ice_and_global_cooling(self):
        """Global anomaly shifts both T targets; sea ice weakens northern restoring only below T_f."""
        m = ChannelBasinModel(NVParameters(tracers="ts", nz=40, north_sea_ice=True, global_temperature_anomaly=-1.5))
        F = m.forcing(0.0)
        self.assertAlmostEqual(F["T_basin_surface"], 18.0 - 1.5)
        self.assertAlmostEqual(F["T_north_surface"], 2.0 - 1.5)
        m.state["north"]["T"][0] = 5.0
        self.assertEqual(m.sea_ice_factor(), 1.0)
        m.state["north"]["T"][0] = 0.5  # 3 K below T_f = 3.5
        self.assertAlmostEqual(m.sea_ice_factor(), np.exp(-0.006 * 3.0**4))
        _, tau = m._restoring("north", "T", F)
        self.assertAlmostEqual(tau, m.p.tau_restore_north / np.exp(-0.006 * 81))

    def test_roquet_equation_of_state(self):
        """Simplified nonlinear EOS: b(0,35) = 0, thermal expansion small in cold water, model runs."""
        from pycno.nv.parameters import buoyancy_from_ts, thermal_expansion
        self.assertAlmostEqual(float(buoyancy_from_ts(0.0, 35.0, "roquet")), 0.0)
        self.assertTrue(5e-5 < thermal_expansion(0.0, 35.0, "roquet") < 8e-5)
        self.assertTrue(2.2e-4 < thermal_expansion(18.0, 35.0, "roquet") < 2.6e-4)
        self.assertAlmostEqual(thermal_expansion(5.0, 35.0, "linear"), 2e-4)
        res = ChannelBasinModel(NVParameters(tracers="ts", nz=40, equation_of_state="roquet")).run(500)
        self.assertTrue(5 * SV < res.amoc[-1] < 30 * SV)

    def test_roquet_reference_depth(self):
        """Thermobaricity: at a deep reference, cold fresh AABW becomes denser than warm salty NADW."""
        from pycno.nv.parameters import buoyancy_from_ts
        aabw, nadw = (0.0, 34.7), (3.0, 35.05)
        self.assertAlmostEqual(float(buoyancy_from_ts(0.0, 35.0, "roquet", 2000.0)), 0.0)
        self.assertGreater(buoyancy_from_ts(*aabw, "roquet", 0.0), buoyancy_from_ts(*nadw, "roquet", 0.0))
        self.assertLess(buoyancy_from_ts(*aabw, "roquet", 2000.0), buoyancy_from_ts(*nadw, "roquet", 2000.0))
        m = ChannelBasinModel(NVParameters(tracers="ts", equation_of_state="roquet", eos_reference_depth=2000.0))
        self.assertAlmostEqual(float(m.buoyancy_ts(*aabw)), float(buoyancy_from_ts(*aabw, "roquet", 2000.0)))

    def test_default_spinup(self):
        """Default configuration: three-cell circulation with plausible magnitudes."""
        res = ChannelBasinModel(NVParameters(nz=40)).run(1500)
        self.assertTrue(10 * SV < res.amoc[-1] < 25 * SV)
        self.assertTrue(2 * SV < res.so_upper_cell[-1] < 15 * SV)
        self.assertTrue(1 * SV < res.aabw[-1] < 15 * SV)
        self.assertLess(abs(res.amoc[-1] - res.amoc[-50]), 0.05 * SV)  # near steady
        self.assertTrue(np.all(np.diff(res.b_basin[-1]) <= 1e-15))  # statically stable

    def test_northern_freshening_weakens_amoc(self):
        m = ChannelBasinModel(NVParameters(nz=40))
        base = m.run(1000).amoc[-1]
        m.p = m.p.copy(north_buoyancy_flux=1e-8)
        self.assertLess(m.run(300).amoc[-1], base)


class TSMode(unittest.TestCase):
    """T/S mode: consistency with buoyancy mode, mixed BCs and hosing."""

    @classmethod
    def setUpClass(cls):
        cls.model = ChannelBasinModel(NVParameters(tracers="ts", nz=40))
        cls.spinup = cls.model.run(1500)

    def test_buoyancy_from_ts_used(self):
        from pycno.nv import buoyancy_from_ts

        m = self.model
        np.testing.assert_allclose(m.b_basin, buoyancy_from_ts(m.state["basin"]["T"], m.state["basin"]["S"]))
        self.assertTrue(self.spinup.has_ts)
        self.assertTrue(10 * SV < self.spinup.amoc[-1] < 25 * SV)

    def test_convective_adjustment_mixes_T_and_S_together(self):
        rng = np.random.default_rng(1)
        T, S = rng.random(20) * 10, 34 + rng.random(20)
        from pycno.nv import buoyancy_from_ts

        b, T2, S2 = convective_adjustment(buoyancy_from_ts(T, S), T, S)
        np.testing.assert_allclose(b, buoyancy_from_ts(T2, S2), atol=1e-15)
        self.assertAlmostEqual(T2.sum(), T.sum(), places=10)
        self.assertAlmostEqual(S2.sum(), S.sum(), places=10)

    def test_outcrop_transport_mixed_layers(self):
        """Ties (mixed layers) at either end clamp to the deepest abyssal / top interior face."""
        from pycno.nv.overturning import outcrop_transport

        g = Grid(H=4000.0, nz=8)
        b = np.array([0.02, 0.02, 0.02, 0.01, 0.005, 0.001, 0.001, 0.001])  # surface and abyssal mixed layers
        psi = np.zeros(9)
        psi[1:-1] = np.arange(1, 8) * 1e6  # interior faces 1..7, top to bottom
        out = outcrop_transport(g, b, psi, np.array([-1.0, 1.0]))
        self.assertEqual(out[0], 7e6)  # denser than the basin: deepest interior face
        self.assertEqual(out[1], 1e6)  # lighter than the basin: top interior face

    def test_freezing_point_floor(self):
        """The ocean temperature is floored at the freezing point; the restoring target is not."""
        p = NVParameters(tracers="ts", global_temperature_anomaly=-12.0, north_sea_ice=False, run_years=20)
        m = ChannelBasinModel(p)
        F = m.forcing(0.0)
        self.assertLess(m._restoring("north", "T", F)[0], -1.8)  # target left alone
        m.run()
        self.assertGreaterEqual(m.state["north"]["T"].min(), -1.8)
        m = ChannelBasinModel(p.copy(ocean_freezing_point=None))
        m.run()
        self.assertLess(m.state["north"]["T"].min(), -1.8)

    def test_convective_adjustment_ts_cabbeling(self):
        """With the Roquet EOS one pass can leave cabbeling instabilities; the iterated version cannot."""
        from pycno.nv import buoyancy_from_ts
        from pycno.nv.column import convective_adjustment_ts

        def b(T, S):
            return buoyancy_from_ts(T, S, "roquet")

        rng = np.random.default_rng(0)
        left = 0
        for _ in range(200):
            z = np.arange(20)
            T = 2 + 1.5 * np.exp(-z / 5) + rng.normal(0, 0.05, 20)
            S = 34.95 + 0.1 * np.exp(-z / 5)
            T[0], S[0] = rng.uniform(-1.9, 1), rng.uniform(34.7, 35.1)
            _, T1, S1 = convective_adjustment(b(T, S), T, S)
            left += np.any(np.diff(b(T1, S1)) > 0)
            b2, T2, S2 = convective_adjustment_ts(T, S, b)
            self.assertFalse(np.any(np.diff(b2) > 0))
            self.assertAlmostEqual(T2.sum(), T.sum(), places=10)
            self.assertAlmostEqual(S2.sum(), S.sum(), places=10)
        self.assertGreater(left, 0)  # the single pass does leave instabilities

    def test_mixed_boundary_conditions_keep_steady_state(self):
        import copy

        m = copy.deepcopy(self.model)
        m.switch_to_mixed_boundary_conditions()
        self.assertTrue(math.isinf(m.p.tau_restore_S_north))
        r = m.run(500)
        self.assertLess(abs(r.amoc[-1] - self.spinup.amoc[-1]), 0.2 * SV)

    def test_hosing_weakens_amoc_and_salinity_drops(self):
        import copy

        m = copy.deepcopy(self.model)
        m.switch_to_mixed_boundary_conditions()
        S0 = m.state["north"]["S"][0]
        m.p = m.p.copy(freshwater_flux_north=0.2 * SV)
        r = m.run(300)
        self.assertLess(r.amoc[-1], 0.5 * self.spinup.amoc[-1])
        self.assertLess(r.S_north[-1, 0], S0)

    def test_compensated_hosing_conserves_salt(self):
        """With compensation and no restoring/channel, hosing does not change total salt."""
        import copy

        m = copy.deepcopy(self.model)
        m.switch_to_mixed_boundary_conditions()
        p = m.p
        m.p = p.copy(tau=0.0, K_gm=0.0, salt_flux_basin=0.0, salt_flux_north=0.0,
                     freshwater_flux_north=0.3 * SV, compensate_hosing=True)
        salt = lambda: p.basin_area * m.state["basin"]["S"].sum() + p.north_area * m.state["north"]["S"].sum()  # noqa: E731
        s0 = salt()
        m.run(100)
        self.assertAlmostEqual(salt() / s0, 1.0, places=10)

    def test_channel_salt_box_conserves_salt(self):
        """With the salt box, basin + north + channel salt changes only by the surface fluxes."""
        from pycno.nv.parameters import YEAR

        m = ChannelBasinModel(NVParameters(tracers="ts", channel_salt_box=True))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        p = m.p
        s0 = m.total_salt
        m.run(50)
        rate = p.salt_flux_basin * p.basin_area + p.salt_flux_north * p.north_area + p.salt_flux_channel
        volume = (p.basin_area + p.north_area) * p.H
        self.assertAlmostEqual((m.total_salt - s0 - rate * 50 * YEAR) / volume, 0.0, places=9)

    def test_channel_box_relaxation_conserves_salt(self):
        """The weak box relaxation under mixed BCs pulls S_c back and is compensated in the basin."""
        from pycno.nv.parameters import YEAR

        m = ChannelBasinModel(NVParameters(tracers="ts", channel_salt_box=True, tau_relax_S_channel=20 * YEAR))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        target = m.S_channel
        m.S_channel += 0.2  # perturb the box
        p = m.p
        s0 = m.total_salt
        m.run(50)
        rate = p.salt_flux_basin * p.basin_area + p.salt_flux_north * p.north_area + p.salt_flux_channel
        volume = (p.basin_area + p.north_area) * p.H
        self.assertAlmostEqual((m.total_salt - s0 - rate * 50 * YEAR) / volume, 0.0, places=9)
        self.assertLess(abs(m.S_channel - target), 0.05)
        # relaxation switched on only after the switch also works
        m = ChannelBasinModel(NVParameters(tracers="ts", channel_salt_box=True))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        target = m.S_channel
        m.p = m.p.copy(tau_relax_S_channel=20 * YEAR)
        m.S_channel += 0.2
        m.run(50)
        self.assertLess(abs(m.S_channel - target), 0.05)
        m.p = m.p.copy(tau_relax_S_channel=m.p.dt)
        with self.assertRaises(ValueError):
            m.run(1)

    def test_channel_box_upper_return(self):
        """Upper-cell inflow with the box salinity: salt conserved, and S_c is restored without AABW."""
        from pycno.nv.parameters import YEAR

        base = NVParameters(tracers="ts", channel_salt_box=True, channel_box_upper_return=True)
        m = ChannelBasinModel(base)
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        p = m.p
        s0 = m.total_salt
        m.run(50)
        rate = p.salt_flux_basin * p.basin_area + p.salt_flux_north * p.north_area + p.salt_flux_channel
        volume = (p.basin_area + p.north_area) * p.H
        self.assertAlmostEqual((m.total_salt - s0 - rate * 50 * YEAR) / volume, 0.0, places=9)
        # a box perturbation decays much faster with the upper return (light AABW, which
        # enters only at mid depth): twin runs, one with S_c + 0.3 psu
        import copy

        m = ChannelBasinModel(base.copy(T_channel_south=10.0))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        m2 = copy.deepcopy(m)
        m2.S_channel += 0.3
        m.run(500)
        m2.run(500)
        d_return = abs(m2.S_channel - m.S_channel)
        self.assertLess(d_return, 0.1)
        # without the upper return it decays only through the AABW
        m = ChannelBasinModel(NVParameters(tracers="ts", channel_salt_box=True, T_channel_south=10.0,
                                           channel_box_upper_return=False))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()
        m2 = copy.deepcopy(m)
        m2.S_channel += 0.3
        m.run(500)
        m2.run(500)
        self.assertGreater(abs(m2.S_channel - m.S_channel), 2 * d_return)

    def test_channel_salt_box_sets_aabw(self):
        """New AABW salinity = box salinity + excess; brine makes AABW denser and the abyssal cell stronger."""
        base = NVParameters(tracers="ts", channel_salt_box=True, run_years=300)
        m = ChannelBasinModel(base)
        F = m.forcing(0.0)
        self.assertAlmostEqual(F["S_aabw"], 34.7)
        r0 = m.run()
        r1 = ChannelBasinModel(base.copy(aabw_salinity_excess=0.1)).run()
        self.assertLess(r1.b_channel_south[-1], r0.b_channel_south[-1])
        self.assertGreater(r1.aabw[-1], r0.aabw[-1])
        with self.assertRaises(ValueError):
            ChannelBasinModel(NVParameters(channel_salt_box=True))
        cold = ChannelBasinModel(base.copy(global_temperature_anomaly=-2.0, aabw_brine_per_degree=0.05,
                                           aabw_salinity_excess=0.01))
        self.assertAlmostEqual(cold.forcing(0.0)["S_aabw"], 34.7 + 0.01 + 0.1)

    def test_subpolar_column(self):
        """Two-column north: psi_N is the sum of both cells, salt is conserved, results carry the parts."""
        from pycno.nv.parameters import YEAR

        p = NVParameters(tracers="ts", subpolar_column=True, channel_salt_box=True, nz=40,
                         nordic_exchange=1.0 * SV, subpolar_exchange=1.0 * SV, subpolar_exchange_depth=200.0)
        m = ChannelBasinModel(p)
        r = m.run(300)
        self.assertGreater(r.amoc_subpolar[-1], 1 * SV)
        self.assertGreater(r.amoc_north[-1], 1 * SV)
        self.assertGreater(r.amoc[-1], r.amoc_north[-1])
        parts, _ = m.overturning(parts=True)
        np.testing.assert_allclose(sum(parts.values()), m.overturning()[0])
        flux = m.switch_to_mixed_boundary_conditions()
        self.assertIn("subpolar", flux)
        m.p = m.p.copy(freshwater_flux_subpolar=0.2 * SV, freshwater_flux_north=0.1 * SV)
        q = m.p
        s0 = m.total_salt
        m.run(50)
        rate = (q.salt_flux_basin * q.basin_area + q.salt_flux_north * q.north_area
                + q.salt_flux_subpolar * q.subpolar_area + q.salt_flux_channel)
        volume = (q.basin_area + q.north_area + q.subpolar_area) * q.H
        self.assertAlmostEqual((m.total_salt - s0 - rate * 50 * YEAR) / volume, 0.0, places=9)

    def test_south_heat_reservoir_diagnostic(self):
        """Without compensation the reservoir leaves the ocean state bitwise unchanged."""
        base = dict(tracers="ts", nz=40, subpolar_column=True, north_exchange=2 * SV)
        a = ChannelBasinModel(NVParameters(**base))
        b = ChannelBasinModel(NVParameters(**base, southern_heat_reservoir=True, seesaw_compensate=False,
                                           seesaw_fraction=1.0))
        b.start_south_heat_reservoir()
        a.run(100)
        r = b.run(100)
        for c in a.columns:
            for k in ("T", "S"):
                np.testing.assert_array_equal(a.state[c][k], b.state[c][k])
        self.assertNotEqual(b.T_south, 0.0)  # the initial state is not steady, so the transports change
        self.assertEqual(r.T_south.shape, r.time.shape)
        # the recorded transports are those of the snapshot state
        F = b.forcing(b.t_years)
        parts, psi_S = b.overturning(F, parts=True)
        b.tendencies(sum(parts.values()), psi_S, F, parts)
        self.assertEqual((r.H_N[-1], r.H_S[-1]), (b._H_N, b._H_S))
        with self.assertRaises(ValueError):
            ChannelBasinModel(NVParameters(southern_heat_reservoir=True))  # needs tracers='ts'

    def test_south_heat_reservoir_reference(self):
        """Started on a state, the first step sees exactly the reference transports: T_S' stays 0."""
        m = ChannelBasinModel(NVParameters(tracers="ts", nz=40, southern_heat_reservoir=True, seesaw_fraction=1.0))
        m.run(30)
        H_ref = m.start_south_heat_reservoir()
        m.step()
        self.assertEqual(m.T_south, 0.0)
        self.assertEqual((m._H_N, m._H_S), H_ref)

    def test_south_heat_reservoir_conserves_heat(self):
        """No channel flow, no T restoring: columns + reservoir heat is conserved with compensation."""
        p = NVParameters(tracers="ts", nz=40, tau=0.0, K_gm=0.0, tau_restore_basin=math.inf,
                         tau_restore_north=math.inf, tau_restore_S_basin=math.inf, tau_restore_S_north=math.inf,
                         north_exchange=5 * SV, ocean_freezing_point=None, southern_heat_reservoir=True,
                         seesaw_fraction=1.0, tau_south_heat=math.inf)
        m = ChannelBasinModel(p)
        m.start_south_heat_reservoir()
        h0 = m.total_heat
        m.run(100)
        self.assertGreater(abs(m.T_south), 1e-3)  # the reservoir did take up heat
        volume = (p.basin_area + p.north_area) * p.H
        self.assertAlmostEqual((m.total_heat - h0) / volume, 0.0, places=10)

    def test_south_feedbacks_act_on_anomaly(self):
        """The feedbacks change nothing while T_S' = 0 and have the expected size for T_S' = 1 K."""
        import copy

        from pycno.nv.parameters import G, thermal_expansion

        p = NVParameters(tracers="ts", nz=40, channel_salt_box=True, channel_surface="flux", aabw_brine_per_degree=0.2,
                         global_temperature_anomaly=-2.0, southern_heat_reservoir=True, seesaw_fraction=1.0)
        a = ChannelBasinModel(p)
        a.run(30)
        a.start_south_heat_reservoir()
        b = copy.deepcopy(a)
        b.p = b.p.copy(brine_per_south_degree=0.1, channel_surface_per_south_degree=1.0, aabw_T_per_south_degree=0.5,
                       wind_per_south_degree=0.1)
        t = a.t_years
        F0, F1 = a.forcing(t), b.forcing(t)
        for k in ("tau", "S_aabw", "T_channel_south", "b_channel_south"):
            self.assertEqual(F0[k], F1[k])
        a.step()
        b.step()  # T_S' is 0 during this step, so the states stay identical
        np.testing.assert_array_equal(a.state["basin"]["T"], b.state["basin"]["T"])
        np.testing.assert_array_equal(a.b_channel, b.b_channel)
        b.T_south = 1.0
        F2 = b.forcing(t)
        self.assertAlmostEqual(F2["tau"], 1.1 * F0["tau"])
        self.assertAlmostEqual(F2["T_channel_south"], F0["T_channel_south"] + 0.5)
        self.assertAlmostEqual(F2["S_aabw"], F0["S_aabw"] - 0.1)
        T_mid = 0.5 * (F2["T_channel_south"] + b.state["basin"]["T"][0])
        S_mid = 0.5 * (F2["S_aabw"] + b.state["basin"]["S"][0])
        alpha = thermal_expansion(T_mid, S_mid, p.equation_of_state)
        eta = b.channel_y / p.channel_length
        b_off = b.channel_target({**F2, "T_south": 0.0})
        np.testing.assert_allclose(b.channel_target(F2) - b_off, G * alpha * 4 * eta * (1 - eta), rtol=1e-12)
        # (a) acts on the whole excess: with a fixed excess and no cooling brine, warming lowers it
        c = copy.deepcopy(b)
        c.p = c.p.copy(aabw_brine_per_degree=0.0, aabw_salinity_excess=0.3)
        self.assertAlmostEqual(c.forcing(t)["S_aabw"], c.forcing(t)["S_channel_box"] + 0.2)
        c.T_south = 10.0
        self.assertAlmostEqual(c.forcing(t)["S_aabw"], c.forcing(t)["S_channel_box"])  # never negative
        with self.assertRaises(ValueError):
            ChannelBasinModel(NVParameters(tracers="ts", brine_per_south_degree=0.1))  # needs the reservoir
        with self.assertRaises(ValueError):
            ChannelBasinModel(NVParameters(tracers="ts", southern_heat_reservoir=True, brine_per_south_degree=0.1))

    def test_south_brine_feedback_conserves_salt(self):
        """With the brine feedback on, basin + north + box salt changes only by the surface fluxes."""
        from pycno.nv.parameters import YEAR

        m = ChannelBasinModel(NVParameters(tracers="ts", channel_salt_box=True, aabw_brine_per_degree=0.2,
                                           global_temperature_anomaly=-3.0, southern_heat_reservoir=True,
                                           seesaw_fraction=1.0, brine_per_south_degree=0.5, tau_south_heat=100 * YEAR))
        m.run(50)
        m.switch_to_mixed_boundary_conditions()  # starts the reservoir
        p = m.p
        s0 = m.total_salt
        m.run(50)
        self.assertGreater(abs(m.T_south), 1e-3)
        rate = p.salt_flux_basin * p.basin_area + p.salt_flux_north * p.north_area + p.salt_flux_channel
        volume = (p.basin_area + p.north_area) * p.H
        self.assertAlmostEqual((m.total_salt - s0 - rate * 50 * YEAR) / volume, 0.0, places=9)

    def test_subpolar_off_unchanged(self):
        """Without the subpolar column the results have no subpolar fields."""
        r = ChannelBasinModel(NVParameters(tracers="ts", nz=40)).run(20)
        self.assertIsNone(r.psi_subpolar)
        np.testing.assert_allclose(r.amoc_north, r.amoc)

    def test_save_and_load(self):
        import tempfile

        from pycno.nv import NVResults

        with tempfile.TemporaryDirectory() as d:
            path = os.path.join(d, "r.npz")
            self.spinup.save(path)
            r = NVResults.load(path)
        np.testing.assert_array_equal(r.psi_N, self.spinup.psi_N)
        np.testing.assert_array_equal(r.S_north, self.spinup.S_north)
        np.testing.assert_array_equal(r.tau, self.spinup.tau)


if __name__ == "__main__":
    unittest.main()
