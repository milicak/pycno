"""
Tests for pycno.

Run with ``python -m unittest discover tests`` (or ``pytest``).
"""

import os
import sys
import unittest
import warnings

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

import matlab_reference as ref  # noqa: E402

from pycno import SV, BoxModel, ehlert_levermann_2014, no_hosing, southern_sinking_aabw  # noqa: E402
from pycno.box.model import box_volumes  # noqa: E402

RTOL = 1e-10

# Python output name -> MATLAB output name
COMMON = {
    "H_pyc": "HUtime",
    "phi_N": "TrN",
    "phi_ek": "TrW",
    "phi_gm": "TrE",
    "phi_up": "TrU",
    "S_U": "SUtime",
    "S_N": "SNtime",
    "S_S": "SStime",
    "S_D": "SDtime",
    "T_U": "TUtime",
    "T_N": "TNtime",
    "T_S": "TStime",
    "T_D": "TDtime",
    "drho_N": "drho",
    "drho_ND": "drhoD",
    "drho_S": "drhoSO",
}


class MatchesMatlab(unittest.TestCase):
    """The refactored model reproduces the literal MATLAB transliteration."""

    def _compare(self, res, m, mapping):
        n = len(m["HUtime"])
        self.assertEqual(len(res.time), n)
        for py, ml in mapping.items():
            np.testing.assert_allclose(getattr(res, py), m[ml], rtol=RTOL, atol=1e-12, err_msg=py)
        # MATLAB stores the hosing for the *next* year; we store the one applied
        # during the year, so they differ by a one-year shift.
        np.testing.assert_array_equal(res.hosing[1:], m["Fwater"][:-1])

    def test_four_box(self):
        res = BoxModel(ehlert_levermann_2014()).run()
        self._compare(res, ref.ehlert_levermann_temp(), COMMON)

    def test_aabw(self):
        with warnings.catch_warnings():
            warnings.simplefilter("ignore", RuntimeWarning)
            res = BoxModel(southern_sinking_aabw()).run()
        mapping = dict(COMMON, H_aabw="hAADWtime", H_deep="hDEEPtime", phi_itu="TrI")
        self._compare(res, ref.ehlert_levermann_temp_sosinking(), mapping)


class Conservation(unittest.TestCase):
    """Basic physical consistency checks."""

    def _totals(self, model):
        p, s = model.p, model.state
        V = box_volumes(p, s.H_pyc, s.H_deep)
        salt = sum(v * getattr(s, f"S_{b}") for v, b in zip(V, "UNSD"))
        return sum(V), salt

    def _check(self, params):
        model = BoxModel(params.copy(hosing=no_hosing))
        V0, salt0 = self._totals(model)
        model.run(200)
        V1, salt1 = self._totals(model)
        self.assertAlmostEqual(V1 / V0, 1.0, places=12)
        self.assertAlmostEqual(salt1 / salt0, 1.0, places=12)

    def test_four_box_conserves_volume_and_salt(self):
        self._check(ehlert_levermann_2014())

    def test_aabw_conserves_volume_and_salt(self):
        self._check(southern_sinking_aabw())

    def test_hosing_removes_salt(self):
        """With hosing on, salt drops by S0 * F * dt every step."""
        p = ehlert_levermann_2014().copy(hosing=lambda t: 1.0 * SV)
        model = BoxModel(p)
        _, salt0 = self._totals(model)
        model.run(1)
        _, salt1 = self._totals(model)
        expected = -p.S0 * 1.0 * SV * p.dt * p.steps_per_year
        self.assertAlmostEqual((salt1 - salt0) / expected, 1.0, places=6)

    def test_spinup_overturning_is_reasonable(self):
        """AMOC of the 4-box model before hosing is O(10 Sv)."""
        res = BoxModel(ehlert_levermann_2014()).run(500)
        self.assertTrue(5 < res.phi_N[-1] / SV < 40)


if __name__ == "__main__":
    unittest.main()
