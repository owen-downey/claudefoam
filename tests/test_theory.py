"""Unit tests for the exact oblique-shock solution used to verify the example case.

Standard library only:  python3 -m unittest discover -s tests -v     (pytest also works)
"""
import math
import sys
import unittest
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "examples/oblique_shock_ramp"))
from theory import beta_weak, oblique_shock  # noqa: E402


class TestObliqueShock(unittest.TestCase):

    def test_textbook_values(self):
        # Anderson, Modern Compressible Flow, 3rd ed., worked examples (chart accuracy, 3 s.f.)
        for M1, theta, beta, p21, M2 in ((2.0, 10.0, 39.3, 1.706, 1.64),
                                         (3.0, 20.0, 37.8, 3.77, 1.99)):
            with self.subTest(M1=M1, theta=theta):
                r = oblique_shock(M1, theta)
                self.assertAlmostEqual(r["beta_deg"], beta, delta=0.05)
                self.assertAlmostEqual(r["p2_p1"] / p21, 1.0, delta=2e-3)
                self.assertAlmostEqual(r["M2"] / M2, 1.0, delta=3e-3)

    def test_example_case_reference(self):
        """The values the example case is verified against (M 2.5, 15 deg)."""
        r = oblique_shock(2.5, 15.0)
        self.assertAlmostEqual(r["beta_deg"], 36.9449, delta=1e-4)
        self.assertAlmostEqual(r["p2_p1"], 2.46750, delta=2e-5)
        self.assertAlmostEqual(r["T2_T1"], 1.32196, delta=2e-5)
        self.assertAlmostEqual(r["M2"], 1.87353, delta=2e-5)

    def test_conservation_identities(self):
        """Independent of any table: total temperature is conserved (adiabatic shock),
        tangential velocity is continuous, and stagnation pressure falls (entropy rises)."""
        g = 1.4
        for M1 in (1.5, 2.0, 2.5, 3.0, 5.0):
            for theta in (2.0, 5.0, 10.0):
                with self.subTest(M1=M1, theta=theta):
                    r = oblique_shock(M1, theta, g)
                    b, th = math.radians(r["beta_deg"]), math.radians(theta)
                    T0_1 = 1 + 0.5 * (g - 1) * M1**2
                    T0_2 = r["T2_T1"] * (1 + 0.5 * (g - 1) * r["M2"]**2)
                    self.assertAlmostEqual(T0_2 / T0_1, 1.0, places=10)
                    Vt1 = M1 * math.cos(b)
                    Vt2 = r["M2"] * math.cos(b - th) * math.sqrt(r["T2_T1"])
                    self.assertAlmostEqual(Vt2 / Vt1, 1.0, places=10)
                    self.assertTrue(0 < r["p02_p01"] < 1)

    def test_weak_shock_limit_is_mach_wave(self):
        self.assertAlmostEqual(math.degrees(beta_weak(2.0, 1e-9)), 30.0, delta=1e-5)

    def test_detachment(self):
        # theta_max(M = 2, gamma = 1.4) = 22.97 deg (NACA Report 1135, chart 2)
        oblique_shock(2.0, 22.9)
        with self.assertRaisesRegex(ValueError, "detaches"):
            oblique_shock(2.0, 23.1)


if __name__ == "__main__":
    unittest.main()
