from __future__ import annotations

import sys
import unittest
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))
sys.path.insert(0, str(ROOT / "src"))

from src import (  # noqa: E402
    AirfoilModel,
    BladeGeometry,
    calibrate_airfoil,
    load_static_data,
    solve_bemt,
)
from src.bemt import prandtl_tip_loss  # noqa: E402


class BEMTTestCase(unittest.TestCase):
    @classmethod
    def setUpClass(cls) -> None:
        cls.geometry = BladeGeometry.from_csv(ROOT / "data" / "apce_10x7_geom.csv")
        cls.points = load_static_data(ROOT / "data" / "apce_10x7_static.csv")

    def test_static_data(self) -> None:
        self.assertEqual(len(self.points), 16)
        self.assertAlmostEqual(self.points[0].rpm, 1975.0)
        self.assertAlmostEqual(self.points[-1].rpm, 6542.0)

    def test_geometry(self) -> None:
        r = np.array([0.15 * self.geometry.radius, 0.75 * self.geometry.radius, self.geometry.radius])
        chord = self.geometry.chord(r)
        self.assertTrue(np.all(chord > 0))
        self.assertAlmostEqual(float(np.rad2deg(self.geometry.beta(r)[1])), 16.74, places=6)

    def test_tip_loss_limits(self) -> None:
        r = np.array([0.5 * self.geometry.radius, self.geometry.radius])
        F = prandtl_tip_loss(r, np.array([0.1, 0.1]), 2, self.geometry.radius)
        self.assertGreater(F[0], 0.9)
        self.assertAlmostEqual(F[1], 0.0, places=12)

    def test_methods_agree(self) -> None:
        newton = solve_bemt(5011.0, self.geometry, AirfoilModel(), n_elements=12, method="newton")
        fixed = solve_bemt(5011.0, self.geometry, AirfoilModel(), n_elements=12, method="fixed")
        self.assertTrue(newton.converged)
        self.assertTrue(fixed.converged)
        self.assertLess(abs(newton.T - fixed.T) / newton.T, 1e-8)
        self.assertLess(abs(newton.P - fixed.P) / newton.P, 1e-8)

    def test_climb_methods_agree(self) -> None:
        newton = solve_bemt(
            5011.0, self.geometry, AirfoilModel(), n_elements=12, method="newton", v_climb=3.0
        )
        fixed = solve_bemt(
            5011.0, self.geometry, AirfoilModel(), n_elements=12, method="fixed", v_climb=3.0
        )
        self.assertLess(abs(newton.T - fixed.T) / newton.T, 1e-8)

    def test_calibration_reproduces_target(self) -> None:
        result = calibrate_airfoil(self.geometry, self.points, n_elements=24)
        self.assertEqual(result.iterations, 4)
        self.assertLess(abs(result.residual_CT), 1e-9)
        self.assertLess(abs(result.residual_CP), 1e-9)
        self.assertAlmostEqual(result.cl_max, 1.48288979, places=6)
        self.assertAlmostEqual(result.drag_quadratic, 0.07631690, places=6)

    def test_performance_coefficients(self) -> None:
        solution = solve_bemt(5011.0, self.geometry, AirfoilModel(), n_elements=24)
        rho, n, D = 1.225, 5011.0 / 60.0, 2.0 * self.geometry.radius
        self.assertAlmostEqual(solution.CT, solution.T / (rho * n**2 * D**4), places=12)
        self.assertAlmostEqual(solution.CP, solution.P / (rho * n**3 * D**5), places=12)
        self.assertGreater(solution.FM, 0.0)
        self.assertLess(solution.FM, 1.0)


if __name__ == "__main__":
    unittest.main()
