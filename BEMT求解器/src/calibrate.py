"""Two-parameter calibration of the analytic airfoil polar.

The lift ceiling ``cl_max`` and the quadratic drag coefficient are fitted to
the thrust and power coefficients of one UIUC static operating point.  The
remaining points are then used as an independent validation set.
"""

from __future__ import annotations

from dataclasses import dataclass, replace

import numpy as np

from .bemt import AirfoilModel, BladeGeometry, solve_bemt
from .uiuc import StaticPoint


@dataclass(frozen=True)
class CalibrationResult:
    target_rpm: float
    target_CT: float
    target_CP: float
    cl_max: float
    drag_quadratic: float
    residual_CT: float
    residual_CP: float
    iterations: int
    function_evaluations: int

    def as_dict(self) -> dict[str, float]:
        return {
            "target_rpm": self.target_rpm,
            "target_CT": self.target_CT,
            "target_CP": self.target_CP,
            "cl_max": self.cl_max,
            "drag_quadratic": self.drag_quadratic,
            "residual_CT": self.residual_CT,
            "residual_CP": self.residual_CP,
            "iterations": float(self.iterations),
            "function_evaluations": float(self.function_evaluations),
        }


def calibrate_airfoil(
    geometry: BladeGeometry,
    points: list[StaticPoint],
    base_airfoil: AirfoilModel | None = None,
    *,
    target_rpm: float = 5011.0,
    n_elements: int = 24,
    grid_distribution: str = "tip",
    tol: float = 1e-10,
    max_iter: int = 12,
) -> CalibrationResult:
    """Calibrate ``cl_max`` and ``drag_quadratic`` with a 2-D Newton method."""
    target = next((p for p in points if abs(p.rpm - target_rpm) < 1e-9), None)
    if target is None:
        available = ", ".join(f"{p.rpm:g}" for p in points)
        raise ValueError(f"RPM={target_rpm:g} not present; available: {available}")
    base = base_airfoil or AirfoilModel()
    target_vec = np.array([target.CT, target.CP], dtype=float)

    def evaluate(x: np.ndarray) -> tuple[np.ndarray, int]:
        airfoil = replace(
            base,
            cl_max=float(x[0]),
            drag_quadratic=float(x[1]),
        )
        solution = solve_bemt(
            target_rpm,
            geometry,
            airfoil,
            n_elements=n_elements,
            method="newton",
            grid_distribution=grid_distribution,
            tol=tol,
        )
        return np.array([solution.CT, solution.CP], dtype=float), solution.stats.iterations

    x = np.array([1.55, 0.060], dtype=float)
    evaluations = 0
    residual = np.array([np.inf, np.inf])
    iterations = 0
    for iterations in range(1, max_iter + 1):
        value, _ = evaluate(x)
        evaluations += 1
        residual = value - target_vec
        if np.max(np.abs(residual)) < 1e-10:
            break
        h = np.array([1e-5, 1e-7], dtype=float)
        jac = np.zeros((2, 2), dtype=float)
        for j in range(2):
            xp = x.copy()
            xp[j] += h[j]
            value_p, _ = evaluate(xp)
            evaluations += 1
            jac[:, j] = (value_p - value) / h[j]
        x = x - np.linalg.solve(jac, residual)

    value, _ = evaluate(x)
    evaluations += 1
    residual = value - target_vec
    return CalibrationResult(
        target_rpm=target_rpm,
        target_CT=target.CT,
        target_CP=target.CP,
        cl_max=float(x[0]),
        drag_quadratic=float(x[1]),
        residual_CT=float(residual[0]),
        residual_CP=float(residual[1]),
        iterations=iterations,
        function_evaluations=evaluations,
    )
