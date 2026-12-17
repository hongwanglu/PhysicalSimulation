"""Numerical experiments and CSV/JSON output for the BEMT project."""

from __future__ import annotations

import csv
import json
import math
import time
from pathlib import Path
from typing import Any, Iterable

import numpy as np

from .bemt import AirfoilModel, BladeGeometry, RotorSolution, solve_bemt
from .uiuc import (
    StaticPoint,
    dimensional_performance,
    error_metrics,
    validation_table,
)


# ---------------------------------------------------------------------------
# Helpers
# ---------------------------------------------------------------------------


def _write_csv(path: Path, rows: list[dict[str, Any]], fieldnames: list[str] | None = None) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    if not rows:
        raise ValueError(f"no rows for {path}")
    if fieldnames is None:
        fieldnames = list(rows[0].keys())
    with open(path, "w", newline="", encoding="utf-8-sig") as fh:
        writer = csv.DictWriter(fh, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(rows)


def _json_default(value: Any) -> Any:
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(f"not JSON serialisable: {type(value)!r}")


def _write_json(path: Path, payload: Any) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "w", encoding="utf-8") as fh:
        json.dump(payload, fh, ensure_ascii=False, indent=2, default=_json_default)


def _solution_row(solution: RotorSolution) -> dict[str, Any]:
    row = solution.row()
    row["collective_offset_deg"] = solution.collective_offset_deg
    row["theta_75_deg"] = float(
        np.rad2deg(solution.geom.beta(np.array([0.75 * solution.geom.radius]))[0])
        + solution.collective_offset_deg
    )
    row["max_phi_deg"] = float(np.rad2deg(np.max(solution.phi)))
    row["mean_phi_deg"] = float(np.rad2deg(np.mean(solution.phi)))
    row["P_induced_fraction"] = (
        solution.P_induced / solution.P if solution.P > 0 else math.nan
    )
    return row


def solve_rpm_for_thrust(
    target_thrust: float,
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    collective_offset_deg: float = 0.0,
    n_elements: int = 24,
    rpm_bracket: tuple[float, float] = (300.0, 12000.0),
    iterations: int = 36,
) -> RotorSolution:
    """Bisection on RPM to reach a prescribed hover thrust."""
    lo, hi = rpm_bracket
    s_lo = solve_bemt(
        lo,
        geometry,
        airfoil,
        n_elements=n_elements,
        collective_offset_deg=collective_offset_deg,
    )
    s_hi = solve_bemt(
        hi,
        geometry,
        airfoil,
        n_elements=n_elements,
        collective_offset_deg=collective_offset_deg,
    )
    if not (s_lo.T <= target_thrust <= s_hi.T):
        raise ValueError(
            f"target thrust {target_thrust:g} N outside bracket "
            f"[{s_lo.T:.3f}, {s_hi.T:.3f}] N"
        )
    mid = 0.5 * (lo + hi)
    solution = s_lo
    for _ in range(iterations):
        mid = 0.5 * (lo + hi)
        solution = solve_bemt(
            mid,
            geometry,
            airfoil,
            n_elements=n_elements,
            collective_offset_deg=collective_offset_deg,
        )
        if solution.T < target_thrust:
            lo = mid
        else:
            hi = mid
        if abs(solution.T - target_thrust) < 1e-10:
            break
    return solution


# ---------------------------------------------------------------------------
# Experiments
# ---------------------------------------------------------------------------


def rpm_sweep(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    n_elements: int = 24,
    rpm_min: float = 1500.0,
    rpm_max: float = 6500.0,
    rpm_step: float = 100.0,
) -> list[dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    rpms = np.arange(rpm_min, rpm_max + 0.5 * rpm_step, rpm_step)
    for rpm in rpms:
        solution = solve_bemt(
            float(rpm), geometry, airfoil, n_elements=n_elements, method="newton"
        )
        rows.append(_solution_row(solution))
    return rows


def pitch_sweep(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    n_elements: int = 24,
    fixed_thrust_N: float = 4.0,
    fixed_rpm: float = 5011.0,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    """Pitch sweeps at fixed thrust and at fixed RPM."""
    rows: list[dict[str, Any]] = []
    fixed_thrust_rows: list[dict[str, Any]] = []
    for offset in np.arange(-12.0, 8.5, 0.5):
        solution = solve_rpm_for_thrust(
            fixed_thrust_N,
            geometry,
            airfoil,
            collective_offset_deg=float(offset),
            n_elements=n_elements,
        )
        row = _solution_row(solution)
        row["case"] = "fixed_thrust"
        row["target_T_N"] = fixed_thrust_N
        rows.append(row)
        fixed_thrust_rows.append(row)

    for offset in np.arange(-8.0, 10.5, 0.5):
        solution = solve_bemt(
            fixed_rpm,
            geometry,
            airfoil,
            n_elements=n_elements,
            collective_offset_deg=float(offset),
            method="newton",
        )
        row = _solution_row(solution)
        row["case"] = "fixed_rpm"
        row["target_T_N"] = math.nan
        rows.append(row)

    peak_row = max(fixed_thrust_rows, key=lambda r: r["FM"])
    peak = {
        "target_T_N": peak_row["T_N"],
        "collective_offset_deg": peak_row["collective_offset_deg"],
        "theta_75_deg": peak_row["theta_75_deg"],
        "rpm": peak_row["rpm"],
        "P_W": peak_row["P_W"],
        "FM": peak_row["FM"],
    }
    return rows, peak


def grid_convergence(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    rpm: float = 5011.0,
    n_values: Iterable[int] = (5, 10, 20, 40, 80, 160, 320, 640),
    n_reference: int = 1280,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    rows: list[dict[str, Any]] = []
    orders: dict[str, Any] = {}
    for distribution in ("uniform", "tip"):
        ref = solve_bemt(
            rpm,
            geometry,
            airfoil,
            n_elements=n_reference,
            method="newton",
            grid_distribution=distribution,
        )
        for n in n_values:
            solution = solve_bemt(
                rpm,
                geometry,
                airfoil,
                n_elements=n,
                method="newton",
                grid_distribution=distribution,
            )
            rows.append(
                {
                    "grid": distribution,
                    "n_elements": n,
                    "T_N": solution.T,
                    "P_W": solution.P,
                    "CT": solution.CT,
                    "CP": solution.CP,
                    "T_abs_error_N": abs(solution.T - ref.T),
                    "P_abs_error_W": abs(solution.P - ref.P),
                    "T_rel_error": abs(solution.T - ref.T) / abs(ref.T),
                    "P_rel_error": abs(solution.P - ref.P) / abs(ref.P),
                    "iterations": solution.stats.iterations,
                }
            )
        # Fit the observed order on the asymptotic part of each grid family.
        n_min = 40 if distribution == "tip" else 20
        fit = [
            r
            for r in rows
            if r["grid"] == distribution and r["n_elements"] >= n_min
        ]
        log_n = np.log([r["n_elements"] for r in fit])
        orders[distribution] = {
            "n_fit_min": n_min,
            "T_order": float(
                -np.polyfit(log_n, np.log([r["T_rel_error"] for r in fit]), 1)[0]
            ),
            "P_order": float(
                -np.polyfit(log_n, np.log([r["P_rel_error"] for r in fit]), 1)[0]
            ),
        }
    return rows, orders


def iteration_study(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    rpm: float = 5011.0,
    n_elements: int = 24,
) -> tuple[list[dict[str, Any]], list[dict[str, Any]], dict[str, Any]]:
    history_rows: list[dict[str, Any]] = []
    summary_rows: list[dict[str, Any]] = []
    histories: dict[str, list[float]] = {}

    for method in ("fixed", "newton"):
        solution = solve_bemt(
            rpm,
            geometry,
            airfoil,
            n_elements=n_elements,
            method=method,
            tol=1e-10,
        )
        histories[method] = solution.stats.residual_history
        max_len = max(len(solution.stats.step_history), len(solution.stats.residual_history))
        for i in range(max_len):
            history_rows.append(
                {
                    "method": method,
                    "iteration": i + 1,
                    "step_rad": (
                        solution.stats.step_history[i]
                        if i < len(solution.stats.step_history)
                        else math.nan
                    ),
                    "residual_norm": (
                        solution.stats.residual_history[i]
                        if i < len(solution.stats.residual_history)
                        else math.nan
                    ),
                }
            )
        summary_rows.append(
            {
                "n_elements": n_elements,
                "rpm": rpm,
                "method": method,
                "iterations": solution.stats.iterations,
                "function_evaluations": solution.stats.function_evaluations,
                "converged": solution.stats.converged,
                "T_N": solution.T,
                "P_W": solution.P,
                "CT": solution.CT,
                "CP": solution.CP,
                "FM": solution.FM,
                "final_residual_norm": solution.stats.residual_history[-1],
            }
        )

    for n in (5, 10, 20, 40, 80):
        for method in ("fixed", "newton"):
            solution = solve_bemt(
                rpm,
                geometry,
                airfoil,
                n_elements=n,
                method=method,
                tol=1e-10,
            )
            summary_rows.append(
                {
                    "n_elements": n,
                    "rpm": rpm,
                    "method": method,
                    "iterations": solution.stats.iterations,
                    "function_evaluations": solution.stats.function_evaluations,
                    "converged": solution.stats.converged,
                    "T_N": solution.T,
                    "P_W": solution.P,
                    "CT": solution.CT,
                    "CP": solution.CP,
                    "FM": solution.FM,
                    "final_residual_norm": solution.stats.residual_history[-1],
                }
            )

    fixed_steps = next(
        r["iterations"]
        for r in summary_rows
        if r["n_elements"] == n_elements and r["method"] == "fixed"
    )
    newton_steps = next(
        r["iterations"]
        for r in summary_rows
        if r["n_elements"] == n_elements and r["method"] == "newton"
    )
    summary = {
        "fixed_iterations": fixed_steps,
        "newton_iterations": newton_steps,
        "speedup": fixed_steps / newton_steps,
    }
    return history_rows, summary_rows, summary


def blade_loading(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    *,
    rpm: float = 5011.0,
    n_elements: int = 24,
) -> list[dict[str, Any]]:
    solution = solve_bemt(
        rpm, geometry, airfoil, n_elements=n_elements, method="newton"
    )
    theta = geometry.beta(solution.r)
    rows: list[dict[str, Any]] = []
    for i in range(n_elements):
        rows.append(
            {
                "r_R": solution.r_R[i],
                "theta_deg": float(np.rad2deg(theta[i])),
                "phi_deg": float(np.rad2deg(solution.phi[i])),
                "alpha_deg": float(np.rad2deg(solution.alpha[i])),
                "cl": solution.cl[i],
                "cd": solution.cd[i],
                "F_tip": solution.F[i],
                "dT_dr_N_per_m": solution.dT_dr[i],
                "dQ_dr_Nm_per_m": solution.dQ_dr[i],
            }
        )
    return rows


def uiuc_validation(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    points: list[StaticPoint],
    *,
    n_elements: int = 24,
    calibration_rpm: float = 5011.0,
) -> tuple[list[dict[str, Any]], dict[str, Any]]:
    predicted_ct: list[float] = []
    predicted_cp: list[float] = []
    for point in points:
        solution = solve_bemt(
            point.rpm, geometry, airfoil, n_elements=n_elements, method="newton"
        )
        predicted_ct.append(solution.CT)
        predicted_cp.append(solution.CP)

    rows = validation_table(
        points,
        np.array(predicted_ct),
        np.array(predicted_cp),
        geometry.radius,
    )

    def collect(key: str, exclude_calibration: bool = False) -> np.ndarray:
        return np.array(
            [
                row[key]
                for row in rows
                if not (
                    exclude_calibration
                    and abs(row["rpm"] - calibration_rpm) < 1e-9
                )
            ],
            dtype=float,
        )

    metrics: dict[str, Any] = {}
    for label, exclude in (("all", False), ("holdout", True)):
        metrics[label] = {
            "CT": error_metrics(
                collect("CT_predicted", exclude), collect("CT_measured", exclude)
            ),
            "CP": error_metrics(
                collect("CP_predicted", exclude), collect("CP_measured", exclude)
            ),
            "T": error_metrics(
                collect("T_predicted_N", exclude), collect("T_measured_N", exclude)
            ),
            "P": error_metrics(
                collect("P_predicted_W", exclude), collect("P_measured_W", exclude)
            ),
            "FM": error_metrics(
                collect("FM_predicted", exclude), collect("FM_measured", exclude)
            ),
        }
    return rows, metrics


# ---------------------------------------------------------------------------
# Orchestration
# ---------------------------------------------------------------------------


def run_experiments(
    geometry: BladeGeometry,
    airfoil: AirfoilModel,
    static_points: list[StaticPoint],
    output_dir: str | Path,
    *,
    n_elements: int = 24,
    calibration_rpm: float = 5011.0,
) -> dict[str, Any]:
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    started = time.perf_counter()
    summary: dict[str, Any] = {
        "model": {
            "radius_m": geometry.radius,
            "diameter_m": geometry.diameter,
            "n_blades": geometry.n_blades,
            "n_elements": n_elements,
            "airfoil": airfoil.__dict__,
            "calibration_rpm": calibration_rpm,
        }
    }

    design = solve_bemt(
        calibration_rpm, geometry, airfoil, n_elements=n_elements, method="newton"
    )
    summary["design_point"] = _solution_row(design)

    rpm_rows = rpm_sweep(geometry, airfoil, n_elements=n_elements)
    _write_csv(output / "rpm_sweep.csv", rpm_rows)
    summary["rpm_sweep"] = {
        "rpm_min": min(r["rpm"] for r in rpm_rows),
        "rpm_max": max(r["rpm"] for r in rpm_rows),
        "n_points": len(rpm_rows),
    }

    pitch_rows, peak = pitch_sweep(geometry, airfoil, n_elements=n_elements)
    _write_csv(output / "pitch_sweep.csv", pitch_rows)
    summary["pitch_sweep_peak"] = peak

    grid_rows, orders = grid_convergence(geometry, airfoil)
    _write_csv(output / "grid_convergence.csv", grid_rows)
    summary["grid_orders"] = orders
    summary["grid_required_points"] = {
        row["grid"] + f"_{row['n_elements']}": {
            "T_rel_error": row["T_rel_error"],
            "P_rel_error": row["P_rel_error"],
        }
        for row in grid_rows
        if row["n_elements"] in (5, 10, 20, 40)
    }

    history_rows, iteration_rows, iteration_summary = iteration_study(
        geometry, airfoil, rpm=calibration_rpm, n_elements=n_elements
    )
    _write_csv(output / "iteration_history.csv", history_rows)
    _write_csv(output / "iteration_summary.csv", iteration_rows)
    summary["iteration"] = iteration_summary

    loading_rows = blade_loading(
        geometry, airfoil, rpm=calibration_rpm, n_elements=n_elements
    )
    _write_csv(output / "blade_loading.csv", loading_rows)

    validation_rows, metrics = uiuc_validation(
        geometry,
        airfoil,
        static_points,
        n_elements=n_elements,
        calibration_rpm=calibration_rpm,
    )
    _write_csv(output / "uiuc_validation.csv", validation_rows)
    _write_json(output / "error_metrics.json", metrics)
    summary["validation"] = metrics

    summary["runtime_seconds"] = time.perf_counter() - started
    _write_json(output / "summary.json", summary)
    return summary
