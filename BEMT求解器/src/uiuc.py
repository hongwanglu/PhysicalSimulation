"""UIUC propeller data loading and error metrics."""

from __future__ import annotations

import csv
from dataclasses import dataclass
from pathlib import Path

import numpy as np

Array = np.ndarray


@dataclass(frozen=True)
class StaticPoint:
    rpm: float
    CT: float
    CP: float


def load_static_data(path: str | Path) -> list[StaticPoint]:
    points: list[StaticPoint] = []
    with open(path, newline="", encoding="utf-8") as fh:
        for row in csv.DictReader(fh):
            points.append(
                StaticPoint(
                    rpm=float(row["RPM"]),
                    CT=float(row["CT"]),
                    CP=float(row["CP"]),
                )
            )
    if not points:
        raise ValueError(f"no data found in {path}")
    return points


def dimensional_performance(
    CT: float, CP: float, rpm: float, radius: float, rho: float = 1.225
) -> tuple[float, float, float]:
    """Return thrust (N), shaft power (W) and figure of merit."""
    n = rpm / 60.0
    D = 2.0 * radius
    T = CT * rho * n**2 * D**4
    P = CP * rho * n**3 * D**5
    A = np.pi * radius**2
    FM = T**1.5 / (P * np.sqrt(2.0 * rho * A)) if T > 0 and P > 0 else np.nan
    return T, P, FM


def error_metrics(predicted: Array, measured: Array) -> dict[str, float]:
    """Common regression/error metrics, including percentage errors."""
    predicted = np.asarray(predicted, dtype=float)
    measured = np.asarray(measured, dtype=float)
    if predicted.shape != measured.shape:
        raise ValueError("predicted and measured must have the same shape")
    mask = np.isfinite(predicted) & np.isfinite(measured)
    p = predicted[mask]
    m = measured[mask]
    err = p - m
    abs_err = np.abs(err)
    pct = 100.0 * abs_err / np.abs(m)
    ss_res = float(np.sum(err**2))
    ss_tot = float(np.sum((m - np.mean(m)) ** 2))
    return {
        "n": int(m.size),
        "bias": float(np.mean(err)),
        "mae": float(np.mean(abs_err)),
        "rmse": float(np.sqrt(np.mean(err**2))),
        "mape_percent": float(np.mean(pct)),
        "max_abs_percent": float(np.max(pct)),
        "r2": float(1.0 - ss_res / ss_tot) if ss_tot > 0 else float("nan"),
    }


def validation_table(
    points: list[StaticPoint],
    predicted_ct: Array,
    predicted_cp: Array,
    radius: float,
    rho: float = 1.225,
) -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    for point, ct, cp in zip(points, predicted_ct, predicted_cp):
        t_pred, p_pred, fm_pred = dimensional_performance(ct, cp, point.rpm, radius, rho)
        t_meas, p_meas, fm_meas = dimensional_performance(
            point.CT, point.CP, point.rpm, radius, rho
        )
        rows.append(
            {
                "rpm": point.rpm,
                "CT_measured": point.CT,
                "CT_predicted": float(ct),
                "CT_error_percent": 100.0 * (ct - point.CT) / point.CT,
                "CP_measured": point.CP,
                "CP_predicted": float(cp),
                "CP_error_percent": 100.0 * (cp - point.CP) / point.CP,
                "T_measured_N": t_meas,
                "T_predicted_N": t_pred,
                "T_error_percent": 100.0 * (t_pred - t_meas) / t_meas,
                "P_measured_W": p_meas,
                "P_predicted_W": p_pred,
                "P_error_percent": 100.0 * (p_pred - p_meas) / p_meas,
                "FM_measured": fm_meas,
                "FM_predicted": fm_pred,
                "FM_error_percent": 100.0 * (fm_pred - fm_meas) / fm_meas,
            }
        )
    return rows
