#!/usr/bin/env python3
"""Run the complete BEMT hover-performance study.

Usage
-----
    python run_all.py                # experiments + figures + plt.show()
    python run_all.py --no-show      # experiments + figures, no display windows
    python run_all.py --no-plots     # experiments only

The only runtime requirements are NumPy, Matplotlib and the Python standard
library.  All dimensional results are written to ``results/`` and all figures
to ``figures/``.
"""

from __future__ import annotations

import argparse
import json
import sys
from dataclasses import replace
from pathlib import Path

import numpy as np

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT))

from src import (  # noqa: E402
    AirfoilModel,
    BladeGeometry,
    calibrate_airfoil,
    load_static_data,
)
from src.experiments import run_experiments  # noqa: E402


def _json_default(value):
    if isinstance(value, np.floating):
        return float(value)
    if isinstance(value, np.integer):
        return int(value)
    if isinstance(value, np.ndarray):
        return value.tolist()
    raise TypeError(f"not JSON serialisable: {type(value)!r}")


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--no-plots", action="store_true", help="skip figure generation")
    parser.add_argument(
        "--no-show",
        action="store_true",
        help="save figures but do not open plt.show() windows",
    )
    parser.add_argument(
        "--output", default=str(ROOT / "results"), help="directory for CSV/JSON results"
    )
    parser.add_argument(
        "--figures", default=str(ROOT / "figures"), help="directory for figures"
    )
    return parser.parse_args()


def main() -> int:
    args = parse_args()
    output = Path(args.output)
    figures = Path(args.figures)
    output.mkdir(parents=True, exist_ok=True)
    figures.mkdir(parents=True, exist_ok=True)

    geometry = BladeGeometry.from_csv(
        ROOT / "data" / "apce_10x7_geom.csv", radius=0.127, n_blades=2
    )
    static_points = load_static_data(ROOT / "data" / "apce_10x7_static.csv")

    print("[1/4] Calibrating analytic airfoil polar at 5011 rpm ...")
    calibration = calibrate_airfoil(geometry, static_points)
    with open(output / "calibration.json", "w", encoding="utf-8") as fh:
        json.dump(calibration.as_dict(), fh, ensure_ascii=False, indent=2, default=_json_default)
    print(
        f"      cl_max={calibration.cl_max:.8f}, "
        f"k={calibration.drag_quadratic:.8f}, "
        f"residual=({calibration.residual_CT:.2e}, {calibration.residual_CP:.2e})"
    )

    airfoil = replace(
        AirfoilModel(),
        cl_max=calibration.cl_max,
        drag_quadratic=calibration.drag_quadratic,
    )

    print("[2/4] Running RPM, pitch, convergence and UIUC experiments ...")
    summary = run_experiments(
        geometry,
        airfoil,
        static_points,
        output,
        n_elements=24,
        calibration_rpm=5011.0,
    )

    design = summary["design_point"]
    peak = summary["pitch_sweep_peak"]
    print(
        f"      design: T={design['T_N']:.3f} N, P={design['P_W']:.2f} W, "
        f"CT={design['CT']:.4f}, CP={design['CP']:.4f}, FM={design['FM']:.4f}"
    )
    print(
        f"      peak FM at fixed thrust: FM={peak['FM']:.4f}, "
        f"theta_75={peak['theta_75_deg']:.2f} deg, rpm={peak['rpm']:.0f}"
    )
    print(
        f"      iterations: fixed={summary['iteration']['fixed_iterations']}, "
        f"newton={summary['iteration']['newton_iterations']}"
    )
    print(
        f"      observed order (tip grid): T={summary['grid_orders']['tip']['T_order']:.2f}, "
        f"P={summary['grid_orders']['tip']['P_order']:.2f}"
    )
    holdout = summary["validation"]["holdout"]
    print(
        "      UIUC holdout MAPE: "
        f"CT={holdout['CT']['mape_percent']:.2f}%, "
        f"CP={holdout['CP']['mape_percent']:.2f}%, "
        f"FM={holdout['FM']['mape_percent']:.2f}%"
    )

    if not args.no_plots:
        print("[3/4] Generating figures ...")
        if args.no_show:
            # Batch mode: select a non-interactive backend before pyplot is
            # imported by src.plotting, so the script works without a display.
            import matplotlib

            matplotlib.use("Agg")
        from src.plotting import make_all_figures

        make_all_figures(output, figures, show=not args.no_show)
    else:
        print("[3/4] Skipping figures (--no-plots).")

    print("[4/4] Done.")
    print(f"      results: {output}")
    print(f"      figures: {figures}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
