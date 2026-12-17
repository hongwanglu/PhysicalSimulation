#!/usr/bin/env python3
"""Solve one hover case with the BEMT solver.

Examples
--------
    python solve_case.py --rpm 6000
    python solve_case.py --rpm 5000 --pitch 2.0 --n 24 --method fixed
    python solve_case.py --rpm 6000 --json
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from src import AirfoilModel, BladeGeometry, solve_bemt

ROOT = Path(__file__).resolve().parent


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--rpm", type=float, default=5011.0, help="rotor speed, r/min")
    parser.add_argument("--pitch", type=float, default=0.0, help="collective pitch offset, deg")
    parser.add_argument("--n", type=int, default=24, help="number of blade elements")
    parser.add_argument("--method", choices=("newton", "fixed"), default="newton")
    parser.add_argument("--climb", type=float, default=0.0, help="climb speed, m/s")
    parser.add_argument("--json", action="store_true", help="print a JSON object")
    args = parser.parse_args()

    geometry = BladeGeometry.from_csv(ROOT / "data" / "apce_10x7_geom.csv")
    solution = solve_bemt(
        args.rpm,
        geometry,
        AirfoilModel(),
        n_elements=args.n,
        method=args.method,
        collective_offset_deg=args.pitch,
        v_climb=args.climb,
    )
    payload = solution.row()
    payload.update(
        {
            "converged": solution.stats.converged,
            "iterations": solution.stats.iterations,
            "function_evaluations": solution.stats.function_evaluations,
            "theta_75_deg": float(
                np.rad2deg(geometry.beta(np.array([0.75 * geometry.radius]))[0])
                + args.pitch
            ),
            "profile_power_fraction": (
                solution.P_profile / solution.P if solution.P else None
            ),
        }
    )
    if args.json:
        print(json.dumps(payload, ensure_ascii=False, indent=2))
    else:
        print(f"APC 10x7E, rpm={args.rpm:.1f}, N={args.n}, method={args.method}")
        print(f"  converged      : {solution.stats.converged} ({solution.stats.iterations} iterations)")
        print(f"  thrust         : {solution.T:.6f} N")
        print(f"  shaft power    : {solution.P:.6f} W")
        print(f"  torque         : {solution.Q:.6f} N m")
        print(f"  CT / CP / FM   : {solution.CT:.6f} / {solution.CP:.6f} / {solution.FM:.6f}")
        print(f"  profile power  : {solution.P_profile:.3f} W ({solution.P_profile/solution.P*100:.1f}%)")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
