"""Blade-element / momentum-theory (BEMT) solver for a hovering rotor.

The implementation is intentionally dependency-light: only NumPy and the
Python standard library are required.  Each blade element is reduced to a
scalar nonlinear equation in the inflow angle phi.  The equation is solved
with either a fixed-point map or a safeguarded Newton iteration.

Sign and geometry conventions
-----------------------------
* r is the dimensional radius, measured from the axis of rotation.
* theta is the geometric blade angle measured from the rotor plane.
* phi is the inflow angle, positive upwards; alpha = theta - phi.
* The rotor climbs with velocity Vc (set to zero for hover).
* Swirl is neglected in the momentum balance; this is the standard
  "simple BEMT" approximation used in the accompanying report.
"""

from __future__ import annotations

from dataclasses import dataclass, field
from pathlib import Path
from typing import Literal

import numpy as np

Array = np.ndarray
SolverName = Literal["newton", "fixed"]


# ---------------------------------------------------------------------------
# Data containers
# ---------------------------------------------------------------------------


@dataclass(frozen=True)
class BladeGeometry:
    """Radial blade description.

    Parameters
    ----------
    r_R, chord_R, beta_deg:
        Radial station (r/R), chord-to-radius ratio and geometric blade angle.
        Values are interpolated linearly between the supplied stations.
    radius:
        Tip radius R in metres.
    n_blades:
        Number of blades.
    """

    r_R: Array
    chord_R: Array
    beta_deg: Array
    radius: float = 0.127
    n_blades: int = 2

    def __post_init__(self) -> None:
        r = np.asarray(self.r_R, dtype=float)
        c = np.asarray(self.chord_R, dtype=float)
        b = np.asarray(self.beta_deg, dtype=float)
        if r.ndim != 1 or r.size < 2:
            raise ValueError("r_R must be a one-dimensional array with >= 2 points")
        if not (r.size == c.size == b.size):
            raise ValueError("r_R, chord_R and beta_deg must have equal length")
        if np.any(np.diff(r) <= 0):
            raise ValueError("r_R must be strictly increasing")
        if r[0] <= 0 or r[-1] > 1.0 + 1e-12:
            raise ValueError("r_R must lie in (0, 1]")
        if np.any(c <= 0):
            raise ValueError("chord_R must be positive")
        object.__setattr__(self, "r_R", r)
        object.__setattr__(self, "chord_R", c)
        object.__setattr__(self, "beta_deg", b)

    @classmethod
    def from_csv(
        cls,
        path: str | Path,
        radius: float = 0.127,
        n_blades: int = 2,
    ) -> "BladeGeometry":
        data = np.genfromtxt(path, delimiter=",", names=True)
        return cls(
            r_R=data["r_R"],
            chord_R=data["c_R"],
            beta_deg=data["beta_deg"],
            radius=radius,
            n_blades=n_blades,
        )

    def chord(self, r: Array) -> Array:
        return np.interp(np.asarray(r) / self.radius, self.r_R, self.chord_R) * self.radius

    def beta(self, r: Array) -> Array:
        """Geometric blade angle in radians."""
        return np.deg2rad(
            np.interp(np.asarray(r) / self.radius, self.r_R, self.beta_deg)
        )

    @property
    def disk_area(self) -> float:
        return np.pi * self.radius**2

    @property
    def diameter(self) -> float:
        return 2.0 * self.radius


@dataclass(frozen=True)
class AirfoilModel:
    """Analytic lift/drag polar used by the BEMT model.

    Lift is linear until it softly saturates at ``cl_max``.  Drag is a
    quadratic polar plus a separated-flow penalty once the local angle of
    attack exceeds ``alpha_stall_deg``.  All angles are in radians internally.

    The default constants are calibrated against one UIUC static point (see
    :mod:`calibrate`); the calibration and its physical interpretation are
    documented in the project report.
    """

    lift_slope: float = 6.0                 # dCl/dalpha, 1/rad
    alpha_zero_deg: float = -2.5            # zero-lift angle
    cl_max: float = 1.48288979               # soft-stall lift ceiling
    cd0: float = 0.015                      # profile drag at Cl = 0
    drag_quadratic: float = 0.07631690      # k in Cd = Cd0 + k Cl^2
    alpha_stall_deg: float = 12.0           # start of the separated-flow penalty
    separation_drag: float = 1.5            # coefficient of the post-stall penalty

    @property
    def alpha_zero(self) -> float:
        return np.deg2rad(self.alpha_zero_deg)

    @property
    def alpha_stall(self) -> float:
        return np.deg2rad(self.alpha_stall_deg)

    def coefficients(
        self, alpha: Array, derivatives: bool = False
    ) -> tuple[Array, Array] | tuple[Array, Array, Array, Array]:
        """Return Cl, Cd and, optionally, dCl/dalpha and dCd/dalpha."""
        a = self.lift_slope
        cl_linear = a * (alpha - self.alpha_zero)
        tanh_arg = cl_linear / self.cl_max
        t = np.tanh(tanh_arg)
        cl = self.cl_max * t
        dcl = a * (1.0 - t * t)

        over = np.maximum(np.abs(alpha) - self.alpha_stall, 0.0)
        cd = self.cd0 + self.drag_quadratic * cl * cl + self.separation_drag * over**2
        if not derivatives:
            return cl, cd
        dcd = (
            2.0 * self.drag_quadratic * cl * dcl
            + 2.0 * self.separation_drag * over * np.sign(alpha)
        )
        return cl, cd, dcl, dcd


@dataclass
class SolverStats:
    iterations: int = 0
    converged: bool = False
    step_history: list[float] = field(default_factory=list)
    residual_history: list[float] = field(default_factory=list)
    function_evaluations: int = 0
    stop_reason: str = ""


@dataclass
class RotorSolution:
    rpm: float
    n_elements: int
    method: SolverName
    collective_offset_deg: float
    T: float
    P: float
    Q: float
    CT: float
    CP: float
    FM: float
    P_induced: float
    P_profile: float
    stats: SolverStats
    r: Array
    r_R: Array
    phi: Array
    alpha: Array
    cl: Array
    cd: Array
    F: Array
    dT_dr: Array
    dQ_dr: Array
    geom: BladeGeometry
    airfoil: AirfoilModel

    @property
    def converged(self) -> bool:
        return self.stats.converged

    @property
    def thrust_N(self) -> float:
        return self.T

    @property
    def power_W(self) -> float:
        return self.P

    def row(self) -> dict[str, float]:
        return {
            "rpm": self.rpm,
            "T_N": self.T,
            "P_W": self.P,
            "Q_Nm": self.Q,
            "CT": self.CT,
            "CP": self.CP,
            "FM": self.FM,
            "P_induced_W": self.P_induced,
            "P_profile_W": self.P_profile,
            "profile_fraction": self.P_profile / self.P if self.P else np.nan,
            "iterations": float(self.stats.iterations),
            "converged": float(self.stats.converged),
            "method": self.method,
        }


# ---------------------------------------------------------------------------
# Aerodynamic helpers
# ---------------------------------------------------------------------------


def prandtl_tip_loss(r: Array, phi: Array, n_blades: int, radius: float) -> Array:
    """Prandtl tip-loss factor F for a rotor with B blades."""
    s = np.sin(phi)
    f = 0.5 * n_blades * (radius - r) / np.maximum(r * s, 1e-12)
    q = np.exp(-f)
    return (2.0 / np.pi) * np.arccos(np.clip(q, -1.0, 1.0))


def _tip_loss_derivative(
    r: Array, phi: Array, n_blades: int, radius: float
) -> Array:
    """dF/dphi, computed analytically."""
    s, c = np.sin(phi), np.cos(phi)
    f = 0.5 * n_blades * (radius - r) / np.maximum(r * s, 1e-12)
    q = np.exp(-f)
    denom = np.sqrt(np.maximum(1.0 - q * q, 1e-15))
    return (
        -(2.0 / np.pi)
        * q
        / denom
        * f
        * c
        / np.maximum(s, 1e-12)
    )


def _element_residual(
    phi: Array,
    r: Array,
    chord: Array,
    theta: Array,
    omega: float,
    rho: float,
    n_blades: int,
    radius: float,
    airfoil: AirfoilModel,
    use_tip_loss: bool,
    v_climb: float = 0.0,
) -> tuple[Array, Array]:
    """Blade-element minus momentum thrust per unit span and its derivative.

    The returned residual has units of force per unit span (N/m).  Its zero is
    the BEMT equilibrium inflow angle for each blade element.
    """
    alpha = theta - phi
    cl, cd, dcl_da, dcd_da = airfoil.coefficients(alpha, derivatives=True)

    s, c = np.sin(phi), np.cos(phi)
    c = np.maximum(c, 1e-12)
    w2 = (omega * r / c) ** 2

    if use_tip_loss:
        F = prandtl_tip_loss(r, phi, n_blades, radius)
        dF = _tip_loss_derivative(r, phi, n_blades, radius)
    else:
        F = np.ones_like(phi)
        dF = np.zeros_like(phi)

    cn = cl * c - cd * s
    d_t_be = 0.5 * rho * n_blades * chord * w2 * cn

    # Axial momentum: dT/dr = 4*pi*rho*r*F*v_i*(Vc + v_i)
    v_i = omega * r * np.tan(phi) - v_climb
    d_t_mom = 4.0 * np.pi * rho * r * F * v_i * (v_climb + v_i)

    # Derivatives with respect to phi.
    dcl = -dcl_da
    dcd = -dcd_da
    dcn = dcl * c - cl * s - dcd * s - cd * c
    dw2 = 2.0 * w2 * s / c
    d_t_be_dphi = 0.5 * rho * n_blades * chord * (dw2 * cn + w2 * dcn)

    dv_i = omega * r / c**2
    d_t_mom_dphi = 4.0 * np.pi * rho * r * (
        dF * v_i * (v_climb + v_i)
        + F * dv_i * (v_climb + 2.0 * v_i)
    )
    return d_t_be - d_t_mom, d_t_be_dphi - d_t_mom_dphi


def _element_forces(
    phi: Array,
    r: Array,
    chord: Array,
    theta: Array,
    omega: float,
    rho: float,
    n_blades: int,
    radius: float,
    airfoil: AirfoilModel,
    use_tip_loss: bool,
    v_climb: float = 0.0,
) -> dict[str, Array]:
    """Blade-element thrust/torque per unit span and local state."""
    alpha = theta - phi
    cl, cd = airfoil.coefficients(alpha)
    s, c = np.sin(phi), np.cos(phi)
    c = np.maximum(c, 1e-12)
    w2 = (omega * r / c) ** 2
    F = (
        prandtl_tip_loss(r, phi, n_blades, radius)
        if use_tip_loss
        else np.ones_like(phi)
    )
    cn = cl * c - cd * s
    dT_dr = 0.5 * rho * n_blades * chord * w2 * cn
    dQ_dr = 0.5 * rho * n_blades * chord * w2 * r * (cl * s + cd * c)
    # For diagnostics, split profile torque from lift-induced torque.
    dQ_profile_dr = 0.5 * rho * n_blades * chord * w2 * r * cd * c
    dQ_induced_dr = 0.5 * rho * n_blades * chord * w2 * r * cl * s
    return {
        "alpha": alpha,
        "cl": cl,
        "cd": cd,
        "F": F,
        "W": np.sqrt(w2),
        "dT_dr": dT_dr,
        "dQ_dr": dQ_dr,
        "dQ_profile_dr": dQ_profile_dr,
        "dQ_induced_dr": dQ_induced_dr,
    }


# ---------------------------------------------------------------------------
# Iterative solvers
# ---------------------------------------------------------------------------


def _residual_norm(
    phi: Array,
    *args,
    force_scale: float,
) -> float:
    f, _ = _element_residual(phi, *args)
    return float(np.max(np.abs(f)) / force_scale)


def _newton_solve(
    phi0: Array,
    args: tuple,
    tol: float,
    max_iter: int,
    force_scale: float,
) -> tuple[Array, SolverStats]:
    """Safeguarded, vectorised Newton iteration on all blade elements."""
    n = phi0.size
    phi = np.clip(phi0, 1e-7, np.pi / 2 - 1e-6)
    lo = np.full(n, 1e-8)
    hi = np.full(n, np.pi / 2 - 1e-6)
    stats = SolverStats(function_evaluations=0)

    # Establish a bracket.  In normal operation f(lo) > 0 and f(hi) < 0.
    f_lo, _ = _element_residual(lo, *args)
    f_hi, _ = _element_residual(hi, *args)
    stats.function_evaluations += 2
    lo = np.where(f_lo > 0, lo, np.minimum(phi, lo))
    hi = np.where(f_hi < 0, hi, np.maximum(phi, hi))

    for it in range(1, max_iter + 1):
        f, df = _element_residual(phi, *args)
        stats.function_evaluations += 1
        stats.residual_history.append(float(np.max(np.abs(f)) / force_scale))

        positive = f > 0
        negative = f < 0
        lo = np.where(positive, np.maximum(lo, phi), lo)
        hi = np.where(negative, np.minimum(hi, phi), hi)

        with np.errstate(divide="ignore", invalid="ignore"):
            step = -f / df
        step = np.where(np.isfinite(step), step, 0.0)
        step = np.clip(step, -0.30, 0.30)
        cand = phi + step

        # Use strict comparisons: a candidate sitting exactly on a bracket
        # endpoint (which happens once f is at round-off level) is valid.
        bad = (~np.isfinite(cand)) | (cand < lo) | (cand > hi)
        cand = np.where(bad, 0.5 * (lo + hi), cand)
        cand = np.clip(cand, 1e-8, np.pi / 2 - 1e-6)

        delta = float(np.max(np.abs(cand - phi)))
        stats.step_history.append(delta)
        phi = cand

        residual_norm = float(np.max(np.abs(f)) / force_scale)
        if delta < tol or residual_norm < 1e-11:
            stats.iterations = it
            stats.converged = True
            stats.stop_reason = (
                "step tolerance reached" if delta < tol else "residual tolerance reached"
            )
            return phi, stats

    stats.iterations = max_iter
    stats.converged = False
    stats.stop_reason = "maximum iterations reached"
    return phi, stats


def _fixed_point_solve(
    phi0: Array,
    r: Array,
    chord: Array,
    theta: Array,
    omega: float,
    rho: float,
    n_blades: int,
    radius: float,
    airfoil: AirfoilModel,
    use_tip_loss: bool,
    v_climb: float,
    tol: float,
    max_iter: int,
    relaxation: float,
    force_scale: float,
) -> tuple[Array, SolverStats]:
    """Fixed-point iteration using the local momentum relation.

    Starting from the momentum equation

        v_i^2 = B c W^2 (Cl cos(phi) - Cd sin(phi)) / (8 pi r F)

    the map updates ``phi = atan(v_i / (Omega r))``.  For hover this map is a
    natural, derivative-free fixed-point form of the BEMT equations.
    """
    if not (0.0 < relaxation <= 1.0):
        raise ValueError("relaxation must lie in (0, 1]")
    phi = np.clip(phi0, 1e-7, np.pi / 2 - 1e-6)
    stats = SolverStats(function_evaluations=0)
    args = (r, chord, theta, omega, rho, n_blades, radius, airfoil, use_tip_loss, v_climb)

    for it in range(1, max_iter + 1):
        f_diag, _ = _element_residual(phi, *args)
        stats.residual_history.append(float(np.max(np.abs(f_diag)) / force_scale))

        alpha = theta - phi
        cl, cd = airfoil.coefficients(alpha)
        s, c = np.sin(phi), np.cos(phi)
        c = np.maximum(c, 1e-12)
        w2 = (omega * r / c) ** 2
        F = (
            prandtl_tip_loss(r, phi, n_blades, radius)
            if use_tip_loss
            else np.ones_like(phi)
        )
        cn = cl * c - cd * s
        # Solve 4*pi*rho*r*F*v_i*(Vc+v_i) = dT_be for the positive root.
        d_t_be = 0.5 * rho * n_blades * chord * w2 * cn
        disc = v_climb**2 + d_t_be / (np.pi * rho * r * F)
        v_new = 0.5 * (-v_climb + np.sqrt(np.maximum(disc, 0.0)))
        phi_map = np.arctan2(v_climb + v_new, omega * r)
        phi_new = (1.0 - relaxation) * phi + relaxation * phi_map

        delta = float(np.max(np.abs(phi_new - phi)))
        stats.step_history.append(delta)
        stats.function_evaluations += 1
        phi = phi_new

        if delta < tol:
            stats.iterations = it
            stats.converged = True
            stats.stop_reason = "step tolerance reached"
            return phi, stats

    stats.iterations = max_iter
    stats.converged = False
    stats.stop_reason = "maximum iterations reached"
    return phi, stats


# ---------------------------------------------------------------------------
# Public solver
# ---------------------------------------------------------------------------


def solve_bemt(
    rpm: float,
    geometry: BladeGeometry,
    airfoil: AirfoilModel | None = None,
    *,
    n_elements: int = 24,
    method: SolverName = "newton",
    collective_offset_deg: float = 0.0,
    rho: float = 1.225,
    r_hub_frac: float = 0.15,
    tip_loss: bool = True,
    grid_distribution: Literal["uniform", "tip"] = "tip",
    v_climb: float = 0.0,
    tol: float = 1e-10,
    max_iter: int = 500,
    relaxation: float = 0.5,
) -> RotorSolution:
    """Solve the hover BEMT equations at one rotational speed.

    Parameters
    ----------
    rpm:
        Rotor speed in revolutions per minute.
    geometry, airfoil:
        Blade geometry and analytic airfoil polar.
    n_elements:
        Number of blade elements between ``r_hub_frac*R`` and R.  The default
        grid is clustered toward the tip; see ``grid_distribution``.
    method:
        ``"newton"`` or ``"fixed"``.
    collective_offset_deg:
        Uniform pitch increment added to the tabulated blade angle.
    tip_loss:
        Include the Prandtl tip-loss factor.
    v_climb:
        Axial climb speed (m/s); zero for hover.
    tol:
        Convergence tolerance on the maximum change in inflow angle (rad).
    relaxation:
        Under-relaxation factor for the fixed-point method.  A value of 0.5
        keeps the iteration stable on tip-clustered grids; it is ignored by
        Newton's method.
    """
    if rpm <= 0:
        raise ValueError("rpm must be positive")
    if not (0.0 <= r_hub_frac < 1.0):
        raise ValueError("r_hub_frac must lie in [0, 1)")
    if n_elements < 3:
        raise ValueError("n_elements must be at least 3")
    if method not in ("newton", "fixed"):
        raise ValueError("method must be 'newton' or 'fixed'")
    airfoil = airfoil or AirfoilModel()

    omega = 2.0 * np.pi * rpm / 60.0
    r_hub = r_hub_frac * geometry.radius
    if grid_distribution not in ("uniform", "tip"):
        raise ValueError("grid_distribution must be 'uniform' or 'tip'")
    s_edges = np.linspace(0.0, 1.0, n_elements + 1)
    if grid_distribution == "uniform":
        r_edges = r_hub + s_edges * (geometry.radius - r_hub)
    else:
        # One-sided cosine clustering toward the tip, where the Prandtl
        # tip-loss factor varies most rapidly.
        r_edges = r_hub + np.sin(0.5 * np.pi * s_edges) * (
            geometry.radius - r_hub
        )
    r = 0.5 * (r_edges[:-1] + r_edges[1:])
    dr = np.diff(r_edges)
    chord = geometry.chord(r)
    theta = geometry.beta(r) + np.deg2rad(collective_offset_deg)

    # A physically motivated initial guess: the inflow angle is below the
    # blade angle, with roughly half the blade angle at the root.
    phi0 = np.clip(0.5 * theta, 0.02, 0.45)

    force_scale = rho * (omega * geometry.radius) ** 2 * geometry.radius
    args = (
        r,
        chord,
        theta,
        omega,
        rho,
        geometry.n_blades,
        geometry.radius,
        airfoil,
        tip_loss,
        v_climb,
    )

    if method == "newton":
        phi, stats = _newton_solve(phi0, args, tol, max_iter, force_scale)
    else:
        phi, stats = _fixed_point_solve(
            phi0,
            r,
            chord,
            theta,
            omega,
            rho,
            geometry.n_blades,
            geometry.radius,
            airfoil,
            tip_loss,
            v_climb,
            tol,
            max_iter,
            relaxation,
            force_scale,
        )

    forces = _element_forces(
        phi,
        r,
        chord,
        theta,
        omega,
        rho,
        geometry.n_blades,
        geometry.radius,
        airfoil,
        tip_loss,
        v_climb,
    )

    T = float(np.sum(forces["dT_dr"] * dr))
    Q = float(np.sum(forces["dQ_dr"] * dr))
    P = omega * Q
    P_profile = omega * float(np.sum(forces["dQ_profile_dr"] * dr))
    P_induced = omega * float(np.sum(forces["dQ_induced_dr"] * dr))

    n_rev = rpm / 60.0
    D = geometry.diameter
    CT = T / (rho * n_rev**2 * D**4)
    CP = P / (rho * n_rev**3 * D**5)
    A = geometry.disk_area
    FM = T**1.5 / (P * np.sqrt(2.0 * rho * A)) if P > 0 and T > 0 else np.nan

    return RotorSolution(
        rpm=float(rpm),
        n_elements=n_elements,
        method=method,
        collective_offset_deg=float(collective_offset_deg),
        T=T,
        P=P,
        Q=Q,
        CT=float(CT),
        CP=float(CP),
        FM=float(FM),
        P_induced=P_induced,
        P_profile=P_profile,
        stats=stats,
        r=r,
        r_R=r / geometry.radius,
        phi=phi,
        alpha=forces["alpha"],
        cl=forces["cl"],
        cd=forces["cd"],
        F=forces["F"],
        dT_dr=forces["dT_dr"],
        dQ_dr=forces["dQ_dr"],
        geom=geometry,
        airfoil=airfoil,
    )


def solve_rpm_sweep(
    rpms: Array,
    geometry: BladeGeometry,
    airfoil: AirfoilModel | None = None,
    **kwargs,
) -> list[RotorSolution]:
    """Convenience wrapper that returns one solution per RPM."""
    return [solve_bemt(float(rpm), geometry, airfoil, **kwargs) for rpm in rpms]


# ---------------------------------------------------------------------------
# 平台展示用：内置 APC 10x7E 几何 + 数据生成接口
# ---------------------------------------------------------------------------

# UIUC APC 10x7E 几何（r/R, c/R, beta_deg），避免平台示例依赖外部 CSV。
GEOMETRY_R_R = np.array(
    [
        0.15, 0.20, 0.25, 0.30, 0.35, 0.40, 0.45, 0.50, 0.55,
        0.60, 0.65, 0.70, 0.75, 0.80, 0.85, 0.90, 0.95, 1.00,
    ],
    dtype=float,
)
GEOMETRY_CHORD_R = np.array(
    [
        0.138, 0.154, 0.175, 0.190, 0.198, 0.202, 0.200, 0.195, 0.186,
        0.174, 0.161, 0.145, 0.129, 0.112, 0.096, 0.081, 0.061, 0.040,
    ],
    dtype=float,
)
GEOMETRY_BETA_DEG = np.array(
    [
        37.86, 45.82, 44.19, 38.35, 33.64, 29.90, 27.02, 24.67, 22.62,
        20.88, 19.36, 17.98, 16.74, 15.79, 14.64, 13.86, 12.72, 11.53,
    ],
    dtype=float,
)


def default_geometry() -> BladeGeometry:
    """Return the built-in APC 10x7E two-blade geometry."""
    return BladeGeometry(
        r_R=GEOMETRY_R_R,
        chord_R=GEOMETRY_CHORD_R,
        beta_deg=GEOMETRY_BETA_DEG,
        radius=0.127,
        n_blades=2,
    )


def simulate_case(
    rpm: float = 5011.0,
    collective_offset_deg: float = 0.0,
    n_elements: int = 24,
    method: str = "newton",
) -> dict:
    """Simulate one hover case and return a plain dictionary for the UI."""
    solution = solve_bemt(
        rpm=float(rpm),
        geometry=default_geometry(),
        airfoil=AirfoilModel(),
        n_elements=int(n_elements),
        method=str(method),
        collective_offset_deg=float(collective_offset_deg),
    )
    return {
        "rpm": solution.rpm,
        "collective_offset_deg": solution.collective_offset_deg,
        "T_N": solution.T,
        "P_W": solution.P,
        "Q_Nm": solution.Q,
        "CT": solution.CT,
        "CP": solution.CP,
        "FM": solution.FM,
        "P_induced_W": solution.P_induced,
        "P_profile_W": solution.P_profile,
        "iterations": solution.stats.iterations,
        "converged": solution.stats.converged,
        "method": solution.method,
        "n_elements": solution.n_elements,
    }


def generate_rpm_curve(
    rpm_min: float = 1500.0,
    rpm_max: float = 6500.0,
    rpm_step: float = 250.0,
    collective_offset_deg: float = 0.0,
    n_elements: int = 24,
    method: str = "newton",
) -> dict:
    """Generate a thrust/power RPM dataset for plotting."""
    if rpm_step <= 0:
        raise ValueError("rpm_step must be positive")
    rpms = np.arange(float(rpm_min), float(rpm_max) + 0.5 * float(rpm_step), float(rpm_step))
    rows = [
        simulate_case(
            rpm=float(rpm),
            collective_offset_deg=collective_offset_deg,
            n_elements=n_elements,
            method=method,
        )
        for rpm in rpms
    ]
    return {
        "rpm": np.array([row["rpm"] for row in rows], dtype=float),
        "T_N": np.array([row["T_N"] for row in rows], dtype=float),
        "P_W": np.array([row["P_W"] for row in rows], dtype=float),
        "CT": np.array([row["CT"] for row in rows], dtype=float),
        "CP": np.array([row["CP"] for row in rows], dtype=float),
        "FM": np.array([row["FM"] for row in rows], dtype=float),
    }


if __name__ == "__main__":
    data = generate_rpm_curve()
    print("rpm,T_N,P_W,CT,CP,FM")
    for i in range(len(data["rpm"])):
        print(
            f"{data['rpm'][i]:.0f},"
            f"{data['T_N'][i]:.6f},"
            f"{data['P_W'][i]:.6f},"
            f"{data['CT'][i]:.6f},"
            f"{data['CP'][i]:.6f},"
            f"{data['FM'][i]:.6f}"
        )
