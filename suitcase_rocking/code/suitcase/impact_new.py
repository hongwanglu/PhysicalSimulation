# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""第 6 节冲击映射：单轮 Routh 过程、ρ 截断、两轮互补和冲量功。"""

from dataclasses import dataclass
from math import copysign, isclose, sqrt

import numpy as np
from numpy.polynomial import Polynomial

from . import _generated as G
from .contact import uh_norm
from .sim import _W


GAP_TOL = 1e-9
NORMAL_TOL = 1e-9
SLIP_TOL = 1e-12
IMPULSE_TOL = 1e-12
SCALE_TOL = 1e-12


@dataclass
class _Contact:
    """第 4、5 节：法向 n、仿射横向滑速 t·qd+t0 和接触点 rP。"""

    n: np.ndarray
    t: np.ndarray
    t0: float
    rP: np.ndarray


@dataclass
class _Single:
    """第 6(b) 节：Routh 的碰前法速、滑速及 D 矩阵系数。"""

    vn: float
    vs: float
    velocity_map: np.ndarray
    nn: float
    nt: float
    tt: float
    nb: float
    tb: float


def _contact(q, p, wheel, cos_eta):
    """第 4、5 节：n=∇A₀，t=−a/cosη，t₀=−b/cosη。"""
    w = _W[wheel]
    return _Contact(w['gA0'](q, p), -w['a'](q, p) / cos_eta,
                    -w['b'](q, p) / cos_eta, w['pos'](q, p))


def _single_data(contact, qd, mass, couple_velocity):
    """第 6(b) 节：D_xy=x M⁻¹ yᵀ，M⁻¹b=K⁻¹û。"""
    n, t = contact.n, contact.t
    jac = np.stack((n, t))
    vel = np.column_stack((np.linalg.solve(mass, jac.T), couple_velocity))
    d = jac @ vel
    return _Single(n @ qd, t @ qd + contact.t0, vel,
                   d[0, 0], d[0, 1], d[1, 1], d[0, 2], d[1, 2])


def _trace(data, mu, impulse_scale, couple, fixed_endpoint=False):
    """第 6(b) 节：沿累积法向冲量追踪滑动、粘滞及第一次 v_n=0。"""
    # x=p/impulse_scale. For a proposed fixed point, x=1 applies all of C.
    normal_rate = data.nn * impulse_scale + data.nb * couple
    cross_rate = data.nt * impulse_scale + data.tb * couple
    stick = -cross_rate / data.tt
    limit = mu * impulse_scale
    vn, vs = data.vn, data.vs
    x, lt = 0.0, 0.0
    segments = []
    if np.isinf(mu):
        lt = -vs / data.tt
        vn += data.nt * lt
        vs = 0.0
        if vn >= 0.0:
            return None
    elif abs(vs) <= SLIP_TOL:
        vs = 0.0

    # With a constant free tangential slope, slip can reach zero at most once.
    for _ in range(2):
        if vs != 0.0:
            sigma = copysign(1.0, vs)
        else:
            sigma = 0.0 if abs(stick) <= limit else -copysign(1.0, stick)
        slope = stick if sigma == 0.0 else -limit * sigma
        vn_rate = normal_rate + data.nt * slope
        # 本段 v_n 不回升时，只有滑速也不会在本段过零（末段）才是 jam；
        # 否则推进到停滑点，再按 |k|≤μ 粘住或反滑。
        dx_end = -vn / vn_rate if vn_rate > 0.0 else np.inf
        if fixed_endpoint and x <= 1.0 and np.isfinite(dx_end) \
                and isclose(x + dx_end, 1.0, rel_tol=1e-10):
            # Use the same endpoint for P, C and the integrated friction.
            dx_end = 1.0 - x
        vs_rate = cross_rate + data.tt * slope if sigma else 0.0
        dx_stop = -vs / vs_rate if vs * vs_rate < 0.0 else np.inf
        end = dx_end <= dx_stop
        dx = min(dx_end, dx_stop)
        if not np.isfinite(dx):
            return None   # 真正的 jam：末段 v_n 不回升
        segments.append(dict(p_start=x * impulse_scale, p_end=(x + dx) * impulse_scale,
                             mode='stick' if sigma == 0.0 else 'slip', sigma=sigma))
        x += dx
        lt += slope * dx
        if end:
            return x * impulse_scale, lt, segments
        vn += vn_rate * dx
        vs = 0.0
    return None


def _quadratic_roots(a, b, c):
    """第 6(b) 节：反向滑动的定点二次方程，保留两个实根供过程校验。"""
    if a == 0.0:
        return (-c / b,) if b else ()
    scale = max(abs(a), abs(b), abs(c))
    a, b, c = a / scale, b / scale, c / scale
    disc = b * b - 4.0 * a * c
    if disc < 0.0:
        return ()
    numerator = -0.5 * (b + copysign(sqrt(disc), b))
    return (numerator / a, c / numerator) if numerator else (0.0,)


def _fixed_points(data, mu, C):
    """第 6(b) 节及任务 A：枚举 v_n(P)=0 的粘滞、滑动和反向滑动候选 P。"""
    normal = data.vn + data.nb * C
    stick_rate = data.nn - data.nt * data.nt / data.tt
    if stick_rate > 0.0:
        initial_vs = 0.0 if np.isfinite(mu) and abs(data.vs) <= SLIP_TOL else data.vs
        yield -(normal - data.nt * (initial_vs + data.tb * C) / data.tt) / stick_rate
    if np.isinf(mu):
        return

    for sigma in (-1.0, 1.0):
        rate = data.nn - data.nt * mu * sigma
        if rate:
            yield -normal / rate
    if abs(data.vs) <= SLIP_TOL:
        return

    # After reversal Λt(P)=μσ(P−2p_stop), where
    # p_stop/P=−v_s⁻/H and H=(D_tn−μσD_tt)P+D_tb C.
    signed_mu = copysign(mu, data.vs)
    h_rate = data.nt - signed_mu * data.tt
    h_offset = data.tb * C
    rate = data.nn + signed_mu * data.nt
    yield from _quadratic_roots(
        rate * h_rate,
        normal * h_rate + rate * h_offset + 2.0 * signed_mu * data.nt * data.vs,
        normal * h_offset,
    )


def _solve_single(data, qd, mu, C):
    """第 6(b) 节：选最小正定点 P，并用广义冲量方程更新 qd。"""
    if data.vn >= 0.0:
        return None, 'not-approaching'
    if data.tt <= 0.0:
        return None, 'singular'
    if C == 0.0:
        trial = _trace(data, mu, 1.0, 0.0)
        if trial is None:
            return None, 'jam'
    else:
        trial = None
        jam = False
        for normal in sorted(set(_fixed_points(data, mu, C))):
            if normal <= 0.0 or not np.isfinite(normal):
                continue
            path = _trace(data, mu, normal, C, fixed_endpoint=True)
            if path is None:
                jam = True
            elif path[0] == normal:
                trial = path
                break
        if trial is None:
            return None, 'jam' if jam else 'no-positive-impulse'
    normal, lateral, segments = trial
    qd_plus = qd + data.velocity_map @ np.array([normal, lateral, C])
    return (qd_plus, normal, lateral, segments), None


def routh(q, qd, p, s, mu, C_tot):
    """第 6(b) 节及任务 A：单轮 Routh，返回 (qd_plus, info)，含 Ln、Lt 和 segments。"""
    qd = np.asarray(qd, dtype=float)
    try:
        cos_eta = uh_norm(q, p)
        if cos_eta == 0.0:
            return qd.copy(), dict(ok=False, reason='singular', Ln=0.0, Lt=0.0, segments=[])
        contact = _contact(q, p, s, cos_eta)
        mass = G.mass_matrix(q, p)
        couple_velocity = _couple(q, qd, p, contact)[1] if C_tot else np.zeros(3)
        result, reason = _solve_single(_single_data(contact, qd, mass, couple_velocity),
                                       qd, mu, C_tot)
    except (np.linalg.LinAlgError, FloatingPointError, ZeroDivisionError):
        result, reason = None, 'singular'
    if result is None:
        return qd.copy(), dict(ok=False, reason=reason, Ln=0.0, Lt=0.0, segments=[])
    qd_plus, normal, lateral, segments = result
    return qd_plus, dict(ok=True, reason=None, Ln=normal, Lt=lateral, segments=segments)


def _couple(q, qd, p, contact):
    """第 6 节角动量引理和冲量方程：û=rP/|rP|、K⁻¹û、L_u⁻=û·K qd。"""
    u_hat = contact.rP / np.linalg.norm(contact.rP)
    momentum = G.ang_mom_matrix(q, p)
    # 转弯：角动量取相对非转动系的值 K(qd + Om e_φ)；Om = p[-2]，直行时为 0
    return u_hat, np.linalg.solve(momentum, u_hat), float(u_hat @ momentum @ (qd + np.array([p[-2], 0.0, 0.0])))


def _truncation_boundaries(data, qd, mu, full, old):
    """第 6(b)、6(c)1 节：找出过程换段、定点分岔与旧轮法速过界的 C/C_full。"""
    if full == 0.0 or data.tt <= 0.0:
        return set()
    vn, vs = data.vn, data.vs
    if np.isfinite(mu) and abs(vs) <= SLIP_TOL:
        vs = 0.0
    old_speed = old.n @ qd + NORMAL_TOL if old is not None else 1.0
    old_n, old_t, old_b = old.n @ data.velocity_map if old is not None else (0.0, 0.0, 0.0)
    C = Polynomial([0.0, 1.0])
    boundaries = set()

    def add(value):
        """第 6(c)1 节：只保留 ρ 截断区间内部的候选边界。"""
        scale = value / full
        if 0.0 < scale < 1.0:
            boundaries.add(float(scale))

    def add_linear(poly):
        """第 6(b) 节：直线冲击分支的边界是 C 的一次方程。"""
        if poly.degree() == 1 and poly.coef[1] != 0.0:
            add(-poly.coef[0] / poly.coef[1])

    stick_rate = data.nn - data.nt**2 / data.tt
    if stick_rate > 0.0:
        P = (-vn - data.nb * C + data.nt * (vs + data.tb * C) / data.tt) / stick_rate
        lateral = -(vs + data.nt * P + data.tb * C) / data.tt
        add_linear(P)
        add_linear(old_speed + old_n * P + old_t * lateral + old_b * C)
        if np.isfinite(mu):
            for slope in (-mu, mu):
                add_linear(data.nt * P + data.tb * C + data.tt * slope * P)
                add_linear(vs + data.nt * P + data.tb * C + data.tt * slope * P)
                add_linear((data.nn + data.nt * slope) * P + data.nb * C)
    if np.isinf(mu):
        return boundaries

    for slope in (-mu, mu):
        rate = data.nn + data.nt * slope
        if rate != 0.0:
            P = (-vn - data.nb * C) / rate
            add_linear(P)
            add_linear(vs + (data.nt + data.tt * slope) * P + data.tb * C)
            add_linear(old_speed + (old_n + old_t * slope) * P + old_b * C)
    if vs == 0.0:
        return boundaries

    # For a reversal, x=p_stop/P. Solve the two endpoint equations at
    # fixed x to write P and C as ratios with a common denominator.
    x = Polynomial([0.0, 1.0])
    signed_mu = copysign(mu, vs)
    h = data.nt - signed_mu * data.tt
    g = data.nn + signed_mu * data.nt * (1.0 - 2.0 * x)
    denominator = x * (h * data.nb - data.tb * g)
    p_num = -vs * data.nb + vn * data.tb * x
    c_num = vs * g - vn * h * x
    if not np.any(denominator.coef):
        return boundaries

    old_rate = old_n + old_t * signed_mu * (1.0 - 2.0 * x)
    equations = (
        p_num,
        (data.nn - signed_mu * data.nt) * p_num + data.nb * c_num,
        (data.nn + signed_mu * data.nt) * p_num + data.nb * c_num,
        (data.nt + signed_mu * data.tt) * p_num + data.tb * c_num,
        old_speed * denominator + old_rate * p_num + old_b * c_num,
        c_num.deriv() * denominator - c_num * denominator.deriv(),
    )
    stops = [0.0, 1.0]
    for equation in equations:
        stops.extend(float(r.real) for r in equation.trim().roots()
                     if abs(r.imag) <= 1e-12 and 0.0 < r.real < 1.0)
    for stop in stops:
        if denominator(stop) != 0.0:
            add(c_num(stop) / denominator(stop))
    return boundaries


def _truncate(data, qd, mu, full, old):
    """第 6 节 C 的可行性截断、6(c)1：检查 A、B 并选择 C/C_full。"""
    def evaluate(scale):
        """第 6(c)1 节：在给定 C/C_full 时检查单轮解和旧轮法速。"""
        result, reason = _solve_single(data, qd, mu, scale * full)
        old_ok = result is not None and (old is None or old.n @ result[0] >= -NORMAL_TOL)
        return result, reason, old_ok

    result, reason, old_ok = evaluate(1.0)
    if old_ok:
        return result, None, 1.0, None, False
    if full == 0.0:
        return None, 'old-wheel' if result is not None else reason, 0.0, None, False

    grid = {s / 10: evaluate(s / 10) for s in range(10)}
    grid[1.0] = (result, reason, old_ok)
    # Probe each algebraic region as well as the eleven required sample
    # points. A narrow feasible region can lie between two tenth points.
    stops = sorted(set(grid) | _truncation_boundaries(data, qd, mu, full, old))
    midpoints = {(lo + hi) / 2.0 for lo, hi in zip(stops, stops[1:])}
    samples = [(scale, grid[scale] if scale in grid else evaluate(scale))
               for scale in sorted(set(stops) | midpoints)]
    a = [trial[0] is not None for _, trial in samples]
    b = [trial[2] for _, trial in samples if trial[0] is not None]
    nonmonotone = any(sum(x != y for x, y in zip(series, series[1:])) > 1
                      for series in (a, b))
    feasible = [index for index, (_, trial) in enumerate(samples) if trial[2]]
    if feasible:
        index = feasible[-1]
        lower, trial = samples[index]
        upper, upper_trial = samples[index + 1]
        while upper - lower > SCALE_TOL:
            mid = (lower + upper) / 2.0
            candidate = evaluate(mid)
            if candidate[2]:
                lower, trial = mid, candidate
            else:
                upper, upper_trial = mid, candidate
        if upper_trial[0] is not None:
            return trial[0], None, lower, 'B', nonmonotone
        binding = 'A'
    else:
        binding = 'A' if result is None else 'B'

    zero, why, zero_old_ok = samples[0][1]
    if zero_old_ok:
        return zero, None, 0.0, 'A', nonmonotone
    return None, 'old-wheel' if zero is not None else why, 0.0, binding, nonmonotone


def _in_cone(lateral, normal, mu):
    """第 6 节摩擦锥：|Λt|≤μΛn，μ=∞ 时零法向也须无该轮横向冲量。"""
    if np.isinf(mu):
        return normal > 0.0 or abs(lateral) <= IMPULSE_TOL
    return abs(lateral) <= mu * normal + IMPULSE_TOL


def _two_wheels(qd, mass, contacts, landing, mu):
    """第 6(c)2 节：枚举法向活跃集，先试终态粘滞，再试两个滑向。"""
    wheels = (+1, -1)
    contact = contacts[landing]
    normals = np.stack([contacts[wheel].n for wheel in wheels])
    jac = np.vstack((normals, contact.t))
    vel = np.linalg.solve(mass, jac.T)
    speed = jac @ qd
    speed[-1] += contact.t0
    d = jac @ vel
    solutions = []

    for active in ([0, 1], [0], [1]):
        stick = active + [2]
        for sigma in (0, -1, 1) if np.isfinite(mu) else (0,):
            try:
                if sigma == 0:
                    impulses = np.linalg.solve(d[np.ix_(stick, stick)], -speed[stick])
                    normal, lateral = impulses[:-1], impulses[-1]
                else:
                    slope = -mu * sigma
                    matrix = d[np.ix_(active, active)] + slope * d[active, 2, None]
                    normal = np.linalg.solve(matrix, -speed[active])
                    lateral = slope * np.maximum(normal, 0.0).sum()
            except np.linalg.LinAlgError:
                continue
            if np.any(normal < -IMPULSE_TOL):
                continue
            impulse = np.zeros(3)
            impulse[active] = np.maximum(normal, 0.0)
            impulse[2] = lateral
            total_normal = impulse[:2].sum()
            if total_normal <= 0.0 or not _in_cone(lateral, total_normal, mu):
                continue
            qd_plus = qd + vel @ impulse
            vn = normals @ qd_plus
            vs = contact.t @ qd_plus + contact.t0
            if np.any(vn < -NORMAL_TOL) or np.any(abs(vn[active]) > NORMAL_TOL):
                continue
            if sigma == 0 and abs(vs) > SLIP_TOL:
                continue
            if sigma and sigma * vs <= 0.0:
                continue
            if not any(np.allclose(impulse, prev, atol=IMPULSE_TOL, rtol=0)
                       for _, prev in solutions):
                solutions.append((qd_plus, impulse))
            if sigma == 0:
                break

    if len(solutions) != 1:
        return None, 'two-wheel-multi' if solutions else 'two-wheel-none'
    qd_plus, impulse = solutions[0]
    weights = impulse[:2] / impulse[:2].sum()
    impulses = {wheel: (impulse[i], weights[i] * impulse[2]) for i, wheel in enumerate(wheels)}
    return (qd_plus, impulses), None


def _diagnostics(qd, qd_plus, mass, p, contacts, impulses, uh, mu):
    """第 6 节物理条件与能量：接触诊断和 W_tot=ΔT_R−V u_x·ΣJ_i。"""
    wheels = {}
    for wheel, contact in contacts.items():
        normal, lateral = impulses.get(wheel, (0.0, 0.0))
        wheels[wheel] = dict(Ln=float(normal), Lt=float(lateral), uh=uh.copy(), rP=contact.rP,
                             vn_plus=float(contact.n @ qd_plus),
                             vs_plus=float(contact.t @ qd_plus + contact.t0))
    # The vertical impulses have no x component.
    om = np.array([p[-2], 0.0, 0.0])        # 转弯：动能用 qd + Om e_φ；地面在接触点的速度 V ux − Om uz×rP
    delta_t = 0.5 * (qd_plus - qd) @ mass @ (qd_plus + qd + 2 * om)
    work = float(delta_t - sum((p[3] * uh[0] + p[-2] * (uh[0] * w['rP'][1] - uh[1] * w['rP'][0])) * w['Lt']
                               for w in wheels.values()))
    return dict(wheels=wheels, W_tot=work, W_pos=work > 1e-12,
                normal_ok=all(w['Ln'] >= -IMPULSE_TOL for w in wheels.values()),
                cone_ok=all(_in_cone(w['Lt'], w['Ln'], mu) for w in wheels.values()),
                nonpenetration_ok=all(w['vn_plus'] >= -NORMAL_TOL for w in wheels.values()))


def impact(y, p, landing, support_before, mu, rho):
    """第 6 节：按候选轮、碰前支撑和 ρ 截断返回 (qd_plus, info)。"""
    y = np.asarray(y, dtype=float)
    q, qd = y[:3], y[3:]
    swap = support_before == -landing
    info = dict(ok=False, reason=None, branch='swap' if swap else 'land',
                C_full=0.0, C=0.0, s=0.0, binding=None, u_hat=None,
                wheels={}, segments=[], W_tot=0.0, W_pos=False,
                normal_ok=True, cone_ok=True, nonpenetration_ok=False,
                trunc_nonmonotone=False, flags=[])
    qd_plus, impulses = qd.copy(), {}
    try:
        cos_eta = uh_norm(q, p)
        if cos_eta == 0.0:
            info['reason'] = 'singular'
            return qd_plus, info
        uh = G.axle_dir(q, p) * np.array([1.0, 1.0, 0.0]) / cos_eta
        contacts = {wheel: _contact(q, p, wheel, cos_eta) for wheel, w in _W.items()
                    if abs(w['A0'](q, p)) < GAP_TOL}
        mass = G.mass_matrix(q, p)
        if landing not in contacts:
            info['reason'] = 'landing-not-candidate'
        elif contacts[landing].n @ qd >= 0.0:
            info['reason'] = 'not-approaching'
        else:
            contact = contacts[landing]
            routh_result = None
            if swap:
                u_hat, couple_velocity, lu = _couple(q, qd, p, contact)
                full = -(1.0 - rho) * lu
                data = _single_data(contact, qd, mass, couple_velocity)
                routh_result, reason, scale, binding, nonmonotone = _truncate(
                    data, qd, mu, full, contacts.get(-landing))
                info.update(reason=reason, C_full=full, C=scale * full, s=scale,
                            u_hat=u_hat, binding=binding, trunc_nonmonotone=nonmonotone)
                if nonmonotone:
                    info['flags'].append('trunc-nonmonotone')
            elif len(contacts) == 1:
                data = _single_data(contact, qd, mass, np.zeros(3))
                routh_result, info['reason'] = _solve_single(data, qd, mu, 0.0)

            if routh_result is not None:
                qd_plus, normal, lateral, info['segments'] = routh_result
                impulses[landing] = normal, lateral
                info['ok'] = True
            elif len(contacts) == 2:
                # 推导 6(c)：旧轮间隙为零时，单轮分支（含截断到 C=0）因旧轮穿地、jam 或无正冲量解
                # 而失败，都先试两轮分支；两边都不行才判失败（原因记两段）。
                single_reason = info['reason']
                info.update(branch='two', binding=None)
                result, why = _two_wheels(qd, mass, contacts, landing, mu)
                info['reason'] = why if single_reason in (None, 'old-wheel') or why is None \
                    else f'{single_reason}+{why}'
                if result is not None:
                    qd_plus, impulses = result
                    info['ok'] = True
        info.update(_diagnostics(qd, qd_plus, mass, p, contacts, impulses, uh, mu))
    except (np.linalg.LinAlgError, FloatingPointError, ZeroDivisionError):
        info['reason'] = 'singular'
    if not info['ok']:
        return qd.copy(), info
    return qd_plus, info
