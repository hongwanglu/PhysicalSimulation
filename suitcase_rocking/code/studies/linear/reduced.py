# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""降阶模型：从完整模型在直立处线性化，得到 (φ, θ, θ̇) 的分段线性方程 + 线性化冲击律，求稳定摇摆门槛。
飞行：θ̈ = ±a0 + kφ φ + kθ θ + kθ̇ θ̇ ，φ̇ = β1 θ̇ + β2 φ（纯滚动约束）；冲击 θ=0：θ̇+ = γ1 θ̇- + γ2 φ。"""
import numpy as np
from scipy.optimize import fsolve
from scipy.integrate import solve_ivp
from suitcase.sim import Suitcase, _W, accel, impact


def cons_state(p, s, phi, th, dth):
    W = _W[s]
    psi = fsolve(lambda x: [W['A0'](np.array([phi, x[0], th]), p)], [0.0], xtol=1e-14)[0]
    q = np.array([phi, psi, th]); C = np.vstack([W['gA0'](q, p), W['a'](q, p)])
    dphi, dpsi = np.linalg.solve(C[:, :2], -C[:, 2] * dth - np.array([0, W['b'](q, p)]))
    return np.array([phi, psi, th, dphi, dpsi, dth])


def coeffs(sc, h=1e-6):
    p = sc.params(); s = -1
    f = lambda ph, th, dth: accel(cons_state(p, s, ph, th, dth), p, s)[0][2]
    g = lambda ph, dth: cons_state(p, s, ph, 0.0, dth)[3]
    c = dict(a0=f(0, 0, 0), kph=(f(h, 0, 0) - f(-h, 0, 0)) / 2 / h, kth=(f(0, h, 0) - f(0, -h, 0)) / 2 / h,
             kdth=(f(0, 0, h) - f(0, 0, -h)) / 2 / h, b1=(g(0, h) - g(0, -h)) / 2 / h, b2=(g(h, 0) - g(-h, 0)) / 2 / h)
    # 冲击：W- 支撑、θ̇<0 撞向 W+（θ=0）
    imp = lambda ph, dth: impact(cons_state(p, -1, ph, 0.0, dth), p, +1, sc.rho)[5]
    c['g1'] = (imp(0, -h) - imp(0, h)) / 2 / -h
    c['g2'] = (imp(h, -1e-3) - imp(-h, -1e-3)) / 2 / h
    c['dphi_jump'] = None
    return c


def half_map(c, z):
    """z = (φ, θ̇) 刚换到 W+ 支撑之后（θ=0, θ̇<0 进入 θ<0 侧）。用镜像返回同侧坐标。"""
    # W+ 支撑（θ<0 一侧）：镜像 θ→-θ, φ→-φ 后等价于 W- 支撑方程
    ph, dth = -z[0], -z[1]  # 镜像到 W- 支撑、θ>0
    def rhs(t, x):
        ph, th, dth = x
        return [c['b1'] * dth + c['b2'] * ph, dth, c['a0'] + c['kph'] * ph + c['kth'] * th + c['kdth'] * dth]
    ev = lambda t, x: x[1] if t > 1e-9 else 1.0
    ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (0, 1e4), [ph, 0.0, dth], events=ev, rtol=1e-11, atol=1e-13)
    if not len(sol.t_events[0]):
        return None, None
    ph, th, dth = sol.y_events[0][0]
    amp = sol.y[1].max()
    dth_new = c['g1'] * dth + c['g2'] * ph
    return np.array([ph, dth_new]), amp


# ---------- 带非线性重力的降阶模型（用于对称破缺检验） ----------
def gravity_curve(sc, n=120):
    """θ̈ 在 φ=0、θ̇=0 时随 θ 的变化（W- 支撑，θ>0），即非线性的重力回复项"""
    from scipy.interpolate import CubicSpline
    p = sc.params(); s = -1
    th = np.linspace(0, sc.eta_M - 0.03, n)
    g = [accel(cons_state(p, s, 0.0, t, 0.0), p, s)[0][2] for t in th]
    return CubicSpline(th, g)


def half_map_nl(c, gcur, z, use_kph=True, use_kdth=True, th_over=1.0):
    ph, dth = -z[0], -z[1]
    kph = c['kph'] if use_kph else 0.0
    kdt = c['kdth'] if use_kdth else 0.0

    def rhs(t, x):
        ph, th, dth = x
        return [c['b1'] * dth + c['b2'] * ph, dth, gcur(th) + kph * ph + kdt * dth]
    ev = lambda t, x: x[1] if t > 1e-9 else 1.0
    ev.terminal = True; ev.direction = -1
    ov = lambda t, x: th_over - x[1]
    ov.terminal = True
    sol = solve_ivp(rhs, (0, 1e3), [ph, 0.0, dth], events=(ev, ov), rtol=1e-10, atol=1e-12)
    if len(sol.t_events[1]) or not len(sol.t_events[0]):
        return None, sol.y[1].max()
    ph, th, dth = sol.y_events[0][0]
    return np.array([ph, c['g1'] * dth + c['g2'] * ph]), sol.y[1].max()
