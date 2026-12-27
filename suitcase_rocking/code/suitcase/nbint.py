# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""完全 numba 编译的 Dormand-Prince 5(4) 积分器 + 事件定位，用于快速计算半周期映射。

half_orbit_nb(y0, p, s, rho, etaM_eff, rtol, atol, t_max)
  从状态 y0（支撑轮 s）出发积分，直到另一轮落地（施加冲击映射）或倾覆。
  返回 (flag, y_after, T, amp)：
    flag = 1 换轮成功；2 倾覆；0 超时；-1 数值失败；
           3 支撑轮法向力变负（会离地，模型失效）；
           4 冲击后旧支撑轮不能离地（两轮都留在地上 = 停止摇摆）
"""
import numpy as np
from numba import njit

from .fast import (rhs_nb, accel_nb, other_height, eta_nb, peak_nb, ang_mom_matrix,
                   gradA0_p, gradA0_m, nh_a_p, nh_a_m, nh_b_p, nh_b_m, wheelpos_p, wheelpos_m)

BAUM = 8.0

# Dormand-Prince 系数
C2, C3, C4, C5 = 1 / 5, 3 / 10, 4 / 5, 8 / 9
A21 = 1 / 5
A31, A32 = 3 / 40, 9 / 40
A41, A42, A43 = 44 / 45, -56 / 15, 32 / 9
A51, A52, A53, A54 = 19372 / 6561, -25360 / 2187, 64448 / 6561, -212 / 729
A61, A62, A63, A64, A65 = 9017 / 3168, -355 / 33, 46732 / 5247, 49 / 176, -5103 / 18656
B1, B3, B4, B5, B6 = 35 / 384, 500 / 1113, 125 / 192, -2187 / 6784, 11 / 84
E1, E3, E4, E5, E6, E7 = 71 / 57600, -71 / 16695, 71 / 1920, -17253 / 339200, 22 / 525, -1 / 40


@njit(cache=True)
def _hermite(y0, f0, y1, f1, h, th):
    h00 = 2 * th ** 3 - 3 * th ** 2 + 1
    h10 = th ** 3 - 2 * th ** 2 + th
    h01 = -2 * th ** 3 + 3 * th ** 2
    h11 = th ** 3 - th ** 2
    return h00 * y0 + h10 * h * f0 + h01 * y1 + h11 * h * f1


@njit(cache=True)
def rk_step(y, f, p, s, h):
    k1 = f
    k2 = rhs_nb(0.0, y + h * (A21 * k1), p, s, BAUM)
    k3 = rhs_nb(0.0, y + h * (A31 * k1 + A32 * k2), p, s, BAUM)
    k4 = rhs_nb(0.0, y + h * (A41 * k1 + A42 * k2 + A43 * k3), p, s, BAUM)
    k5 = rhs_nb(0.0, y + h * (A51 * k1 + A52 * k2 + A53 * k3 + A54 * k4), p, s, BAUM)
    k6 = rhs_nb(0.0, y + h * (A61 * k1 + A62 * k2 + A63 * k3 + A64 * k4 + A65 * k5), p, s, BAUM)
    return y + h * (B1 * k1 + B3 * k3 + B4 * k4 + B5 * k5 + B6 * k6)


@njit(cache=True)
def impact_nb(y, p, s_new, rho):
    q = y[:3]
    qdb = y[3:]
    K = ang_mom_matrix(q, p)
    if s_new > 0:
        n = wheelpos_p(q, p); g = gradA0_p(q, p); a = nh_a_p(q, p); b = nh_b_p(q, p)
    else:
        n = wheelpos_m(q, p); g = gradA0_m(q, p); a = nh_a_m(q, p); b = nh_b_m(q, p)
    n = n / np.sqrt(n[0] ** 2 + n[1] ** 2 + n[2] ** 2)
    nK = n @ K
    A = np.empty((3, 3))
    A[0] = g
    A[1] = a
    A[2] = nK
    r = np.array([0.0, -b, rho * (nK @ qdb)])
    out = np.empty(6)
    out[:3] = q
    out[3:] = np.linalg.solve(A, r)
    return out


@njit(cache=True)
def _deriv(y, p, s):
    x = accel_nb(y, p, s, BAUM)
    f = np.empty(6)
    f[:3] = y[3:]
    f[3:] = x[:3]
    return f, x[3]


@njit(cache=True)
def _old_lift_speed(ya, p, s_old):
    """冲击后旧支撑轮的竖直速度（必须 > 0 才能真正换轮）"""
    q = ya[:3]
    if s_old > 0:
        g = gradA0_p(q, p)
    else:
        g = gradA0_m(q, p)
    return g[0] * ya[3] + g[1] * ya[4] + g[2] * ya[5]


@njit(cache=True)
def half_orbit_nb(y0, p, s, rho, etaM_eff, rtol, atol, t_max):
    y = y0.copy()
    t = 0.0
    h = 1e-3
    f, lamP = _deriv(y, p, s)
    amp = 0.0
    g_old = other_height(y, p, s)
    pk_old = peak_nb(y)
    started = g_old > 1e-12  # 离开截面后才允许落地事件
    nstep = 0
    while t < t_max:
        nstep += 1
        if nstep > 2000000:
            return -1, y, t, amp
        if h > t_max - t:
            h = t_max - t
        k1 = f
        k2 = rhs_nb(t + C2 * h, y + h * (A21 * k1), p, s, BAUM)
        k3 = rhs_nb(t + C3 * h, y + h * (A31 * k1 + A32 * k2), p, s, BAUM)
        k4 = rhs_nb(t + C4 * h, y + h * (A41 * k1 + A42 * k2 + A43 * k3), p, s, BAUM)
        k5 = rhs_nb(t + C5 * h, y + h * (A51 * k1 + A52 * k2 + A53 * k3 + A54 * k4), p, s, BAUM)
        k6 = rhs_nb(t + h, y + h * (A61 * k1 + A62 * k2 + A63 * k3 + A64 * k4 + A65 * k5), p, s, BAUM)
        yn = y + h * (B1 * k1 + B3 * k3 + B4 * k4 + B5 * k5 + B6 * k6)
        fn, lamPn = _deriv(yn, p, s)
        err_v = h * (E1 * k1 + E3 * k3 + E4 * k4 + E5 * k5 + E6 * k6 + E7 * fn)
        sc = atol + rtol * np.maximum(np.abs(y), np.abs(yn))
        err = np.sqrt(np.mean((err_v / sc) ** 2))
        if not np.isfinite(err):
            h *= 0.2
            if h < 1e-14:
                return -1, y, t, amp
            continue
        if err > 1.0:
            h *= max(0.2, 0.9 * err ** (-0.2))
            if h < 1e-14:
                return -1, y, t, amp
            continue
        # ---- 接受步 ----
        g_new = other_height(yn, p, s)
        pk_new = peak_nb(yn)
        # 步内 η 极值（用于振幅和倾覆判据）
        if pk_old * pk_new < 0:
            lo, hi = 0.0, 1.0
            for _ in range(50):
                mid = 0.5 * (lo + hi)
                ym = _hermite(y, f, yn, fn, h, mid)
                if peak_nb(ym) * pk_old > 0:
                    lo = mid
                else:
                    hi = mid
            ym = _hermite(y, f, yn, fn, h, 0.5 * (lo + hi))
            e = abs(eta_nb(ym))
            if e > amp:
                amp = e
        ea = abs(eta_nb(yn))
        if ea > amp:
            amp = ea
        if amp > etaM_eff:
            return 2, yn, t + h, amp
        if lamPn < 0.0:
            return 3, yn, t + h, amp
        if g_new > 1e-12:
            started = True
        if started and g_new <= 0.0 and g_old > 0.0:
            # 有界的 Illinois 法，用真实 RK 子步定位落地时刻
            ta, ga = 0.0, g_old
            tb, gb = h, g_new
            side = 0
            tc = h
            for _ in range(80):
                tc = (ta * gb - tb * ga) / (gb - ga)
                gc = other_height(rk_step(y, f, p, s, tc), p, s)
                if abs(gc) < 1e-14 or (tb - ta) < 1e-15 * max(1.0, h):
                    break
                if gc > 0:
                    ta, ga = tc, gc
                    if side == 1:
                        gb *= 0.5
                    side = 1
                else:
                    tb, gb = tc, gc
                    if side == -1:
                        ga *= 0.5
                    side = -1
            yb = rk_step(y, f, p, s, tc)
            if abs(other_height(yb, p, s)) > 1e-9:
                return -1, yb, t + tc, amp
            ya = impact_nb(yb, p, -s, rho)
            if _old_lift_speed(ya, p, s) <= 0.0:
                return 4, ya, t + tc, amp
            return 1, ya, t + tc, amp
        t += h
        y = yn
        f = fn
        g_old = g_new
        pk_old = pk_new
        h *= min(5.0, max(0.2, 0.9 * err ** (-0.2)))
    return 0, y, t, amp
