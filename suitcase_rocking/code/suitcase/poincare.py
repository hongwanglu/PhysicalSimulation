# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""换轮瞬间的 Poincaré 截面、周期轨道打靶和弧长延拓。

截面：刚换完轮（θ = ψ = 0，支撑轮 s）。此时速度满足新支撑轮的两个约束，
所以截面上的状态只有两个自由坐标 z = (φ, θ̇)。

对称箱子：镜像 S: (φ,ψ,θ) → (-φ,ψ,-θ)（速度同理）把 W+ 支撑映成 W- 支撑，
所以对称摇摆周期轨道 = 半周期映射 S∘P 的不动点。
不对称箱子：用完整周期映射 P∘P（两次换轮）。
"""
import numpy as np
from scipy.integrate import solve_ivp

from . import _generated as G
from .sim import Suitcase, _W, rhs, impact, _eta_of, OVER_MARGIN
from .nbint import half_orbit_nb


def section_state(z, s, p):
    """截面坐标 z=(φ, θ̇) + 支撑轮 s → 完整状态"""
    phi, thd = z
    q = np.array([phi, 0.0, 0.0])
    W = _W[s]
    gA = W['gA0'](q, p)
    a = W['a'](q, p)
    b = W['b'](q, p)
    # 未知 (φ̇, ψ̇)：gA·q̇ = 0,  a·q̇ + b = 0
    A = np.array([[gA[0], gA[1]], [a[0], a[1]]])
    r = -np.array([gA[2] * thd, a[2] * thd + b])
    phid, psid = np.linalg.solve(A, r)
    return np.array([phi, 0.0, 0.0, phid, psid, thd])


class HalfMap:
    """从截面出发，积分到下一次换轮（含冲击）。"""

    def __init__(self, sc: Suitcase, rtol=1e-11, atol=1e-13, fast=True):
        self.fast = fast
        self.sc = sc
        self.p = sc.params()
        self.etaM = sc.eta_M
        self.rtol, self.atol = rtol, atol

    def set(self, **kw):
        for k, v in kw.items():
            setattr(self.sc, k, v)
        self.p = self.sc.params()
        self.etaM = self.sc.eta_M

    def run(self, z, s, t_max=200.0):
        """返回 (z_next, s_next, info)；info 含半周期时长、|η| 极大值；失败返回 None"""
        if self.fast:
            y = section_state(z, s, self.p)
            try:
                flag, ya, T, amp = half_orbit_nb(y, self.p, s, self.sc.rho, self.etaM - OVER_MARGIN,
                                                 self.rtol, self.atol, t_max)
            except np.linalg.LinAlgError:
                return None
            if flag != 1:
                return None
            return np.array([ya[0], ya[5]]), -s, dict(T=T, amp=amp, y_after=ya)
        return self.run_scipy(z, s, t_max)

    def run_scipy(self, z, s, t_max=200.0):
        p = self.p
        y = section_state(z, s, p)
        other = -s
        etaM = self.etaM

        def ev_impact(t, yy, *_):
            return _W[other]['A0'](yy[:3], p)
        ev_impact.terminal = True
        ev_impact.direction = -1

        def ev_over(t, yy, *_):
            return etaM - OVER_MARGIN - abs(_eta_of(yy))
        ev_over.terminal = True
        ev_over.direction = -1

        def ev_peak(t, yy, *_):
            return -np.sin(yy[1]) * yy[4] * np.sin(yy[2]) + np.cos(yy[1]) * np.cos(yy[2]) * yy[5]

        sol = solve_ivp(rhs, (0, t_max), y, method='DOP853', args=(p, s), rtol=self.rtol,
                        atol=self.atol, events=(ev_impact, ev_over, ev_peak))
        if not (sol.status == 1 and len(sol.t_events[0])):
            return None
        yb = sol.y_events[0][0]
        ya = impact(yb, p, other, self.sc.rho)
        amp = max([abs(_eta_of(yy)) for yy in sol.y_events[2]] + [0.0])
        info = dict(T=sol.t_events[0][0], amp=amp, y_after=ya)
        return np.array([ya[0], ya[5]]), other, info

    def sym(self, z, s=-1):
        """对称半周期映射 S∘P（截面始终用 s 支撑来表示）"""
        out = self.run(z, s)
        if out is None:
            return None
        zn, sn, info = out
        return np.array([-zn[0], -zn[1]]), info

    def full(self, z, s=-1):
        """完整周期映射（两次换轮）"""
        o1 = self.run(z, s)
        if o1 is None:
            return None
        o2 = self.run(o1[0], o1[1])
        if o2 is None:
            return None
        info = dict(T=o1[2]['T'] + o2[2]['T'], amp=max(o1[2]['amp'], o2[2]['amp']),
                    amp1=o1[2]['amp'], amp2=o2[2]['amp'])
        return o2[0], info


def _jac(F, z, h=1e-7):
    f0, info = F(z)
    J = np.zeros((len(f0), len(z)))
    for k in range(len(z)):
        dz = np.zeros(len(z))
        dz[k] = h * max(1.0, abs(z[k]))
        f1, _ = F(z + dz)
        J[:, k] = (f1 - f0) / dz[k]
    return f0, J, info


def newton_fixed(mapf, z0, tol=1e-10, maxit=30, verbose=False):
    """解 mapf(z) = z。返回 (z, 雅可比, info) 或 None"""
    z = np.array(z0, float)
    for it in range(maxit):
        try:
            f0, J, info = _jac(lambda zz: mapf(zz), z)
        except TypeError:
            return None
        F = f0 - z
        A = J - np.eye(len(z))
        dz = -np.linalg.solve(A, F)
        # 简单阻尼
        lam = 1.0
        if np.linalg.norm(dz) > 0.3 * max(1e-3, np.linalg.norm(z)):
            lam = 0.3 * max(1e-3, np.linalg.norm(z)) / np.linalg.norm(dz)
        z = z + lam * dz
        if verbose:
            print(it, z, np.linalg.norm(F))
        if np.linalg.norm(F) < tol and lam == 1.0:
            f0, J, info = _jac(lambda zz: mapf(zz), z)
            return z, J, info
    return None


def continue_branch(hm: HalfMap, z0, par0, par_name='Fr', ds=0.05, n_steps=200,
                    par_range=(0.5, 60.0), amp_max=None, use_sym=True, verbose=True,
                    par_scale=1.0):
    """伪弧长延拓：未知量 x = (φ, θ̇, par/par_scale)。
    返回列表 dict(par, z, amp, T, mults)。"""
    mapname = 'sym' if use_sym else 'full'
    if use_sym and (par_name in ('dm', 'ey', 'extra') or hm.sc.dm != 0 or hm.sc.ey != 0 or hm.sc.extra):
        raise ValueError('不对称参数下不能用镜像半周期映射，请设 use_sym=False')

    n = len(z0)  # 截面维数（纯滚动 2 维，带滑动 3 维）

    def G_(x):
        hm.set(**{par_name: x[n] * par_scale})
        out = getattr(hm, mapname)(x[:n])
        if out is None:
            return None
        zn, info = out
        return zn - x[:n], info

    def jac3(x, h=1e-7):
        r = G_(x)
        if r is None:
            return None
        f0, info = r
        J = np.zeros((n, n + 1))
        for k in range(n + 1):
            dx = np.zeros(n + 1)
            dx[k] = h * max(1.0, abs(x[k]))
            r1 = G_(x + dx)
            if r1 is None:
                return None
            J[:, k] = (r1[0] - f0) / dx[k]
        return f0, J, info

    x = np.concatenate([np.asarray(z0, float), [par0 / par_scale]])
    # 先在固定参数下修正到不动点
    hm.set(**{par_name: par0})
    sol = newton_fixed(getattr(hm, mapname), x[:n])
    if sol is None:
        raise RuntimeError('初始不动点 Newton 不收敛')
    x[:n] = sol[0]
    r = jac3(x)
    f0, J, info = r
    # 切向量：J 的零空间
    tvec = np.linalg.svd(J)[2][-1]
    if tvec[n] < 0:
        tvec = -tvec
    pts = []

    def record(x, J, info):
        Jz = J[:, :n] + np.eye(n)  # 映射对 z 的雅可比
        mults = np.linalg.eigvals(Jz)
        d = dict(par=x[n] * par_scale, z=x[:n].copy(), amp=info['amp'], T=info['T'], mults=mults)
        for k in ('amp1', 'amp2', 't_slip', 't_flight'):
            if k in info:
                d[k] = info[k]
        pts.append(d)
        if verbose:
            print(f"{par_name}={x[n]*par_scale:8.4f}  amp={info['amp']:.5f}  |μ|max={max(abs(mults)):.4f}  z={x[:n]}", flush=True)

    record(x, J, info)
    h_cur = ds
    for step in range(n_steps):
        ok = False
        h = h_cur
        for attempt in range(6):
            xp = x + h * tvec
            xn = xp.copy()
            conv = False
            for it in range(12):
                r = jac3(xn)
                if r is None:
                    break
                f0, Jn, info = r
                Fa = np.concatenate([f0, [tvec @ (xn - xp)]])
                Ja = np.vstack([Jn, tvec])
                try:
                    dx = -np.linalg.solve(Ja, Fa)
                except np.linalg.LinAlgError:
                    break
                xn = xn + dx
                if np.linalg.norm(dx) < 1e-9:
                    conv = True
                    break
            if conv:
                ok = True
                break
            h *= 0.5
        h_cur = h if not ok else (min(abs(ds), abs(h) * 1.5) * np.sign(ds))
        if not ok:
            if verbose:
                print('延拓失败，停止')
            break
        r = jac3(xn)
        if r is None:
            break
        f0, Jn, info = r
        tnew = np.linalg.svd(Jn)[2][-1]
        if tnew @ tvec < 0:
            tnew = -tnew
        x, tvec = xn, tnew
        record(x, Jn, info)
        par = x[n] * par_scale
        if not (par_range[0] <= par <= par_range[1]):
            break
        if amp_max and info['amp'] > amp_max:
            break
        if info['amp'] < 1e-4:
            break
    return pts
