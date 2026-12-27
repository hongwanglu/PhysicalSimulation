# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""行李箱摇摆的数值模拟（无量纲：l = 2, g = 1，所以长度单位 l/2，时间单位 sqrt(l/2g)，V = Fr）。

状态 y = (phi, psi, theta, dphi, dpsi, dtheta)，加上离散量 s = 支撑轮（+1 = W+，-1 = W-）。
单轮支撑阶段解 Lagrange-d'Alembert 方程 (3.20)，约束用 Baumgarte 稳定化；
另一轮落地时用冲击映射 (3.21)-(3.23)（广义形式，任意质量分布都适用）换支撑轮。
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import fsolve, brentq

from . import _generated as G

BAUM = 8.0  # Baumgarte 稳定化频率（无量纲）
OVER_MARGIN = 0.02  # η 到达 ηM 时约束奇异（箱面竖直），提前判倾覆


@dataclass
class Suitcase:
    alpha: float = 0.92
    NL: float = 100 / 13      # 2L/l
    NH: float = 37 / 13       # 2H/l
    Nh: float = 851 / 260     # h/l
    Fr: float = 5.0           # V sqrt(2/(g l))
    rho: float = 1.0          # 冲击附加耗散因子 (3.23)
    # ---- 扩展：左右不对称 ----
    dm: float = 0.0           # 质量不对称：右 M(1+dm)，左 M(1-dm)
    ey: float = 0.0           # 两个质量整体沿轮轴方向的横向偏移（单位 l/2）
    extra: tuple = ()         # 额外点质量 (m, X, Y, Z)，静止位置，单位 l/2，m 以 M 为单位
    # ---- 扩展：箱子厚度 ----
    Dn: float = 0.0           # 两个质量沿箱面法向（静止时朝上）离开"把手-轮轴"平面的距离，单位 l/2
    # ---- 扩展：质量分布（惯量）----
    # sy 不为 None 时改用"箱体模式"：总质量 2M，重心在轴上距 O 为 H、法向偏 Dn、横向偏 ey，
    # 对重心的二阶矩为 (sa², sy², sn²)（沿箱轴、沿轮轴、沿箱面法向），用 4 个点质量精确表示：
    # 重心 + (±sa, ±sy, ±sn)，取负号个数为偶数的 4 个组合（交叉矩为零）。均匀长方体 s = 边长/√12。
    sy: float = None
    sa: float = 0.0
    sn: float = 0.0
    # ---- 扩展：轮半径（原文模型为 0），单位 l/2 ----
    rw: float = 0.0
    # ---- 箱体几何（新模型翻倒判据"箱体触地"用；原文铝框为 None）----
    # (a_lo, a_hi, n_lo, n_hi, y_half)，单位 l/2：箱体在静止系中沿 â 占 [a_lo,a_hi]（从 O 量），沿 n̂ 占 [n_lo,n_hi]，横向 ±y_half
    box: tuple = None
    # ---- 转弯：参考系绕竖直轴的角速度（单位 sqrt(2g/l)），转弯半径 R = Fr/Om（单位 l/2），Om>0 时 W+ 为外侧轮 ----
    Om: float = 0.0

    def params(self):
        a = self.alpha
        L = self.NL          # l/2 = 1 → L = NL
        H = self.NH          # H = NH * l/2
        h = 2 * self.Nh      # h = Nh * l
        p = [a, L, 2.0, self.Fr, 1.0]
        ax = np.array([np.sin(a), 0, -np.cos(a)]); ny = np.array([0, 1.0, 0]); nn = np.array([np.cos(a), 0, np.sin(a)])
        if self.sy is None:
            X = H * np.sin(a) + self.Dn * np.cos(a)
            Z = -H * np.cos(a) + self.Dn * np.sin(a)
            masses = [
                (1 + self.dm, X, +h / 2 + self.ey, Z),
                (1 - self.dm, X, -h / 2 + self.ey, Z),
            ]
        else:
            G0 = H * ax + (self.ey + self.dm * h) * ny + self.Dn * nn
            masses = [(0.5, *(G0 + i * self.sa * ax + j * self.sy * ny + k * self.sn * nn))
                      for i, j, k in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
        masses += list(self.extra)
        masses += [(0.0, 0.0, 0.0, 0.0)] * (G.NMASS - len(masses))
        assert len(masses) == G.NMASS
        for m in masses:
            p += list(m)
        p.append(self.Om)
        p.append(self.rw)
        return np.array(p, dtype=float)

    @property
    def eta_M(self):
        """箱面转到竖直时的侧倾角，原文 (2.1)：cos ηM = cos α + (r/L)(1 - cos ηM) - (l/2L) sin ηM"""
        a, lL, rL = self.alpha, 1 / self.NL, self.rw / self.NL  # l/(2L) = 1/NL，r/L = rw/NL
        return brentq(lambda e: np.cos(e) - np.cos(a) - rL * (1 - np.cos(e)) + lL * np.sin(e), 1e-6, np.pi / 2)

    def static_family(self, s=+1, n=400):
        """单轮 W_s 着地、速度为零的静态姿态族：返回 (eta, 重心高度)。"""
        p = self.params()
        W = _W[s]
        th = np.linspace(0, -s * 1.6, n)  # W+ 着地 → θ<0；扫到 η 超过 ηM 为止
        etas, zg, psi = [], [], 0.0
        ms = p[5:5 + 4 * G.NMASS].reshape(-1, 4)
        for t in th:
            psi = fsolve(lambda x: [W['A0'](np.array([0.0, x[0], t]), p)], [psi], xtol=1e-13)[0]
            q = np.array([0.0, psi, t])
            if abs(W['A0'](q, p)) > 1e-9 or (etas and abs(G.eta(q, p)) < etas[-1]):
                break  # η 到 ηM 后会回头，截断
            R = G.rotmat(q, p)
            z = sum(m[0] * (R @ m[1:])[2] for m in ms) / ms[:, 0].sum()
            etas.append(abs(G.eta(q, p))); zg.append(z)
        return np.array(etas), np.array(zg)

    def eta_tip(self, s=+1):
        """静态倾覆角：静态姿态族上重心最高处（Dn=0、dm=0 时等于 ηM）。"""
        e, z = self.static_family(s)
        return e[np.argmax(z)]


# ---------------- 连续动力学 ----------------
_W = {+1: dict(A0=G.A0_p, gA0=G.gradA0_p, qA0=G.quadA0_p, a=G.nh_a_p, b=G.nh_b_p, qnh=G.nh_quad_p, pos=G.wheelpos_p),
      -1: dict(A0=G.A0_m, gA0=G.gradA0_m, qA0=G.quadA0_m, a=G.nh_a_m, b=G.nh_b_m, qnh=G.nh_quad_m, pos=G.wheelpos_m)}


def accel(y, p, s):
    """返回 (qdd, lamP, lamR)"""
    q, qd = y[:3], y[3:]
    W = _W[s]
    M = G.mass_matrix(q, p)
    f = G.f_free(q, qd, p)
    gA = W['gA0'](q, p)
    a = W['a'](q, p)
    c = W['A0'](q, p)
    cd = gA @ qd
    cnh = a @ qd + W['b'](q, p)
    A = np.zeros((5, 5))
    A[:3, :3] = M
    A[:3, 3] = -gA
    A[:3, 4] = -a
    A[3, :3] = gA
    A[4, :3] = a
    rhs = np.empty(5)
    rhs[:3] = f
    rhs[3] = -W['qA0'](q, qd, p) - 2 * BAUM * cd - BAUM ** 2 * c
    rhs[4] = -W['qnh'](q, qd, p) - BAUM * cnh
    x = np.linalg.solve(A, rhs)
    return x[:3], x[3], x[4]


def rhs(t, y, p, s):
    qdd, _, _ = accel(y, p, s)
    return np.concatenate([y[3:], qdd])


# ---------------- 冲击映射 ----------------
def impact(y, p, s_new, rho):
    """另一轮 W_{s_new} 落地瞬间：位置不变，速度跳变。返回新状态。"""
    q, qdb = y[:3], y[3:]
    W = _W[s_new]
    K = G.ang_mom_matrix(q, p)
    n = W['pos'](q, p)
    n = n / np.linalg.norm(n)
    A = np.vstack([W['gA0'](q, p), W['a'](q, p), n @ K])
    r = np.array([0.0, -W['b'](q, p), rho * (n @ K @ qdb)])
    qda = np.linalg.solve(A, r)
    return np.concatenate([q, qda])


# ---------------- 初始条件 ----------------
def rest_state(sc: Suitcase, theta_i, p=None):
    """原文做法：给定 theta，速度为零，解 phi, psi 满足 A0 = 0 和 B = 0。"""
    p = sc.params() if p is None else p
    s = -1 if theta_i > 0 else +1  # theta>0 → W+ 抬起 → W- 支撑
    W = _W[s]

    def F(x):
        q = np.array([x[0], x[1], theta_i])
        return [W['A0'](q, p), W['b'](q, p)]

    guess = [theta_i / np.tan(sc.alpha) * 0.5, 0.0]
    phi, psi = fsolve(F, guess, xtol=1e-13)
    y = np.array([phi, psi, theta_i, 0.0, 0.0, 0.0])
    assert max(abs(np.array(F([phi, psi])))) < 1e-9
    return y, s


# ---------------- 主积分循环 ----------------
@dataclass
class Result:
    t_imp: list = field(default_factory=list)      # 每次换轮的时间
    y_imp: list = field(default_factory=list)      # 冲击后状态
    s_imp: list = field(default_factory=list)      # 冲击后支撑轮
    amps: list = field(default_factory=list)       # 每个半周期的 |eta| 极大值
    t_amp: list = field(default_factory=list)
    status: str = 'running'                        # 'damped' / 'overturn' / 'tmax' / 'liftoff'
    min_lamP: float = np.inf
    traj: list = field(default_factory=list)       # (t, y, s) 片段（record=True 时）


def _eta_of(y):
    return np.arcsin(np.cos(y[1]) * np.sin(y[2]))


def simulate(sc: Suitcase, y0, s0, t_max=400.0, max_impacts=None, record=False,
             damp_tol=1e-4, rtol=1e-10, atol=1e-12, p=None):
    p = sc.params() if p is None else p
    etaM = sc.eta_M
    res = Result()
    t, y, s = 0.0, np.array(y0, float), s0

    while t < t_max:
        other = -s

        def ev_impact(tt, yy, *_):
            return _W[other]['A0'](yy[:3], p)
        ev_impact.terminal = True
        ev_impact.direction = -1

        def ev_over(tt, yy, *_):
            return etaM - OVER_MARGIN - abs(_eta_of(yy))
        ev_over.terminal = True
        ev_over.direction = -1

        def ev_peak(tt, yy, *_):  # d/dt (cos psi sin theta) = 0
            return -np.sin(yy[1]) * yy[4] * np.sin(yy[2]) + np.cos(yy[1]) * np.cos(yy[2]) * yy[5]
        ev_peak.terminal = False

        sol = solve_ivp(rhs, (t, t_max), y, method='DOP853', args=(p, s), rtol=rtol, atol=atol,
                        events=(ev_impact, ev_over, ev_peak), dense_output=record)
        if record:
            res.traj.append((sol.t, sol.y, s))
        # 记录法向反力（检查单侧约束：λP 必须 ≥ 0，否则支撑轮会离地）
        for k in range(0, sol.y.shape[1], max(1, sol.y.shape[1] // 20)):
            _, lp, _ = accel(sol.y[:, k], p, s)
            res.min_lamP = min(res.min_lamP, lp)
        # 振幅：取这一段的 |eta| 极大
        if len(sol.t_events[2]):
            etas = [abs(_eta_of(yy)) for yy in sol.y_events[2]]
            k = int(np.argmax(etas))
            res.amps.append(etas[k])
            res.t_amp.append(sol.t_events[2][k])
        if sol.status == 1 and len(sol.t_events[1]):
            res.status = 'overturn'
            return res
        if sol.status == 1 and len(sol.t_events[0]):
            t = sol.t_events[0][0]
            yb = sol.y_events[0][0]
            y = impact(yb, p, other, sc.rho)
            s = other
            res.t_imp.append(t)
            res.y_imp.append(y.copy())
            res.s_imp.append(s)
            if max_impacts and len(res.t_imp) >= max_impacts:
                res.status = 'max_impacts'
                return res
            if res.amps and res.amps[-1] < damp_tol:
                res.status = 'damped'
                return res
            # 冲击后在 θ=ψ=0 处，新事件函数（离开的那个轮子的高度）从 0 开始增长；
            # 向前推一个极小步避免在起点误触发
            continue
        if sol.status == 0:
            # 没有冲击：要么已经衰减到静止（单轮支撑不可能长时间静止，说明已回到双轮着地附近）
            res.status = 'tmax'
            return res
        raise RuntimeError(sol.message)
    res.status = 'tmax'
    return res
