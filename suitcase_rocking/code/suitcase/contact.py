# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""三态接触：粘滞（纯滚动，原文）/ 滑动（库仑摩擦）/ 腾空（两轮都离地，只挂在手上）。

模式 mode：
  ('stick', s)        轮 W_s 着地且不横滑：原文的 5×5 方程（sim.accel）
  ('slip', s, sig)    轮 W_s 着地、横向滑动；滑移速度 v_s 的符号为 sig。横向摩擦力 = -mu·sig·λP
  ('flight',)         两轮都不着地：M q̈ = f

记号（与 derive.py 一致）：
  λP   法向力（对应约束"接触点高度 A0 = 0"，>0 表示地面往上推）
  c_nh = a·q̇ + b = -(v_rel·u_h)，u_h 是轮轴的水平投影（长度 |u_h|），v_rel 是接触点相对皮带的速度
  滑移速度 v_s = v_rel·û = -c_nh/|u_h|；粘滞时横向力 F_lat = -λR |u_h|（沿 û）
  滑动时广义摩擦力 Q = mu·sig·λP·a/|u_h|，即相当于 λR = κ λP，κ = mu·sig/|u_h|

转换：
  粘滞 → 滑动：|F_lat| > mu λP，sig = sign(λR)（朝着摩擦力打不住的方向滑）
  滑动 → 粘滞：v_s 过零且粘滞所需 |F_lat| ≤ mu λP；否则反向滑动
  着地 → 腾空：λP 过零
  落地（另一轮或腾空后任一轮）：冲击。先按纯滚动冲击（含 ρ）算，若所需横向冲量超过 mu·法向冲量，
  改为滑动冲击：冲量方向 (∇A0 + κ a)，法向速度归零，ρ 不再使用（耗散来自摩擦）。
mu = inf 时与 sim.simulate 完全一致。
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp

from .sim import Suitcase, _W, BAUM, OVER_MARGIN, accel, impact, rest_state, _eta_of
from . import _generated as G

REAL = dict(  # 真实两轮登机箱（单位 l/2 = 16 cm；来源见报告第 6 节）
    alpha=np.radians(45), NL=100 / 16, NH=(100 - 22) / 16, rw=3.5 / 16,
    sa=55 / 12 ** 0.5 / 16, sy=36 / 12 ** 0.5 / 16, sn=23 / 12 ** 0.5 / 16, Dn=11.5 / 16)


def uh_norm(q, p):
    u = G.axle_dir(q, p)
    return np.hypot(u[0], u[1])


def slip_vel(y, p, s):
    q, qd = y[:3], y[3:]
    W = _W[s]
    return -(W['a'](q, p) @ qd + W['b'](q, p)) / uh_norm(q, p)


def accel_slip(y, p, s, kappa):
    """滑动：返回 (qdd, λP)"""
    q, qd = y[:3], y[3:]
    W = _W[s]
    M = G.mass_matrix(q, p)
    f = G.f_free(q, qd, p)
    gA = W['gA0'](q, p)
    a = W['a'](q, p)
    c = W['A0'](q, p)
    A = np.zeros((4, 4))
    A[:3, :3] = M
    A[:3, 3] = -(gA + kappa * a)
    A[3, :3] = gA
    rhs = np.empty(4)
    rhs[:3] = f
    rhs[3] = -W['qA0'](q, qd, p) - 2 * BAUM * (gA @ qd) - BAUM ** 2 * c
    x = np.linalg.solve(A, rhs)
    return x[:3], x[3]


def accel_flight(y, p):
    q, qd = y[:3], y[3:]
    return np.linalg.solve(G.mass_matrix(q, p), G.f_free(q, qd, p))


def stick_forces(y, p, s):
    """粘滞所需的法向力和横向力 (λP, F_lat)"""
    _, lp, lr = accel(y, p, s)
    return lp, -lr * uh_norm(y[:3], p)


def mode_rhs(t, y, p, mode, mu):
    if mode[0] == 'stick':
        qdd = accel(y, p, mode[1])[0]
    elif mode[0] == 'slip':
        s, sig = mode[1], mode[2]
        qdd = accel_slip(y, p, s, mu * sig / uh_norm(y[:3], p))[0]
    else:
        qdd = accel_flight(y, p)
    return np.concatenate([y[3:], qdd])


def landing(y, p, s_new, rho, mu, tol=1e-12):
    """轮 W_{s_new} 落地的冲击：只含接触力的冲量模型。
    冲量 = 法向 Λn·∇A0 + 横向 Λt·t，t = -a/|u_h|（横向单位滑速的行）。完全塑性：碰后法向速度为 0。
    先试粘滞（碰后横滑为 0），要求 Λn ≥ 0 且 |Λt| ≤ μΛn；否则按库仑滑动冲击。
    若碰后旧轮仍向下（法速 < 0），改为两轮联合冲击，之后两轮着地 → 'settled'。
    ρ 在新模型中不使用（参数保留只为接口兼容）。返回 (新状态, 新模式, 说明)。"""
    q, qd = y[:3], y[3:].copy()
    M = G.mass_matrix(q, p)
    U = uh_norm(q, p)
    Wn, Wo = _W[s_new], _W[-s_new]
    n1 = Wn['gA0'](q, p)
    t = -Wn['a'](q, p) / U
    ct = -Wn['b'](q, p) / U
    vn, vs = n1 @ qd, t @ qd + ct
    J = np.vstack([n1, t])
    Minv = np.linalg.solve(M, J.T)
    D = J @ Minv
    lam = np.linalg.solve(D, -np.array([vn, vs]))
    if lam[0] >= -tol and (not np.isfinite(mu) or abs(lam[1]) <= mu * lam[0]):
        qn, mode, info = qd + Minv @ lam, ('stick', s_new), 'stick-impact'
    elif not np.isfinite(mu):
        return y, ('painleve',), 'impact-unresolved'
    else:
        sig = -np.sign(lam[1])
        gam = D[0, 0] - mu * sig * D[0, 1]
        if gam <= tol:
            return y, ('painleve',), 'impact-unresolved'
        jn = -vn / gam
        qn = qd + Minv @ np.array([jn, -mu * sig * jn])
        vs2 = t @ qn + ct
        mode = ('slip', s_new, float(np.sign(vs2))) if abs(vs2) > 1e-12 else ('stick', s_new)
        info = 'slip-impact'
    # 旧轮检查：若仍在地面且被压向地面，做两轮联合冲击
    no = Wo['gA0'](q, p)
    if abs(Wo['A0'](q, p)) < 1e-7 and no @ qn < -1e-9:
        J3 = np.vstack([n1, no, t])
        Minv3 = np.linalg.solve(M, J3.T)
        D3 = J3 @ Minv3
        v3 = np.array([vn, no @ qd, vs])
        lam3 = np.linalg.solve(D3, -v3)
        if min(lam3[:2]) >= -tol and (not np.isfinite(mu) or abs(lam3[2]) <= mu * (lam3[0] + lam3[1])):
            return np.concatenate([q, qd + Minv3 @ lam3]), ('settled',), 'dual-stick'
        if np.isfinite(mu):
            sig = -np.sign(lam3[2])
            # 横向冲量 = -μσ(Λn1+Λn2)；未知 Λn1, Λn2 由两轮法速为零确定
            Mn = np.linalg.solve(M, np.vstack([n1 - mu * sig * t, no - mu * sig * t]).T)
            A = np.vstack([n1, no]) @ Mn
            ln = np.linalg.solve(A, -np.array([vn, no @ qd]))
            if min(ln) >= -tol:
                return np.concatenate([q, qd + Mn @ ln]), ('settled',), 'dual-slip'
        return y, ('painleve',), 'dual-unresolved'
    return np.concatenate([q, qn]), mode, info


def _vs_dot(y, p, s, qdd, h=1e-7):
    y2 = y.copy(); y2[:3] += h * y[3:]; y2[3:] += h * qdd
    return (slip_vel(y2, p, s) - slip_vel(y, p, s)) / h


def flight_ok(y, p, s):
    """腾空是否自洽：轮 W_s 的离地加速度 ≥ 0"""
    W = _W[s]
    qdd = accel_flight(y, p)
    return W['gA0'](y[:3], p) @ qdd + W['qA0'](y[:3], y[3:], p) >= 0


def resolve(y, p, s, mu):
    """滑移速度为零、轮 W_s 着地时选一个自洽的接触模式（粘滞 > 滑动 > 腾空）。
    都不自洽（或两个滑动方向都自洽）就是 Painlevé 型悖论，返回 ('painleve',)。"""
    lp, fl = stick_forces(y, p, s)
    if lp >= 0 and (not np.isfinite(mu) or abs(fl) <= mu * lp):
        return ('stick', s)
    ok = []
    if np.isfinite(mu):
        for sig in (+1.0, -1.0):
            qdd, lP = accel_slip(y, p, s, mu * sig / uh_norm(y[:3], p))
            if lP >= 0 and sig * _vs_dot(y, p, s, qdd) > 0:
                ok.append(('slip', s, sig))
    if len(ok) == 1:
        return ok[0]
    if not ok and flight_ok(y, p, s):
        return ('flight',)
    return ('painleve',)


@dataclass
class CResult:
    status: str = 'running'      # damped / overturn / tmax / settled / error
    amps: list = field(default_factory=list)
    t_amp: list = field(default_factory=list)
    events: list = field(default_factory=list)   # (t, 说明)
    traj: list = field(default_factory=list)     # (t, y, mode)
    over_side: int = 0
    y_end: object = None
    mode_end: object = None
    t_end: float = 0.0
    t_slip: float = 0.0
    t_flight: float = 0.0


def simulate_c(sc: Suitcase, y0, s0, mu=np.inf, t_max=300.0, record=False, damp_tol=1e-4,
               rtol=1e-9, atol=1e-11, max_switch=4000, mode0=None, stop_at_land=False):
    """stop_at_land=True：第一次落地冲击后立即返回（res.y_end, res.mode_end），用于 Poincaré 映射"""
    p = sc.params()
    etaM = sc.eta_M
    res = CResult()
    t, y, mode = 0.0, np.array(y0, float), (mode0 or ('stick', s0))
    t_last_contact_change = -1.0
    for _ in range(max_switch):
        if t >= t_max:
            res.status = 'tmax'
            return res
        # 段首一致性检查（见 resolve）
        if mode[0] == 'stick':
            new = resolve(y, p, mode[1], mu)
            if new != mode:
                mode = new; res.events.append((t, 'resolve', mode))
        elif mode[0] == 'slip':
            if accel_slip(y, p, mode[1], mu * mode[2] / uh_norm(y[:3], p))[1] < 0:
                mode = ('flight',) if flight_ok(y, p, mode[1]) else ('painleve',)
                res.events.append((t, 'lift0', mode))
        if mode[0] == 'painleve':
            res.status = 'painleve'
            return res
        evs, names = [], []

        def add(fn, name, direction):
            fn.terminal = True
            fn.direction = direction
            evs.append(fn); names.append(name)

        t0 = t

        def ev_over(tt, yy, *_):
            return etaM - OVER_MARGIN - abs(_eta_of(yy))
        add(ev_over, 'over', -1)
        if mode[0] in ('stick', 'slip'):
            s = mode[1]

            def ev_land(tt, yy, *_):
                return _W[-s]['A0'](yy[:3], p) + 1e-12
            add(ev_land, 'land', -1)
        if mode[0] == 'stick':
            def ev_lift(tt, yy, *_):
                return accel(yy, p, s)[1]
            add(ev_lift, 'lift', -1)
            if np.isfinite(mu):
                def ev_slip(tt, yy, *_):
                    lp, fl = stick_forces(yy, p, s)
                    return mu * lp - abs(fl)
                add(ev_slip, 'slip', -1)
        elif mode[0] == 'slip':
            sig = mode[2]
            kap_s = mu * sig

            def ev_lift(tt, yy, *_):
                return accel_slip(yy, p, s, kap_s / uh_norm(yy[:3], p))[1]
            add(ev_lift, 'lift', -1)

            def ev_stop(tt, yy, *_):
                return slip_vel(yy, p, s) * sig + 1e-12
            add(ev_stop, 'stop', -1)
        else:
            for sw in (+1, -1):
                def ev_l(tt, yy, *_, sw=sw):
                    return _W[sw]['A0'](yy[:3], p) + 1e-12
                add(ev_l, f'land{sw:+d}', -1)

        def ev_peak(tt, yy, *_):
            return -np.sin(yy[1]) * yy[4] * np.sin(yy[2]) + np.cos(yy[1]) * np.cos(yy[2]) * yy[5]
        ev_peak.terminal = False
        evs.append(ev_peak); names.append('peak')

        try:
            sol = solve_ivp(mode_rhs, (t, t_max), y, method='DOP853', args=(p, mode, mu), rtol=rtol, atol=atol,
                            events=evs, dense_output=record)
        except np.linalg.LinAlgError:
            res.status = 'error'
            return res
        if record:
            res.traj.append((sol.t, sol.y, mode))
        dt = sol.t[-1] - t
        if mode[0] == 'slip':
            res.t_slip += dt
        elif mode[0] == 'flight':
            res.t_flight += dt
        ip = names.index('peak')
        if len(sol.t_events[ip]):
            for tt_, yy_ in zip(sol.t_events[ip], sol.y_events[ip]):
                res.amps.append(abs(_eta_of(yy_))); res.t_amp.append(tt_)
        if sol.status == -1:
            res.status = 'error'
            return res
        if sol.status != 1:
            res.status = 'tmax'
            return res
        hit = [k for k in range(len(names) - 1) if len(sol.t_events[k])]
        k = min(hit, key=lambda k: sol.t_events[k][0])
        name = names[k]
        t = sol.t_events[k][0]
        y = sol.y_events[k][0].copy()
        res.events.append((t, name, mode))
        if name == 'over':
            res.status = 'overturn'
            res.over_side = -int(np.sign(_eta_of(y)))
            return res
        if name == 'land' or name.startswith('land'):
            s_new = -mode[1] if mode[0] != 'flight' else int(name[4:])
            y, mode, info = landing(y, p, s_new, sc.rho, mu)
            res.events.append((t, info, mode))
            if stop_at_land:
                res.status = 'landed'; res.y_end = y; res.mode_end = mode; res.t_end = t
                return res
            if mode[0] == 'settled':          # 两轮联合冲击后都在地面：直线滚动
                res.status = 'settled'
                return res
            if mode[0] == 'painleve':
                res.status = 'painleve'
                return res
            if res.amps and res.amps[-1] < damp_tol:
                res.status = 'damped'
                return res
            continue
        if name == 'lift':
            mode = ('flight',) if flight_ok(y, p, mode[1]) else ('painleve',)
            continue
        if name == 'slip':
            lp, fl = stick_forces(y, p, mode[1])
            # 摩擦力 = -mu·sig·λP 应与 F_lat 同号 → sig = -sign(F_lat)
            mode = ('slip', mode[1], -np.sign(fl))
            continue
        if name == 'stop':
            mode = resolve(y, p, mode[1], mu)
            continue
    res.status = 'max_switch'
    return res


class HalfMapC:
    """带三态接触的对称半周期映射。截面：刚落地后（θ=ψ=0），z = (φ, θ̇, φ̇)，ψ̇ 由法向速度为零确定。"""

    def __init__(self, sc: Suitcase, mu, rtol=1e-10, atol=1e-12):
        self.sc, self.mu, self.rtol, self.atol = sc, mu, rtol, atol
        self.p = sc.params()

    def set(self, **kw):
        for k, v in kw.items():
            if k == 'imu':           # 以 1/μ 为延拓参数：0 = 纯滚动
                self.mu = 1.0 / v if v > 0 else np.inf
            else:
                setattr(self.sc, k, v)
        self.p = self.sc.params()

    def state(self, z, s=-1):
        phi, thd, phid = z
        q = np.array([phi, 0.0, 0.0])
        gA = _W[s]['gA0'](q, self.p)
        psid = -(gA[0] * phid + gA[2] * thd) / gA[1]
        return np.array([phi, 0.0, 0.0, phid, psid, thd])

    def sym(self, z, s=-1):
        y0 = self.state(z, s)
        vs = slip_vel(y0, self.p, s)
        if np.isfinite(self.mu) and abs(vs) > 1e-9:
            mode0 = ('slip', s, float(np.sign(vs)))
        else:
            mode0 = resolve(y0, self.p, s, self.mu)
        r = simulate_c(self.sc, y0, s, mu=self.mu, t_max=200.0, rtol=self.rtol, atol=self.atol,
                       mode0=mode0, stop_at_land=True, max_switch=200)
        if r.status != 'landed' or r.mode_end[0] == 'painleve':
            return None
        ya = r.y_end
        amp = max(r.amps) if r.amps else 0.0
        return -np.array([ya[0], ya[5], ya[3]]), dict(T=r.t_end, amp=amp, t_slip=r.t_slip, t_flight=r.t_flight)
