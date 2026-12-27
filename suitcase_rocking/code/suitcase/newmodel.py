# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""新模型：连续状态、Painlevé 分类、状态切换主循环、翻倒判据。冲击在 impact_new.py。

规格说明：仓库根目录的 模型推导.md（下称"推导"）。每个函数注明对应的节。
记号与 contact.py 一致：
  y = (φ,ψ,θ,φ̇,ψ̇,θ̇)；无量纲 l/2=1、g=1、V=Fr、总质量 m=2（box 模式 4 个点质量各 0.5），力的单位 mg/2。
  轮 s 的法向行 n = ∇A0_s（v_n = n·q̇）；横向约束 a·q̇+b，滑速 v_s = −(a·q̇+b)/cosη（推导第 4 节），
  横向物理力 F_lat（沿 û_h）的广义力 = −F_lat a/cosη；粘滞时写成 λ_R a，F_lat = −λ_R cosη（推导 5(a)）。
模式：('stick',s) ('slip',s,σ) ('flight',) ('two-stick',) ('two-slip',σ)；终止时 ('painleve', 原因)。
"""
from dataclasses import dataclass, field
import numpy as np
from scipy.integrate import solve_ivp

from .sim import Suitcase, _W, BAUM, rest_state
from . import _generated as G

from .impact_new import impact as _impact

# 推导第 7 节：真实登机箱（单位 l/2 = 16 cm）。箱底齐轮轴、背面贴"把手–轮轴"平面，重心距轮轴 27.5 cm。
# 轮半径：沿用原文 r=0（刚性 r 在原文铝框上使起摇速度离实验更远）。实测轮半径 3.5 cm 仅作模型内推论时用 REAL_RW。
REAL_RW = 3.5 / 16
REAL = dict(alpha=np.radians(45), NL=100 / 16, NH=72.5 / 16, rw=0.0,
            sy=36 / 12 ** 0.5 / 16, sa=55 / 12 ** 0.5 / 16, sn=23 / 12 ** 0.5 / 16, Dn=11.5 / 16,
            box=(45 / 16, 100 / 16, 0.0, 23 / 16, 18 / 16), rho=0.83)

EPS_G = 1e-12      # Painlevé 分类中 g 视为 0 的阈值
SINGULAR = 1e3     # 粘滞所需 λ_P 或 |F_lat| 超过它（单位 mg/2，即无量纲）视为约束病态
TOUCH = 1e-9       # 间隙小于它的轮视为在地面上
LIFT_TOL = 1e-9    # 离地判断：自由法向加速度 ≥ −LIFT_TOL 视为可离地（事件点上 λ_P、d 都只剩舍入误差）


# ---------------- 几何（推导 3.1、4、9）----------------
def cos_eta(q, p):
    u = G.axle_dir(q, p)
    return np.hypot(u[0], u[1])


def eta(y):
    return np.arcsin(np.cos(y[1]) * np.sin(y[2]))


def eta_dot(y):
    return (-np.sin(y[1]) * y[4] * np.sin(y[2]) + np.cos(y[1]) * np.cos(y[2]) * y[5]) / np.sqrt(
        max(1e-300, 1 - (np.cos(y[1]) * np.sin(y[2])) ** 2))


def face_up(q, p):
    """k·n̂ = sinα cosθ cosψ − cosα sinψ（推导 3.1）。变号 = 箱面越过竖直。"""
    a = p[0]
    return np.sin(a) * np.cos(q[2]) * np.cos(q[1]) - np.cos(a) * np.sin(q[1])


def tip_val(q, p, s):
    """翻倒判据（只用这一条）：重心越过"手–支撑轮 s"轴所在的竖直面。值 = k·(r_P × r_G)，
    归一到静止时为正；变负即重力矩由回正变为外翻。r=0 时接地点 r_P = L â + s ŷ。与 nbseg.tip_val 逐式对应。"""
    a, L = p[0], p[1]
    k = np.array([-np.sin(q[1]), np.sin(q[2]) * np.cos(q[1]), np.cos(q[2]) * np.cos(q[1])])
    ms = p[5:5 + 4 * G.NMASS].reshape(-1, 4)
    rG = (ms[:, :1] * ms[:, 1:]).sum(0) / ms[:, 0].sum()
    c = np.cross([L * np.sin(a), float(s), -L * np.cos(a)], rG)
    v = k @ c
    return v if c[2] > 0 else -v


def body_clearance(q, p, box):
    """8 个箱角的最小高度减地面高度（推导 3.1"箱体触地"）。高度 = k·r0，地面 z = −(L cosα + r)。"""
    a, L, rw = p[0], p[1], p[-1]
    k = np.array([-np.sin(q[1]), np.sin(q[2]) * np.cos(q[1]), np.cos(q[2]) * np.cos(q[1])])
    ah = np.array([np.sin(a), 0, -np.cos(a)]); nh = np.array([np.cos(a), 0, np.sin(a)])
    ka, ky, kn = k @ ah, k[1], k @ nh
    a_lo, a_hi, n_lo, n_hi, yh = box
    zmin = min(a_lo * ka, a_hi * ka) + min(n_lo * kn, n_hi * kn) - yh * abs(ky)
    return zmin + L * np.cos(a) + rw


def nu(y, p):
    """两个轮接触点的侧移角 ν = atan2(r_P·u_y, r_P·u_x)（推导第 9 节），返回 (ν₊, ν₋)。"""
    q = y[:3]
    return tuple(float(np.arctan2(r[1], r[0])) for r in (_W[+1]['pos'](q, p), _W[-1]['pos'](q, p)))


def slip_vel(y, p, s):
    """v_s = −(a·q̇+b)/cosη（推导第 4 节）"""
    q, qd = y[:3], y[3:]
    return -(_W[s]['a'](q, p) @ qd + _W[s]['b'](q, p)) / cos_eta(q, p)


# ---------------- 连续状态（推导第 5 节）----------------
def _single_py(y, p, s, kappa=None):
    """单轮着地。kappa=None：粘滞 5×5（推导 5(a)）；否则滑动 4×4，广义摩擦力 λ_P κ a，κ=μσ/cosη（推导 5(b)）。
    返回 (q̈, λ_P, λ_R)，滑动时 λ_R = κλ_P。约束用 Baumgarte 稳定化（与 sim.accel 相同）。"""
    q, qd = y[:3], y[3:]
    W = _W[s]
    M = G.mass_matrix(q, p)
    f = G.f_free(q, qd, p)
    n = W['gA0'](q, p)
    a = W['a'](q, p)
    rn = -W['qA0'](q, qd, p) - 2 * BAUM * (n @ qd) - BAUM ** 2 * W['A0'](q, p)
    if kappa is None:
        A = np.zeros((5, 5))
        A[:3, :3] = M; A[:3, 3] = -n; A[:3, 4] = -a; A[3, :3] = n; A[4, :3] = a
        rt = -W['qnh'](q, qd, p) - BAUM * (a @ qd + W['b'](q, p))
        x = np.linalg.solve(A, np.r_[f, rn, rt])
        return x[:3], x[3], x[4]
    A = np.zeros((4, 4))
    A[:3, :3] = M; A[:3, 3] = -(n + kappa * a); A[3, :3] = n
    x = np.linalg.solve(A, np.r_[f, rn])
    return x[:3], x[3], kappa * x[3]


def _two_py(y, p, kappa=None):
    """两轮着地（推导 5(d)）。横向行用 a₊（θ=ψ=0 时两轮相同，含 h_P = L cosα + r）。
    kappa=None：两轮粘滞 6×6，返回 (q̈, N₊, N₋, λ_R)；否则两轮一起横滑，总摩擦广义力 (N₊+N₋)κa，返回 λ_R=κ(N₊+N₋)。"""
    q, qd = y[:3], y[3:]
    M = G.mass_matrix(q, p)
    f = G.f_free(q, qd, p)
    n1, n2 = _W[+1]['gA0'](q, p), _W[-1]['gA0'](q, p)
    r1 = -_W[+1]['qA0'](q, qd, p) - 2 * BAUM * (n1 @ qd) - BAUM ** 2 * _W[+1]['A0'](q, p)
    r2 = -_W[-1]['qA0'](q, qd, p) - 2 * BAUM * (n2 @ qd) - BAUM ** 2 * _W[-1]['A0'](q, p)
    a = _W[+1]['a'](q, p)
    if kappa is None:
        A = np.zeros((6, 6))
        A[:3, :3] = M; A[:3, 3] = -n1; A[:3, 4] = -n2; A[:3, 5] = -a
        A[3, :3] = n1; A[4, :3] = n2; A[5, :3] = a
        rt = -_W[+1]['qnh'](q, qd, p) - BAUM * (a @ qd + _W[+1]['b'](q, p))
        x = np.linalg.solve(A, np.r_[f, r1, r2, rt])
        return x[:3], x[3], x[4], x[5]
    A = np.zeros((5, 5))
    A[:3, :3] = M; A[:3, 3] = -(n1 + kappa * a); A[:3, 4] = -(n2 + kappa * a); A[3, :3] = n1; A[4, :3] = n2
    x = np.linalg.solve(A, np.r_[f, r1, r2])
    return x[:3], x[3], x[4], kappa * (x[3] + x[4])


def _flight_py(y, p):
    """腾空 M q̈ = f（推导 5(c)）"""
    return np.linalg.solve(G.mass_matrix(y[:3], p), G.f_free(y[:3], y[3:], p))


# ---- numba 编译版分派（与上面的 _py 参照实现逐式相同；USE_NB=False 切回参照实现）----
try:
    from . import newmodel_nb as _NB
    USE_NB = True
except Exception:                     # numba 不可用
    USE_NB = False


def _single(y, p, s, kappa=None):
    if not USE_NB:
        return _single_py(y, p, s, kappa)
    x = _NB.single_nb(np.asarray(y, float), p, int(s), kappa is not None, 0.0 if kappa is None else float(kappa))
    return x[:3], x[3], x[4]


def _two(y, p, kappa=None):
    if not USE_NB:
        return _two_py(y, p, kappa)
    x = _NB.two_nb(np.asarray(y, float), p, kappa is not None, 0.0 if kappa is None else float(kappa))
    return x[:3], x[3], x[4], x[5]


def _flight(y, p):
    if not USE_NB:
        return _flight_py(y, p)
    return _NB.flight_nb(np.asarray(y, float), p)



def forces(y, p, mode, mu):
    """返回 dict(qdd, lamP 或 N=(N₊,N₋), F_lat, v_s)。F_lat 是物理横向力（沿支撑轮 û_h；两轮时为总力）。"""
    q = y[:3]
    k = mode[0]
    if k == 'stick':
        qdd, lp, lr = _single(y, p, mode[1])
        return dict(qdd=qdd, lamP=lp, F_lat=-lr * cos_eta(q, p), v_s=slip_vel(y, p, mode[1]))
    if k == 'slip':
        s, sig = mode[1], mode[2]
        qdd, lp, _ = _single(y, p, s, mu * sig / cos_eta(q, p))
        return dict(qdd=qdd, lamP=lp, F_lat=-mu * sig * lp, v_s=slip_vel(y, p, s))
    if k == 'two-stick':
        qdd, n1, n2, lr = _two(y, p)
        return dict(qdd=qdd, N=(n1, n2), F_lat=-lr * cos_eta(q, p), v_s=slip_vel(y, p, +1))
    if k == 'two-slip':
        sig = mode[1]
        qdd, n1, n2, _ = _two(y, p, mu * sig / cos_eta(q, p))
        return dict(qdd=qdd, N=(n1, n2), F_lat=-mu * sig * (n1 + n2), v_s=slip_vel(y, p, +1))
    return dict(qdd=_flight(y, p), F_lat=0.0)


def mode_rhs(t, y, p, mode, mu):
    return np.concatenate([y[3:], forces(y, p, mode, mu)['qdd']])


# ---------------- Painlevé 分类（推导第 5 节"Painlevé 情形"）----------------
def slip_lcp(y, p, s, sig, mu):
    """滑动时 Ä0 = g λ_P + d：g = n M⁻¹(n+κa)ᵀ，d = λ_P=0 时的 Ä0（含与积分相同的 Baumgarte 项）"""
    q, qd = y[:3], y[3:]
    W = _W[s]
    M = G.mass_matrix(q, p)
    n = W['gA0'](q, p)
    kap = mu * sig / cos_eta(q, p)
    g = n @ np.linalg.solve(M, n + kap * W['a'](q, p))
    d = free_lift(y, p, s)
    return g, d


def free_lift(y, p, s):
    """自由运动（不受接触力）下轮 s 的离地加速度 Ä0_free（含 Baumgarte 项）"""
    q, qd = y[:3], y[3:]
    W = _W[s]
    n = W['gA0'](q, p)
    return n @ _flight(y, p) + W['qA0'](q, qd, p) + 2 * BAUM * (n @ qd) + BAUM ** 2 * W['A0'](q, p)


def lcp_class(g, d):
    """推导第 5 节的 7 种情形。返回 'contact'（贴地，λ_P=−d/g≥0 唯一）、'lift'（离地唯一）、
    'zero'（只有零力零加速度解，由高阶导数定，不是悖论，按贴地处理）、'none'（无解）、'two'（两解）、'indet'（不确定）"""
    if g > EPS_G:
        return 'contact' if d <= 0 else 'lift'
    if g < -EPS_G:
        return 'none' if d < 0 else ('two' if d > 0 else 'zero')
    return 'lift' if d > 0 else ('none' if d < 0 else 'indet')


def _vs_dot0(y, p, s, qdd):
    """v_s=0 处的 v̇_s = −(a·q̈ + d/dt(a)·q̇ + ḃ)/cosη（a·q̇+b=0，所以 1/cosη 的导数项为零）"""
    q, qd = y[:3], y[3:]
    return -(_W[s]['a'](q, p) @ qdd + _W[s]['qnh'](q, qd, p)) / cos_eta(q, p)


def classify_single(y, p, s, mu):
    """单轮 s 着地、滑速为零时选模式（推导第 5 节状态切换表"滑动 → v_s 降到 0"）：
    粘滞可行 → stick；否则唯一可行的滑动方向（Painlevé 分类为贴地，且 σ v̇_s > 0）→ slip；
    否则自由运动下离地 → flight；否则 Painlevé。滑动方向有两解/不确定的也算 Painlevé。"""
    qdd, lp, lr = _single(y, p, s)
    F = -lr * cos_eta(y[:3], p)
    if lp >= 0 and (not np.isfinite(mu) or abs(F) <= mu * lp):
        return ('stick', s)
    if np.isfinite(mu):
        ok, amb = [], []
        for sig in (+1.0, -1.0):
            g, d = slip_lcp(y, p, s, sig, mu)
            c = lcp_class(g, d)
            if c in ('contact', 'zero', 'two'):
                qs = _single(y, p, s, mu * sig / cos_eta(y[:3], p))[0]
                if sig * _vs_dot0(y, p, s, qs) > 0:
                    (ok if c != 'two' else amb).append(sig)
            elif c == 'indet':
                amb.append(sig)
        if amb:
            return ('painleve', 'slip-ambiguous')
        if len(ok) == 1:
            return ('slip', s, ok[0])
        if len(ok) == 2:
            return ('painleve', 'two-slip-directions')
    if free_lift(y, p, s) >= -LIFT_TOL:
        return ('flight',)
    return ('painleve', 'no-consistent-mode')


def check_slip(y, p, s, sig, mu):
    """已在滑动（v_s≠0，方向确定）时的法向判断：贴地 → slip；离地 → flight；否则 Painlevé"""
    c = lcp_class(*slip_lcp(y, p, s, sig, mu))
    if c in ('contact', 'zero'):
        return ('slip', s, sig)
    if c == 'lift':
        return ('flight',)
    return ('painleve', 'slip-' + c)


def classify_two(y, p, mu, at_rest=False):
    """两轮都贴地、法速为零时（推导 5(d)）：有滑速 → 两轮滑动；否则两轮粘滞 → 按所需力方向两轮滑动；
    某轮法向力为负 → 转另一轮单轮支撑；否则 Painlevé。at_rest=True：滑速刚降到 0，忽略残余滑速。"""
    q = y[:3]
    vs = slip_vel(y, p, +1)
    if np.isfinite(mu) and abs(vs) > 1e-12 and not at_rest:
        sig = float(np.sign(vs))
        _, n1, n2, _ = _two(y, p, mu * sig / cos_eta(q, p))
        if n1 >= 0 and n2 >= 0:
            return ('two-slip', sig)
    else:
        _, n1, n2, lr = _two(y, p)
        F = -lr * cos_eta(q, p)
        if n1 >= 0 and n2 >= 0:
            if not np.isfinite(mu) or abs(F) <= mu * (n1 + n2):
                return ('two-stick',)
            sig = -float(np.sign(F))
            _, m1, m2, _ = _two(y, p, mu * sig / cos_eta(q, p))
            if m1 >= 0 and m2 >= 0:
                return ('two-slip', sig)
            n1, n2 = m1, m2
    if n1 < 0 and n2 >= 0:
        return unload_mode(y, p, +1, mu)
    if n2 < 0 and n1 >= 0:
        return unload_mode(y, p, -1, mu)
    if n1 < 0 and n2 < 0 and free_lift(y, p, +1) >= -LIFT_TOL and free_lift(y, p, -1) >= -LIFT_TOL:
        return ('flight',)
    return ('painleve', 'two-wheel')


def _gap_acc(y, p, w, qdd):
    """轮 w 的法向加速度 Ä0_w = n·q̈ + q̇ᵀ∇²A0 q̇（含与积分相同的 Baumgarte 项）"""
    q, qd = y[:3], y[3:]
    W = _W[w]
    n = W['gA0'](q, p)
    return n @ qdd + W['qA0'](q, qd, p) + 2 * BAUM * (n @ qd) + BAUM ** 2 * W['A0'](q, p)


def unload_mode(y, p, sw, mu):
    """两轮着地、轮 sw 卸载（法向力降到 0 或为负）（推导 5(d)、切换表）：下一阶段是另一轮 −sw 单独支撑，
    所以先求 −sw 的单轮模式，再看该模式下轮 sw 的法向加速度是否 ≥ −LIFT_TOL（能离地）；否则 Painlevé。"""
    cand = single_mode(y, p, -sw, mu)
    if cand[0] == 'painleve':
        return cand
    if cand[0] == 'flight':
        return cand if free_lift(y, p, sw) >= -LIFT_TOL else ('painleve', 'two-wheel-lift')
    qdd = forces(y, p, cand, mu)['qdd']
    return cand if _gap_acc(y, p, sw, qdd) >= -LIFT_TOL else ('painleve', 'two-wheel-lift')


def single_mode(y, p, s, mu):
    """单轮 s 贴地：有滑速则按滑动判断，否则 classify_single"""
    vs = slip_vel(y, p, s)
    if np.isfinite(mu) and abs(vs) > 1e-12:
        return check_slip(y, p, s, float(np.sign(vs)), mu)
    return classify_single(y, p, s, mu)


def post_mode(y, p, mu):
    """碰后（或擦地）按接触状态选模式（推导第 6 节"碰后状态由碰后法速决定"）：
    间隙为零且法速不为正的轮视为贴地；两个 → classify_two；一个 → single_mode；零个 → 腾空。"""
    q, qd = y[:3], y[3:]
    on = [s for s in (+1, -1) if abs(_W[s]['A0'](q, p)) < TOUCH and _W[s]['gA0'](q, p) @ qd <= 1e-9]
    if len(on) == 2:
        return classify_two(y, p, mu)
    if len(on) == 1:
        return single_mode(y, p, on[0], mu)
    return ('flight',)


# ---------------- 主循环（推导第 5 节切换表、3.1 节翻倒）----------------
@dataclass
class Result:
    status: str = 'running'   # damped / settled / overturn / painleve / impact-fail / singular / tmax / error / impact
    kind: str = None          # 翻倒类型：tip（重心越过支撑轴竖直面，唯一判据）/ model-failure
    over_side: int = 0        # 倒向：= −sgn(η)（与 contact.py 相同的约定）
    eta_end: float = None
    reason: str = None
    amps: list = field(default_factory=list)
    t_amp: list = field(default_factory=list)
    events: list = field(default_factory=list)    # (t, 名称, info)
    traj: list = field(default_factory=list)      # (t数组, y数组, mode)
    t_slip: float = 0.0
    t_flight: float = 0.0
    t_two: float = 0.0
    n_impact: int = 0
    n_trunc: int = 0
    n_W_pos: int = 0
    y_end: object = None
    mode_end: object = None
    t_end: float = 0.0


def _family_point(sc, p, s, th, psi0):
    """静态姿态族（φ=0、轮 s 贴地、速度为零）上 θ=th 处的 (|η|, 重心高度, ψ)。与 sim.Suitcase.static_family 同一定义。"""
    from scipy.optimize import fsolve
    W = _W[s]
    psi = fsolve(lambda x: [W['A0'](np.array([0.0, x[0], th]), p)], [psi0], xtol=1e-13)[0]
    q = np.array([0.0, psi, th])
    ms = p[5:5 + 4 * G.NMASS].reshape(-1, 4)
    R = G.rotmat(q, p)
    z = sum(m[0] * (R @ m[1:])[2] for m in ms) / ms[:, 0].sum()
    return abs(G.eta(q, p)), z, psi


def _eta_tip(sc, s):
    """静态倾覆角（推导 3.1）：静态姿态族上重心高度的最大点。先用 Suitcase.static_family 的 400 点采样定位，
    再在相邻采样点之间对重心高度做连续极大化（纯采样误差约 2e-3 rad）。"""
    cache = sc.__dict__.setdefault('_eta_tip_cache', {})
    key = (s, tuple(sc.params()))
    if key not in cache:
        p = sc.params()
        e, z = sc.static_family(s)
        k = int(np.argmax(z))
        n = 400
        th = np.linspace(0, -s * 1.6, n)
        if 0 < k < len(z) - 1:
            from scipy.optimize import brentq
            lo, hi = sorted((th[k - 1], th[k + 1]))
            psi0 = _family_point(sc, p, s, th[k], 0.0)[2]

            def dz(t, h=1e-6):          # 重心高度对 θ 的中心差分；在极大点过零（直接极大化 z 只能精确到 √ε）
                return (_family_point(sc, p, s, t + h, psi0)[1] - _family_point(sc, p, s, t - h, psi0)[1]) / (2 * h)
            tm = brentq(dz, lo, hi, xtol=1e-14)
            cache[key] = _family_point(sc, p, s, tm, psi0)[0]
        else:
            cache[key] = e[k]                 # 最高点在姿态族端点（η 到 η_M 截断处）：倾覆角 = 该端点
    return cache[key]


def _support_of(mode):
    return mode[1] if mode[0] in ('stick', 'slip') else None


def _finish_fail(res, sc, y, mode_before, status, reason, t=None):
    """单轮着地时因 Painlevé / 冲击无解 / 病态终止：越过该侧静态倾覆点且 η 朝外 → 翻倒（模型失效）（推导 3.1 末段）。
    一般积分错误（status='error'）不升级。"""
    res.reason = reason
    res.eta_end = float(eta(y))
    res.y_end = y
    res.mode_end = mode_before
    if t is not None:
        res.t_end = float(t)
    s = _support_of(mode_before)
    if s is not None and status in ('painleve', 'impact-fail', 'singular'):
        e, ed = eta(y), eta_dot(y)
        if abs(e) > _eta_tip(sc, s) and e * ed > 0:
            res.status, res.kind = 'overturn', 'model-failure'
            res.over_side = -int(np.sign(e))
            return res
    res.status = status
    return res


BACKEND = __import__('os').environ.get('SUITCASE_BACKEND', 'nb')   # 默认积分后端：'nb' = suitcase/nbseg.py 的编译版（默认）；'scipy' = solve_ivp 参照实现


def simulate(sc: Suitcase, y0, mode0, mu=np.inf, t_max=300.0, record=False, damp_tol=1e-4,
             rtol=1e-10, atol=1e-12, max_switch=4000, stop_at_impact=False, backend=None):
    """mode0：初始模式（或支撑轮号 ±1，此时按 single_mode 判定：有滑速按滑动，否则 classify_single）。
    stop_at_impact=True：第一次冲击（换轮或落地）后立即返回，res.y_end / res.mode_end 为碰后（HalfMap 用）。
    backend：'scipy'（solve_ivp，参照实现）或 'nb'（编译版分段积分，事件与下面的 Python 定义逐个对应）；None 用 BACKEND。"""
    backend = backend or BACKEND
    p = sc.params()
    mu = float(mu)
    res = Result()
    t, y = 0.0, np.array(y0, float)
    mode = single_mode(y, p, mode0, mu) if isinstance(mode0, (int, np.integer)) else tuple(mode0)
    box = sc.box
    prev = mode
    vmin_bias = {}          # 刚在某轮间隙极小点停过：下一段该轮的 vmin 事件加偏置，避免起点处立即重触发
    for _ in range(max_switch):
        if t >= t_max:
            res.status = 'tmax'; res.y_end = y; res.mode_end = mode; res.t_end = t; break
        if mode == ('two-stick',) and max(abs(y[0]), abs(y[3])) < 1e-7:     # 已在落定阈值内
            res.status = 'settled'; res.y_end = y; res.mode_end = mode; res.t_end = t
            return res
        # ---- 段首一致性检查 ----
        try:
            if mode[0] == 'stick':
                new = classify_single(y, p, mode[1], mu)
            elif mode[0] == 'slip':
                new = check_slip(y, p, mode[1], mode[2], mu)
            elif mode[0] == 'two-stick':
                new = classify_two(y, p, mu, at_rest=True)
            elif mode[0] == 'two-slip':
                _, n1, n2, _ = _two(y, p, mu * mode[1] / cos_eta(y[:3], p))
                new = mode if min(n1, n2) >= 0 else classify_two(y, p, mu)
            else:
                new = mode
        except np.linalg.LinAlgError:
            return _finish_fail(res, sc, y, mode, 'singular', 'linalg-start', t=t)
        if new != mode:
            res.events.append((t, 'reclassify', dict(old=mode, new=new)))
            prev, mode = mode, new
        if mode[0] == 'painleve':
            return _finish_fail(res, sc, y, prev, 'painleve', mode[1], t=t)

        evs, names, codes = [], [], []

        def add(fn, name, direction, code):
            fn.terminal = True; fn.direction = direction
            evs.append(fn); names.append(name); codes.append(code)

        single = mode[0] in ('stick', 'slip')
        # 翻倒只用一条：重心越过支撑轴所在竖直面。单轮着地查支撑轮；腾空时两侧都查。
        # 原来的"箱面越过竖直"（face_up）和"箱体触地"（body_clearance）不再作为翻倒事件。
        for sw in ((mode[1],) if single else ((+1, -1) if mode[0] == 'flight' else ())):
            add(lambda tt, yy, *_, sw=sw: tip_val(yy[:3], p, sw), 'tip', -1, NBS.EV_TIPP if sw > 0 else NBS.EV_TIPM)
        if single:
            s = mode[1]
            add(lambda tt, yy, *_: _W[-s]['A0'](yy[:3], p) + 1e-12, f'land{-s:+d}', -1, NBS.EV_LANDM if s > 0 else NBS.EV_LANDP)
        # 步内先穿地再出来时端点同号、land 事件会漏：在离地轮法速由负转正（间隙极小）处停一下检查。
        # 只在间隙 < 0.05 时启用（法速 < 0 时间隙只减不增，所以门控不会造出假的向上过零）。
        free_wheels = (+1, -1) if mode[0] == 'flight' else ((-mode[1],) if single else ())
        for sw in free_wheels:
            def ev_vmin(tt, yy, *_, sw=sw, b=1e-12 + vmin_bias.get(sw, 0.0)):
                q_ = yy[:3]
                return _W[sw]['gA0'](q_, p) @ yy[3:] + b if _W[sw]['A0'](q_, p) < 0.05 else 1.0
            add(ev_vmin, f'vmin{sw:+d}', +1, NBS.EV_VMINP if sw > 0 else NBS.EV_VMINM)
        bias_nb = (vmin_bias.get(+1, 0.0), vmin_bias.get(-1, 0.0))
        vmin_bias = {}
        if mode[0] == 'stick':
            def ev_lift(tt, yy, *_):
                return _single(yy, p, s)[1]
            add(ev_lift, 'lift', -1, NBS.EV_LIFT)
            if np.isfinite(mu):
                def ev_slip(tt, yy, *_):
                    _, lp, lr = _single(yy, p, s)
                    return mu * lp - abs(lr) * cos_eta(yy[:3], p)
                add(ev_slip, 'slip', -1, NBS.EV_SLIPST)

            def ev_sing(tt, yy, *_):
                _, lp, lr = _single(yy, p, s)
                return SINGULAR - max(abs(lp), abs(lr) * cos_eta(yy[:3], p))
            add(ev_sing, 'singular', -1, NBS.EV_SING)
        elif mode[0] == 'slip':
            sig = mode[2]

            def ev_lift(tt, yy, *_):
                return _single(yy, p, s, mu * sig / cos_eta(yy[:3], p))[1]
            add(ev_lift, 'lift', -1, NBS.EV_LIFT)
            add(lambda tt, yy, *_: slip_vel(yy, p, s) * sig + 1e-12, 'stop', -1, NBS.EV_STOP)
            add(lambda tt, yy, *_: slip_lcp(yy, p, s, sig, mu)[0], 'g-zero', -1, NBS.EV_GZERO)
        elif mode[0] == 'flight':
            for sw in (+1, -1):
                add(lambda tt, yy, *_, sw=sw: _W[sw]['A0'](yy[:3], p) + 1e-12, f'land{sw:+d}', -1,
                    NBS.EV_LANDP if sw > 0 else NBS.EV_LANDM)
        elif mode[0] == 'two-stick':
            add(lambda tt, yy, *_: _two(yy, p)[1], 'N+zero', -1, NBS.EV_NPZ)
            add(lambda tt, yy, *_: _two(yy, p)[2], 'N-zero', -1, NBS.EV_NMZ)
            if np.isfinite(mu):
                def ev_tslip(tt, yy, *_):
                    _, n1, n2, lr = _two(yy, p)
                    return mu * (n1 + n2) - abs(lr) * cos_eta(yy[:3], p)
                add(ev_tslip, 'slip', -1, NBS.EV_TSLIP)
            add(lambda tt, yy, *_: max(abs(yy[0]), abs(yy[3])) - 1e-7, 'settled', -1, NBS.EV_SETTLED)
        elif mode[0] == 'two-slip':
            sig = mode[1]
            kap = lambda yy: mu * sig / cos_eta(yy[:3], p)
            add(lambda tt, yy, *_: _two(yy, p, kap(yy))[1], 'N+zero', -1, NBS.EV_NPZ)
            add(lambda tt, yy, *_: _two(yy, p, kap(yy))[2], 'N-zero', -1, NBS.EV_NMZ)
            add(lambda tt, yy, *_: slip_vel(yy, p, +1) * sig + 1e-12, 'stop', -1, NBS.EV_STOP2)

        def ev_peak(tt, yy, *_):
            return -np.sin(yy[1]) * yy[4] * np.sin(yy[2]) + np.cos(yy[1]) * np.cos(yy[2]) * yy[5]
        ev_peak.terminal = False
        evs.append(ev_peak); names.append('peak'); codes.append(NBS.EV_PEAK)

        try:
            # 两轮模式运动很慢，DOP853 会取很大的步长，事件点靠插值定位，误差约 1e-7；限制步长
            ms = 0.1 if mode[0].startswith('two') else np.inf
            t_seg0 = t
            if backend == 'nb':
                sol = _solve_nb(y, t, t_max, p, mode, mu, codes, [e.direction for e in evs[:-1]] + [0],
                                box, bias_nb, rtol, atol, ms)
            else:
                sol = solve_ivp(mode_rhs, (t, t_max), y, method='DOP853', args=(p, mode, mu), rtol=rtol, atol=atol,
                                events=evs, dense_output=bool(free_wheels), max_step=ms)
        except np.linalg.LinAlgError:
            return _finish_fail(res, sc, y, mode, 'singular', 'linalg', t=t)
        if record:
            res.traj.append((sol.t, sol.y, mode))
        dt = sol.t[-1] - t
        if mode[0] == 'slip':
            res.t_slip += dt
        elif mode[0] == 'flight':
            res.t_flight += dt
        elif mode[0].startswith('two'):
            res.t_two += dt
        ip = names.index('peak')
        for tt_, yy_ in zip(sol.t_events[ip], sol.y_events[ip]):
            if not mode[0].startswith('two') and abs(eta(yy_)) > 1e-12:     # 两轮段不记侧倾峰值；去掉零点
                res.amps.append(abs(eta(yy_))); res.t_amp.append(tt_)
        if sol.status == -1:
            return _finish_fail(res, sc, sol.y[:, -1], mode, 'error', sol.message, t=sol.t[-1])
        if sol.status != 1:
            res.status = 'tmax'; res.y_end = sol.y[:, -1]; res.mode_end = mode; res.t_end = sol.t[-1]
            break
        hit = [k for k in range(len(names) - 1) if len(sol.t_events[k])]
        k = min(hit, key=lambda k: sol.t_events[k][0])
        name = names[k]
        t = sol.t_events[k][0]
        y = sol.y_events[k][0].copy()
        res.events.append((t, name, dict(mode=mode)))
        prev = mode

        if name.startswith('vmin'):
            sw = int(name[4:])
            gap = _W[sw]['A0'](y[:3], p)
            if gap >= TOUCH:                       # 没碰到地面：原模式继续
                res.events.pop()
                vmin_bias = {sw: 1e-9}
                continue
            if gap >= -1e-12:                      # 相切：擦地（推导第 5 节切换表"腾空 → 擦地"）
                res.events[-1] = (t, 'graze', dict(mode=mode, gap=gap, via='vmin'))
                vmin_bias = {sw: 1e-9}
                mode = post_mode(y, p, mu)
                if mode[0] == 'painleve':
                    return _finish_fail(res, sc, y, prev, 'painleve', mode[1], t=t)
                continue
            # 已穿地：回到本段第一次穿地处（稠密输出上找第一个零点），按落地处理
            from scipy.optimize import brentq
            gfun = lambda tt: _W[sw]['A0'](sol.sol(tt)[:3], p) + 1e-12
            ts = np.linspace(t_seg0, t, 401)
            gv = np.array([gfun(x) for x in ts])
            j = int(np.argmax(gv < 0))
            tr = brentq(gfun, ts[j - 1], ts[j], xtol=1e-15) if j > 0 else t_seg0
            back = t - tr
            if mode[0] == 'slip':
                res.t_slip -= back
            elif mode[0] == 'flight':
                res.t_flight -= back
            while res.t_amp and res.t_amp[-1] > tr:
                res.t_amp.pop(); res.amps.pop()
            t, y = tr, sol.sol(tr)
            name = f'land{sw:+d}'
            res.events[-1] = (t, name, dict(mode=mode, via='vmin', gap_min=gap))

        if name in ('tip', 'face-vertical', 'body-touch'):
            res.status, res.kind = 'overturn', name
            res.eta_end = float(eta(y)); res.over_side = -int(np.sign(eta(y))); res.y_end = y
            res.mode_end = mode; res.t_end = t
            return res
        if name == 'settled':
            res.status = 'settled'; res.y_end = y; res.mode_end = mode; res.t_end = t
            return res
        if name == 'singular':
            return _finish_fail(res, sc, y, mode, 'singular', 'stick-forces>1e3', t=t)
        if name.startswith('land'):
            sw = int(name[4:])
            vn = _W[sw]['gA0'](y[:3], p) @ y[3:]
            if abs(vn) < 1e-10:          # 擦地：不发生冲击（推导第 5 节切换表"腾空 → 擦地"）
                mode = post_mode(y, p, mu)
                res.events.append((t, 'graze', dict(vn=vn, new=mode)))
                if mode[0] == 'painleve':
                    return _finish_fail(res, sc, y, prev, 'painleve', mode[1], t=t)
                continue
            sup = _support_of(mode)
            qd_plus, info = _impact(y, p, sw, sup, mu, sc.rho)
            res.n_impact += 1
            info = dict(info, y_minus=y.copy(), landing=sw, support_before=sup)
            if not info.get('ok', False):
                res.events.append((t, 'impact-fail', info))
                return _finish_fail(res, sc, y, mode, 'impact-fail', info.get('reason'), t=t)
            y = np.concatenate([y[:3], qd_plus])
            info['y_plus'] = y.copy()
            vmin = min(_W[w]['gA0'](y[:3], p) @ qd_plus for w in (+1, -1) if abs(_W[w]['A0'](y[:3], p)) < TOUCH)
            if vmin < -1e-7:                 # 碰后贴地轮仍在穿地：冲击结果不自洽（推导第 6 节条件 1）
                info['ok'] = False; info['reason'] = f'post-impact penetration {vmin:.1e}'
                res.events.append((t, 'impact-fail', info))
                return _finish_fail(res, sc, y, mode, 'impact-fail', info['reason'], t=t)
            res.n_trunc += int(info.get('binding') is not None)
            res.n_W_pos += int(info.get('W_tot', 0.0) > 1e-12)
            mode = post_mode(y, p, mu)
            info['mode_after'] = mode
            res.events.append((t, 'impact', info))
            if stop_at_impact:
                res.status = 'impact'; res.y_end = y; res.mode_end = mode; res.t_end = t
                return res
            if mode[0] == 'painleve':
                return _finish_fail(res, sc, y, prev, 'painleve', mode[1], t=t)
            if res.amps and res.amps[-1] < damp_tol:
                res.status = 'damped'; res.y_end = y; res.mode_end = mode; res.t_end = t
                return res
            continue
        # 连续状态切换
        if name == 'lift':
            s = mode[1]
            mode = ('flight',) if free_lift(y, p, s) >= -LIFT_TOL else ('painleve', 'lift-inconsistent')
        elif name == 'slip' and mode[0] == 'stick':
            s = mode[1]
            _, _, lr = _single(y, p, s)
            mode = check_slip(y, p, s, float(np.sign(lr)), mu)   # F_lat = −λ_R cosη，σ = −sgn F_lat = sgn λ_R
        elif name == 'stop' and mode[0] == 'slip':
            mode = classify_single(y, p, mode[1], mu)
        elif name == 'g-zero':
            mode = ('painleve', 'g-zero')
        elif name in ('N+zero', 'N-zero'):
            sw = +1 if name == 'N+zero' else -1          # 该轮法向力到 0：自由运动下离地则转另一轮单轮支撑
            mode = unload_mode(y, p, sw, mu)
        elif name == 'slip' and mode[0] == 'two-stick':
            _, _, _, lr = _two(y, p)
            sig = float(np.sign(lr))
            mode = ('two-slip', sig)
        elif name == 'stop' and mode[0] == 'two-slip':
            mode = classify_two(y, p, mu, at_rest=True)
        res.events.append((t, 'switch', dict(old=prev, new=mode)))
        if mode[0] == 'painleve':
            return _finish_fail(res, sc, y, prev, 'painleve', mode[1], t=t)
    else:
        res.status = 'max_switch'; res.y_end = y; res.mode_end = mode; res.t_end = t
    return res


# ---------------- 编译版分段积分的包装（返回与 solve_ivp 结果同名的字段）----------------
from . import nbseg as NBS
from types import SimpleNamespace

_KIND = {'stick': NBS.STICK, 'slip': NBS.SLIP, 'flight': NBS.FLIGHT, 'two-stick': NBS.TWOSTICK, 'two-slip': NBS.TWOSLIP}
_NOBOX = np.zeros(5)


def _solve_nb(y, t0, t_max, p, mode, mu, codes, dirs, box, bias, rtol, atol, max_step):
    k = mode[0]
    kind = _KIND[k]
    s = int(mode[1]) if k in ('stick', 'slip') else 1
    sig = float(mode[2]) if k == 'slip' else (float(mode[1]) if k == 'two-slip' else 1.0)
    codes = np.array(codes, np.int64)
    term = np.ones(len(codes), np.bool_); term[-1] = False          # 最后一个是 peak（非终止）
    st, t_end, y_end, i_term, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st = NBS.integrate(
        np.asarray(y, float), float(t0), float(t_max), p, kind, s, sig, float(mu), codes, np.array(dirs, np.int64),
        term, _NOBOX if box is None else np.asarray(box, float), float(bias[0]), float(bias[1]),
        float(rtol), float(atol), float(max_step), 50_000_000)
    t_ev = [[] for _ in codes]; y_ev = [[] for _ in codes]
    for j in range(n_ev):
        t_ev[ev_i[j]].append(ev_t[j]); y_ev[ev_i[j]].append(ev_y[j])
    t_ev = [np.array(a) for a in t_ev]
    y_ev = [np.array(a) if a else np.zeros((0, 6)) for a in y_ev]
    ts, ys, fs = ts[:n_st], ys[:n_st], fs[:n_st]
    if st == 1:
        tt, yy = np.r_[ts[:-1], t_end], np.vstack([ys[:-1], y_end])
    else:
        tt, yy = ts, ys

    def dense(x):
        j = min(max(int(np.searchsorted(ts, x, 'right')) - 1, 0), n_st - 2)
        return NBS.dense_at(ts[j], ys[j], fs[j], ts[j + 1], ys[j + 1], fs[j + 1], float(x), p, kind, s, sig, float(mu))
    msg = {0: 'ok', 1: 'event', -1: 'nb: step size too small', -2: 'nb: too many steps'}[int(st)]
    return SimpleNamespace(status=int(st) if st >= 0 else -1, message=msg, t=tt, y=yy.T, t_events=t_ev, y_events=y_ev,
                           sol=dense)


# ---------------- 对称半周期映射（移植 contact.HalfMapC）----------------
class HalfMap:
    """截面：刚换轮后（θ=ψ=0），支撑轮 s，z = (φ, θ̇, φ̇)，ψ̇ 由支撑轮法速为零确定。"""

    def __init__(self, sc: Suitcase, mu, rtol=1e-10, atol=1e-12, backend=None):
        self.sc, self.mu, self.rtol, self.atol, self.backend = sc, mu, rtol, atol, backend
        self.p = sc.params()

    def set(self, **kw):
        for k, v in kw.items():
            if k == 'imu':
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

    def _symmetric(self):
        sc = self.sc
        return sc.dm == 0 and sc.ey == 0 and not sc.extra and getattr(sc, 'Om', 0.0) == 0   # 转弯（Om≠0）左右不对称

    def _half(self, y0, s):
        """从支撑轮 s 出发走到下一次换轮（轮 −s 落地、碰后由 −s 单轮支撑）。入口要求轮 −s 不在接近地面。"""
        q0 = y0[:3]
        if abs(_W[-s]['A0'](q0, self.p)) < TOUCH and _W[-s]['gA0'](q0, self.p) @ y0[3:] < -1e-12:
            return None
        r = simulate(self.sc, y0, single_mode(y0, self.p, s, self.mu), mu=self.mu, t_max=200.0,
                     rtol=self.rtol, atol=self.atol, stop_at_impact=True, max_switch=200, backend=self.backend)
        if r.status != 'impact' or r.mode_end[0] not in ('stick', 'slip') or r.mode_end[1] != -s:
            return None
        if r.events[-1][2].get('landing') != -s:
            return None
        return r

    def sym(self, z, s=-1):
        """对称半周期映射（左右镜像折叠）。只在左右对称参数下成立（推导 3.1、5(d)），偏载时报错，请用 full。"""
        if not self._symmetric():
            raise ValueError('HalfMap.sym 只适用于左右对称参数（dm=ey=0、无 extra、不转弯）；偏载或转弯请用 HalfMap.full')
        r = self._half(self.state(z, s), s)
        if r is None:
            return None
        ya = r.y_end
        amp = max(r.amps) if r.amps else 0.0
        return -np.array([ya[0], ya[5], ya[3]]), dict(T=r.t_end, amp=amp, t_slip=r.t_slip, t_flight=r.t_flight,
                                                     info=r.events[-1][2])

    def full(self, z, s=-1):
        """整周期映射（不做镜像，偏载也成立）：支撑轮 s 的截面 → 换到 −s → 换回 s 的截面。返回 (z_next, info)。"""
        r1 = self._half(self.state(z, s), s)
        if r1 is None:
            return None
        r2 = self._half(r1.y_end, -s)
        if r2 is None:
            return None
        ya = r2.y_end
        amps = r1.amps + r2.amps
        return np.array([ya[0], ya[5], ya[3]]), dict(T=r1.t_end + r2.t_end, T1=r1.t_end,
                                                    amp=max(amps) if amps else 0.0,
                                                    amp1=max(r1.amps) if r1.amps else 0.0,
                                                    amp2=max(r2.amps) if r2.amps else 0.0,
                                                    t_slip=r1.t_slip + r2.t_slip, t_flight=r1.t_flight + r2.t_flight,
                                                    info=r2.events[-1][2])
