# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""带经验耗散 ρ 的落地冲击：把 ρ 解释为一个沿 O–P 轴（O 万向节，P 新着地轮的接触点）的冲量力偶。

物理图像
--------
v3 的 landing() 只有两项接触冲量（法向 Λn、横向 Λt），都作用在 P 上，它们对 O 的冲量矩垂直于 OP，
所以"绕 OP 轴的角动量" L_u = û·L_O 在冲击中守恒——这正是原文 (3.23) 取 ρ=1 的内容。
原文 ρ<1 要求 L_u⁺ = ρ L_u⁻，这需要一个沿 û 的冲量力偶 C（来源：手/万向节里的摩擦、轮胎接地斑的变形……）。

  M Δq̇ = n Λn + t Λt + b C,      b = J_ωᵀ û（力偶 C û 的广义冲量）

因为 M = J_ωᵀ I_O J_ω、K = I_O J_ω（L_O = K q̇），有 b = M K⁻¹ û，并且 û·K M⁻¹ b = 1、
û·K M⁻¹ n = û·K M⁻¹ t = 0。于是 C 与接触冲量解耦：C = −(1−ρ) L_u⁻（力偶恰好吃掉 1−ρ 那部分角动量）。
随后 (Λn, Λt) 由"碰后法速 0、横滑 0"解出，再检查 Λn ≥ 0、|Λt| ≤ μΛn、旧轮不被压向地面。

检验不过时的处理（fallback）
  'rho1'：退回 contact.landing（ρ=1，只含接触力；含库仑滑动冲击和两轮联合冲击）。任务要求的默认做法。
  'slip'：保留力偶 C，接触改按库仑滑动冲击（Λt = −μσΛn）；仍不自洽（Λn<0、旧轮被压）才退回 ρ=1。
          这样 stick→slip 的切换是连续的。
passive=True：还要求力偶的冲量功 W_C = C ĉ·(ω⁻+ω⁺)/2 ≤ 0（被动元件只能耗能）；否则同样走 fallback。
  注意 C 反向于 L_u 而不是 ω_u；惯量张量各向异性时二者可以反号，此时"耗散力偶"反而做正功。
cdir：力偶方向。None = 沿 OP（默认，只改 L_u）；也可给实验室系单位向量（如轮胎接地斑力偶 (1,0,0)），
      碰后速度不变（只有 û 分量起作用，C 按 1/(ĉ·û) 放大），但接触冲量 Λn、Λt 不同。

用法
  from tests.ref_rho_landing import patched
  with patched(fallback='rho1'):        # 临时替换 suitcase.contact.landing；simulate_c / HalfMapC 自动使用
      ...  sc.rho = 0.83 ...
统计：STATS 计数各分支被走到的次数。
"""
import contextlib
from collections import Counter
import numpy as np

from suitcase import contact as C_
from suitcase import _generated as G
from suitcase.sim import _W

STATS = Counter()
_ORIG = C_.landing


def couple_vec(q, p, s, cdir=None):
    """返回 (û, b, scale)：OP 单位向量、单位力偶（沿 ĉ）的广义冲量、以及 ĉ·û"""
    P = _W[s]['pos'](q, p)
    u = P / np.linalg.norm(P)
    c = u if cdir is None else np.asarray(cdir, float) / np.linalg.norm(cdir)
    M = G.mass_matrix(q, p)
    K = G.ang_mom_matrix(q, p)
    b = M @ np.linalg.solve(K, c)        # J_ωᵀ ĉ
    return u, b, float(c @ u), M, K


def impact_parts(y, p, s_new, rho, mu, cdir=None, fallback='rho1', passive=True, tol=1e-12):
    """返回 dict：qd_new, mode, info, Λn, Λt, C, 以及能量/功诊断。不修改任何全局量。"""
    q, qd = y[:3], y[3:].copy()
    U = C_.uh_norm(q, p)
    Wn, Wo = _W[s_new], _W[-s_new]
    n1 = Wn['gA0'](q, p)
    t = -Wn['a'](q, p) / U
    ct = -Wn['b'](q, p) / U
    vn, vs = n1 @ qd, t @ qd + ct
    u, b, cu, M, K = couple_vec(q, p, s_new, cdir)
    Lu = u @ K @ qd
    Cc = -(1 - rho) * Lu / cu             # 力偶冲量（沿 ĉ）
    J = np.vstack([n1, t])
    Minv = np.linalg.solve(M, np.column_stack([n1, t, b]))
    D = J @ Minv[:, :2]
    rhs = -np.array([vn, vs]) - J @ Minv[:, 2] * Cc
    lam = np.linalg.solve(D, rhs)
    out = dict(Lu_before=Lu, C=Cc, vn=vn, vs=vs)
    no = Wo['gA0'](q, p)
    old_down = lambda qn: abs(Wo['A0'](q, p)) < 1e-7 and no @ qn < -1e-9
    ok_cone = lam[0] >= -tol and (not np.isfinite(mu) or abs(lam[1]) <= mu * lam[0])
    wc = lambda qn: Cc * 0.5 * (b @ qd + b @ qn)    # 力偶冲量功
    if ok_cone:
        qn = qd + Minv @ np.array([lam[0], lam[1], Cc])
        if wc(qn) > 1e-14:
            STATS['W_C>0'] += 1
        if old_down(qn):
            reason = 'old-wheel'
        elif passive and wc(qn) > 1e-14:
            reason = 'active'
        else:
            out.update(qd_new=qn, mode=('stick', s_new), info='rho-stick', Ln=lam[0], Lt=lam[1])
            return _diag(out, qd, u, K, b, Cc)
    else:
        reason = 'Ln<0' if lam[0] < -tol else 'cone'
    if fallback == 'slip' and reason == 'cone' and np.isfinite(mu):
        sig = -np.sign(lam[1])
        g = n1 @ np.linalg.solve(M, n1 - mu * sig * t)
        if g > tol:
            jn = -(vn + n1 @ Minv[:, 2] * Cc) / g
            if jn >= -tol:
                qn = qd + Minv @ np.array([jn, -mu * sig * jn, Cc])
                if not old_down(qn) and not (passive and wc(qn) > 1e-14):
                    vs2 = t @ qn + ct
                    mode = ('slip', s_new, float(np.sign(vs2))) if abs(vs2) > 1e-12 else ('stick', s_new)
                    out.update(qd_new=qn, mode=mode, info='rho-slip', Ln=jn, Lt=-mu * sig * jn)
                    return _diag(out, qd, u, K, b, Cc)
        reason = 'slip-fail'
    ya, mode, info = _ORIG(y, p, s_new, 1.0, mu)
    out.update(qd_new=ya[3:], mode=mode, info=f'fallback({reason})->{info}', Ln=lam[0], Lt=lam[1],
               C=0.0, trial_Ln=lam[0], trial_Lt=lam[1])
    return _diag(out, qd, u, K, b, 0.0)


def _diag(out, qd, u, K, b, Cc):
    """L_u⁺ 和力偶的冲量功 W_C = C ĉ·(ω⁻+ω⁺)/2 = C b·(q̇⁻+q̇⁺)/2（≤0 表示力偶耗散能量）"""
    qn = out['qd_new']
    out['Lu_after'] = u @ K @ qn
    out['W_couple'] = Cc * 0.5 * (b @ qd + b @ qn)
    return out


def landing_rho(y, p, s_new, rho, mu, tol=1e-12, cdir=None, fallback='rho1', passive=True):
    """与 contact.landing 接口相同"""
    if rho == 1.0 and cdir is None:
        STATS['rho==1'] += 1
        return _ORIG(y, p, s_new, rho, mu, tol)
    r = impact_parts(y, p, s_new, rho, mu, cdir=cdir, fallback=fallback, passive=passive, tol=tol)
    STATS[r['info'].split('->')[0]] += 1
    if r['mode'][0] == 'painleve':
        return y, r['mode'], r['info']
    return np.concatenate([y[:3], r['qd_new']]), r['mode'], r['info']


@contextlib.contextmanager
def patched(cdir=None, fallback='rho1', passive=True):
    def f(y, p, s_new, rho, mu, tol=1e-12):
        return landing_rho(y, p, s_new, rho, mu, tol, cdir=cdir, fallback=fallback, passive=passive)
    C_.landing = f
    try:
        yield STATS
    finally:
        C_.landing = _ORIG
