# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""编译版分段积分器：newmodel.simulate 的一段（一个连续模式，到第一个终止事件为止）整段在 numba 里跑。

- 积分器：DOP853，逐行移植 scipy 1.18 的 `DOP853`（初始步长 select_initial_step、步长控制 SAFETY/MIN/MAX_FACTOR、
  误差范数 E3/E5、稠密输出 A_EXTRA/C_EXTRA/D），系数直接取自 scipy 的 dop853_coefficients，所以和 scipy 路径同一算法。
- 事件：与 scipy solve_ivp 相同的语义——在每个接受步末计算事件函数，find_active_events 判定（g≤0≤g_new 为上穿，
  g≥0≥g_new 为下穿），在稠密输出上用 Brent 法（移植 scipy brentq，xtol=rtol=4ε）求根；根排序后截到第一个终止事件。
- 事件函数和右端项与 newmodel 的 Python 定义逐式对应（见 EV_* 注释）。模式切换、冲击、Painlevé 分类留在 Python。
- 每个接受步存 (t, y, f)，Python 端可用 dense_at 在任一步内重算稠密输出（重算的级与积分时逐位相同）。
"""
import numpy as np
from numba import njit
from scipy.integrate._ivp import dop853_coefficients as _D

from .fast import J as _J, mass_matrix, A0_p, A0_m, gradA0_p, gradA0_m, nh_a_p, nh_a_m, nh_b_p, nh_b_m
from .newmodel_nb import single_nb, two_nb, flight_nb, gsolve

axle_dir = _J['axle_dir']

# ---- DOP853 系数（scipy）----
NS = _D.N_STAGES                       # 12
A = np.ascontiguousarray(_D.A[:NS, :NS])
B = np.ascontiguousarray(_D.B)
C = np.ascontiguousarray(_D.C[:NS])
E3 = np.ascontiguousarray(_D.E3)
E5 = np.ascontiguousarray(_D.E5)
DD = np.ascontiguousarray(_D.D)
A_EX = np.ascontiguousarray(_D.A[NS + 1:])
C_EX = np.ascontiguousarray(_D.C[NS + 1:])
SAFETY, MIN_FACTOR, MAX_FACTOR = 0.9, 0.2, 10.0
ERR_EXP = -1.0 / 8.0                   # −1/(error_estimator_order+1)，DOP853 的 error_estimator_order = 7
EPS = np.finfo(float).eps

# ---- 模式编码 ----
STICK, SLIP, FLIGHT, TWOSTICK, TWOSLIP = 0, 1, 2, 3, 4
# ---- 事件编码（与 newmodel.simulate 中的 Python 事件一一对应）----
EV_FACE = 0      # face_up(q)                                  'face-vertical'
EV_BODY = 1      # body_clearance(q, box)                      'body-touch'
EV_LANDP = 2     # A0₊(q) + 1e-12                              'land+1'
EV_LANDM = 3     # A0₋(q) + 1e-12                              'land-1'
EV_VMINP = 4     # A0₊<0.05 ? ∇A0₊·q̇ + 1e-12 + bias₊ : 1      'vmin+1'
EV_VMINM = 5     #                                             'vmin-1'
EV_LIFT = 6      # stick：粘滞 λ_P；slip：滑动 λ_P              'lift'
EV_SLIPST = 7    # μλ_P − |λ_R| cosη（粘滞）                   'slip'
EV_SING = 8      # SINGULAR − max(|λ_P|, |λ_R| cosη)           'singular'
EV_STOP = 9      # v_s(s)·σ + 1e-12                            'stop'
EV_GZERO = 10    # g = n M⁻¹ (n + κa)                          'g-zero'
EV_NPZ = 11      # N₊                                          'N+zero'
EV_NMZ = 12      # N₋                                          'N-zero'
EV_TSLIP = 13    # μ(N₊+N₋) − |λ_R| cosη（两轮粘滞）           'slip'
EV_SETTLED = 14  # max(|φ|,|φ̇|) − 1e-7                        'settled'
EV_STOP2 = 15    # v_s(+1)·σ + 1e-12（两轮滑动）               'stop'
EV_PEAK = 16     # dη 的分子（非终止）                          'peak'
EV_TIPP = 17     # 重心越过支撑轴 O–P₊ 所在竖直面（翻倒只用这一条）  'tip'
EV_TIPM = 18     # 同上，支撑轮 P₋                               'tip'
SINGULAR = 1e3
from ._generated import NMASS as NMASS_NB


@njit(cache=True)
def tip_val(q, p, s):
    """k·(r_P × r_G) 归一到静止时为正：变负 = 重心越过"手–支撑轮 s"轴所在的竖直面，重力矩由回正变为外翻。
    k = R^T ẑ（与 body_clearance 同），r_P = L â + s ŷ（r=0 时的接地点），r_G 由 p 中点质量算。"""
    a, L = p[0], p[1]
    k0 = -np.sin(q[1]); k1 = np.sin(q[2]) * np.cos(q[1]); k2 = np.cos(q[2]) * np.cos(q[1])
    P0 = L * np.sin(a); P1 = float(s); P2 = -L * np.cos(a)
    mt = 0.0; G0 = 0.0; G1 = 0.0; G2 = 0.0
    for i in range(NMASS_NB):
        m = p[5 + 4 * i]
        mt += m; G0 += m * p[6 + 4 * i]; G1 += m * p[7 + 4 * i]; G2 += m * p[8 + 4 * i]
    G0 /= mt; G1 /= mt; G2 /= mt
    c0 = P1 * G2 - P2 * G1; c1 = P2 * G0 - P0 * G2; c2 = P0 * G1 - P1 * G0
    v = k0 * c0 + k1 * c1 + k2 * c2
    return v if c2 > 0 else -v


@njit(cache=True)
def cos_eta(q, p):
    u = axle_dir(q, p)
    return np.hypot(u[0], u[1])


@njit(cache=True)
def slip_vel(y, p, s):
    q = y[:3]; qd = y[3:]
    if s > 0:
        a = nh_a_p(q, p); b = nh_b_p(q, p)
    else:
        a = nh_a_m(q, p); b = nh_b_m(q, p)
    return -(a[0] * qd[0] + a[1] * qd[1] + a[2] * qd[2] + b) / cos_eta(q, p)


@njit(cache=True)
def face_up(q, p):
    a = p[0]
    return np.sin(a) * np.cos(q[2]) * np.cos(q[1]) - np.cos(a) * np.sin(q[1])


@njit(cache=True)
def body_clearance(q, p, box):
    a, L, rw = p[0], p[1], p[p.shape[0] - 1]
    k0 = -np.sin(q[1]); k1 = np.sin(q[2]) * np.cos(q[1]); k2 = np.cos(q[2]) * np.cos(q[1])
    ka = k0 * np.sin(a) - k2 * np.cos(a)
    kn = k0 * np.cos(a) + k2 * np.sin(a)
    zmin = min(box[0] * ka, box[1] * ka) + min(box[2] * kn, box[3] * kn) - box[4] * abs(k1)
    return zmin + L * np.cos(a) + rw


@njit(cache=True)
def rhs(y, p, kind, s, sig, mu):
    out = np.empty(6)
    out[0] = y[3]; out[1] = y[4]; out[2] = y[5]
    if kind == STICK:
        x = single_nb(y, p, s, False, 0.0)
    elif kind == SLIP:
        x = single_nb(y, p, s, True, mu * sig / cos_eta(y[:3], p))
    elif kind == FLIGHT:
        x = flight_nb(y, p)
    elif kind == TWOSTICK:
        x = two_nb(y, p, False, 0.0)
    else:
        x = two_nb(y, p, True, mu * sig / cos_eta(y[:3], p))
    out[3] = x[0]; out[4] = x[1]; out[5] = x[2]
    return out


@njit(cache=True)
def ev_all(codes, y, p, kind, s, sig, mu, box, bias_p, bias_m):
    """codes 中各事件函数在 y 处的值（力只算一次）"""
    q = y[:3]; qd = y[3:]
    need = False
    for c in codes:
        if c == EV_LIFT or c == EV_SLIPST or c == EV_SING or c == EV_NPZ or c == EV_NMZ or c == EV_TSLIP:
            need = True
    x = np.zeros(6)
    if need:
        if kind == STICK:
            x[:5] = single_nb(y, p, s, False, 0.0)
        elif kind == SLIP:
            x[:5] = single_nb(y, p, s, True, mu * sig / cos_eta(q, p))
        elif kind == TWOSTICK:
            x[:] = two_nb(y, p, False, 0.0)
        elif kind == TWOSLIP:
            x[:] = two_nb(y, p, True, mu * sig / cos_eta(q, p))
    out = np.empty(codes.shape[0])
    for i in range(codes.shape[0]):
        c = codes[i]
        if c == EV_FACE:
            v = face_up(q, p)
        elif c == EV_BODY:
            v = body_clearance(q, p, box)
        elif c == EV_LANDP:
            v = A0_p(q, p) + 1e-12
        elif c == EV_LANDM:
            v = A0_m(q, p) + 1e-12
        elif c == EV_VMINP:
            if A0_p(q, p) < 0.05:
                g = gradA0_p(q, p)
                v = g[0] * qd[0] + g[1] * qd[1] + g[2] * qd[2] + (1e-12 + bias_p)
            else:
                v = 1.0
        elif c == EV_VMINM:
            if A0_m(q, p) < 0.05:
                g = gradA0_m(q, p)
                v = g[0] * qd[0] + g[1] * qd[1] + g[2] * qd[2] + (1e-12 + bias_m)
            else:
                v = 1.0
        elif c == EV_LIFT:
            v = x[3]
        elif c == EV_SLIPST:
            v = mu * x[3] - abs(x[4]) * cos_eta(q, p)
        elif c == EV_SING:
            v = SINGULAR - max(abs(x[3]), abs(x[4]) * cos_eta(q, p))
        elif c == EV_STOP:
            v = slip_vel(y, p, s) * sig + 1e-12
        elif c == EV_GZERO:
            if s > 0:
                n = gradA0_p(q, p); a = nh_a_p(q, p)
            else:
                n = gradA0_m(q, p); a = nh_a_m(q, p)
            kap = mu * sig / cos_eta(q, p)
            w = gsolve(mass_matrix(q, p), n + kap * a)
            v = n[0] * w[0] + n[1] * w[1] + n[2] * w[2]
        elif c == EV_NPZ:
            v = x[3]
        elif c == EV_NMZ:
            v = x[4]
        elif c == EV_TSLIP:
            v = mu * (x[3] + x[4]) - abs(x[5]) * cos_eta(q, p)
        elif c == EV_SETTLED:
            v = max(abs(y[0]), abs(y[3])) - 1e-7
        elif c == EV_STOP2:
            v = slip_vel(y, p, 1) * sig + 1e-12
        elif c == EV_TIPP:
            v = tip_val(q, p, 1)
        elif c == EV_TIPM:
            v = tip_val(q, p, -1)
        else:   # EV_PEAK
            v = -np.sin(y[1]) * y[4] * np.sin(y[2]) + np.cos(y[1]) * np.cos(y[2]) * y[5]
        out[i] = v
    return out


# ---------------- DOP853 ----------------
@njit(cache=True)
def _rms(x):
    return np.sqrt(np.sum(x * x) / x.shape[0])


@njit(cache=True)
def _stages(t, y, f, h, p, kind, s, sig, mu, K):
    """scipy rk_step：K[0..11] 级，返回 y_new，K[12] = f_new"""
    K[0] = f
    yt = np.empty(6)
    for st in range(1, NS):
        for i in range(6):
            acc = 0.0
            for j in range(st):
                acc += K[j, i] * A[st, j]
            yt[i] = y[i] + acc * h
        K[st] = rhs(yt, p, kind, s, sig, mu)
    y_new = np.empty(6)
    for i in range(6):
        acc = 0.0
        for j in range(NS):
            acc += K[j, i] * B[j]
        y_new[i] = y[i] + h * acc
    K[NS] = rhs(y_new, p, kind, s, sig, mu)
    return y_new


@njit(cache=True)
def _dense_F(y_old, y_new, f_old, f_new, h, p, kind, s, sig, mu, K):
    """scipy DOP853._dense_output_impl：补 3 个级，返回插值系数 F(7×6)"""
    for st in range(NS + 1, NS + 4):
        a = A_EX[st - NS - 1]
        dy = np.zeros(6)
        for j in range(st):
            dy += K[j] * a[j]
        K[st] = rhs(y_old + dy * h, p, kind, s, sig, mu)
    F = np.empty((7, 6))
    dlt = y_new - y_old
    F[0] = dlt
    F[1] = h * f_old - dlt
    F[2] = 2 * dlt - h * (f_new + f_old)
    for i in range(4):
        acc = np.zeros(6)
        for j in range(16):
            acc += DD[i, j] * K[j]
        F[3 + i] = h * acc
    return F


@njit(cache=True)
def _dense_eval(F, t_old, h, y_old, t):
    x = (t - t_old) / h
    y = np.zeros(6)
    for i in range(7):
        y += F[6 - i]
        if i % 2 == 0:
            y *= x
        else:
            y *= 1 - x
    return y + y_old


@njit(cache=True)
def _ev_dense(code1, F, t_old, h, y_old, t, p, kind, s, sig, mu, box, bias_p, bias_m):
    return ev_all(code1, _dense_eval(F, t_old, h, y_old, t), p, kind, s, sig, mu, box, bias_p, bias_m)[0]


@njit(cache=True)
def _brentq(code1, F, t_old, h, y_old, xa, xb, p, kind, s, sig, mu, box, bias_p, bias_m):
    """scipy brentq（C 版 zeros.c 的移植），xtol = rtol = 4ε，maxiter 100"""
    xtol = 4 * EPS; rtol = 4 * EPS
    xpre, xcur = xa, xb
    xblk = 0.0; fblk = 0.0; spre = 0.0; scur = 0.0
    fpre = _ev_dense(code1, F, t_old, h, y_old, xpre, p, kind, s, sig, mu, box, bias_p, bias_m)
    fcur = _ev_dense(code1, F, t_old, h, y_old, xcur, p, kind, s, sig, mu, box, bias_p, bias_m)
    if fpre == 0:
        return xpre
    if fcur == 0:
        return xcur
    if (fpre > 0) == (fcur > 0):        # 稠密输出端点与步末值有舍入差、没有变号：取较近零的端点（scipy 此处会抛错）
        return xpre if abs(fpre) < abs(fcur) else xcur
    for _ in range(100):
        if fpre != 0 and fcur != 0 and ((fpre < 0) != (fcur < 0)):
            xblk = xpre; fblk = fpre
            spre = xcur - xpre; scur = spre
        if abs(fblk) < abs(fcur):
            xpre = xcur; xcur = xblk; xblk = xpre
            fpre = fcur; fcur = fblk; fblk = fpre
        delta = (xtol + rtol * abs(xcur)) / 2
        sbis = (xblk - xcur) / 2
        if fcur == 0 or abs(sbis) < delta:
            return xcur
        if abs(spre) > delta and abs(fcur) < abs(fpre):
            if xpre == xblk:
                stry = -fcur * (xcur - xpre) / (fcur - fpre)
            else:
                dpre = (fpre - fcur) / (xpre - xcur)
                dblk = (fblk - fcur) / (xblk - xcur)
                stry = -fcur * (fblk * dblk - fpre * dpre) / (dblk * dpre * (fblk - fpre))
            if 2 * abs(stry) < min(abs(spre), 3 * abs(sbis) - delta):
                spre = scur; scur = stry
            else:
                spre = sbis; scur = sbis
        else:
            spre = sbis; scur = sbis
        xpre = xcur; fpre = fcur
        if abs(scur) > delta:
            xcur += scur
        else:
            xcur += delta if sbis > 0 else -delta
        fcur = _ev_dense(code1, F, t_old, h, y_old, xcur, p, kind, s, sig, mu, box, bias_p, bias_m)
    return xcur


@njit(cache=True)
def _grow2(a, n):
    b = np.empty((2 * a.shape[0], a.shape[1]))
    b[:n] = a[:n]
    return b


@njit(cache=True)
def _grow1(a, n):
    b = np.empty(2 * a.shape[0], a.dtype)
    b[:n] = a[:n]
    return b


@njit(cache=True)
def integrate(y0, t0, t_bound, p, kind, s, sig, mu, codes, dirs, term, box, bias_p, bias_m,
              rtol, atol, max_step, max_steps):
    """积分一段。返回 (status, t_end, y_end, i_term, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st)：
    status 0 = 到 t_bound，1 = 终止事件（i_term 为其在 codes 中的下标），−1 = 步长过小，−2 = 步数超限；
    ev_* 为非终止事件及终止事件本身的 (t, 下标, y)（按时间顺序，与 scipy 的 t_events/y_events 同内容）；
    ts/ys/fs 为接受步的 (t, y, f)（含起点；终止时最后一步是完整步，事件点不在其中）。"""
    n_codes = codes.shape[0]
    cap = 256
    ts = np.empty(cap); ys = np.empty((cap, 6)); fs = np.empty((cap, 6))
    ecap = 32
    ev_t = np.empty(ecap); ev_i = np.empty(ecap, np.int64); ev_y = np.empty((ecap, 6))
    n_ev = 0
    t = t0
    y = y0.copy()
    f = rhs(y, p, kind, s, sig, mu)
    ts[0] = t; ys[0] = y; fs[0] = f
    n_st = 1
    K = np.empty((16, 6))
    # select_initial_step（order = 7）
    L = abs(t_bound - t0)
    if L == 0.0:
        return 0, t, y, -1, ev_t, ev_i, ev_y, 0, ts, ys, fs, n_st
    scale = atol + np.abs(y) * rtol
    d0 = _rms(y / scale); d1 = _rms(f / scale)
    h0 = 1e-6 if (d0 < 1e-5 or d1 < 1e-5) else 0.01 * d0 / d1
    h0 = min(h0, L)
    f1 = rhs(y + h0 * f, p, kind, s, sig, mu)
    d2 = _rms((f1 - f) / scale) / h0
    if d1 <= 1e-15 and d2 <= 1e-15:
        h1 = max(1e-6, h0 * 1e-3)
    else:
        h1 = (0.01 / max(d1, d2)) ** (1.0 / 8.0)
    h_abs = min(100 * h0, h1, L, max_step)

    g = ev_all(codes, y, p, kind, s, sig, mu, box, bias_p, bias_m)
    code1 = np.empty(1, np.int64)
    roots = np.empty(n_codes); act = np.empty(n_codes, np.int64)
    for it in range(max_steps):
        # ---- 一步（scipy RungeKutta._step_impl）----
        min_step = 10 * abs(np.nextafter(t, np.inf) - t)
        if h_abs > max_step:
            h_abs = max_step
        elif h_abs < min_step:
            h_abs = min_step
        rejected = False
        while True:
            if h_abs < min_step:
                return -1, t, y, -1, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st
            h = h_abs
            t_new = t + h
            if t_new - t_bound > 0:
                t_new = t_bound
            h = t_new - t
            h_abs = abs(h)
            y_new = _stages(t, y, f, h, p, kind, s, sig, mu, K)
            scale = atol + np.maximum(np.abs(y), np.abs(y_new)) * rtol
            n5 = 0.0; n3 = 0.0
            for i in range(6):
                a5 = 0.0; a3 = 0.0
                for j in range(NS + 1):
                    a5 += K[j, i] * E5[j]; a3 += K[j, i] * E3[j]
                a5 /= scale[i]; a3 /= scale[i]
                n5 += a5 * a5; n3 += a3 * a3
            if n5 == 0 and n3 == 0:
                err = 0.0
            else:
                err = abs(h) * n5 / np.sqrt((n5 + 0.01 * n3) * 6)
            if err < 1:
                if err == 0:
                    fac = MAX_FACTOR
                else:
                    fac = min(MAX_FACTOR, SAFETY * err ** ERR_EXP)
                if rejected:
                    fac = min(1.0, fac)
                h_abs *= fac
                break
            h_abs *= max(MIN_FACTOR, SAFETY * err ** ERR_EXP)
            rejected = True
        t_old = t; y_old = y; f_old = f
        f_new = K[NS].copy()
        t = t_new; y = y_new; f = f_new
        if n_st == ts.shape[0]:
            ts = _grow1(ts, n_st); ys = _grow2(ys, n_st); fs = _grow2(fs, n_st)
        ts[n_st] = t; ys[n_st] = y; fs[n_st] = f
        n_st += 1
        # ---- 事件（scipy solve_ivp）----
        g_new = ev_all(codes, y, p, kind, s, sig, mu, box, bias_p, bias_m)
        na = 0
        for i in range(n_codes):
            up = g[i] <= 0 and g_new[i] >= 0
            dn = g[i] >= 0 and g_new[i] <= 0
            if (up and dirs[i] > 0) or (dn and dirs[i] < 0) or ((up or dn) and dirs[i] == 0):
                act[na] = i; na += 1
        if na > 0:
            F = _dense_F(y_old, y, f_old, f, h, p, kind, s, sig, mu, K)
            for k in range(na):
                code1[0] = codes[act[k]]
                roots[k] = _brentq(code1, F, t_old, h, y_old, t_old, t, p, kind, s, sig, mu, box, bias_p, bias_m)
            order = np.argsort(roots[:na], kind='mergesort')
            i_term = -1
            for k in order:
                i = act[k]
                if n_ev == ev_t.shape[0]:
                    ev_t = _grow1(ev_t, n_ev); ev_i = _grow1(ev_i, n_ev); ev_y = _grow2(ev_y, n_ev)
                ev_t[n_ev] = roots[k]; ev_i[n_ev] = i
                ev_y[n_ev] = _dense_eval(F, t_old, h, y_old, roots[k])
                n_ev += 1
                if term[i]:
                    i_term = i
                    t_end = roots[k]
                    break
            if i_term >= 0:
                return 1, t_end, _dense_eval(F, t_old, h, y_old, t_end), i_term, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st
        g = g_new
        if t - t_bound >= 0:
            return 0, t, y, -1, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st
    return -2, t, y, -1, ev_t, ev_i, ev_y, n_ev, ts, ys, fs, n_st


@njit(cache=True)
def dense_at(t_old, y_old, f_old, t_new, y_new, f_new, tt, p, kind, s, sig, mu):
    """在步 [t_old, t_new] 内重算稠密输出（级与积分时逐位相同）"""
    K = np.empty((16, 6))
    h = t_new - t_old
    _stages(t_old, y_old, f_old, h, p, kind, s, sig, mu, K)
    F = _dense_F(y_old, y_new, f_old, f_new, h, p, kind, s, sig, mu, K)
    return _dense_eval(F, t_old, h, y_old, tt)
