# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装箱指导 第 1 步：翻倒门槛、摇几下停 随重心位置 (H, D_n, e) 和绕重心惯量 (s_a, s_y, s_n) 的变化。完整模型，μ=0.8。
门槛：从"侧向抬起、速度为零"出发，在静态倾覆点以内找会翻倒的最小初始倾角，换算成轮轴倾角 η（度）。
摇几下停：从 η=10° 放开，数换轮次数直到摆幅 < 1°。
用法: uv run python studies/packing_guide/curves.py"""
import sys, pickle, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from scipy.optimize import brentq
sys.path.insert(0, 'studies')
from common import outcome
from suitcase.sim import Suitcase, rest_state
from suitcase import newmodel as NM, _generated as G

U = 16.0
REAL = dict(NM.REAL)
UNI = dict(H=72.5, D=11.5, e=0.0, sa=55 / 12 ** .5, sy=36 / 12 ** .5, sn=23 / 12 ** .5)   # 均匀装满（cm）
FRS = [1.0, 1.5, 2.0, 2.5, 3.0]


def kw_of(c):
    return dict(REAL, NH=c['H'] / U, Dn=c['D'] / U, ey=c['e'] / U, sa=c['sa'] / U, sy=c['sy'] / U, sn=c['sn'] / U)


def eta_of(sc, th):
    y, s = rest_state(sc, th)
    return abs(G.eta(y[:3], sc.params()))


def theta_static(sc, sgn):
    p = sc.params()

    def f(t):
        y, s = rest_state(sc, sgn * t, p)
        return NM.tip_val(y[:3], p, s)
    return brentq(f, 0.02, 1.5, xtol=1e-6)


def tips(sc, th):
    try:
        c, s, a, i = outcome(sc, th, max_half=80)
    except Exception:
        return None
    return c == 2


def threshold(sc, sgn, tol=2e-3):
    """返回 (动态门槛 θ, 静态 θ)。先在 (0, 静态) 上粗扫找最小会翻的 θ，再二分。不翻记为静态值。"""
    ts = theta_static(sc, sgn)
    grid = ts * np.array([0.15, 0.3, 0.45, 0.6, 0.7, 0.8, 0.87, 0.93, 0.97]) ; grid = list(grid) + [ts - 2e-3]
    lo = 0.0
    for g in grid:
        r = tips(sc, sgn * g)
        if r:
            hi = g
            break
        lo = g
    else:
        return ts, ts
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if tips(sc, sgn * m):
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi), ts


def swings(sc, eta0=np.radians(10), stop=np.radians(1)):
    th = brentq(lambda t: eta_of(sc, t) - eta0, 0.01, 1.0, xtol=1e-7)
    try:
        c, s, a, info = outcome(sc, th, max_half=200, damp_tol=stop)
    except Exception:
        return np.nan, -1
    return info['n'], c


T_UNIT = np.sqrt(0.16 / 9.81)          # 无量纲时间单位（l/2 = 16 cm）= 0.128 s


def settle(sc, eta0=np.radians(10), stop=np.radians(1)):
    """从 η=eta0 放开，摆幅峰值降到 stop 以下所用时间（s），在相邻两个峰之间按对数插值。翻倒记 nan。"""
    th = brentq(lambda t: eta_of(sc, t) - eta0, 0.01, 1.0, xtol=1e-7)
    y, s = rest_state(sc, th)
    try:
        r = NM.simulate(sc, y, s, mu=0.8, t_max=300.0, damp_tol=np.radians(0.2), rtol=1e-9, atol=1e-11)
    except Exception:
        return np.nan
    if r.status == 'overturn':
        return np.nan
    A = [eta0] + list(r.amps); T = [0.0] + list(r.t_amp)
    for k in range(1, len(A)):
        if A[k] < stop:
            a0, a1 = np.log(A[k - 1]), np.log(A[k])
            w = (a0 - np.log(stop)) / (a0 - a1) if a0 > a1 else 1.0
            return (T[k - 1] + w * (T[k] - T[k - 1])) * T_UNIT
    return np.nan


def job(args):
    tag, c, Fr = args
    sc = Suitcase(**kw_of(c), Fr=Fr)
    out = dict(tag=tag, c=c, Fr=Fr)
    sides = (1, -1) if c['e'] else (1,)
    for sgn in sides:
        thd, ts = threshold(sc, sgn)
        out[f'thr{sgn:+d}'] = np.degrees(eta_of(sc, sgn * thd))
        out[f'sta{sgn:+d}'] = np.degrees(eta_of(sc, sgn * ts))
    if not c['e']:
        out['thr-1'], out['sta-1'] = out['thr+1'], out['sta+1']
    out['swings'], out['swing_code'] = swings(sc)
    out['settle'] = settle(sc)
    return out


def tasks():
    T = []
    for D in np.linspace(1, 22, 22):
        T.append(('D', dict(UNI, D=D)))
    for H in np.linspace(50, 95, 19):
        T.append(('H', dict(UNI, H=H)))
    for e in np.linspace(0.5, 6, 12):
        T.append(('e', dict(UNI, e=e)))
    for base, D in (('uni', 11.5), ('front', 18.0)):
        b = dict(UNI, D=D)
        for sa in np.linspace(4, 27, 16):
            T.append((f'sa_{base}', dict(b, sa=sa)))
        for sy in np.linspace(2, 17.5, 16):
            T.append((f'sy_{base}', dict(b, sy=sy)))
        smax = np.sqrt(D * (23 - D))
        for sn in np.linspace(1, smax - 0.3, 14):
            T.append((f'sn_{base}', dict(b, sn=sn)))
    return [(t, c, Fr) for t, c in T for Fr in FRS]


if __name__ == '__main__':
    import time
    TT = tasks()
    print(len(TT), '个任务', flush=True)
    t0 = time.time()
    res = []
    with Pool(4) as pool:
        for k, r in enumerate(pool.imap_unordered(job, TT, chunksize=1)):
            res.append(r)
            if k % 40 == 0:
                print(f'{k}/{len(TT)} {time.time()-t0:.0f}s', flush=True)
    pickle.dump(res, open('results/guide_curves.pkl', 'wb'))
    res.sort(key=lambda r: (r['tag'], r['Fr'], tuple(r['c'].values())))
    for r in res:
        c = r['c']
        print(f"{r['tag']:9s} Fr={r['Fr']:.1f} H={c['H']:5.1f} D={c['D']:5.1f} e={c['e']:4.1f} sa={c['sa']:5.1f} sy={c['sy']:5.1f} sn={c['sn']:5.1f} | "
              f"门槛 {r['thr+1']:5.1f}/{r['thr-1']:5.1f}° 静态 {r['sta+1']:5.1f}/{r['sta-1']:5.1f}° 摇 {r['swings']} 次 {r['settle']:.2f}s")
    print(f'总用时 {time.time()-t0:.0f}s')
