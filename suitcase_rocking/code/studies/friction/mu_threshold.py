# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""摩擦 F2：翻倒门槛（初始扰动 |θi|）随 μ 的变化。两种装法，Fr=2、3，直行。
同时统计门槛附近（略低于门槛）一次衰减运动中的打滑时间占比。
用法: uv run python studies/friction/mu_threshold.py"""
import sys, pickle, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
sys.path.insert(0, 'studies'); sys.path.insert(0, 'studies/packing'); sys.path.insert(0, 'studies/turning')
from common import outcome
from pack import pack
from suitcase.sim import Suitcase
from suitcase import newmodel as NM


def tips(kw, Fr, th, mu):
    try:
        c, s, a, i = outcome(Suitcase(**kw, Fr=Fr), th, mu=mu, max_half=80)
    except Exception:
        return False
    return c == 2


def threshold(kw, Fr, mu, lo=0.0, tol=2e-3):
    """到静态倾覆点内侧 0.002 仍不翻 → 门槛 = 静态倾覆点（返回负号作标记）"""
    from tip_threshold import static_theta
    ts = static_theta(kw, Fr, 1)
    hi = ts - 2e-3
    if not tips(kw, Fr, hi, mu):
        return -ts
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if tips(kw, Fr, m, mu):
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi)


def job(a):
    name, kw, Fr, mu = a
    thr = threshold(kw, Fr, mu)
    th = 0.9 * abs(thr)
    c, s, amp, info = outcome(Suitcase(**kw, Fr=Fr), th, mu=mu, max_half=80)
    return name, Fr, mu, thr, info['t_slip']


if __name__ == '__main__':
    tasks = [(n, kw, Fr, mu) for n, kw in (('均匀装满', dict(NM.REAL)), ('70%贴正面+两侧', pack(0.7, n=21, y=15)))
             for Fr in (2.0, 3.0, 4.0) for mu in (0.2, 0.3, 0.5, 0.8, 1.5, 3.0)]
    with Pool(4) as p:
        res = p.map(job, tasks)
    pickle.dump(res, open('results/mu_threshold.pkl', 'wb'))
    for name, Fr, mu, thr, ts in res:
        how = '= 静态倾覆点' if thr < 0 else '动态门槛'
        print(f'{name} Fr={Fr} μ={mu}: 翻倒门槛 |θi|={abs(thr):.3f} {how}   （0.9×门槛处衰减过程打滑时间 {ts:.2f}）', flush=True)
