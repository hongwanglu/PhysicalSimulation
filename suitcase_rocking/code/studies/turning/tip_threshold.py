# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""转弯 T3：真实登机箱（均匀装满，不会持续摇摆）在转弯中被扰动时多大会翻。
对比：直行、转弯 a/g、直行 + 等效偏载 e_eq=(a/g)D_n/sinα·cosφ*（偏向外侧 W+）。
二分初始扰动 θi（抬起一侧、速度为零）：θi<0 先靠在外侧轮 W+，θi>0 先靠在内侧轮 W−。μ=0.8。
用法: uv run python studies/turning/tip_threshold.py"""
import sys, pickle, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
sys.path.insert(0, 'studies'); sys.path.insert(0, 'studies/packing')
from common import outcome
from pack import pack
from suitcase.sim import Suitcase
from suitcase import newmodel as NM

REAL = dict(NM.REAL)
ELL = REAL['NL'] * np.sin(REAL['alpha'])


def tips(kw, Fr, th):
    try:
        c, s, a, i = outcome(Suitcase(**kw, Fr=Fr), th, max_half=80)
    except Exception:
        return False, 9
    return c == 2, s


def static_theta(kw, Fr, sgn):
    """静止释放时重心恰在支撑轴竖直面上的 |θi|（静态倾覆点；转弯时含离心力的"静态"由 rest_state 的偏航自洽给出）"""
    from scipy.optimize import brentq
    from suitcase.sim import rest_state
    sc = Suitcase(**kw, Fr=Fr); p = sc.params()

    def f(t):
        y, s = rest_state(sc, sgn * t, p)
        return NM.tip_val(y[:3], p, s)
    return brentq(f, 0.05, 1.3, xtol=1e-6)


def threshold(kw, Fr, sgn, lo=0.0, tol=2e-3):
    """|θi| 的翻倒门槛。到静态倾覆点内侧 0.002 仍不翻，则门槛 = 静态倾覆点，倒向记 9。返回 (门槛, 倒向, 静态倾覆点)"""
    ts = static_theta(kw, Fr, sgn)
    hi = ts - 2e-3
    if not tips(kw, Fr, sgn * hi)[0]:
        return ts, 9, ts
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if tips(kw, Fr, sgn * m)[0]:
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi), tips(kw, Fr, sgn * hi)[1], ts


def job(a):
    label, kw, Fr, sgn = a
    return label, Fr, sgn, threshold(kw, Fr, sgn)


if __name__ == '__main__':
    tasks = []
    for base_name, base in (('均匀装满', REAL), ('70%贴正面+两侧', pack(0.7, n=21, y=15))):
        for Fr in (1.0, 2.0):
            for ag in (0.0, 0.1, 0.2):
                Om = ag / Fr; R = Fr / Om if Om else np.inf
                cphi = np.sqrt(1 - (ELL / R) ** 2) if Om else 1.0
                eeq = ag * base['Dn'] / np.sin(base['alpha']) * cphi
                for sgn in (-1, 1):
                    tasks.append(((base_name, '转弯', ag, eeq), dict(base, Om=Om), Fr, sgn))
                    if ag:
                        tasks.append(((base_name, '等效偏载', ag, eeq), dict(base, ey=base.get('ey', 0) + eeq), Fr, sgn))
    with Pool(4) as p:
        res = p.map(job, tasks)
    pickle.dump(res, open('results/turn_tip_threshold.pkl', 'wb'))
    for (bn, kind, ag, eeq), Fr, sgn, (thr, side, ts) in res:
        how = '= 静态倾覆点（动力学不降低门槛）' if side == 9 else f'动态门槛，倒向{"外侧" if side < 0 else "内侧"}'
        print(f'{bn} Fr={Fr} {kind:4s} a/g={ag:.1f} e_eq={eeq:.3f} 先靠{"外侧" if sgn < 0 else "内侧"}: 门槛 |θi|={thr:.3f}（静态倾覆点 {ts:.3f}）{how}', flush=True)
