# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""讨论用：扰动为"直立时给一个侧倾角速度"时，刚好翻倒的角速度（rad/s），与"抬起角度"的排序对比。步行 4.5 km/h。
用法: uv run python studies/packing_guide/kick_check.py"""
import sys, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
sys.path.insert(0, 'studies/packing_guide'); sys.path.insert(0, 'studies')
from massmodel import suitcase
from common import outcome
from geom import static
from suitcase import newmodel as NM
T_UNIT = np.sqrt(0.16 / 9.81)
C = (7.0, (72.5, 0, 11.5), (55, 36, 23))
CASES = [('放中间', (72.5, 0, 11.5), (25, 8, 15)), ('放一侧', (72.5, 12, 11.5), (25, 8, 15)), ('贴背板', (72.5, 0, 4), (15, 25, 8)),
         ('贴前盖', (72.5, 0, 19), (15, 25, 8)), ('靠轮子', (88, 0, 11.5), (25, 8, 15)), ('靠把手', (57, 0, 11.5), (25, 8, 15))]


def heavy(sc):
    p = sc.params(); ms = p[5:21].reshape(4, 4); return 1 if (ms[:, 0] * ms[:, 2]).sum() >= -1e-12 else -1


def tips(sc, w, s):
    y = NM.HalfMap(sc, 0.8).state((0.0, -s * w, 0.0), s)
    try:
        return outcome(sc, None, y0=y, mode0=s, max_half=80)[0] == 2
    except Exception:
        return None


def job(c):
    name, cen, d = c
    sc = suitcase([C, (3.0, cen, d)], Fr=1.0); s = heavy(sc)
    lo, hi = 0.0, 0.5
    while not tips(sc, hi, s):
        lo, hi = hi, hi * 1.6
    while hi - lo > 1e-3 * hi:
        m = 0.5 * (lo + hi)
        if tips(sc, m, s): hi = m
        else: lo = m
    H, e, D = (np.array(C[1]) * 7 + np.array(cen) * 3) / 10
    eta, bar, _ = static(H, D, e, s)
    return name, 0.5 * (lo + hi) / T_UNIT, eta, bar


if __name__ == '__main__':
    with Pool(4) as p:
        for name, w, eta, bar in p.map(job, CASES):
            print(f'{name}: 推倒要 {w:.2f} rad/s；同侧静态倾覆角 {eta:.1f}°，势垒 {bar:.2f} cm')
