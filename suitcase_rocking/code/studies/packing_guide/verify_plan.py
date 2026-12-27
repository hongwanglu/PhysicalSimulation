# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""用完整模型核对装箱程序的摆法：各速度下的翻倒门槛（左右取小）、势垒、从 10° 放开多久停。
输入 app/ 下 node cli.js 的输出 JSON。用法: uv run python studies/packing_guide/verify_plan.py plan.json"""
import sys, json, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
sys.path.insert(0, 'studies/packing_guide')
from massmodel import suitcase_raw
from curves import threshold, eta_of, settle
from suitcase import newmodel as NM

SPEEDS = [4.5, 6.75, 9.0, 11.25, 13.5]


def job(a):
    key, S, v = a
    sc = suitcase_raw(S, Fr=v / 4.5)
    thr = []
    for sgn in (1, -1):
        t, ts = threshold(sc, sgn)
        thr.append((np.degrees(eta_of(sc, sgn * t)), np.degrees(eta_of(sc, sgn * ts))))
    return key, v, min(t for t, _ in thr), min(s for _, s in thr), settle(sc)


if __name__ == '__main__':
    P = json.load(open(sys.argv[1]))
    keys = [k for k in ('best', 'second', 'casual', 'worst') if P.get(k)]
    tasks = [(k, P[k]['raw'], v) for k in keys for v in SPEEDS]
    with Pool(4) as pool:
        R = pool.map(job, tasks)
    name = dict(best='最优', second='次优', casual='随手装', worst='最差')
    for k in keys:
        pred = {s['v']: s['thr'] for s in P[k]['eval']['speeds']}
        rows = [r for r in R if r[0] == k]
        print(f"{name[k]}：静态 {rows[0][3]:.1f}°（程序 {P[k]['eval']['eta']:.1f}°） 势垒 {P[k]['eval']['barrier']:.2f} cm  从 10° 放开 {rows[0][4]:.2f} s 停")
        print('   完整模型门槛 ' + ' '.join(f'{v:g}km/h {t:.1f}°' for _, v, t, _, _ in rows))
        print('   程序预测     ' + ' '.join(f'{v:g}km/h {pred[v]:.1f}°' for v in SPEEDS))
