# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""偏载周期轨道的自洽检查：原文模型（sim.py，纯滚动）算出的周期轨道不动点代入扩展模型（newmodel.py）。
对每个点：(a) 扩展模型整周期映射 μ=0.8 的残差、打滑/腾空时间；(b) μ=∞ 走一整周期，连续段所需 max|F_lat|/λ_P 和 min λ_P（法向力）。
用法: uv run python studies/offload/check_orbits.py"""
import pickle, glob, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from suitcase.sim import Suitcase
from suitcase.poincare import section_state
from suitcase import newmodel as NM

NH = 851 / 260


def half_ratio(sc, p, y, s):
    r = NM.simulate(sc, y, NM.single_mode(y, p, s, np.inf), mu=np.inf, t_max=200.0, record=True,
                    stop_at_impact=True, rtol=1e-10, atol=1e-12)
    worst, lpmin = 0.0, np.inf
    for t, Y, mode in r.traj:
        if mode[0] != 'stick':
            continue
        for k in range(0, Y.shape[1], max(1, Y.shape[1] // 400)):
            f = NM.forces(Y[:, k], p, mode, np.inf)
            worst = max(worst, abs(f['F_lat']) / f['lamP']); lpmin = min(lpmin, f['lamP'])
    return r, worst, lpmin


def job(a):
    dm, pt = a
    sc = Suitcase(Fr=pt['par'], rho=0.83, dm=dm); p = sc.params()
    y = section_state(pt['z'], -1, p)
    z0 = np.array([y[0], y[5], y[3]])
    hm = NM.HalfMap(sc, 0.8)
    out = hm.full(z0, -1)
    if out is None:
        res, ts, tf = np.nan, np.nan, np.nan
    else:
        res = np.max(np.abs(out[0] - z0)); ts, tf = out[1]['t_slip'], out[1]['t_flight']
    r1, w1, l1 = half_ratio(sc, p, y, -1)
    w2 = l2 = np.nan
    if r1.status == 'impact':
        _, w2, l2 = half_ratio(sc, p, r1.y_end, +1)
    st = max(abs(np.atleast_1d(pt['mults']))) < 1
    return dm, pt['par'], pt['amp1'], pt['amp2'], st, res, ts, tf, w1, w2, l1, l2


if __name__ == '__main__':
    tasks = []
    for f in sorted(glob.glob('results/asym_dm*.pkl')):
        d = pickle.load(open(f, 'rb'))
        if d['dm'] not in (0.0, 0.01, 0.015, 0.03, 0.05, 0.07, 0.085):
            continue
        P = [q for q in d['pts'] if q['par'] < 8]
        P = sorted(P, key=lambda q: (q['par'], q['amp']))
        P = P[::max(1, len(P) // 12)] + [min(P, key=lambda q: q['par'])]
        tasks += [(d['dm'], q) for q in P]
    with Pool(4) as pool:
        out = pool.map(job, tasks)
    pickle.dump(out, open('results/offload_check_orbits.pkl', 'wb'))
    print('e      Fr     amp轻   amp重  稳定  残差(μ=0.8)  t打滑 t腾空  横/法(轻侧支撑) 横/法(重侧支撑)  min法向')
    for dm, Fr, a1, a2, st, res, ts, tf, w1, w2, l1, l2 in out:
        print(f'{dm*NH:.3f} {Fr:6.3f}  {a1:.3f}  {a2:.3f}  {"稳" if st else "不"}   {res:9.2e}   {ts:.2g}  {tf:.2g}   {w1:.4f}   {w2:.4f}   {min(l1,l2):.3f}')
