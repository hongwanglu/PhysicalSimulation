# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""从已有分支上的某一点出发，先沿另一参数延拓到目标值，再沿 Fr 延拓。
用法: uv run python scripts/bif_from.py src_tag idx par target  out_tag  [Nh]"""
import sys, pickle
import numpy as np
from suitcase.sim import Suitcase
from suitcase.poincare import HalfMap, continue_branch, newton_fixed
src, idx, par, target, out = sys.argv[1], int(sys.argv[2]), sys.argv[3], float(sys.argv[4]), sys.argv[5]
d = pickle.load(open(f'results/bif_{src}.pkl', 'rb'))
pt = d['pts'][idx]
sc = Suitcase(rho=d['rho'], Nh=d['Nh'], Fr=pt['par'])
hm = HalfMap(sc)
z = pt['z']
cur = getattr(sc, par)
# 伪弧长延拓第二个参数，直到越过目标值
pts = continue_branch(hm, z, cur, par_name=par, ds=0.01 * np.sign(target - cur), n_steps=400,
                      par_range=(min(cur, target) - 1e-9, max(cur, target) + 1e-9), par_scale=1.0, verbose=False)
# 取越过目标前后的点，再在目标值处 Newton
last = pts[-1]
hm.set(**{par: target})
r = newton_fixed(hm.sym, last['z'])
if r is None:
    raise SystemExit(f'延拓到 {par}={last["par"]} 后 Newton 失败')
z = r[0]
print('seed at', par, target, 'z', z, 'amp', r[2]['amp'])
res = {}
Fr0 = sc.Fr          # 延拓会改动 sc.Fr，两个方向都从同一个起点出发
for dsgn in (1, -1):
    hm.set(Fr=Fr0, **{par: target})
    res[dsgn] = continue_branch(hm, z, Fr0, ds=dsgn * 0.02, n_steps=600, par_range=(0.3, 60), par_scale=10.0,
                                amp_max=sc.eta_M - 0.05, verbose=False)
    print('dir', dsgn, 'n', len(res[dsgn]), 'end', res[dsgn][-1]['par'], res[dsgn][-1]['amp'])
    pickle.dump(dict(rho=sc.rho, Nh=sc.Nh, pts=res[dsgn]), open(f'results/bif_{out}_d{dsgn}.pkl', 'wb'))
