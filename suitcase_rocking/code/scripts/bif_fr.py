# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""沿 Fr 延拓对称摇摆周期轨道。用法: uv run python scripts/bif_fr.py rho Nh direction(+1/-1) tag [Fr_seed theta_seed]"""
import os, sys, pickle, time
import numpy as np
from suitcase.sim import Suitcase, rest_state, simulate
from suitcase.poincare import HalfMap, continue_branch

rho, Nh, direction, tag = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), sys.argv[4]
Fr0 = float(sys.argv[5]) if len(sys.argv) > 5 else 6.0
th0 = float(sys.argv[6]) if len(sys.argv) > 6 else 0.3
sc = Suitcase(rho=rho, Nh=Nh, Fr=Fr0)
y0, s0 = rest_state(sc, th0)
r = simulate(sc, y0, s0, t_max=400, max_impacts=80)
y, s = r.y_imp[-1], r.s_imp[-1]
z = np.array([y[0], y[5]]) if s == -1 else np.array([-y[0], -y[5]])
hm = HalfMap(sc)
t0 = time.time()
pts = continue_branch(hm, z, Fr0, ds=direction * 0.02, n_steps=400, par_range=(0.3, 60), par_scale=10.0,
                      amp_max=sc.eta_M - 0.05)
os.makedirs('results', exist_ok=True)
pickle.dump(dict(rho=rho, Nh=Nh, pts=pts), open(f'results/bif_{tag}.pkl', 'wb'))
print('done', time.time() - t0)
