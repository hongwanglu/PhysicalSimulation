# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""摩擦 F1：真实箱子从小扰动出发（μ=∞，纯滚动）第一个半周期内不打滑所需 max|F_lat|/λ_P。
用法: uv run python studies/friction/demand.py"""
import sys, numpy as np, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, 'studies/packing')
from pack import pack
from suitcase.sim import Suitcase, rest_state
from suitcase import newmodel as NM

ALU = dict(rho=0.83)
for name, kw in (('铝框', ALU), ('均匀装满', dict(NM.REAL)), ('70%贴正面+两侧', pack(0.7, n=21, y=15))):
    for Fr in (1.0, 2.0, 3.0, 6.0):
        row = []
        for th in (0.01, 0.05, 0.15):
            sc = Suitcase(**kw, Fr=Fr); p = sc.params()
            y, s = rest_state(sc, th, p)
            r = NM.simulate(sc, y, s, mu=np.inf, t_max=200, record=True, stop_at_impact=True)
            w = 0.0
            for t, Y, mode in r.traj:
                if mode[0] != 'stick':
                    continue
                for k in range(0, Y.shape[1], max(1, Y.shape[1] // 300)):
                    f = NM.forces(Y[:, k], p, mode, np.inf)
                    w = max(w, abs(f['F_lat']) / f['lamP'])
            row.append(f'θi={th}: {w:.3f}{"" if r.status == "impact" else "(" + r.status + ")"}')
        print(f'{name:12s} Fr={Fr}: ' + '  '.join(row), flush=True)
