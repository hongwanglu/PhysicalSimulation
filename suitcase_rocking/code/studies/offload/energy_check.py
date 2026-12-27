# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""解释：一个半周期像竖直上抛。换轮后以同样的侧倾动能出发，在重侧要爬的势能坡比轻侧缓，所以爬得更高。
检验 (1) 小摆幅：A重/A轻 ≈ 轻侧回复力矩/重侧回复力矩 = (N_H+eN_L)/(N_H−eN_L)；
     (2) 大摆幅：重心高度 U_重(A重) 与 U_轻(A轻) 是否相等（两侧"爬到同样高度"）。
用法: uv run python studies/offload/energy_check.py"""
import pickle, glob, numpy as np, warnings
warnings.filterwarnings('ignore')
from suitcase.sim import Suitcase

NH, NL, Nh = 37 / 13, 100 / 13, 851 / 260
for f in sorted(glob.glob('results/asym_dm0.0[1-8]*.pkl')):
    d = pickle.load(open(f, 'rb')); dm = d['dm']; e = dm * Nh
    if dm not in (0.01, 0.015, 0.03, 0.05, 0.07, 0.085):
        continue
    sc = Suitcase(rho=0.83, dm=dm)
    U = {}
    for s in (+1, -1):            # s=+1：W+（重侧）着地
        et, z = sc.static_family(s, n=1200); U[s] = (et, z - z[0])
    uh = lambda a: np.interp(a, *U[+1]); ul = lambda a: np.interp(a, *U[-1])
    P = sorted([q for q in d['pts'] if max(abs(q['mults'])) < 1 and q['par'] < 8.5], key=lambda q: q['par'])
    print(f'e={e:.3f}  力矩比 (N_H+eN_L)/(N_H−eN_L)={(NH+e*NL)/(NH-e*NL):.3f}   重侧坡顶高度 U重(η_M)={U[+1][1].max():.4f}')
    for q in [P[0]] + P[len(P) // 4::len(P) // 4]:
        a1, a2 = q['amp1'], q['amp2']
        print(f'   Fr={q["par"]:.2f} A轻={a1:.3f} A重={a2:.3f} 比={a2/a1:.3f}   U轻(A轻)={ul(a1):.4f} U重(A重)={uh(a2):.4f}')
