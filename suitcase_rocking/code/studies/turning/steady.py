# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""转弯 T1：稳态转弯（两轮着地、不摇）。检验 (a) 稳态偏航 sinφ* = −ℓ/R（ℓ=L sinα，R=Fr/Om）；
(b) 内外轮载荷差 = 直行时等效偏载 e_eq = Fr·Om·D_n/sinα 产生的载荷差（铝框 D_n=0 时为零）。
用法: uv run python studies/turning/steady.py"""
import numpy as np, warnings
warnings.filterwarnings('ignore')
from scipy.optimize import brentq
from suitcase.sim import Suitcase, _W
from suitcase import newmodel as NM

ALU = dict(rho=0.83)
cases = [('铝框', ALU), ('铝框 D_n=0.5', dict(ALU, Dn=0.5)), ('真实箱子', NM.REAL)]


def steady(sc):
    p = sc.params()
    # 两轮着地 θ=ψ=0，偏航 φ 使侧滑约束在 q̇=0 时成立：b(φ) = 0（b 已含 Om·a_φ）
    f = lambda ph: _W[+1]['b'](np.array([ph, 0, 0.]), p)   # 生成的 b 已含 Om·a_φ
    ph = brentq(f, -1.5, 1.5)
    y = np.array([ph, 0, 0, 0, 0, 0.])
    fr = NM.forces(y, p, ('two-stick',), np.inf)
    return ph, fr['N'], fr['F_lat'], fr['qdd']


for name, kw in cases:
    print('==', name)
    for Fr, k in ((1.0, 4.0), (1.0, 2.0), (2.0, 8.0), (2.0, 2.0)):
        R = k * Suitcase(**kw).NL * np.sin(Suitcase(**kw).alpha)       # R = k·ℓ
        Om = Fr / R
        sc = Suitcase(**kw, Fr=Fr, Om=Om)
        ph, N, Flat, qdd = steady(sc)
        a = Fr * Om
        ell = sc.NL * np.sin(sc.alpha)
        eeq = a * sc.Dn / np.sin(sc.alpha)
        # 直行 + 等效偏载 eeq（box 模式用 ey；两质量模式用 dm：e = dm·N_h）
        kw2 = dict(kw, ey=eeq) if kw.get('sy') is not None else dict(kw, dm=eeq / (851 / 260))
        sc0 = Suitcase(**kw2, Fr=Fr)
        _, N0, _, _ = steady(sc0)
        print(f'  Fr={Fr} R={k:.0f}ℓ={R:.2f} (a/g={a:.3f}): φ*={ph:+.4f} 预期 −asin(ℓ/R)={-np.arcsin(ell/R):+.4f} | '
              f'N+−N− 转弯={N[0]-N[1]:+.5f}  直行+等效偏载 e_eq={eeq:.4f}: {N0[0]-N0[1]:+.5f} | 横向力/总法向={abs(Flat)/(N[0]+N[1]):.3f}  q̈残差={np.abs(qdd).max():.1e}')
