# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""线性化模型（studies/linear/reduced.py）用于真实箱子修正几何。
找半周期映射的不动点（对称周期轨道），并沿 s_y 扫描找出现摇摆的门槛。"""
import sys, numpy as np, warnings
warnings.filterwarnings('ignore')
sys.path.insert(0, 'studies/linear')
from scipy.optimize import fsolve
from reduced import coeffs, half_map
from suitcase.sim import Suitcase
from suitcase import newmodel as NM


def eth(sc):
    al, L, r, H, Dn, sa, sy, sn = sc.alpha, sc.NL, sc.rw, sc.NH, sc.Dn, sc.sa, sc.sy, sc.sn
    Iaa = sy**2+sn**2+Dn**2; Iyy = sa**2+sn**2+H**2+Dn**2; Inn = sa**2+sy**2+H**2; Ian = -H*Dn
    a = L + r*np.cos(al); c = -r*np.sin(al); X = Iaa*a*a + Inn*c*c + 2*Ian*a*c; Y = Iyy
    return (X-Y)/(X+Y), np.cos(al) + np.sin(al)*H*Dn/Iaa


def fixed_points(sc):
    c = coeffs(sc)
    sols = []
    for v in np.geomspace(1e-3, 3, 25):
        z0 = np.array([0.0, -v])
        def F(z):
            zn, _ = half_map(c, z)
            return (zn - z) if zn is not None else np.array([1e3, 1e3])
        z, info, ier, _ = fsolve(F, z0, full_output=True, xtol=1e-12)
        if ier == 1 and np.abs(F(z)).max() < 1e-9 and abs(z[1]) > 1e-6:
            if not any(np.allclose(z, s, atol=1e-6) for s, _ in sols):
                h = 1e-7; J = np.zeros((2, 2)); f0 = half_map(c, z)[0]
                for k in range(2):
                    dz = np.zeros(2); dz[k] = h; J[:, k] = (half_map(c, z + dz)[0] - f0) / h
                sols.append((z, np.abs(np.linalg.eigvals(J)).max()))
    amps = [half_map(c, z)[1] for z, _ in sols]
    return c, [(z, m, a) for (z, m), a in zip(sols, amps)]


if __name__ == '__main__':
    for Fr in (1.0, 2.0, 5.0, 15.0):
        sc = Suitcase(**NM.REAL, Fr=Fr)
        c, fps = fixed_points(sc)
        e, Q = eth(sc)
        print(f'真实箱子 Fr={Fr}: e_θ={e:.3f} Q={Q:.2f}  g1={c["g1"]:.3f}  周期轨道: ' +
              (', '.join(f'振幅={a:.4f} |μ|max={m:.3f}' for z, m, a in fps) if fps else '无'), flush=True)
    print('沿 s_y 扫描（Fr=5）：')
    for sy in (0.65, 1.0, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0):
        sc = Suitcase(**dict(NM.REAL, sy=sy), Fr=5.0)
        c, fps = fixed_points(sc); e, Q = eth(sc)
        print(f'  s_y={sy:4.2f} e_θ={e:.3f} Q={Q:.2f}: ' + (', '.join(f'振幅={a:.4f} |μ|={m:.3f}' for z, m, a in fps) if fps else '无周期轨道'), flush=True)
