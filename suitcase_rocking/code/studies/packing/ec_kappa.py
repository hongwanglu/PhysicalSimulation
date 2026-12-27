# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""判据 e_θ > e_c(κ)：直接用论文第五节的无量纲线性模型求门槛（高速极限）。
  Θ'' = −1 + K(χ+Θ'),  χ' = −χ − Θ',  换轮 Θ'+ = ρ e_θ Θ'− − (1−ρ) K χ，然后左右镜像（Θ',χ 变号）。
  K = (1+e_θ)/2 · cos²α0 · κ，α0 = 52.7°（铝框 κ=1）。
e_c(κ) = 存在周期轨道（半周期映射不动点）的最小 e_θ。核对：κ=1、1.28、1.64、3.96 → 0.953、0.897、0.831、0.536。
用法: uv run python studies/packing/ec_kappa.py"""
import numpy as np
from scipy.integrate import solve_ivp

RHO = 0.83
C0 = np.cos(np.radians(52.7)) ** 2


def half(v, chi, K, eth):
    """从 Θ=0、Θ'=v>0、χ 出发走到 Θ 回到 0，换轮并镜像。返回 (v', χ')；倒不回来返回 None。"""
    def rhs(t, x):
        th, thd, c = x
        return [thd, -1 + K * (c + thd), -c - thd]
    ev = lambda t, x: x[0]
    ev.terminal, ev.direction = True, -1
    s = solve_ivp(rhs, (0, 200), [0.0, v, chi], events=ev, rtol=1e-10, atol=1e-12)
    if not s.t_events[0].size:
        return None
    _, thd, c = s.y_events[0][0]
    thd_p = RHO * eth * thd - (1 - RHO) * K * c
    return -thd_p, -c


def has_orbit(kappa, eth):
    """有无不动点：在 χ 由 v 决定的一维截面上看 v'−v 的符号变化（先对每个 v 迭代 χ 到自洽，近似）。
    稳妥做法：对 (v,χ) 二维求根，多初值。"""
    from scipy.optimize import fsolve
    K = (1 + eth) / 2 * C0 * kappa
    for v0 in np.geomspace(0.05, 50, 14):
        for c0 in (-0.5 * v0, -v0, 0.0):
            def F(z):
                r = half(z[0], z[1], K, eth)
                return np.array([1e3, 1e3]) if r is None or z[0] <= 0 else np.array(r) - z
            z, info, ier, _ = fsolve(F, [v0, c0], full_output=True, xtol=1e-12)
            if ier == 1 and z[0] > 1e-6 and np.abs(F(z)).max() < 1e-9:
                return True
    return False


def ec(kappa, lo=0.0, hi=0.999, tol=2e-4):
    if not has_orbit(kappa, hi):
        return np.nan
    while hi - lo > tol:
        m = 0.5 * (lo + hi)
        if has_orbit(kappa, m):
            hi = m
        else:
            lo = m
    return 0.5 * (lo + hi)


if __name__ == '__main__':
    import sys
    ks = [float(x) for x in sys.argv[1:]] or [1.0, 1.28, 1.64, 3.96]
    for k in ks:
        print(f'κ={k:.3f}  e_c={ec(k):.4f}', flush=True)
