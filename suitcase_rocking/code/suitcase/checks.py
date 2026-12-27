# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""沿周期轨道检查支撑轮法向反力 λP 是否保持为正（否则轮子会离地，原模型失效）。"""
import numpy as np
from scipy.integrate import solve_ivp
from .sim import _W, rhs, accel
from .poincare import section_state


def min_normal_force(hm, z, s=-1, n_half=1, npts=400):
    p = hm.p
    y = section_state(z, s, p)
    lam_min = np.inf
    for k in range(n_half):
        other = -s
        def ev(t, yy, *_):
            return _W[other]['A0'](yy[:3], p)
        ev.terminal = True; ev.direction = -1
        sol = solve_ivp(rhs, (0, 200), y, method='DOP853', args=(p, s), rtol=1e-10, atol=1e-12,
                        events=ev, dense_output=True)
        T = sol.t_events[0][0]
        for t in np.linspace(0, T, npts):
            _, lp, _ = accel(sol.sol(t), p, s)
            lam_min = min(lam_min, lp)
        from .sim import impact
        y = impact(sol.y_events[0][0], p, other, hm.sc.rho)
        s = other
    return lam_min
