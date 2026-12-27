# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""快速判结局：从原文式的初始扰动（抬起一侧，速度为零）出发，逐个半周期推进。

返回 code：0 衰减到静止；1 收敛到摇摆极限环；2 翻倒；3 未定（达到上限）；4 支撑轮离地（模型失效）
以及翻倒方向（+1：向 W- 一侧倒，即 η>0；-1：η<0）和最后的振幅。
"""
import numpy as np

from .sim import Suitcase, rest_state, OVER_MARGIN
from .nbint import half_orbit_nb


def outcome(sc: Suitcase, theta_i, max_half=600, damp_tol=2e-4, conv_tol=1e-5, rtol=1e-9, atol=1e-11):
    p = sc.params()
    etaM_eff = sc.eta_M - OVER_MARGIN
    y, s = rest_state(sc, theta_i, p)
    amps = []
    for k in range(max_half):
        try:
            flag, ya, T, amp = half_orbit_nb(y, p, s, sc.rho, etaM_eff, rtol, atol, 400.0)
        except np.linalg.LinAlgError:
            return 3, 0, np.nan, k
        if flag == 2:
            # 倒向：s=-1 支撑（W+ 抬起，η>0）时倒下 → +1
            return 2, (+1 if s == -1 else -1), amp, k
        if flag == 3:   # 支撑轮法向力变负：倒向当前支撑轮一侧的过程中离地
            return 4, (+1 if s == -1 else -1), amp, k
        if flag == 4:   # 冲击后旧轮无法离地：两轮都留在地上，摇摆停止
            return 0, 0, amp, k
        if flag != 1:
            return 3, 0, amp, k
        amps.append(amp)
        if amp < damp_tol:
            return 0, 0, amp, k
        # 按支撑侧分别比较：amps[-1] 与 amps[-3] 同侧，amps[-2] 与 amps[-4] 同侧；
        # 连续两个完整周期都几乎不变才算收敛
        if len(amps) >= 6 and amps[-1] > 10 * damp_tol:
            ok = True
            for i in (1, 2, 3, 4):
                a, b = amps[-i], amps[-i - 2]
                if abs(a - b) >= conv_tol * max(a, 1e-3):
                    ok = False
                    break
            if ok:
                return 1, 0, max(amps[-2:]), k
        y, s = ya, -s
    return 3, 0, amps[-1] if amps else np.nan, max_half
