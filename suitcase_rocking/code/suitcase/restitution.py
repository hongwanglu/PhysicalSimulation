# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""冲击恢复系数 e_θ 的数值计算（任意质量分布）：静止姿态、V=0，旧轮 W- 支撑时以 θ̇<0 撞向 W+。"""
import numpy as np
from dataclasses import replace
from .sim import Suitcase, _W, impact


def e_theta(sc: Suitcase):
    p = replace(sc, Fr=0.0).params()
    q = np.zeros(3)
    W = _W[-1]
    A = np.vstack([W['gA0'](q, p), W['a'](q, p)])     # 旧轮约束：2 个方程，3 个速度
    # 取 θ̇ = -1，解 φ̇, ψ̇
    qd = np.linalg.solve(A[:, :2], -A[:, 2] * -1.0)
    qd = np.array([qd[0], qd[1], -1.0])
    ya = impact(np.concatenate([q, qd]), p, +1, 1.0)
    return ya[5] / qd[2]   # 碰后 θ̇ 与碰前同号（继续倒向新轮一侧的转动被"接住"后反向传递）
