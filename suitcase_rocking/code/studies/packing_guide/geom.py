# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""静态稳定性的解析式（只由重心决定）。一侧轮离地后箱子只能绕支撑轴（把手 O—着地轮 W_s 连线）转。
坐标（cm）：H 沿箱轴从 O 量起，D 离背板（"把手–轮轴"平面），e 沿轮轴（+ 指向 W+）。L 把手到轮轴，alpha 倾角，half 半轮距。
  w = 重心相对支撑轴的垂直偏移；β* = 重心翻过支撑轴竖直面要转的角度；
  静态倾覆角 η*：轮轴倾角（sin η = 轮轴方向的竖直分量）；
  势垒 Δz = |w| sinγ (1 − cos β*)：重心从静止位置抬到翻倒点升高的高度，γ 为支撑轴与竖直方向的夹角。"""
import numpy as np


def _frame(alpha):
    return (np.array([np.sin(alpha), 0, -np.cos(alpha)]), np.array([0, 1.0, 0]), np.array([np.cos(alpha), 0, np.sin(alpha)]))


def static(H, D, e, s=1, L=100.0, alpha=np.radians(45), half=16.0):
    """返回 (η* 度, 势垒 cm, β* 度)。s=+1：W+ 着地（e>0 时为重侧）。"""
    ax, ny, nn = _frame(alpha)
    u = np.array([L * np.sin(alpha), s * half, -L * np.cos(alpha)]); u /= np.linalg.norm(u)
    r = H * ax + D * nn + e * ny
    w = r - (r @ u) * u
    z = np.array([0, 0, 1.0]); zp = z - (z @ u) * u; sg = np.linalg.norm(zp); zp /= sg
    m = np.cross(u, z); m /= np.linalg.norm(m)
    b = np.arctan2(abs(w @ m), w @ zp)
    # 绕 u 转 β*：轮轴 ŷ 的竖直分量
    y = ny; yr = y * np.cos(b) + np.cross(u, y) * np.sin(b) * (-s) + u * (u @ y) * (1 - np.cos(b))
    eta = np.degrees(np.arcsin(abs(yr[2])))
    return eta, np.linalg.norm(w) * sg * (1 - np.cos(b)), np.degrees(b)


if __name__ == '__main__':
    import sys, warnings
    warnings.filterwarnings('ignore')
    from suitcase.sim import Suitcase
    from suitcase import newmodel as NM
    REAL = dict(NM.REAL); U = 16.0
    for H, D, e in [(72.5, 11.5, 0), (55, 3, 3), (90, 20, -3), (60, 6, 6)]:
        sc = Suitcase(**dict(REAL, NH=H / U, Dn=D / U, ey=e / U), Fr=1.0)
        for s in (1, -1):
            et, dz, b = static(H, D, e, s)
            print(f'H={H} D={D} e={e} s={s:+d}: η* {et:.2f}° 模型 {np.degrees(NM._eta_tip(sc, s)):.2f}°  势垒 {dz:.2f} cm')
