# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# Copyright (C) 2026 HongwangLu

"""
传输线问题模拟（电动力学）
================================

一、物理模型：电报员方程（telegrapher's equations）
--------------------------------------------------
把传输线看成由无穷多个微元 dz 串联而成，每个微元含有
    单位长度串联电阻 R'、串联电感 L'、并联电导 G'、并联电容 C'。
对微元列基尔霍夫电压/电流定律，得到时域电报员方程：
    ∂v/∂z = -R' i - L' ∂i/∂t
    ∂i/∂z = -G' v - C' ∂v/∂t
无损耗时（R' = G' = 0）两式联立即得一维波动方程
    ∂²v/∂z² = L'C' ∂²v/∂t²，   波速  v_p = 1/√(L'C')，   特性阻抗  Z0 = √(L'/C')。

二、正弦稳态（相量法，时间因子 e^{jωt}）
----------------------------------------
    dV/dz = -(R' + jωL') I,   dI/dz = -(G' + jωC') V
通解是正向波（入射波）与反向波（反射波）的叠加：
    V(z) = V⁺ e^{-γz} + V⁻ e^{+γz}，   I(z) = [V⁺ e^{-γz} - V⁻ e^{+γz}] / Z0
其中传播常数 γ = α + jβ = √((R'+jωL')(G'+jωC'))，β = 2π/λ = ω/v_p，α 为衰减常数。
负载处反射系数 Γ = (Z_L - Z0) / (Z_L + Z0)，电压驻波比 VSWR = (1 + |Γ|) / (1 - |Γ|)：
    匹配 Z_L = Z0 → Γ = 0，只有行波，VSWR = 1；
    短路 Z_L = 0  → Γ = -1，纯驻波，负载处电压为零；
    开路 Z_L = ∞  → Γ = +1，纯驻波，负载处电流为零。

三、三维可视化：把电报方程里的 v、i 还原成看得见的场
----------------------------------------------------
电缆中传播的是 TEM 波，横截面上的场分布与静电场/静磁场形状相同，大小跟随 v(z,t)、i(z,t)：
    同轴线  E_r = v / (r ln(b/a))，  H_φ = i / (2πr)，  能流 S_z = E_r H_φ ∝ v·i
    导体表面电荷线密度 q' = C'·v（正电荷红、负电荷蓝）
横截面形状只通过 L'、C' 两个数进入电报方程：
    同轴线  L' = μ0 ln(b/a) / 2π，  C' = 2π ε0 εr / ln(b/a)  →  Z0 ≈ (60/√εr) ln(b/a)
    平行双线 L' = μ0 arccosh(D/2a) / π，C' = π ε0 εr / arccosh(D/2a) → Z0 ≈ (120/√εr) arccosh(D/2a)
    波速 v = 1/√(L'C') = c/√εr（与形状无关）
用滑块改变形状、尺寸、εr、频率、长度、负载电阻、导线电阻，可看到：
    匹配 → 行波，E、H 同相向负载移动，S 恒指向负载；
    短路/开路 → 驻波，E 与 H 在空间、时间上都错开 1/4 周期，S 来回振荡、平均为零；
    有导线电阻 → 波沿线衰减。
"""

import sys
from pathlib import Path
import numpy as np
import matplotlib
from PySide6 import QtWidgets
from PySide6.QtCore import Qt, QTimer, Signal, QUrl
from PySide6.QtGui import QFont, QDesktopServices
import pyqtgraph as pg
import pyqtgraph.opengl as gl
from OpenGL import GL
from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg as FigureCanvas
from matplotlib.figure import Figure

# 中文字体：按顺序尝试 Windows / macOS / Linux 常见中文字体，找不到时 matplotlib 会自动回退
matplotlib.rcParams['font.sans-serif'] = [
    'Microsoft YaHei', 'SimHei', 'PingFang SC', 'Heiti SC', 'Hei',
    'Noto Sans CJK SC', 'Noto Sans CJK JP', 'WenQuanYi Micro Hei', 'DejaVu Sans']
matplotlib.rcParams['axes.unicode_minus'] = False  # 解决负号显示为方块的问题

C_LIGHT = 299792458.0                  # 真空光速 (m/s)

# 配套论文（与本文件同级的 doc 文件夹），界面上的“查看相关论文”按钮会打开它
PAPER_PDF = Path(__file__).resolve().parent / "doc" / "传输线问题模拟.pdf"

# ======================================================================
#                      第一部分：基础函数
# ======================================================================

def vswr_from_gamma(gamma_abs):
    """驻波比 VSWR = (1+|Γ|)/(1-|Γ|)；全反射时为 ∞。"""
    if gamma_abs >= 1.0 - 1e-12:
        return np.inf
    return (1.0 + gamma_abs) / (1.0 - gamma_abs)


def fmt_length(x):
    """长度自动选择 m / cm / mm 显示。"""
    if abs(x) >= 1.0:
        return f"{x:.4g} m"
    if abs(x) >= 0.01:
        return f"{x * 100:.4g} cm"
    return f"{x * 1000:.4g} mm"


# ======================================================================
#           第二部分：三维电缆可视化（电场 E、磁场 H、能流 S、电荷）
# ======================================================================
#
# 电缆里传播的是 TEM 波：E、H 都在横截面内，且都垂直于电缆方向。
# 在任意位置 z、任意时刻 t，横截面上的场"形状"和静电场/静磁场一样，
# 只是大小随 v(z,t)、i(z,t) 一起变化——这正是电报方程能用 v、i 两个量描述电缆的原因：
#     同轴线：E_r = v / (r·ln(b/a))，    H_φ = i / (2πr)
#     能流（坡印廷矢量）：S = E × H，沿电缆方向，S_z = E_r·H_φ ∝ v·i
# 横截面形状/尺寸只通过两个数影响波的传播：单位长度电感 L' 和电容 C'。

MU0 = 4e-7 * np.pi              # 真空磁导率 (H/m)
EPS0 = 8.8541878128e-12         # 真空介电常数 (F/m)
SHAPE_COAX = "同轴电缆"
SHAPE_TWIN = "平行双线"

# 颜色约定（三维视图与截面图共用）：E 黄、H 青、S 品红；导体上 红 = 正电荷、蓝 = 负电荷
COL_E = np.array([1.00, 0.82, 0.10])
COL_H = np.array([0.15, 0.90, 1.00])
COL_S = np.array([1.00, 0.30, 0.90])
COL_POS = np.array([1.00, 0.18, 0.12])
COL_NEG = np.array([0.18, 0.40, 1.00])
COL_NEUTRAL = np.array([0.62, 0.60, 0.58])
COL_COPPER = np.array([0.85, 0.52, 0.25])


def cable_line_constants(shape, a, s, eps_r):
    """由电缆横截面几何求单位长度电感 L' (H/m) 和电容 C' (F/m)（理想导体、TEM 模）。
    同轴线（内导体半径 a，外导体内半径 b = s）：
        L' = μ0/(2π)·ln(b/a)，         C' = 2π ε0 εr / ln(b/a)
    平行双线（导线半径 a，两线中心距 D = s）：
        L' = μ0/π·arccosh(D/2a)，      C' = π ε0 εr / arccosh(D/2a)
    由此  波速 v = 1/√(L'C') = c/√εr  —— 只由绝缘材料决定，与形状无关；
         特性阻抗 Z0 = √(L'/C')        —— 由形状和尺寸决定。
    """
    if shape == SHAPE_COAX:
        g = np.log(s / a)
        return MU0 / (2 * np.pi) * g, 2 * np.pi * EPS0 * eps_r / g
    g = np.arccosh(s / (2 * a))
    return MU0 / np.pi * g, np.pi * EPS0 * eps_r / g


def line_phasors(Lp, Cp, Rp, f, length, ZL, z):
    """用完整的电报方程（含导线电阻 R'，忽略漏电导 G'）求沿线电压、电流相量。
        γ  = √((R' + jωL')·jωC')          传播常数（实部 = 衰减，虚部 = 2π/λ）
        Zc = √((R' + jωL')/(jωC'))        特性阻抗（R' = 0 时就是 √(L'/C')）
        Γ  = (ZL - Zc)/(ZL + Zc)          负载反射系数
    源端接匹配信号源，归一化使源端入射波电压幅度 = 1 V。z 为离源端的距离。
    """
    w = 2 * np.pi * f
    Zs, Yp = Rp + 1j * w * Lp, 1j * w * Cp
    gamma = np.sqrt(Zs * Yp)
    Zc = np.sqrt(Zs / Yp)
    G = 1.0 + 0j if np.isinf(ZL) else (ZL - Zc) / (ZL + Zc)
    d = length - np.asarray(z, dtype=float)
    Vp = np.exp(-gamma * length)
    Vinc, Vref = Vp * np.exp(gamma * d), Vp * G * np.exp(-gamma * d)
    return gamma, Zc, G, Vinc + Vref, (Vinc - Vref) / Zc


def _segments(pts, w, valid=None):
    """把折线拆成线段对，同时带上两端点的相对场强；valid 为 False 的点（导体内部/视野外）被剔除。"""
    seg = np.stack([pts[:-1], pts[1:]], axis=1)
    sw = np.stack([w[:-1], w[1:]], axis=1)
    if valid is not None:
        keep = valid[:-1] & valid[1:]
        seg, sw = seg[keep], sw[keep]
    return seg, sw


def _arrowhead(p, t, size):
    """在点 p 处画一个指向 t 方向的 "V" 形箭头（两条线段）。"""
    t = np.asarray(t, float)
    t = t / np.linalg.norm(t)
    n = np.array([-t[1], t[0]])
    tip = p + 0.5 * size * t
    back = tip - size * t
    return [np.array([tip, back + 0.55 * size * n]), np.array([tip, back - 0.55 * size * n])]


def cross_section_fields(shape, a, s):
    """计算横截面上的 E 线、H 线几何（二维坐标 (y, z)，单位与 a、s 相同）。

    返回 dict：
        E_seg (n,2,2) 线段，E_w (n,2) 端点相对场强(0~1)，
        E_head_f / E_head_b (m,2,2) 箭头（f: v>0 时的方向，b: 反向），E_head_w (m,2)
        H_* 同理（f: 电流 i>0 时的方向），S_pts (k,2) 画能流箭头的位置
    同轴线：E 沿半径从内导体指向外导体，H 是同心圆，二者都 ∝ 1/r。
    平行双线：等效为位于 ±c (c = √(h²-a²)) 的一对线电荷 / 线电流，
        E 线是过 (±c, 0) 两点的圆族，H 线是以 ±c 为极限点的阿波罗尼斯圆族，两族处处正交。
    """
    E_seg, E_w, E_hf, E_hb, E_hw = [], [], [], [], []
    H_seg, H_w, H_hf, H_hb, H_hw = [], [], [], [], []

    def add_heads(hf, hb, hw, p, t, size, w):
        hf.extend(_arrowhead(p, t, size))
        hb.extend(_arrowhead(p, -np.asarray(t), size))
        hw.extend([[w, w], [w, w]])

    if shape == SHAPE_COAX:
        b = s
        hs = float(np.clip(0.16 * (b - a), 0.04 * b, 0.25 * b))   # 箭头大小
        rr = np.linspace(a, b, 8)
        rm = 0.5 * (a + b)
        for j in range(8):                                      # 8 条径向电场线
            th = (j + 0.5) * 2 * np.pi / 8
            u = np.array([np.cos(th), np.sin(th)])
            seg, sw = _segments(rr[:, None] * u, a / rr)
            E_seg.append(seg); E_w.append(sw)
            add_heads(E_hf, E_hb, E_hw, rm * u, u, hs, a / rm)
        for k, frac in enumerate((0.28, 0.75)):                 # 2 圈磁场线
            rc = a + frac * (b - a)
            th = np.linspace(0, 2 * np.pi, 49)
            pts = rc * np.stack([np.cos(th), np.sin(th)], axis=1)
            seg, sw = _segments(pts, np.full(len(th), a / rc))
            H_seg.append(seg); H_w.append(sw)
            for th0 in np.array([0.0, 2 * np.pi / 3, 4 * np.pi / 3]) + np.pi / 2 + k * np.pi / 3:
                p = rc * np.array([np.cos(th0), np.sin(th0)])
                add_heads(H_hf, H_hb, H_hw, p, [-np.sin(th0), np.cos(th0)], hs, a / rc)
        S_pts = rm * np.array([[1, 0], [0, 1], [-1, 0], [0, -1]], float)   # 与电场线错开（电场线在 22.5°+45°k）
    else:
        h = s / 2.0                                  # 两线中心在 y = ±h
        c = np.sqrt(max(h * h - a * a, 1e-12))        # 等效线电荷位置 ±c
        box_y, box_z = 1.65 * h, 1.05 * h             # 只画这个范围内的场线
        hs = float(np.clip(0.22 * h, 0.5 * a, 1.5 * a + 0.1 * h))

        def emag(P):
            # |E| ∝ |r1/|r1|² − r2/|r2|²|（两根等效线电荷的场叠加；|H| 与 |E| 成正比）
            r1, r2 = P - [c, 0.0], P + [c, 0.0]
            with np.errstate(divide='ignore', invalid='ignore'):
                E = r1 / np.sum(r1 ** 2, axis=-1, keepdims=True) - r2 / np.sum(r2 ** 2, axis=-1, keepdims=True)
            return np.nan_to_num(np.linalg.norm(E, axis=-1))

        e_ref = emag(np.array([h - a, 0.0]))         # 场强最大处：导线内侧表面

        def valid(P):
            return ((np.hypot(P[:, 0] - h, P[:, 1]) >= a) & (np.hypot(P[:, 0] + h, P[:, 1]) >= a)
                    & (np.abs(P[:, 0]) <= box_y) & (np.abs(P[:, 1]) <= box_z))

        # —— 电场线：从 +c 出发、以均匀角度 β 离开（等通量间隔），终止于 -c ——
        for j in range(1, 11):                        # 去掉向外绕得很远的两条，避免画面杂乱
            beta = (j + 0.5) * 2 * np.pi / 12
            k = c / np.tan(beta)                      # 圆心 (0, k)
            R = np.hypot(c, k)
            thP, thQ = np.arctan2(-k, c), np.arctan2(-k, -c)
            sgn = np.sign(np.dot([np.cos(beta), np.sin(beta)], [-np.sin(thP), np.cos(thP)]))
            dth = (thQ - thP) % (2 * np.pi) if sgn > 0 else -((thP - thQ) % (2 * np.pi))
            th = thP + np.linspace(0, dth, 90)
            pts = np.stack([R * np.cos(th), k + R * np.sin(th)], axis=1)
            ok = valid(pts)
            if ok.sum() < 3:
                continue
            seg, sw = _segments(pts, np.clip(emag(pts) / e_ref, 0, 1), ok)
            E_seg.append(seg); E_w.append(sw)
            idx = np.flatnonzero(ok)
            i = int(np.clip(idx[len(idx) // 2], 1, len(pts) - 2))
            add_heads(E_hf, E_hb, E_hw, pts[i], pts[i + 1] - pts[i - 1], hs,
                      float(np.clip(emag(pts[i]) / e_ref, 0, 1)))

        # —— 磁场线：环绕两根导线的阿波罗尼斯圆，+ 线逆时针、- 线顺时针（镜像得到） ——
        u0 = np.arccosh(h / a)                         # 导线表面本身对应 u = u0
        th = np.linspace(0, 2 * np.pi, 73)
        for frac in (0.8, 0.58, 0.38):
            u = frac * u0
            yc, R = c / np.tanh(u), c / np.sinh(u)
            pts = np.stack([yc + R * np.cos(th), R * np.sin(th)], axis=1)
            ok = valid(pts)
            w = np.clip(emag(pts) / e_ref, 0, 1)
            mirror = pts * [-1, 1]
            for P in (pts, mirror):
                seg, sw = _segments(P, w, ok)
                H_seg.append(seg); H_w.append(sw)
            for th0 in (np.pi / 2, np.pi):          # 优先在圆的顶部画箭头，顶部出界才画在内侧
                p = np.array([yc + R * np.cos(th0), R * np.sin(th0)])
                if not valid(p[None])[0]:
                    continue
                t = np.array([-np.sin(th0), np.cos(th0)])
                wp = float(np.clip(emag(p) / e_ref, 0, 1))
                add_heads(H_hf, H_hb, H_hw, p, t, hs, wp)
                # 镜像（另一根导线，电流反向 → 环绕方向自动反过来）
                pm = p * [-1, 1]
                tm = t * [-1, 1]
                add_heads(H_hf, H_hb, H_hw, pm, tm, hs, wp)
                break
        S_pts = np.array([[0.0, 0.0], [0.0, 0.5 * h], [0.0, -0.5 * h]])

    gam = 0.6     # 视觉上的伽马校正：让弱场也能看见
    out = dict(
        E_seg=np.concatenate(E_seg), E_w=np.concatenate(E_w) ** gam,
        E_head_f=np.array(E_hf), E_head_b=np.array(E_hb), E_head_w=np.array(E_hw) ** gam,
        H_seg=np.concatenate(H_seg), H_w=np.concatenate(H_w) ** gam,
        H_head_f=np.array(H_hf), H_head_b=np.array(H_hb), H_head_w=np.array(H_hw) ** gam,
        S_pts=S_pts,
    )
    return out


def _scale_cs(cs, k):
    """把截面场线几何整体缩放 k 倍（mm → 三维显示单位）。"""
    out = dict(cs)
    for key in ("E_seg", "E_head_f", "E_head_b", "H_seg", "H_head_f", "H_head_b", "S_pts"):
        out[key] = cs[key] * k
    return out


def tube_mesh(xs, yc, zc, r, th0=0.0, th1=2 * np.pi, nth=20, closed=True):
    """沿 x 方向的圆柱面（可以只取一部分角度，做"剖开"效果），返回 (顶点, 三角面)。"""
    th = np.linspace(th0, th1, nth, endpoint=not closed)
    nx = len(xs)
    V = np.empty((nx, nth, 3))
    V[:, :, 0] = xs[:, None]
    V[:, :, 1] = yc + r * np.cos(th)[None, :]
    V[:, :, 2] = zc + r * np.sin(th)[None, :]
    i, j = np.meshgrid(np.arange(nx - 1), np.arange(nth if closed else nth - 1), indexing="ij")
    jn = (j + 1) % nth
    a, b = i * nth + j, i * nth + jn
    c, d = (i + 1) * nth + j, (i + 1) * nth + jn
    F = np.concatenate([np.stack([a, b, c], -1).reshape(-1, 3), np.stack([b, d, c], -1).reshape(-1, 3)])
    return V.reshape(-1, 3), F


def annulus_mesh(x, r0, r1, nth=40):
    """x = 常数平面上的圆环（同轴线终端的负载薄膜 / 短路片）。"""
    th = np.linspace(0, 2 * np.pi, nth, endpoint=False)
    V = np.concatenate([np.stack([np.full(nth, x), r0 * np.cos(th), r0 * np.sin(th)], 1),
                        np.stack([np.full(nth, x), r1 * np.cos(th), r1 * np.sin(th)], 1)])
    j = np.arange(nth)
    jn = (j + 1) % nth
    F = np.concatenate([np.stack([j, jn, j + nth], 1), np.stack([jn, jn + nth, j + nth], 1)])
    return V, F


def box_mesh(x0, x1, y0, y1, z0, z1):
    V = np.array([[x, y, z] for x in (x0, x1) for y in (y0, y1) for z in (z0, z1)], float)
    F = np.array([[0, 1, 3], [0, 3, 2], [4, 6, 7], [4, 7, 5], [0, 4, 5], [0, 5, 1],
                  [2, 3, 7], [2, 7, 6], [0, 2, 6], [0, 6, 4], [1, 5, 7], [1, 7, 3]])
    return V, F


def charge_colors(s, alpha=1.0):
    """表面电荷着色：s ∈ [-1, 1]，正 → 红，负 → 蓝，0 → 灰。"""
    s = np.clip(np.asarray(s, float), -1, 1)[:, None]
    rgb = np.where(s >= 0, COL_NEUTRAL + (COL_POS - COL_NEUTRAL) * s,
                   COL_NEUTRAL + (COL_NEG - COL_NEUTRAL) * (-s))
    return np.concatenate([rgb, np.full((len(rgb), 1), alpha)], axis=1)


def _lin(vmin, vmax, steps):
    return (lambda p: vmin + (vmax - vmin) * p / steps,
            lambda v: int(round((v - vmin) / (vmax - vmin) * steps)))


def _log(vmin, vmax, steps):
    la, lb = np.log10(vmin), np.log10(vmax)
    return (lambda p: 10 ** (la + (lb - la) * p / steps),
            lambda v: int(round((np.log10(v) - la) / (lb - la) * steps)))


class ParamSlider(QtWidgets.QWidget):
    """带标题和数值显示的可拖拽滑块。to_value/to_pos 定义滑块位置与物理量之间的映射（线性或对数）。"""
    valueChanged = Signal(float)

    def __init__(self, title, mapping, fmt, init, steps=1000, parent=None):
        super().__init__(parent)
        self._to_value, self._to_pos = mapping
        self._fmt = fmt
        self._value = init
        lay = QtWidgets.QVBoxLayout(self)
        lay.setContentsMargins(0, 2, 0, 2)
        lay.setSpacing(0)
        top = QtWidgets.QHBoxLayout()
        self.lbl_title = QtWidgets.QLabel(title)
        self.lbl_value = QtWidgets.QLabel()
        self.lbl_value.setAlignment(Qt.AlignRight | Qt.AlignVCenter)
        self.lbl_value.setStyleSheet("font-weight: bold; color: #1a4f8a;")
        top.addWidget(self.lbl_title)
        top.addWidget(self.lbl_value, 1)
        lay.addLayout(top)
        self.slider = QtWidgets.QSlider(Qt.Horizontal)
        self.slider.setRange(0, steps)
        self.slider.setValue(int(np.clip(self._to_pos(init), 0, steps)))
        self.slider.valueChanged.connect(self._on_slider)
        lay.addWidget(self.slider)
        self._update_label()

    def _on_slider(self, pos):
        self._value = self._to_value(pos)
        self._update_label()
        self.valueChanged.emit(self._value)

    def _update_label(self):
        self.lbl_value.setText(self._fmt(self._value))

    def value(self):
        return self._value

    def setValue(self, v, emit=True):
        """直接设定物理量（例如"匹配"按钮把 R 设为精确的 Z0），滑块位置跟着移动。"""
        self._value = v
        self.slider.blockSignals(True)
        self.slider.setValue(int(np.clip(self._to_pos(v), 0, self.slider.maximum())))
        self.slider.blockSignals(False)
        self._update_label()
        if emit:
            self.valueChanged.emit(v)

    def refresh_label(self):
        self._update_label()


# 负载电阻滑块：最左 = 短路 (0 Ω)，最右 = 开路 (∞)，中间 1 Ω ~ 10 kΩ 对数刻度
def _load_to_value(p):
    if p <= 0:
        return 0.0
    if p >= 1000:
        return np.inf
    return 10 ** (4.0 * (p - 1) / 998.0)


def _load_to_pos(R):
    if R <= 0:
        return 0
    if np.isinf(R):
        return 1000
    return int(np.clip(1 + round(998 * np.log10(max(R, 1.0)) / 4.0), 1, 999))


# 让场线在导体之后、半透明外屏蔽层之前绘制，并用"加色"混合：场越强越亮，场为零时完全消失
FIELD_GL_OPTIONS = {
    GL.GL_DEPTH_TEST: True,
    GL.GL_BLEND: True,
    GL.GL_CULL_FACE: False,
    'glBlendFunc': (GL.GL_SRC_ALPHA, GL.GL_ONE),
}


class Cable3DPage(QtWidgets.QWidget):
    """三维电缆页面：可拖拽旋转的电缆模型 + 动态显示的 E、H、S 和表面电荷。"""

    SX = 4.0     # 纵向显示比例：1 m 电缆 → 4 个显示单位（地面网格一格 = 1 m）
    ST = 0.9     # 横向显示比例：1 mm → 0.9 个显示单位（横截面被放大了约 40 倍，便于观察）

    def __init__(self, parent=None):
        super().__init__(parent)
        self.phase = 0.0            # 动画中的 ωt
        self.playing = True
        self._geom_key = None
        self._build_ui()
        self._build_scene()
        self.rebuild()
        # 初始负载取为"匹配"（R = Z0），先看最简单的行波
        self.sl_R.setValue(self.Z0_real, emit=False)
        self.rebuild()
        self.reset_camera()
        self.timer = QTimer(self)
        self.timer.timeout.connect(self._tick)

    # ------------------------------------------------------------------
    #                              界面
    # ------------------------------------------------------------------
    def _build_ui(self):
        lay = QtWidgets.QHBoxLayout(self)
        lay.setContentsMargins(0, 0, 0, 0)

        left = QtWidgets.QVBoxLayout()
        header = QtWidgets.QLabel(
            "<b>电报方程</b>　∂v/∂z = −R′i − L′∂i/∂t，　∂i/∂z = −C′∂v/∂t　　"
            "<span style='color:#ffd21a'>■ 电场 E</span>　<span style='color:#26e6ff'>■ 磁场 H</span>　"
            "<span style='color:#ff4de6'>■ 能流 S</span>　导体：<span style='color:#ff4030'>红 = 正电荷</span>"
            "　<span style='color:#4d7dff'>蓝 = 负电荷</span>")
        header.setTextFormat(Qt.RichText)
        header.setWordWrap(True)
        header.setStyleSheet("background:#0c101c; color:#e8e8e8; padding:6px; font-size:13px;")
        left.addWidget(header)

        self.view = gl.GLViewWidget()
        self.view.setBackgroundColor((12, 16, 28))
        self.view.setMinimumSize(420, 320)
        left.addWidget(self.view, 1)

        tip = QtWidgets.QLabel("鼠标左键拖动：旋转视角　滚轮：缩放　Ctrl/中键 + 拖动：平移　"
                               "（横截面已放大显示；动画为慢放，实际振荡快得多）")
        tip.setStyleSheet("color:#555; font-size:11px;")
        left.addWidget(tip)
        lay.addLayout(left, 1)

        # —— 右侧控制面板（可滚动） ——
        panel = QtWidgets.QWidget()
        pl = QtWidgets.QVBoxLayout(panel)
        pl.setContentsMargins(4, 0, 4, 0)

        g1 = QtWidgets.QGroupBox("① 电缆形状与尺寸")
        l1 = QtWidgets.QVBoxLayout(g1)
        self.combo_shape = QtWidgets.QComboBox()
        self.combo_shape.addItems([SHAPE_COAX, SHAPE_TWIN])
        l1.addWidget(self.combo_shape)
        self.sl_a = ParamSlider("导体半径 a", _lin(0.2, 3.0, 280), lambda v: f"{v:.2f} mm", 0.5, 280)
        self.sl_b = ParamSlider("外导体内半径 b", _lin(0.5, 8.0, 300), lambda v: f"{v:.2f} mm", 1.75, 300)
        self.sl_D = ParamSlider("两线中心距 D", _lin(1.0, 16.0, 300), lambda v: f"{v:.2f} mm", 6.0, 300)
        self.sl_eps = ParamSlider("绝缘介质 εr", _lin(1.0, 10.0, 180), lambda v: f"{v:.2f}", 2.25, 180)
        for w in (self.sl_a, self.sl_b, self.sl_D, self.sl_eps):
            l1.addWidget(w)
        pl.addWidget(g1)

        g2 = QtWidgets.QGroupBox("② 工作条件")
        l2 = QtWidgets.QVBoxLayout(g2)
        self.sl_f = ParamSlider("信号频率 f", _log(1e6, 1e9, 600), self._fmt_freq, 100e6, 600)
        self.sl_len = ParamSlider("电缆长度 l", _lin(0.5, 10.0, 380), lambda v: f"{v:.2f} m", 3.0, 380)
        self.sl_R = ParamSlider("负载电阻 R", (_load_to_value, _load_to_pos), self._fmt_load, 50.0, 1000)
        l2.addWidget(self.sl_f)
        l2.addWidget(self.sl_len)
        l2.addWidget(self.sl_R)
        brow = QtWidgets.QHBoxLayout()
        self.btn_match = QtWidgets.QPushButton("匹配 R=Z0")
        self.btn_short = QtWidgets.QPushButton("短路")
        self.btn_open = QtWidgets.QPushButton("开路")
        for b in (self.btn_match, self.btn_short, self.btn_open):
            brow.addWidget(b)
        l2.addLayout(brow)
        self.sl_Rp = ParamSlider("导线电阻 R′（损耗）", _lin(0.0, 20.0, 400), lambda v: f"{v:.2f} Ω/m", 0.0, 400)
        l2.addWidget(self.sl_Rp)
        pl.addWidget(g2)

        g3 = QtWidgets.QGroupBox("③ 显示")
        l3 = QtWidgets.QGridLayout(g3)
        self.chk_E = QtWidgets.QCheckBox("电场 E")
        self.chk_H = QtWidgets.QCheckBox("磁场 H")
        self.chk_S = QtWidgets.QCheckBox("能流 S")
        self.chk_Q = QtWidgets.QCheckBox("导体电荷")
        self.chk_curve = QtWidgets.QCheckBox("电压/电流曲线")
        self.chk_shield = QtWidgets.QCheckBox("外导体(半透明)")
        for k, c in enumerate((self.chk_E, self.chk_H, self.chk_S, self.chk_Q, self.chk_curve, self.chk_shield)):
            c.setChecked(True)
            l3.addWidget(c, k // 2, k % 2)
        self.btn_play = QtWidgets.QPushButton("暂停")
        self.btn_view = QtWidgets.QPushButton("重置视角")
        l3.addWidget(self.btn_play, 3, 0)
        l3.addWidget(self.btn_view, 3, 1)
        self.sl_speed = ParamSlider("动画速度", _lin(0.1, 3.0, 290), lambda v: f"{v:.1f} ×", 1.0, 290)
        l3.addWidget(self.sl_speed, 4, 0, 1, 2)
        pl.addWidget(g3)

        g4 = QtWidgets.QGroupBox("横截面上的场（静止截图）")
        l4 = QtWidgets.QVBoxLayout(g4)
        self.fig_cs = Figure(figsize=(3.2, 2.9))
        self.canvas_cs = FigureCanvas(self.fig_cs)
        self.canvas_cs.setMinimumHeight(250)
        self.ax_cs = self.fig_cs.add_subplot(111)
        l4.addWidget(self.canvas_cs)
        pl.addWidget(g4)

        g5 = QtWidgets.QGroupBox("④ 读数与解释")
        l5 = QtWidgets.QVBoxLayout(g5)
        self.lbl_info = QtWidgets.QLabel()
        self.lbl_info.setWordWrap(True)
        self.lbl_info.setTextFormat(Qt.RichText)
        self.lbl_info.setTextInteractionFlags(Qt.TextSelectableByMouse)
        l5.addWidget(self.lbl_info)
        pl.addWidget(g5)

        g6 = QtWidgets.QGroupBox("⑤ 相关论文")
        l6 = QtWidgets.QVBoxLayout(g6)
        lbl_paper = QtWidgets.QLabel("原理推导、算法说明、课堂演示流程与数值验证见配套论文。")
        lbl_paper.setWordWrap(True)
        l6.addWidget(lbl_paper)
        self.btn_paper = QtWidgets.QPushButton("查看相关论文（PDF）")
        self.btn_paper.setToolTip(str(PAPER_PDF))
        l6.addWidget(self.btn_paper)
        pl.addWidget(g6)
        pl.addStretch()

        scroll = QtWidgets.QScrollArea()
        scroll.setWidgetResizable(True)
        scroll.setWidget(panel)
        scroll.setFixedWidth(360)
        scroll.setHorizontalScrollBarPolicy(Qt.ScrollBarAlwaysOff)
        lay.addWidget(scroll)

        # —— 信号连接：拖动任何滑块都实时重算 ——
        for w in (self.sl_a, self.sl_b, self.sl_D, self.sl_eps, self.sl_f, self.sl_len, self.sl_R, self.sl_Rp):
            w.valueChanged.connect(self.rebuild)
        self.combo_shape.currentIndexChanged.connect(self._on_shape_changed)
        self.btn_match.clicked.connect(lambda: self.sl_R.setValue(self.Z0_real))
        self.btn_short.clicked.connect(lambda: self.sl_R.setValue(0.0))
        self.btn_open.clicked.connect(lambda: self.sl_R.setValue(np.inf))
        for c in (self.chk_E, self.chk_H, self.chk_S, self.chk_Q, self.chk_curve, self.chk_shield):
            c.toggled.connect(self._apply_visibility)
        self.btn_play.clicked.connect(self._toggle_play)
        self.btn_view.clicked.connect(self.reset_camera)
        self.btn_paper.clicked.connect(self._open_paper)
        self._on_shape_changed(emit=False)

    def _open_paper(self):
        """用系统默认的 PDF 阅读器打开 doc 文件夹中的配套论文。"""
        if not PAPER_PDF.exists():
            QtWidgets.QMessageBox.information(self, "相关论文", f"没有找到论文文件：\n{PAPER_PDF}")
            return
        if not QDesktopServices.openUrl(QUrl.fromLocalFile(str(PAPER_PDF))):
            QtWidgets.QMessageBox.warning(self, "相关论文",
                                          f"无法自动打开，请手动打开文件：\n{PAPER_PDF}")

    @staticmethod
    def _fmt_freq(f):
        return f"{f / 1e9:.3g} GHz" if f >= 1e9 else f"{f / 1e6:.3g} MHz"

    def _fmt_load(self, R):
        if R <= 0:
            return "0 Ω（短路）"
        if np.isinf(R):
            return "∞（开路）"
        z0 = getattr(self, "Z0_real", None)
        tag = "（≈匹配）" if z0 and abs(R - z0) / z0 < 0.03 else ""
        return f"{R:.4g} Ω{tag}"

    def _on_shape_changed(self, *_, emit=True):
        coax = self.combo_shape.currentText() == SHAPE_COAX
        self.sl_b.setVisible(coax)
        self.sl_D.setVisible(not coax)
        self.chk_shield.setVisible(coax)
        if emit:
            self.rebuild()
            self.reset_camera()

    # ------------------------------------------------------------------
    #                           三维场景
    # ------------------------------------------------------------------
    def _build_scene(self):
        v = self.view
        dummy = gl.MeshData(vertexes=np.zeros((3, 3)), faces=np.array([[0, 1, 2]]))
        self.grid = gl.GLGridItem(color=(120, 130, 160, 70))
        v.addItem(self.grid)
        # 导体（不透明）
        self.mesh_c1 = gl.GLMeshItem(meshdata=dummy, smooth=True, shader="shaded", glOptions="opaque")
        self.mesh_c2 = gl.GLMeshItem(meshdata=dummy, smooth=True, shader="shaded", glOptions="opaque")
        self.mesh_src = gl.GLMeshItem(meshdata=dummy, smooth=False, shader="shaded", glOptions="opaque",
                                      color=(0.35, 0.42, 0.6, 1.0))
        self.mesh_load = gl.GLMeshItem(meshdata=dummy, smooth=False, shader="shaded", glOptions="opaque",
                                       color=(0.95, 0.55, 0.15, 1.0))
        for m in (self.mesh_c1, self.mesh_c2, self.mesh_src, self.mesh_load):
            v.addItem(m)
        # 场线、能流、曲线（加色混合，场强 → 亮度）
        self.lines_E = gl.GLLinePlotItem(mode="lines", width=1.6, antialias=True, glOptions=FIELD_GL_OPTIONS)
        self.lines_H = gl.GLLinePlotItem(mode="lines", width=1.6, antialias=True, glOptions=FIELD_GL_OPTIONS)
        self.lines_S = gl.GLLinePlotItem(mode="lines", width=2.2, antialias=True, glOptions=FIELD_GL_OPTIONS)
        self.curve_V = gl.GLLinePlotItem(mode="line_strip", width=2.5, antialias=True,
                                         color=(1.0, 0.82, 0.1, 1.0))
        self.curve_I = gl.GLLinePlotItem(mode="line_strip", width=2.5, antialias=True,
                                         color=(0.15, 0.9, 1.0, 1.0))
        self.env_lines = gl.GLLinePlotItem(mode="lines", width=1.0, antialias=True, glOptions=FIELD_GL_OPTIONS)
        for it in (self.lines_E, self.lines_H, self.lines_S, self.curve_V, self.curve_I, self.env_lines):
            it.setDepthValue(1)
            v.addItem(it)
        # 外导体（半透明，剖开半边以便看到内部）
        self.mesh_shield = gl.GLMeshItem(meshdata=dummy, smooth=True, shader="shaded", glOptions="translucent")
        self.mesh_shield.setDepthValue(2)
        v.addItem(self.mesh_shield)
        # 文字标签
        font = QFont()
        font.setFamilies(["Microsoft YaHei", "SimHei", "PingFang SC", "Noto Sans CJK SC", "Noto Sans CJK JP"])
        font.setPointSize(11)
        self.txt_src = gl.GLTextItem(text="信号源", color=(230, 230, 240, 255), font=font)
        self.txt_load = gl.GLTextItem(text="负载", color=(255, 170, 80, 255), font=font)
        self.txt_V = gl.GLTextItem(text="电压 v(z,t)", color=(255, 210, 26, 255), font=font)
        self.txt_I = gl.GLTextItem(text="电流 i(z,t)", color=(38, 230, 255, 255), font=font)
        for t in (self.txt_src, self.txt_load, self.txt_V, self.txt_I):
            t.setDepthValue(3)
            v.addItem(t)

    def reset_camera(self):
        l = self.sl_len.value() * self.SX
        self.view.setCameraPosition(pos=pg.Vector(0, 0, 0), distance=max(14.0, 0.8 * l + 3.5 * self.T + 4),
                                    elevation=18, azimuth=-62)

    # ------------------------------------------------------------------
    #                      参数 → 物理量 → 场景几何
    # ------------------------------------------------------------------
    def params(self):
        shape = self.combo_shape.currentText()
        a = self.sl_a.value()
        if shape == SHAPE_COAX:
            s = max(self.sl_b.value(), 1.1 * a)     # 保证 b > a
        else:
            s = max(self.sl_D.value(), 2.1 * a)     # 保证两线不相碰
        return dict(shape=shape, a=a, s=s, eps=self.sl_eps.value(), f=self.sl_f.value(),
                    l=self.sl_len.value(), R=self.sl_R.value(), Rp=self.sl_Rp.value())

    def rebuild(self, *_):
        p = self.params()
        self.p = p
        Lp, Cp = cable_line_constants(p["shape"], p["a"] * 1e-3, p["s"] * 1e-3, p["eps"])
        self.Lp, self.Cp = Lp, Cp
        l, f = p["l"], p["f"]
        lam = 1.0 / (f * np.sqrt(Lp * Cp))         # 线上波长 λ = v/f
        self.lam = lam

        # 采样：场切片每个波长约 8 片，曲线与导体着色每个波长约 24 点
        if p["shape"] == SHAPE_COAX:
            K = int(np.clip(round(8 * l / lam), 16, 160))
        else:   # 双线的每个截面场线更多，切片少一些，画面更清楚也更流畅
            K = int(np.clip(round(5 * l / lam), 12, 60))
        nf = int(np.clip(round(24 * l / lam), 120, 600))
        zk = (np.arange(K) + 0.5) * l / K
        zf = np.linspace(0, l, nf)
        gamma, Zc, G, Vk, Ik = line_phasors(Lp, Cp, p["Rp"], f, l, p["R"], zk)
        _, _, _, Vf, If = line_phasors(Lp, Cp, p["Rp"], f, l, p["R"], zf)
        self.gamma, self.Zc, self.G = gamma, Zc, G
        self.Z0_real = float(abs(Zc))
        self.Vk, self.Ik, self.Vf, self.If = Vk, Ik, Vf, If
        self.vmax = max(np.abs(Vf).max(), 1e-12)
        self.imax = max(np.abs(If).max(), 1e-15)
        self.pmax = max((np.abs(Vf) * np.abs(If)).max(), 1e-15)

        X0 = -0.5 * self.SX * l
        self.xk = X0 + self.SX * zk
        self.xf = X0 + self.SX * zf
        self.dxk = self.SX * l / K
        self.X0, self.X1 = X0, X0 + self.SX * l

        # —— 横截面几何（只在形状/尺寸变化时重算） ——
        key = (p["shape"], p["a"], p["s"])
        if key != self._geom_key:
            self._geom_key = key
            self.cs_mm = cross_section_fields(p["shape"], p["a"], p["s"])
            self._draw_cross_section()
        self.cs = _scale_cs(self.cs_mm, self.ST)
        self._build_static()
        self.sl_R.refresh_label()
        self._update_info()
        self.render_frame()

    def _build_static(self):
        """导体、源、负载、网格、包络线等不随时间变化的部分。"""
        p, ST = self.p, self.ST
        a = p["a"] * ST
        X0, X1 = self.X0, self.X1
        xs = self.xf
        coax = p["shape"] == SHAPE_COAX
        if coax:
            b = p["s"] * ST
            self.T = b                                   # 横向半宽
            V1, F1 = tube_mesh(xs, 0.0, 0.0, a, nth=20)
            self.md_c1 = gl.MeshData(vertexes=V1, faces=F1)
            self.mesh_c1.setMeshData(meshdata=self.md_c1)
            # 外导体：只画远离默认视角的一半多一点（θ ∈ [-100°, 100°] 对应 y > 0 一侧），剖开看内部
            V2, F2 = tube_mesh(xs, 0.0, 0.0, b, np.radians(-100), np.radians(100), nth=24, closed=False)
            self.md_sh = gl.MeshData(vertexes=V2, faces=F2)
            self.mesh_shield.setMeshData(meshdata=self.md_sh)
            self.md_c2 = None
            self.mesh_c2.setVisible(False)
            Vs, Fs = box_mesh(X0 - 0.7, X0 - 0.05, -1.15 * b, 1.15 * b, -1.15 * b, 1.15 * b)
            Vl, Fl = annulus_mesh(X1, a, b)
            self._n_th = (20, 24)
        else:
            h = 0.5 * p["s"] * ST
            self.T = 1.3 * h
            V1, F1 = tube_mesh(xs, +h, 0.0, a, nth=20)
            V2, F2 = tube_mesh(xs, -h, 0.0, a, nth=20)
            self.md_c1 = gl.MeshData(vertexes=V1, faces=F1)
            self.md_c2 = gl.MeshData(vertexes=V2, faces=F2)
            self.mesh_c1.setMeshData(meshdata=self.md_c1)
            self.mesh_c2.setMeshData(meshdata=self.md_c2)
            self.mesh_c2.setVisible(True)
            self.md_sh = None
            Vs, Fs = box_mesh(X0 - 0.7, X0 - 0.05, -h - 2 * a, h + 2 * a, -2 * a, 2 * a)
            Vl, Fl = box_mesh(X1, X1 + 0.15, -h, h, -0.8 * a, 0.8 * a)
            self._n_th = (20, 20)
        self.mesh_src.setMeshData(meshdata=gl.MeshData(vertexes=Vs, faces=Fs))
        self.mesh_load.setMeshData(meshdata=gl.MeshData(vertexes=Vl, faces=Fl))
        R = p["R"]
        self.mesh_load.setVisible(not np.isinf(R))
        load_col = (COL_COPPER if R <= 0 else np.array([0.95, 0.55, 0.15]))
        self.mesh_load.setColor((*load_col, 1.0))

        # 曲线摆放：电压曲线在电缆上方，电流曲线在下方
        self.amp = 1.5
        self.zV = self.T + 1.0 + self.amp
        self.zI = -(self.T + 1.0 + self.amp)
        envV = np.abs(self.Vf) / self.vmax * self.amp
        envI = np.abs(self.If) / self.imax * self.amp
        pts, cols = [], []

        def add_strip(z, col, alpha):
            P = np.stack([xs, np.zeros_like(xs), z], 1)
            pts.append(np.stack([P[:-1], P[1:]], 1).reshape(-1, 3))
            cols.append(np.tile([*col, alpha], (2 * (len(xs) - 1), 1)))

        for sgn in (1, -1):
            add_strip(self.zV + sgn * envV, COL_E, 0.35)
            add_strip(self.zI + sgn * envI, COL_H, 0.35)
        add_strip(np.full_like(xs, self.zV), (0.6, 0.6, 0.7), 0.35)
        add_strip(np.full_like(xs, self.zI), (0.6, 0.6, 0.7), 0.35)
        self.env_lines.setData(pos=np.concatenate(pts), color=np.concatenate(cols))

        # 地面网格：一格 = 1 m
        zg = self.zI - self.amp - 0.8
        self.grid.resetTransform()
        self.grid.setSize(x=self.SX * 12, y=self.SX * 4)
        self.grid.setSpacing(x=self.SX, y=self.SX)
        self.grid.translate(0, 0, zg)

        # 文字
        self.txt_src.setData(pos=np.array([X0 - 1.0, 0, self.T + 0.6]))
        load_txt = "负载：短路" if R <= 0 else ("负载：开路" if np.isinf(R) else f"负载 R = {R:.4g} Ω")
        self.txt_load.setData(pos=np.array([X1 + 0.3, 0, self.T + 0.6]), text=load_txt)
        self.txt_V.setData(pos=np.array([X0 - 0.5, 0, self.zV + self.amp + 0.4]))
        self.txt_I.setData(pos=np.array([X0 - 0.5, 0, self.zI - self.amp - 0.3]))
        self._apply_visibility()

    def _apply_visibility(self, *_):
        coax = self.p["shape"] == SHAPE_COAX
        self.lines_E.setVisible(self.chk_E.isChecked())
        self.lines_H.setVisible(self.chk_H.isChecked())
        self.lines_S.setVisible(self.chk_S.isChecked())
        for it in (self.curve_V, self.curve_I, self.env_lines, self.txt_V, self.txt_I):
            it.setVisible(self.chk_curve.isChecked())
        self.mesh_shield.setVisible(coax and self.chk_shield.isChecked())
        self.render_frame()

    # ------------------------------------------------------------------
    #                      每一帧：按 ωt 更新场
    # ------------------------------------------------------------------
    def _field_lines(self, seg, w, head_f, head_b, head_w, s_k, col):
        """把同一套截面场线复制到每个切片 x_k 上：亮度 ∝ |场|，箭头方向随场的正负翻转。"""
        K = len(self.xk)
        n1, n2 = len(seg), len(head_f)
        P = np.empty((K, n1 + n2, 2, 3))
        P[..., 0] = self.xk[:, None, None]
        P[:, :n1, :, 1:] = seg[None]
        P[:, n1:, :, 1:] = np.where((s_k >= 0)[:, None, None, None], head_f[None], head_b[None])
        A = np.empty((K, n1 + n2, 2))
        mag = np.abs(s_k)[:, None, None]
        A[:, :n1] = mag * w[None]
        A[:, n1:] = mag * head_w[None]
        C = np.empty((K, n1 + n2, 2, 4))
        C[..., :3] = col
        C[..., 3] = np.clip(A, 0, 1)
        return P.reshape(-1, 3), C.reshape(-1, 4)

    def render_frame(self):
        if not hasattr(self, "cs"):
            return
        ph = np.exp(1j * self.phase)
        v_k = np.real(self.Vk * ph)
        i_k = np.real(self.Ik * ph)
        sv, si = v_k / self.vmax, i_k / self.imax       # 归一化的瞬时 v、i（→ 场强）
        ss = v_k * i_k / self.pmax                      # 瞬时功率 v·i（→ 能流 S）
        cs = self.cs

        if self.chk_E.isChecked():
            pos, col = self._field_lines(cs["E_seg"], cs["E_w"], cs["E_head_f"], cs["E_head_b"],
                                         cs["E_head_w"], sv, COL_E)
            self.lines_E.setData(pos=pos, color=col)
        if self.chk_H.isChecked():
            pos, col = self._field_lines(cs["H_seg"], cs["H_w"], cs["H_head_f"], cs["H_head_b"],
                                         cs["H_head_w"], si, COL_H)
            self.lines_H.setData(pos=pos, color=col)
        if self.chk_S.isChecked():
            # 能流箭头：沿电缆方向，长度 ∝ |v·i|，方向 = sign(v·i)（正 → 指向负载）
            sp = cs["S_pts"]
            K, m = len(self.xk), len(sp)
            L = 0.85 * self.dxk * np.abs(ss)
            d = np.sign(ss)
            hs = min(0.35 * self.dxk, 0.35)
            x_tail = self.xk - 0.5 * L * d
            x_tip = self.xk + 0.5 * L * d
            hx = x_tip - d * np.minimum(hs, 0.6 * L)
            P = np.empty((K, m, 3, 2, 3))
            for q in range(3):
                P[:, :, q, :, 1] = sp[None, :, 0, None]
                P[:, :, q, :, 2] = sp[None, :, 1, None]
            P[:, :, :, 1, 0] = x_tip[:, None, None]
            P[:, :, 0, 0, 0] = x_tail[:, None]
            P[:, :, 1:, 0, 0] = hx[:, None, None]
            hz = np.minimum(hs, 0.6 * L) * 0.6
            P[:, :, 1, 0, 2] += hz[:, None]
            P[:, :, 2, 0, 2] -= hz[:, None]
            C = np.empty((K, m, 3, 2, 4))
            C[..., :3] = COL_S
            C[..., 3] = np.clip(np.sqrt(np.abs(ss)), 0, 1)[:, None, None, None]
            self.lines_S.setData(pos=P.reshape(-1, 3), color=C.reshape(-1, 4))
        if self.chk_curve.isChecked():
            vf = np.real(self.Vf * ph) / self.vmax * self.amp
            i_f = np.real(self.If * ph) / self.imax * self.amp
            zero = np.zeros_like(self.xf)
            self.curve_V.setData(pos=np.stack([self.xf, zero, self.zV + vf], 1))
            self.curve_I.setData(pos=np.stack([self.xf, zero, self.zI + i_f], 1))

        # 导体表面电荷：线电荷密度 q' = C'·v，与瞬时电压成正比
        nth1, nth2 = self._n_th
        sf = np.real(self.Vf * ph) / self.vmax
        if self.chk_Q.isChecked():
            c1 = np.repeat(charge_colors(sf), nth1, axis=0)
            c2 = np.repeat(charge_colors(-sf), nth2, axis=0)
        else:
            c1 = np.tile([*COL_COPPER, 1.0], (len(sf) * nth1, 1))
            c2 = np.tile([*COL_COPPER, 1.0], (len(sf) * nth2, 1))
        self.md_c1.setVertexColors(c1)
        self.mesh_c1.meshDataChanged()
        if self.md_c2 is not None:
            self.md_c2.setVertexColors(c2)
            self.mesh_c2.meshDataChanged()
        if self.md_sh is not None:
            c2[:, 3] = 0.22
            if not self.chk_Q.isChecked():
                c2[:, :3] = (0.75, 0.75, 0.8)
            self.md_sh.setVertexColors(c2)
            self.mesh_shield.meshDataChanged()

    def _tick(self):
        # 慢放：速度 1× 时每 2 秒走完一个振荡周期
        self.phase = (self.phase + 2 * np.pi * 0.033 / 2.0 * self.sl_speed.value()) % (2 * np.pi)
        self.render_frame()

    def _toggle_play(self):
        self.playing = not self.playing
        self.btn_play.setText("暂停" if self.playing else "播放")
        if self.playing and self.isVisible():
            self.timer.start(33)
        else:
            self.timer.stop()

    def showEvent(self, event):
        super().showEvent(event)
        if self.playing:
            self.timer.start(33)

    def hideEvent(self, event):
        self.timer.stop()
        super().hideEvent(event)

    # ------------------------------------------------------------------
    #                     横截面示意图 + 读数说明
    # ------------------------------------------------------------------
    def _draw_cross_section(self):
        from matplotlib.collections import LineCollection
        from matplotlib.patches import Circle
        p, cs = self.p, self.cs_mm
        ax = self.ax_cs
        ax.cla()
        a, s = p["a"], p["s"]
        if p["shape"] == SHAPE_COAX:
            ax.add_patch(Circle((0, 0), s, color="#dbe9f6", zorder=0))
            ax.add_patch(Circle((0, 0), s, fill=False, lw=3, ec="#888", zorder=3))
            ax.add_patch(Circle((0, 0), a, color="#c8742f", zorder=3))
            ax.text(0, 0, "+", ha="center", va="center", color="w", fontsize=9, zorder=4)
            lim = 1.12 * s
            ax.set_xlim(-lim, lim)
            ax.set_ylim(-lim, lim)
        else:
            h = s / 2
            for yc, sg in ((h, "+"), (-h, "−")):
                ax.add_patch(Circle((yc, 0), a, color="#c8742f", zorder=3))
                ax.text(yc, 0, sg, ha="center", va="center", color="w", fontsize=9, zorder=4)
            ax.set_xlim(-1.95 * h, 1.95 * h)
            ax.set_ylim(-1.35 * h, 1.35 * h)

        def coll(seg, w, col, lw):
            rgba = np.zeros((len(seg), 4))
            rgba[:, :3] = col
            rgba[:, 3] = np.clip(0.25 + 0.75 * w.mean(axis=1), 0, 1)
            return LineCollection(seg, colors=rgba, linewidths=lw, zorder=2)

        ax.add_collection(coll(cs["E_seg"], cs["E_w"], (0.85, 0.6, 0.0), 1.3))
        ax.add_collection(coll(cs["E_head_f"], cs["E_head_w"], (0.85, 0.6, 0.0), 1.3))
        ax.add_collection(coll(cs["H_seg"], cs["H_w"], (0.0, 0.6, 0.75), 1.1))
        ax.add_collection(coll(cs["H_head_f"], cs["H_head_w"], (0.0, 0.6, 0.75), 1.1))
        ax.set_aspect("equal")
        ax.set_xticks([])
        ax.set_yticks([])
        ax.set_title("E 线（橙）与 H 线（青）　v>0、i>0 时刻", fontsize=9)
        self.fig_cs.tight_layout()
        self.canvas_cs.draw_idle()

    def _update_info(self):
        p = self.p
        c = C_LIGHT
        v = 1.0 / np.sqrt(self.Lp * self.Cp)
        Zc, G, gamma, lam, l, R = self.Zc, self.G, self.gamma, self.lam, p["l"], p["R"]
        gabs = abs(G)
        vswr = vswr_from_gamma(gabs)
        alpha_db = gamma.real * 20 / np.log(10)
        # 功率：负载实际得到的功率 / 源端送入的入射功率
        VL, IL = self.Vf[-1], self.If[-1]
        P_load = 0.5 * np.real(VL * np.conj(IL))
        P_inc = 0.5 * np.real(1.0 / np.conj(Zc))
        eta = P_load / P_inc if P_inc > 0 else 0.0
        if p["shape"] == SHAPE_COAX:
            zf = "Z0 = (60/√εr)·ln(b/a)"
        else:
            zf = "Z0 = (120/√εr)·arccosh(D/2a)"
        zc_txt = f"{abs(Zc):.1f} Ω" if p["Rp"] == 0 else f"{abs(Zc):.1f} Ω ∠{np.degrees(np.angle(Zc)):.1f}°"
        L_txt = "短路 0 Ω" if R <= 0 else ("开路 ∞" if np.isinf(R) else f"{R:.4g} Ω")
        lines = [
            "<b>形状 → 电报方程的参数</b>",
            f"L′ = {self.Lp * 1e9:.1f} nH/m，C′ = {self.Cp * 1e12:.1f} pF/m",
            f"特性阻抗 <b>Z0 = √(L′/C′) = {zc_txt}</b>　（{zf}）",
            f"波速 v = 1/√(L′C′) = {v / c:.3f} c = {v / 1e8:.3f}×10⁸ m/s",
            f"波长 λ = v/f = {fmt_length(lam)}，电缆上有 <b>{l / lam:.2f} 个波长</b>",
            "<br><b>负载 → 反射</b>",
            f"负载 {L_txt}，反射系数 |Γ| = {gabs:.3f}，驻波比 VSWR = {'∞' if np.isinf(vswr) else f'{vswr:.2f}'}",
            f"负载得到的功率 / 送入的功率 = <b>{100 * max(eta, 0):.1f}%</b>",
        ]
        if p["Rp"] > 0:
            lines.append(f"导线损耗：衰减 {alpha_db:.3f} dB/m，全长 {alpha_db * l:.2f} dB")

        notes = []
        if gabs < 0.02:
            notes.append("<b>匹配 → 行波：</b>波一路传到负载被完全吸收，没有回波。黄色电场和青色磁场一起"
                         "沿电缆向右移动、同时变强变弱；品红能流箭头始终指向负载——能量被源源不断送过去。")
        elif gabs > 0.98:
            end = "短路处电压为 0、电流最大" if R <= 0 else "开路处电流为 0、电压最大"
            notes.append(f"<b>全反射 → 驻波：</b>能量到达终端后全部弹回，入射波和反射波叠加成"
                         f"原地振动、不再前进的驻波（{end}）。电场最强的地方磁场恰好为零，二者错开 λ/4；"
                         "能流箭头来回摆动，平均为零——没有能量被送到负载。")
        else:
            notes.append("<b>部分反射 → 行驻波：</b>一部分能量被负载吸收，一部分反射回源端。"
                         "电压包络有起伏但没有零点，|Γ| 越大起伏越明显（VSWR 越大）。")
        notes.append("<b>试一试：</b>拖动负载电阻经过“匹配”位置，观察波从“跑动”变成“原地振动”；"
                     "改变 a、b（或 D）只会改变 Z0，波速只由 εr 决定；"
                     "改变长度或频率，电缆上装下的波长个数 l/λ 随之改变。")
        if p["Rp"] > 0:
            notes.append("导线有电阻时，波一边走一边变弱（电压曲线越往右越小），一部分能量变成了热。")
        self.lbl_info.setText("<br>".join(lines) + "<br><br>" + "<br>".join(notes))


# ======================================================================
#                      第三部分：案例主窗口
# ======================================================================

class transmission_line_frame(QtWidgets.QWidget):
    """传输线问题模拟：三维电缆中的电场、磁场、能流与电荷（滑块调参，鼠标拖动旋转视角）。"""

    def __init__(self, parent=None):
        super(transmission_line_frame, self).__init__(parent)
        self.setWindowTitle("传输线问题模拟")
        layout = QtWidgets.QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        self.page3d = Cable3DPage()
        layout.addWidget(self.page3d)


if __name__ == "__main__":
    app = QtWidgets.QApplication(sys.argv)
    window = transmission_line_frame()
    window.setWindowTitle('传输线问题模拟')
    window.resize(1300, 850)
    window.show()
    sys.exit(app.exec())
