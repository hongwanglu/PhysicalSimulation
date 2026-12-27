# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""论文示意图：原文几何、转角、贴地与不横滑（含摩擦上限）、质量分布、转弯。纯几何示意。
样式见 style.py（传统纯色、线条为主、宋体+Times、放大字号）；图里只标符号和短标签，说明放图注。
用法: uv run python figures/sch.py"""
import os, sys, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style import plt, save as _save
from matplotlib.patches import Circle, FancyArrowPatch, Arc, Polygon, Rectangle, Ellipse

K, B, R, G, M = 'k', 'b', 'r', 'g', 'm'
GRAY = '0.55'
FS = 20          # 符号标注字号
FSS = 17         # 短中文标签字号


def arrow(ax, a, b, c=K, lw=2.0, ms=18, st='-|>', ls='-'):
    ax.add_patch(FancyArrowPatch(a, b, arrowstyle=st, mutation_scale=ms, color=c, lw=lw, linestyle=ls, shrinkA=0, shrinkB=0))


def dim(ax, a, b, c=GRAY):
    ax.annotate('', b, a, arrowprops=dict(arrowstyle='<|-|>', color=c, lw=1.3, mutation_scale=14, shrinkA=0, shrinkB=0))


def ground(ax, x0, x1, y):
    ax.plot([x0, x1], [y, y], color=K, lw=1.6)
    for x in np.arange(x0 + 0.25, x1, 0.4): ax.plot([x, x - 0.22], [y, y - 0.22], color=GRAY, lw=0.9)


def clean(ax):
    ax.set_aspect('equal'); ax.axis('off')


_LABS = []


def lab(ax, s):
    """子图编号放在子图下方；排版（等比例缩放）完成后在 save 时统一放到各子图实际底边下方的同一高度"""
    _LABS.append((ax, s))


def save(fig, name):
    fig.canvas.draw()
    mine = [(ax, s) for ax, s in _LABS if ax.figure is fig]
    if mine:
        y = min(ax.get_position().y0 for ax, _ in mine) - 0.02
        for ax, s in mine:
            p = ax.get_position(); fig.text((p.x0 + p.x1) / 2, y, s, ha='center', va='top', fontsize=19)
    _save(fig, name)


def rot(v, t):
    c, s = np.cos(t), np.sin(t); return np.array([c * v[0] - s * v[1], s * v[0] + c * v[1]])


def dot(ax, p, c=K, ms=10, fill=True):
    ax.plot(*p, 'o', color=c, ms=ms, mfc=c if fill else 'w', mew=2, zorder=5)


# ---------- 0. 原文几何（侧视） ----------
fig, a = plt.subplots(figsize=(9.5, 5.6))
al, L0, H0 = 0.92, 7.69, 2.85
ah = np.array([np.sin(al), -np.cos(al)]); C = L0 * ah; hP = L0 * np.cos(al)
ground(a, -1.0, 9.6, -hP)
a.plot([0, C[0]], [0, C[1]], color=K, lw=3.5)
dot(a, C, R, 11); a.text(C[0] + 0.3, C[1] + 0.3, '$P$', color=R, fontsize=FS)
dot(a, (0, 0), K, 12); a.text(-0.45, 0.35, '$O$', fontsize=FS)
Mp = H0 * ah; dot(a, Mp, B, 14); a.text(Mp[0] + 0.35, Mp[1] + 0.2, '$M$', color=B, fontsize=FS)
nrm = np.array([np.cos(al), np.sin(al)]) * 0.6
dim(a, nrm, Mp + nrm); a.text(*((Mp + 2 * nrm) / 2 + np.array([-0.1, 0.45])), '$H$', fontsize=FS)
dim(a, 2.4 * nrm, C + 2.4 * nrm); a.text(*((C + 4.8 * nrm) / 2 + np.array([0.15, 0.25])), '$L$', fontsize=FS)
a.plot([0, 0], [0, -3.2], ':', color=GRAY, lw=1.5); a.add_patch(Arc((0, 0), 2.8, 2.8, theta1=-90, theta2=-90 + np.degrees(al), color=K, lw=1.5))
a.text(0.35, -2.05, r'$\alpha$', fontsize=FS)
dim(a, (0, -hP - 0.75), (C[0], -hP - 0.75)); a.text(C[0] / 2, -hP - 1.3, r'$x_P$', ha='center', fontsize=FS)
dim(a, (C[0] + 1.3, 0), (C[0] + 1.3, -hP)); a.text(C[0] + 1.5, -hP / 2, r'$h_P$', fontsize=FS, va='center')
a.plot([0, C[0] + 1.5], [0, 0], ':', color=GRAY, lw=1.2)
arrow(a, (1.8, -hP + 0.5), (3.8, -hP + 0.5), G, 2.5); a.text(2.8, -hP + 0.85, '$Vu_x$', color=G, fontsize=FS, ha='center')
a.set_xlim(-1.4, 10.8); a.set_ylim(-hP - 1.8, 1.9); clean(a)
save(fig, 'n0_geom.png')

# ---------- 1. 三个转角 ----------
fig, ax = plt.subplots(1, 3, figsize=(16, 5.6))
# (a) 俯视：偏航 φ
a = ax[0]; O = np.array([0.0, 0]); Lh = 3.6; ph = 0.35
a.plot([O[0], O[0] + Lh + 0.3], [0, 0], ':', color=GRAY, lw=1.5)
W = O + rot(np.array([Lh, 0]), ph)
a.plot([O[0], W[0]], [O[1], W[1]], color=K, lw=3.5)
ax_dir = rot(np.array([0, 1]), ph)
a.plot([W[0] - 0.9 * ax_dir[0], W[0] + 0.9 * ax_dir[0]], [W[1] - 0.9 * ax_dir[1], W[1] + 0.9 * ax_dir[1]], color=K, lw=3)
for sg in (1, -1): dot(a, W + sg * 0.9 * ax_dir, K, 8)
dot(a, O, K, 11); a.text(O[0] - 0.45, O[1] + 0.3, '$O$', fontsize=FS)
a.add_patch(Arc(O, 3.2, 3.2, theta1=0, theta2=np.degrees(ph), color=B, lw=2.2))
a.text(O[0] + 1.75, O[1] + 0.22, r'$\varphi$', color=B, fontsize=24)
arrow(a, (O[0], 0), (O[0], 1.3), K, 1.6); a.text(O[0] - 0.2, 1.45, '$u_y$', fontsize=FS)
a.text(O[0] + 4.05, -0.2, '$u_x$', fontsize=FS)
arrow(a, (0.4, -1.7), (2.0, -1.7), G, 2.5); a.text(1.2, -1.45, '$Vu_x$', color=G, fontsize=FS, ha='center')
a.set_xlim(-0.9, 5.2); a.set_ylim(-2.2, 2.6); clean(a); lab(a, '(a) 俯视')
# (b) 侧视：俯仰 ψ
a = ax[1]; al = 0.8; Lb = 4.2; ps = 0.25
O = np.array([0, 0]); d0 = np.array([np.sin(al), -np.cos(al)])
a.plot([0, Lb * d0[0]], [0, Lb * d0[1]], ':', color=GRAY, lw=1.5)
d1 = rot(d0, -ps)   # ψ>0：箱轴变陡
a.plot([0, Lb * d1[0]], [0, Lb * d1[1]], color=K, lw=3.5); dot(a, Lb * d1, K, 9)
dot(a, O, K, 11); a.text(-0.6, 0.25, '$O$', fontsize=FS)
a.add_patch(Arc(O, 4.2, 4.2, theta1=np.degrees(np.arctan2(d1[1], d1[0])), theta2=np.degrees(np.arctan2(d0[1], d0[0])), color=B, lw=2.2))
a.text(1.75, -1.6, r'$\psi$', color=B, fontsize=24)
a.plot([0, 0], [0, -2.1], ':', color=GRAY, lw=1.2); a.add_patch(Arc(O, 1.9, 1.9, theta1=-90, theta2=-90 + np.degrees(al), color=K, lw=1.5))
a.text(0.2, -1.5, r'$\alpha$', fontsize=FS)
a.set_xlim(-1.2, 4.6); a.set_ylim(-Lb - 0.3, 0.9); clean(a); lab(a, '(b) 侧视')
# (c) 后视：横滚 θ
a = ax[2]; hP = 3.0; th = 0.3
Pm = np.array([-1.0, -hP]); Pp = Pm + rot(np.array([2.0, 0]), th)
ground(a, -3.0, 3.0, -hP)
a.plot([-1, 1.3], [-hP, -hP], ':', color=GRAY, lw=1.5)
a.plot([Pm[0], Pp[0]], [Pm[1], Pp[1]], color=K, lw=3.5)
dot(a, Pm, R, 11); dot(a, Pp, K, 9)
mid = (Pm + Pp) / 2; a.plot([0, mid[0]], [0, mid[1]], color=K, lw=3)
dot(a, (0, 0), K, 11); a.text(0.25, 0.15, '$O$', fontsize=FS)
a.add_patch(Arc(Pm, 2.8, 2.8, theta1=0, theta2=np.degrees(th), color=B, lw=2.2))
a.text(Pm[0] + 1.5, Pm[1] + 0.12, r'$\eta$', color=B, fontsize=24)
a.text(Pp[0] + 0.2, Pp[1] + 0.1, '抬起', fontsize=FSS)
a.text(Pm[0] - 0.1, Pm[1] - 0.45, '着地', fontsize=FSS, color=R, ha='center', va='top')
a.set_xlim(-3.2, 3.2); a.set_ylim(-hP - 1.1, 0.8); clean(a); lab(a, r'(c) 后视')
save(fig, 'n1_angles.png')

# ---------- 2. 贴地、不横滑、摩擦上限 ----------
fig, ax = plt.subplots(1, 3, figsize=(17, 5.6), gridspec_kw=dict(width_ratios=[1, 1.15, 1.05]))
# (a) 后视：贴地
a = ax[0]; hP = 3.0; th = 0.3
Pm = np.array([-1.0, -hP]); Pp = Pm + rot(np.array([2.0, 0]), th)
ground(a, -3.0, 3.0, -hP)
a.plot([Pm[0], Pp[0]], [Pm[1], Pp[1]], color=K, lw=3.5)
mid = (Pm + Pp) / 2; a.plot([0, mid[0]], [0, mid[1]], color=K, lw=3); dot(a, (0, 0), K, 11); a.text(0.25, 0.15, '$O$', fontsize=FS)
dot(a, Pm, R, 12); dot(a, Pp, K, 9)
a.text(Pm[0], Pm[1] - 0.5, '$A_0=0$', color=R, fontsize=FS, ha='center', va='top')
a.plot([Pp[0], Pp[0]], [-hP, Pp[1]], ':', color=B, lw=1.8); a.text(Pp[0] + 0.15, (Pp[1] - hP) / 2 - 0.05, '离地', color=B, fontsize=FSS)
a.set_xlim(-3.2, 3.2); a.set_ylim(-hP - 1.3, 0.8); clean(a); lab(a, '(a) 贴地')
# (b) 俯视：不横滑
a = ax[1]; P = np.array([0, 0]); ang = 0.35
u_h = rot(np.array([0, 1]), ang); roll = rot(np.array([1, 0]), ang)
blade = np.array([P - 1.1 * roll - 0.13 * u_h, P + 1.1 * roll - 0.13 * u_h, P + 1.1 * roll + 0.13 * u_h, P - 1.1 * roll + 0.13 * u_h])
a.add_patch(Polygon(blade, closed=True, fill=False, edgecolor=K, lw=2.2))
a.plot([P[0] - 2.3 * u_h[0], P[0] + 2.3 * u_h[0]], [P[1] - 2.3 * u_h[1], P[1] + 2.3 * u_h[1]], '--', color=GRAY, lw=1.5)
a.text(*(P + 2.45 * u_h + np.array([0.0, 0.05])), r'$\hat u_h$', fontsize=FS, ha='center', va='bottom')
v = 1.9 * roll + 0.9 * u_h
arrow(a, P, P + v, K, 2.4); a.text(*(P + v + np.array([0.15, 0.05])), '$v_W-Vu_x$', fontsize=FS)
arrow(a, P, P + 1.9 * roll, G, 2.4); a.text(*(P + 1.9 * roll + np.array([0.15, -0.55])), '滚动', color=G, fontsize=FSS)
arrow(a, P + 1.9 * roll, P + v, R, 2.4, ls='--'); a.text(*(P + 1.9 * roll + 0.45 * u_h + np.array([0.25, -0.15])), '$v_s$', color=R, fontsize=FS)
dot(a, P, R, 9)
a.set_xlim(-2.0, 4.8); a.set_ylim(-2.4, 3.1); clean(a); lab(a, '(b) 不横滑（俯视）')
# (c) 摩擦上限（我们加的）
a = ax[2]; mu = 0.65
arrow(a, (0, 0), (0, 3.4), K, 1.6); arrow(a, (-2.5, 0), (2.7, 0), K, 1.6)
a.text(0.15, 3.35, r'$\lambda_P$', fontsize=FS); a.text(2.75, 0.05, r'$F$', fontsize=FS, va='bottom')
a.plot([0, mu * 3.1], [0, 3.1], color=R, lw=2.6); a.plot([0, -mu * 3.1], [0, 3.1], color=R, lw=2.6)
a.text(0.8, 2.3, '不横滑', ha='center', fontsize=FSS, color=G)
a.text(mu * 3.1 + 0.1, 2.75, '横滑', fontsize=FSS, color=R)
a.text(-mu * 3.1 - 0.1, 2.75, '横滑', fontsize=FSS, color=R, ha='right')
a.set_xlim(-3.0, 3.6); a.set_ylim(-0.4, 3.8); clean(a); lab(a, r'(c) 摩擦上限 $|F|\leq\mu\lambda_P$')
save(fig, 'n2_contact.png')

# ---------- 3. 质量分布 ----------
fig, ax = plt.subplots(1, 3, figsize=(16, 6.0))
# (a) 原文：沿箱面看
a = ax[0]; L0 = 4.4; H0 = 1.7; hh = 1.2
a.plot([0, 0], [0, -L0], color=K, lw=3.5); a.plot([-1, 1], [-L0, -L0], color=K, lw=3.5)
for s in (-1, 1): dot(a, (s, -L0), K, 9)
a.plot([-hh, hh], [-H0, -H0], color=K, lw=2)
for s in (-1, 1): dot(a, (s * hh, -H0), B, 15)
a.text(hh + 0.3, -H0 - 0.15, '$M$', color=B, fontsize=FS)
dot(a, (0, 0), K, 11); a.text(0.25, 0.05, '$O$', fontsize=FS)
dim(a, (-hh, -H0 + 0.6), (hh, -H0 + 0.6)); a.text(-0.55, -H0 + 0.72, '$h$', ha='center', fontsize=FS)
dim(a, (-1.8, 0), (-1.8, -H0)); a.text(-2.25, -H0 / 2, '$H$', fontsize=FS, va='center')
dim(a, (2.3, 0), (2.3, -L0)); a.text(2.45, -L0 / 2, '$L$', fontsize=FS, va='center')
a.set_xlim(-2.6, 3.0); a.set_ylim(-L0 - 0.6, 0.7); clean(a); lab(a, '(a) 原文（沿箱面看）')
# (b) 我们：侧视（厚度方向）
a = ax[1]; al = 0.8; Lb = 4.6; d0 = np.array([np.sin(al), -np.cos(al)]); nn = np.array([np.cos(al), np.sin(al)])
C = Lb * d0; a0 = 0.45 * Lb
bx = [a0 * d0, Lb * d0, Lb * d0 + 1.6 * nn, a0 * d0 + 1.6 * nn]
a.add_patch(Polygon(bx, closed=True, fill=False, edgecolor=GRAY, lw=1.6))
a.plot([0, C[0]], [0, C[1]], color=K, lw=3.5); dot(a, C, K, 9); dot(a, (0, 0), K, 11); a.text(-0.55, 0.2, '$O$', fontsize=FS)
A = 0.72 * Lb * d0; Gc = A + 0.75 * nn
a.plot([A[0], Gc[0]], [A[1], Gc[1]], color=R, lw=2.2); dot(a, Gc, B, 13)
a.text(*((A + Gc) / 2 + np.array([0.25, -0.25])), '$D_n$', color=R, fontsize=FS); a.text(Gc[0] + 0.25, Gc[1] + 0.05, '$G$', fontsize=FS, color=B)
off = -0.4 * nn; arrow(a, off, off + 1.3 * d0, K, 2); a.text(*(off + 1.3 * d0 + np.array([-0.55, -0.2])), r'$\hat a$', fontsize=FS)
arrow(a, (0, 0), 1.1 * nn, K, 2); a.text(*(1.1 * nn + np.array([0.05, 0.1])), r'$\hat n$', fontsize=FS)
a.text(*(0.55 * Lb * d0 - 0.55 * nn), '$H$', fontsize=FS, ha='center', va='center')
ground(a, -0.6, 4.8, C[1])
a.set_xlim(-1.1, 5.0); a.set_ylim(C[1] - 0.5, 1.7); clean(a); lab(a, '(b) 我们（侧视）')
# (c) 我们：沿箱面看（y_G 与质量摊开）
a = ax[2]
a.add_patch(Rectangle((-1.6, -L0), 3.2, 0.55 * L0, fill=False, edgecolor=GRAY, lw=1.6))
a.plot([0, 0], [0, -L0], color=K, lw=3.5); a.plot([-1, 1], [-L0, -L0], color=K, lw=3.5)
for s in (-1, 1): dot(a, (s, -L0), K, 9)
dot(a, (0, 0), K, 11); a.text(0.25, 0.05, '$O$', fontsize=FS)
Gc = np.array([0.6, -0.72 * L0])
a.add_patch(Ellipse(Gc, 2.4, 1.3, fill=False, edgecolor=M, lw=2, ls='--'))
dot(a, Gc, B, 12); a.plot([0, Gc[0]], [Gc[1], Gc[1]], color=R, lw=2.2)
a.text(Gc[0] / 2, Gc[1] + 0.2, '$y_G$', color=R, fontsize=FS, ha='center')
a.text(Gc[0] - 1.7, Gc[1], '$I_G$', color=M, fontsize=FS, ha='center', va='center')
arrow(a, (0, -0.45), (1.1, -0.45), K, 2); a.text(1.2, -0.35, r'$\hat y$', fontsize=FS)
a.set_xlim(-2.6, 2.6); a.set_ylim(-L0 - 0.6, 0.7); clean(a); lab(a, '(c) 我们（沿箱面看）')
save(fig, 'n3_mass.png')

# ---------- 4. 转弯 ----------
fig, ax = plt.subplots(1, 2, figsize=(15, 6.2), gridspec_kw=dict(width_ratios=[1.05, 1]))
# (a) 俯视：O 沿半径 r_t 的圆走；O、着地点 P、圆心构成直角三角形，直角在 P
a = ax[0]; rt = 4.0; xP = 1.8; th0 = np.radians(80); phit = np.arcsin(xP / rt)
t = np.linspace(np.radians(25), np.radians(125), 120); a.plot(rt * np.cos(t), rt * np.sin(t), '--', color=GRAY, lw=1.5)
rp = np.sqrt(rt ** 2 - xP ** 2); a.plot(rp * np.cos(t), rp * np.sin(t), ':', color=GRAY, lw=1.5)
Cc = np.array([0.0, 0.0]); a.plot(*Cc, '+', color=K, ms=16, mew=2)
O = rt * np.array([np.cos(th0), np.sin(th0)]); P = rp * np.array([np.cos(th0 - phit), np.sin(th0 - phit)])
a.plot([Cc[0], O[0]], [Cc[1], O[1]], color=GRAY, lw=1.4); a.plot([Cc[0], P[0]], [Cc[1], P[1]], color=GRAY, lw=1.4)
a.plot([O[0], P[0]], [O[1], P[1]], color=K, lw=3.5)
dot(a, O, K, 12); a.text(O[0] - 0.15, O[1] + 0.3, '$O$', fontsize=FS)
dot(a, P, R, 11); a.text(P[0] + 0.25, P[1] - 0.1, '$P$', fontsize=FS, color=R)
# 直角记号（在 P）
e1 = (O - P) / np.linalg.norm(O - P); e2 = (Cc - P) / np.linalg.norm(Cc - P); s_ = 0.32
a.plot([P[0] + s_ * e1[0], P[0] + s_ * (e1[0] + e2[0]), P[0] + s_ * e2[0]], [P[1] + s_ * e1[1], P[1] + s_ * (e1[1] + e2[1]), P[1] + s_ * e2[1]], color=K, lw=1.4)
a.add_patch(Arc(Cc, 2.2, 2.2, theta1=np.degrees(th0 - phit), theta2=np.degrees(th0), color=B, lw=2.2))
a.text(*(1.4 * np.array([np.cos(th0 - phit / 2), np.sin(th0 - phit / 2)]) + np.array([0.05, -0.05])), r'$\varphi_t$', color=B, fontsize=FS)
a.text(*(0.55 * O + np.array([-0.55, 0.0])), '$r_t$', fontsize=FS)
tang = np.array([-np.sin(th0), np.cos(th0)]); arrow(a, O, O + 1.3 * tang, G, 2.5); a.text(*(O + 1.35 * tang + np.array([-0.2, 0.15])), '$V$', color=G, fontsize=FS)
Gc = O + 0.55 * (P - O); dot(a, Gc, B, 11)
ur = O / np.linalg.norm(O); arrow(a, Gc, Gc + 1.3 * ur, R, 2.5); a.text(*(Gc + 1.35 * ur + np.array([0.05, -0.1])), '$ma_c$', color=R, fontsize=FS)
a.text(-0.5, -0.55, '圆心', fontsize=FSS)
a.set_xlim(-3.0, 4.6); a.set_ylim(-0.9, 5.6); clean(a); lab(a, '(a) 俯视')
# (b) 沿支撑轴看：重心在箱面内无力矩，离开箱面才有
a = ax[1]
for x0, Dn, tag in [(-2.7, 0.0, r'$D_n=0$'), (2.3, 1.0, r'$D_n>0$')]:
    A = np.array([x0, 0]); dot(a, A, R, 12)
    face = np.array([np.cos(np.radians(20)), np.sin(np.radians(20))])
    a.plot([A[0] - 0.2 * face[0], A[0] + 2.3 * face[0]], [A[1] - 0.2 * face[1], A[1] + 2.3 * face[1]], color=K, lw=3.5)
    nrm = rot(face, np.pi / 2); Gc = A + 1.5 * face + Dn * nrm
    dot(a, Gc, B, 12)
    arrow(a, Gc, Gc + 1.2 * face, R, 2.5); a.text(*(Gc + 1.25 * face + np.array([0.05, 0.12])), '$ma_c$', color=R, fontsize=FS)
    if Dn: a.plot([A[0] + 1.5 * face[0], Gc[0]], [A[1] + 1.5 * face[1], Gc[1]], color=K, lw=1.6, ls=':'); a.text(Gc[0] - 0.75, Gc[1] - 0.15, '$D_n$', fontsize=FS)
    a.text(x0 + 1.0, -1.0, tag, ha='center', fontsize=FS)
    a.text(x0 + 1.0, -1.7, r'$\tau=0$' if not Dn else r'$\tau\propto ma_cD_n$', ha='center', fontsize=FS, color=R)
a.set_xlim(-3.4, 5.4); a.set_ylim(-2.2, 3.2); clean(a); lab(a, '(b) 沿支撑轴看')
save(fig, 'n4_turn.png')

print('ok')
