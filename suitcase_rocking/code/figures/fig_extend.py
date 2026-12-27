# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""论文第六、七节的图（样式见 style.py）：
  out/pack3.png   三种装法示意（沿箱轴看的截面）：均匀装满、重物分两边、重物堆一边；标出背面/正面
  out/hump.png    翻倒的坎：重心升高随歪的角度（均匀装满 vs 重物堆一边），峰的位置=倾覆角，峰高=Δz
  out/offload.png 铝框重心偏 5 mm：每个速度、松手角的结局（只画分界线和区域名）
  out/turn.png    登机箱 9 km/h 转弯：往弯外倒的临界角随转弯急缓
  out/early.png   (a) 拖着走提前倒的装法占比随 Δz；(b) 3 kg 扁重物放在不同位置的 Δz 与倾覆角
用法: uv run python figures/fig_extend.py [名字…]"""
import os, sys, json, pickle, warnings
import numpy as np
warnings.filterwarnings('ignore')
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, 'studies/packing_guide')
from style import plt, box, save, sublabel
from matplotlib.patches import Rectangle, Circle, FancyArrowPatch
from geom import static, _frame

WANT = set(sys.argv[1:]) or {'pack3', 'hump', 'offload', 'turn', 'early'}

# ---------------- 三种装法示意 ----------------
if 'pack3' in WANT:
    fig, A = plt.subplots(1, 3, figsize=(15, 5.4), gridspec_kw=dict(wspace=0.12))
    W, T = 36, 23
    for k, (ax, title) in enumerate(zip(A, ['均匀装满', '重物分两边', '重物堆一边'])):
        ax.add_patch(Rectangle((-W / 2, 0), W, T, fc='none', ec='k', lw=2.2))
        if k == 0:
            ax.add_patch(Rectangle((-W / 2 + 0.6, 0.6), W - 1.2, T - 1.2, fc='none', ec='0.5', lw=1, hatch='///'))
        elif k == 1:
            for s in (-1, 1):
                ax.add_patch(Rectangle((s * 14 - 3.5, 22.4 - 7), 7, 7, fc='k', ec='k'))
            ax.text(0, 24.2, '左右各一块，靠正面', ha='center', va='bottom', fontsize=15)
        else:
            ax.add_patch(Rectangle((-W / 2 + 0.6, 0.6), 14, T - 1.2, fc='k', ec='k'))
            ax.text(-W / 2 + 7.6, 25.0, '重的一边', ha='center', va='bottom', fontsize=15)
        for s in (-1, 1):
            ax.add_patch(Circle((s * 16, -2.2), 2.0, fc='w', ec='k', lw=2))
        ax.text(0, -5.5, '背面（拉杆、轮子这面，拖着走时朝下）' if k == 0 else '背面', ha='center', va='top', fontsize=14)
        ax.text(W / 2 + 1, T, '正面', ha='left', va='center', fontsize=14) if k == 2 else None
        ax.set_xlim(-24, 24); ax.set_ylim(-14, 30); ax.set_aspect('equal'); ax.axis('off')
        ax.text(0, -12.5, f'({"abc"[k]}) {title}', ha='center', va='top', fontsize=17)
    A[0].text(W / 2 + 1, T, '正面', ha='left', va='center', fontsize=14)
    A[1].text(W / 2 + 1, T, '正面', ha='left', va='center', fontsize=14)
    save(fig, 'pack3.png')

# ---------------- 翻倒的坎 ----------------
def hump(H, D, e, s, L=100.0, alpha=np.radians(45), half=16.0, n=500):
    ax_, ny, nn = _frame(alpha)
    u = np.array([L * np.sin(alpha), s * half, -L * np.cos(alpha)]); u /= np.linalg.norm(u)
    r0 = H * ax_ + D * nn + e * ny
    rot = lambda v, b: v * np.cos(b) + np.cross(u, v) * np.sin(b) * (-s) + u * (u @ v) * (1 - np.cos(b))
    bs = np.linspace(0, np.radians(75), n)
    eta = np.array([np.degrees(np.arcsin(abs(rot(ny, b)[2]))) for b in bs])
    z = np.array([rot(r0, b)[2] - r0[2] for b in bs])
    return eta, z

if 'hump' in WANT:
    fig, ax = plt.subplots(figsize=(11, 5.6))
    for (H, D, e), col, lab in (((72.5, 11.5, 0), 'k', '均匀装满'), ((72.99, 11.87, -3.98), 'r', '重物堆在左边')):
        for s, sg in ((-1, -1), (1, 1)):     # s=-1：左轮着地、往左歪
            et, z = hump(H, D, e, s); m = et < 60
            ax.plot(sg * et[m], z[m], color=col, lw=2.4, label=lab if s == 1 else None)
            i = z.argmax(); x0 = sg * static(H, D, e, s)[0]
            ax.plot(x0, z[i], 'o', color=col, ms=8)
            ax.annotate('', (x0, z[i]), (x0, 0), arrowprops=dict(arrowstyle='<->', color=col, lw=1.5))
            dx = -1.0 if col == 'k' else 1.0
            ax.text(x0 + dx, z[i] * (0.7 if (col == 'k' and sg < 0) else 0.5), f'$\\Delta z$={z[i]:.1f} cm', color=col, fontsize=14, va='center', ha='left' if dx > 0 else 'right', bbox=dict(fc='w', ec='none', pad=0.5))
            ax.text(x0, z[i] + 0.35, f'{abs(x0):.0f}°', color=col, fontsize=15, ha='center', va='bottom')
    ax.axhline(0, color='k', lw=0.8); ax.axvline(0, color='k', lw=0.8, ls=':')
    ax.set_xlim(-60, 60); ax.set_ylim(-0.5, 9.3); box(ax)
    ax.set_xticks(range(-60, 61, 20)); ax.set_xticklabels([f'{abs(v)}' for v in range(-60, 61, 20)])
    ax.set_xlabel('歪的角度（°）　←往左歪　　往右歪→'); ax.set_ylabel('重心升高（cm）')
    ax.legend(loc='upper center', ncol=2)
    save(fig, 'hump.png')

# ---------------- 铝框偏载结局 ----------------
if 'offload' in WANT:
    n = pickle.load(open('results/offload_basin_dm0.05.pkl', 'rb'))
    FR, TH, code = n['FR'], np.degrees(n['TH']), n['code']
    fig, ax = plt.subplots(figsize=(10, 6.2))
    X, Y = np.meshgrid(FR, TH, indexing='ij')
    from matplotlib.colors import ListedColormap
    dF, dT = FR[1] - FR[0], TH[1] - TH[0]
    ax.pcolormesh(np.r_[FR - dF / 2, FR[-1] + dF / 2], np.r_[TH - dT / 2, TH[-1] + dT / 2], code.T,
                  cmap=ListedColormap(['#d5efd0', '#d6e2fa', '#f9d6d6']), vmin=-0.5, vmax=2.5, shading='flat')
    ax.text(1.55, 0, '摇几下\n就停', ha='center', va='center', fontsize=17, color='g')
    ax.text(5.6, -12, '一直稳定地摇', ha='center', va='center', fontsize=19, color='b')
    ax.text(2.1, 27, '往重的那边倒', ha='center', va='center', fontsize=19, color='r')
    ax.text(2.1, -27, '往重的那边倒', ha='center', va='center', fontsize=19, color='r')
    ax.text(5.6, 30, '往重的那边倒', ha='center', va='center', fontsize=19, color='r')
    ax.set_xlim(FR[0] - dF / 2, FR[-1] + dF / 2); ax.set_ylim(TH[0] - dT / 2, TH[-1] + dT / 2); box(ax)
    ax.set_xlabel('拖行速度 Fr（铝框 Fr = 1 约 2 km/h）')
    ax.set_ylabel('松手时歪的角度（°）\n下：抬起轻的一边　上：抬起重的一边')
    save(fig, 'offload.png')

# ---------------- 转弯 ----------------
if 'turn' in WANT:
    T = pickle.load(open('results/turn_tip_threshold.pkl', 'rb'))
    fig, ax = plt.subplots(figsize=(9.5, 5.8))
    for base, lab, mk in (('均匀装满', '均匀装满', 'o'), ('70%贴正面+两侧', '重物分两边', 's')):
        for kind, col, ls in (('转弯', 'b', '-'), ('等效偏载', 'r', '--')):
            xs, ys = [], []
            for (bn, kd, ag, eeq), Fr, sgn, (thr, side, ts) in T:
                if bn == base and Fr == 2.0 and sgn < 0 and (kd == kind or ag == 0):
                    xs.append(ag); ys.append(np.degrees(thr))
            o = np.argsort(xs)
            ax.plot(np.array(xs)[o], np.array(ys)[o], mk + ls, color=col, ms=8, mfc=col if kind == '转弯' else 'none', mew=1.8,
                    label=f'{lab}：{"真实转弯" if kind == "转弯" else "换成重心往外偏"}')
    ax.set_xlabel('转弯的急缓 $a_c/g$（0.1：9 km/h 转半径 6.4 m 的弯）'); ax.set_ylabel('往弯外倒的临界角（°）')
    ax.set_xticks([0, 0.05, 0.1, 0.15, 0.2]); ax.legend(loc='lower left', fontsize=13); box(ax)
    save(fig, 'turn.png')

# ---------------- 提前倒的装法占比 + 扁重物 ----------------
if 'early' in WANT:
    from massmodel import moments
    d = pickle.load(open('results/guide_dyn_table.pkl', 'rb')); F = d['factor']; AX = d['axes']
    bar_of = lambda H, D, e: min(static(H, D, e, 1)[1], static(H, D, e, -1)[1])
    fig = plt.figure(figsize=(15, 6.2))
    gs = fig.add_gridspec(1, 2, width_ratios=[1, 1.15], wspace=0.5)
    ax = fig.add_subplot(gs[0])
    dz = np.array([[bar_of(AX['H'][iH], AX['D'][iD], AX['e'][ie]) for iH in range(3)] for iD in range(7) for ie in range(6)])
    edges = np.arange(0, 7.01, 1.0); mid = (edges[:-1] + edges[1:]) / 2
    for fr, col in ((1.0, 'k'), (2.0, 'b'), (3.0, 'r')):
        kk = AX['Fr'].index(fr); fr_ = []
        f = np.array([[F[iD, ie, isy, iH, kk] for iH in range(3)] for iD in range(7) for ie in range(6) for isy in range(4)])
        z = np.repeat(dz, 4, axis=0)
        for a, b in zip(edges[:-1], edges[1:]):
            m = (z >= a) & (z < b); fr_.append(100 * np.mean(f[m] < 0.98) if m.any() else np.nan)
        ax.plot(mid, fr_, 'o-', color=col, ms=7, label=f'{fr * 4.5:g} km/h')
    ax.axvline(bar_of(72.5, 11.5, 0), color='k', lw=1.2, ls=':'); ax.text(4.9, 50, '均匀装满', fontsize=14)
    ax.set_xlim(0, 7); ax.set_ylim(-3, 100); box(ax)
    ax.set_xlabel(r'翻倒的坎 $\Delta z$（cm）'); ax.set_ylabel('拖着走比静止更早倒的装法（%）')
    ax.legend(loc='upper right'); sublabel(ax, '(a)', y=-0.16)
    a2 = fig.add_subplot(gs[1])
    clothes = (7.0, (72.5, 0, 11.5), (55, 36, 23))
    spots = [('放中间', (72.5, 0, 11.5)), ('贴背面', (72.5, 0, 4)), ('贴正面', (72.5, 0, 19)),
             ('靠轮子', (88, 0, 11.5)), ('靠拉杆', (57, 0, 11.5)), ('放一边', (72.5, 12, 11.5)),
             ('贴背面、靠轮子', (88, 0, 4)), ('贴正面、靠拉杆、一边', (57, 12, 19))]
    names, bars, etas = [], [], []
    for nm, c in spots:
        M, G, S = moments([clothes, (3.0, c, (15, 25, 8) if c[2] in (4, 19) else (25, 8, 15))])
        H, e, D = G
        names.append(nm); bars.append(bar_of(H, D, e)); etas.append(min(static(H, D, e, 1)[0], static(H, D, e, -1)[0]))
    y = np.arange(len(names))[::-1]; base = bars[0]
    cols = ['k' if i == 0 else ('b' if b > base else 'r') for i, b in enumerate(bars)]
    a2.barh(y, bars, color='none', edgecolor=cols, linewidth=2.2, height=0.62)
    for yi, b, et, c in zip(y, bars, etas, cols):
        a2.text(b + 0.1, yi, f'{et:.0f}°', va='center', color=c, fontsize=15)
    a2.set_yticks(y); a2.set_yticklabels(names); a2.axvline(base, color='k', lw=1.2, ls=':')
    a2.set_xlabel(r'翻倒的坎 $\Delta z$（cm）；条末数字为倾覆角'); a2.set_xlim(0, 7.6)
    box(a2); a2.tick_params(axis='y', labelfontfamily='SimSun'); sublabel(a2, '(b)', y=-0.16)
    save(fig, 'early.png')
