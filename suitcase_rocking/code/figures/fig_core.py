# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""第四、五节的核心图（新样式，见 style.py）：
  ts.png     图：四次松手的侧倾角时间历程（标出 η_t、η_s、η_M）
  read12.png 图：摆幅–速度图怎么读（N_h=1.21，ρ=1；标出图 ts 的四次松手）
  exp13.png  图：ρ=0.83 的摆幅–速度（双对数）与频率，叠原文实验点（从原文图 13 读出）
  lag.png    图：两次换轮之间偏航追目标角（标出滞后）与侧倾获得能量的功率
  ec.png     图：判据 e_θ > e_c(κ)
  flow.png   图：从一次颠簸到结局
用法: uv run python figures/fig_core.py [名字…]"""
import os, sys, pickle, numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style import plt, box, save, sublabel, D
from matplotlib.patches import FancyBboxPatch
WANT = set(sys.argv[1:]) or {'ts', 'read12', 'exp13', 'lag', 'ec', 'flow', 'cmp12'}
Nh121, F1, F2 = 629 / 520, 20 / np.sqrt(13), 10 * np.sqrt(17 / 13)
ETA_T1, ETA_S2 = 0.150, 0.229          # Fr=5.55 的 η_t；Fr=11.44 的 η_s（results/bif_rho1_Nh121_*）


def load(*t):
    return sum((pickle.load(open(f'results/bif_{x}.pkl', 'rb'))['pts'] for x in t), [])


def _digit(fn, mask, X, Y, cols, rowok=lambda c, r: True):
    from PIL import Image
    im = np.array(Image.open(os.path.join(D, 'orig', fn)).convert('RGB')).astype(int); R, G, B = im[..., 0], im[..., 1], im[..., 2]
    m = mask(R, G, B); out = []
    for c in cols:
        rows = [r for r in np.where(m[:, c])[0] if rowok(c, r)]
        if not rows: continue
        cl = [[rows[0]]]
        for r in rows[1:]:
            (cl[-1].append(r) if r - cl[-1][-1] <= 3 else cl.append([r]))
        out += [(X(c), Y(np.mean(k))) for k in cl]
    return out



def branches(pts):
    F = np.array([p['par'] for p in pts]); A = np.array([p['amp'] for p in pts]); T = np.array([p['T'] for p in pts])
    st = np.array([max(abs(p['mults'])) < 1 for p in pts]); out = []; k0 = 0
    for k in range(1, len(F) + 1):
        if k == len(F) or st[k] != st[k0]:
            s = slice(k0, min(k + 1, len(F))); out.append((F[s], A[s], T[s], st[k0])); k0 = k
    return out


# ---------------- 时间历程 ----------------
if 'ts' in WANT or 'read12' in WANT:
    from suitcase.sim import Suitcase, rest_state, simulate, _eta_of
    cases = [('a', F1, 0.16, 120), ('b', F1, 0.195, 115), ('c', F2, 0.11, 265), ('d', F2, 0.80, 300)]
    runs = {}
    for lab, Fr, th, tmax in cases:
        sc = Suitcase(rho=1.0, Nh=Nh121, Fr=Fr); y0, s0 = rest_state(sc, th)
        r = simulate(sc, y0, s0, t_max=tmax, record=True)
        t = np.concatenate([tr[0] for tr in r.traj]); e = np.concatenate([[_eta_of(tr[1][:, k]) for k in range(tr[1].shape[1])] for tr in r.traj])
        runs[lab] = (Fr, th, tmax, t, e, r, sc.eta_M)
if 'ts' in WANT:
    fig, axs = plt.subplots(2, 2, figsize=(11, 7.4), gridspec_kw=dict(hspace=0.55, wspace=0.22))
    for ax, lab in zip(axs.flat, 'abcd'):
        Fr, th, tmax, t, e, r, eM = runs[lab]
        ax.plot(t, e, 'k', lw=0.9)
        if lab in 'ab':
            for s in (1, -1): ax.axhline(s * ETA_T1, color='r', ls='--', lw=2)
            ax.text(tmax * 1.01, ETA_T1, r'$\eta_t$', color='r', va='center', fontsize=18)
        else:
            for s in (1, -1): ax.axhline(s * ETA_S2, color='b', ls='--', lw=2)
            ax.text(tmax * 1.01, ETA_S2, r'$\eta_s$', color='b', va='center', fontsize=18)
        if lab == 'b':
            ax.axhline(eM, color='m', lw=2); ax.text(tmax * 1.01, eM, r'$\eta_M$', color='m', va='center', fontsize=18)
            ax.set_ylim(-1.15, 1.15)
        ax.set_xlim(0, tmax); box(ax)
        ax.set_xlabel(r'$t\,/\sqrt{l/2g}$'); ax.set_ylabel(r'$\eta\ (\mathrm{rad})$')
        sublabel(ax, f'({lab}) Fr = {Fr:.2f}，' + r'$\eta_i$' + f' = {th}', y=-0.3)
    axs[0, 0].set_ylim(-0.22, 0.22); axs[1, 0].set_ylim(-0.27, 0.27); axs[1, 1].set_ylim(-0.9, 0.9)
    save(fig, 'ts.png')

# ---------------- 摆幅–速度图怎么读 ----------------
if 'read12' in WANT:
    fig, ax = plt.subplots(figsize=(10, 6.6))
    # 两个文件都从 Fr=11.44 的稳定摇摆出发：d1 先沿稳定支到 Fr≈28.8 折回成下方不稳定支（η_t）；d-1 到 Fr≈10.23 折回成上方不稳定支
    for f in ('rho1_Nh121_d1', 'rho1_Nh121_d-1'):
        for F, A, T, st in branches(load(f)):
            if st: c, ls = 'b', '-'
            elif f.endswith('d1'): c, ls = 'r', '--'
            else: c, ls = 'r', ':'
            ax.plot(F, A, color=c, ls=ls, lw=2.6)
    ax.axhline(1.0556, color='m', lw=2); ax.text(25.3, 1.0556, r'$\eta_M$', color='m', va='center', fontsize=18)
    ax.plot([], [], 'r--', lw=2.6, label=r'$\eta_t$ 起摇临界角'); ax.plot([], [], 'b-', lw=2.6, label=r'$\eta_s$ 稳定摆幅')
    ax.plot([], [], 'r:', lw=2.6, label='越过即翻倒')
    # 图 ts 的四次松手（松手后第一个摆幅）与它们的去向
    go = {'a': ('g', 0.01), 'b': ('r', 1.0556), 'c': ('b', ETA_S2), 'd': ('b', ETA_S2)}
    dx = {'a': -0.9, 'b': 0.45, 'c': 0.45, 'd': 0.45}
    for lab in 'abcd':
        Fr, th, tmax, t, e, r, eM = runs[lab]; a1 = r.amps[1]; c, yend = go[lab]
        x = Fr + (-0.25 if lab == 'a' else 0.25 if lab == 'b' else 0)
        ax.plot(x, a1, 'o', color=c, ms=10)
        ax.annotate('', (x, yend + (0.012 if yend > a1 else -0.0)), (x, a1), arrowprops=dict(arrowstyle='-|>', color=c, lw=2, mutation_scale=18, shrinkA=6, shrinkB=0))
        ax.text(x + dx[lab], a1 + (0.03 if lab == 'b' else 0), f'({lab})', fontsize=17, color=c, va='center', ha='right' if lab == 'a' else 'left')
    ax.text(1.2, 0.05, '回正', fontsize=18, color='g'); ax.text(6.2, 0.45, '翻倒', fontsize=18, color='r')
    ax.text(12.3, 0.36, r'停在 $\eta_s$', fontsize=18, color='b'); ax.text(15.5, 0.98, '翻倒', fontsize=18, color='r')
    ax.set_xlim(0, 25); ax.set_ylim(0, 1.12); box(ax)
    ax.set_xlabel('Fr'); ax.set_ylabel(r'摆幅 $\eta_0\ (\mathrm{rad})$')
    ax.legend(loc='upper right', bbox_to_anchor=(1.0, 0.70))
    save(fig, 'read12.png')

# ---------------- ρ=0.83：摆幅、频率与实验 ----------------
if 'exp13' in WANT:
    from PIL import Image
    from scipy import ndimage

    def dots(fn, mask, A1=150):
        im = np.array(Image.open(os.path.join(D, 'orig', fn)).convert('RGB')).astype(int); R, G, B = im[..., 0], im[..., 1], im[..., 2]
        lab, n = ndimage.label(mask(R, G, B)); out = []
        for i in range(1, n + 1):
            ys, xs = np.where(lab == i)
            if len(ys) < 30: continue
            k = max(1, int(round(len(ys) / A1)))
            if k == 1: out.append((xs.mean(), ys.mean())); continue
            P = np.c_[xs, ys].astype(float); cen = P[np.linspace(0, len(P) - 1, k).astype(int)]
            for _ in range(30):
                lab2 = np.argmin(((P[:, None] - cen[None]) ** 2).sum(-1), 1); cen = np.array([P[lab2 == j].mean(0) for j in range(k)])
            out += [tuple(c) for c in cen]
        return out
    blue = lambda R, G, B: (B > 150) & (R < 190) & (R > 80) & (G < 190) & (B - R > 40)
    org = lambda R, G, B: (R > 230) & (G > 150) & (G < 215) & (B > 90) & (B < 190)
    pxdec = (404 - 43) / np.log10(1.0556 / 1e-4)
    X = lambda c: 10 ** ((c - 137) / (716 - 137) * np.log10(50)); Y = lambda r: 1.0556 * 10 ** (-(r - 43) / pxdec)
    inset = lambda c, r: 191 <= c <= 365 and 176 <= r <= 356
    eb = [(X(c), Y(r)) for c, r in dots('fig13a.png', blue) if not inset(c, r)]
    eo = [(X(c), Y(r)) for c, r in dots('fig13a.png', org) if not inset(c, r)]
    ef = [((c - 158.5) / 38.64, (399 - r) / 1887.5) for c, r in dots('fig13b.png', blue) if r > 150]
    pts = load('rho083_d1', 'rho083_d-1')
    colsA = [int(round(137 + np.log10(F) / np.log10(50) * (716 - 137))) for F in np.exp(np.linspace(np.log(1.4), np.log(48), 22))]
    okA = lambda c, r: 46 < r < 400 and not (191 <= c <= 365 and 176 <= r <= 356)
    mA = sum((_digit('fig13a.png', mk, X, Y, colsA, okA) for mk in (lambda R, G, B: (B > 120) & (R < 90) & (G < 100), lambda R, G, B: (R > 200) & (G > 90) & (G < 170) & (B < 90))), [])
    colsB = [int(round(158.5 + F * 38.64)) for F in np.arange(1.5, 14.6, 0.75)]
    mB = _digit('fig13b.png', lambda R, G, B: (R < 70) & (G < 70) & (B < 70), lambda c: (c - 158.5) / 38.64, lambda r: (399 - r) / 1887.5, colsB,
                lambda c, r: 45 < r < 385 and not (c < 560 and r < 225))
    fig, (a, b) = plt.subplots(1, 2, figsize=(13, 5.6), gridspec_kw=dict(wspace=0.28))
    for F, A, T, st in branches(pts):
        a.plot(F, A, color='b' if st else 'r', ls='-' if st else '--', lw=2.4)
    a.plot(*zip(*eb), 'o', mfc='none', mec='b', ms=9, mew=1.8); a.plot(*zip(*eo), 's', mfc='none', mec='r', ms=8, mew=1.8)
    a.axhline(1.0556, color='m', lw=2); a.text(52, 1.0556, r'$\eta_M$', color='m', va='center', fontsize=18)
    Fg = np.array([10, 50]); a.plot(Fg, 3.2 * Fg ** -2.0 * 2.2, 'k-', lw=1.2); a.text(18, 0.03, r'$\propto\mathrm{Fr}^{-2}$', fontsize=17)
    a.set_xscale('log'); a.set_yscale('log'); a.set_xlim(1, 50); a.set_ylim(1e-4, 2)
    a.set_xticks([1, 2, 5, 10, 20, 50]); a.set_xticklabels(['1', '2', '5', '10', '20', '50'])
    a.set_xlabel('Fr'); a.set_ylabel(r'摆幅 $\eta_0\ (\mathrm{rad})$'); box(a)
    a.plot([], [], 'b-', label=r'$\eta_s$'); a.plot([], [], 'r--', label=r'$\eta_t$')
    a.plot([], [], 'o', mfc='none', mec='b', ms=9, mew=1.8, label=r'实验 $\eta_s$'); a.plot([], [], 's', mfc='none', mec='r', ms=8, mew=1.8, label=r'实验 $\eta_t$')
    a.plot(*zip(*mA), 'x', color='k', ms=6, mew=1.4, label='原文计算（读点）')
    a.legend(loc='lower left', fontsize=13); sublabel(a, '(a)')
    st = sorted([p for p in pts if max(abs(p['mults'])) < 1 and p['par'] <= 15], key=lambda p: p['par'])
    b.plot([p['par'] for p in st], [1 / (2 * p['T']) for p in st], 'b-', lw=2.4, label='计算')
    b.plot(*zip(*ef), 'o', mfc='none', mec='b', ms=9, mew=1.8, label='实验')
    b.set_xlim(0, 15); b.set_ylim(0, 0.2); b.set_xticks([0, 5, 10, 15]); b.set_yticks([0, 0.05, 0.1, 0.15, 0.2]); b.set_xlabel('Fr'); b.set_ylabel(r'频率 $f\sqrt{l/2g}$'); box(b)
    b.plot(*zip(*mB), 'x', color='k', ms=6, mew=1.4, label='原文计算（读点）')
    b.legend(loc='upper left'); sublabel(b, '(b)')
    save(fig, 'exp13.png')

# ---------------- 偏航滞后 ----------------
if 'lag' in WANT:
    sys.path.insert(0, 'studies/linear'); sys.path.insert(0, 'studies/linear')
    from reduced_real import fixed_points
    from suitcase.sim import Suitcase
    from scipy.integrate import solve_ivp
    sc = Suitcase(rho=0.83, Fr=15.0, sy=851 / 260)
    c, fps = fixed_points(sc)
    z = [z for z, m, a in fps if m < 1][0]
    rhs = lambda t, x: [c['b1'] * x[2] + c['b2'] * x[0], x[2], c['a0'] + c['kph'] * x[0] + c['kth'] * x[1] + c['kdth'] * x[2]]
    ev = lambda t, x: x[1] if t > 1e-9 else 1.0; ev.terminal = True; ev.direction = -1
    sol = solve_ivp(rhs, (0, 100), [-z[0], 0, -z[1]], events=ev, rtol=1e-11, atol=1e-13, dense_output=True)
    T = sol.t_events[0][0]; t = np.linspace(0, T, 600); X = sol.sol(t); tt = t / T
    ph, thd = X[0], X[2]; phs = -c['kdth'] / c['kph'] * thd
    s = 1 / np.max(np.abs(phs)); ph, phs = ph * s, phs * s
    P = c['kph'] * (ph / s - phs / s) * thd; P = P / np.max(np.abs(P))
    fig, (b1, b2) = plt.subplots(2, 1, figsize=(10, 7.2), sharex=True, gridspec_kw=dict(hspace=0.08, height_ratios=[1.25, 1]))
    b1.plot(tt, phs, 'k--', lw=2.4, label=r'该有的朝向 $\varphi^*$')
    b1.plot(tt, ph, 'b-', lw=2.6, label=r'实际朝向 $\varphi$')
    i = np.argmin(abs(tt - 0.8))
    b1.annotate('', (tt[i], ph[i]), (tt[i], phs[i]), arrowprops=dict(arrowstyle='<->', color='r', lw=2, shrinkA=0, shrinkB=0))
    b1.text(tt[i] - 0.02, phs[i] + 0.06, r'落后 $\varphi^*-\varphi$', color='r', fontsize=17, va='bottom', ha='right')
    b1.axhline(0, color='k', lw=0.8); b1.set_ylabel('俯视朝向（偏航角）'); b1.legend(loc='upper left'); box(b1); b1.set_yticks([])
    pos, neg = np.where(P >= 0, P, np.nan), np.where(P < 0, P, np.nan)
    b2.plot(tt, pos, 'g-', lw=2.8); b2.plot(tt, neg, 'r-', lw=2.8); b2.axhline(0, color='k', lw=0.8)
    j = np.where(np.diff(np.sign(thd)))[0][0]; tz = tt[j]
    for b in (b1, b2): b.axvline(tz, color='k', ls=':', lw=1.5)
    b2.text(tz - 0.02, 0.75, '上摆', ha='right', fontsize=17); b2.text(tz + 0.02, 0.75, '下摆', fontsize=17)
    b2.text(0.20, 0.10, '失去', color='r', fontsize=18); b2.text(0.82, 0.30, '获得', color='g', fontsize=17)
    b2.set_ylabel(r'$dE/dt$'); b2.set_xlabel('时间 / 半周期'); b2.set_yticks([0]); box(b2); b2.set_xlim(0, 1)
    gain = np.trapezoid(np.clip(P, 0, None), tt); loss = -np.trapezoid(np.clip(P, None, 0), tt)
    print('lag: 获得/失去 =', round(gain / loss, 2), ' θ̇=0 at', round(tz, 3))
    save(fig, 'lag.png')

# ---------------- 判据 ----------------
if 'ec' in WANT:
    g = pickle.load(open('results/ec_kappa_grid.pkl', 'rb'))
    extra = {0.85: 0.9858, 1.15: 0.9217, 1.28: 0.897, 1.32: 0.8880, 1.64: 0.831, 2.0: 0.7686, 2.5: 0.6943}
    k = np.r_[g['kappa'], list(extra)]; e = np.r_[g['ec'], list(extra.values())]
    o = np.argsort(k); k, e = k[o], e[o]; m = k <= 8; k, e = k[m], e[m]
    fig, a = plt.subplots(figsize=(9.5, 6.2))
    a.plot(k, e, 'k-', lw=2.6, label=r'$e_c(\kappa)$')
    for x, y, c, mk, lab in ((1.0, 0.975, 'b', 'o', '原文铝框'), (5.35, 0.323, 'g', 's', '登机箱：均匀装满'), (4.61, 0.58, 'r', 'D', '登机箱：重物分两边')):
        a.plot(x, y, mk, color=c, ms=13, label=lab)
    a.text(2.75, 0.70, '送进的补得上落地丢的：\n颠过 $\\eta_t$ 就越摇越大', fontsize=18, linespacing=1.4)
    a.text(1.1, 0.19, '补不上：小颠簸摇几下就停', fontsize=18)
    a.set_xlim(0.8, 8); a.set_ylim(0.15, 1.02); box(a)
    a.set_xlabel(r'$\kappa$：拖行往摇摆里送能量的强弱（铝框 = 1）'); a.set_ylabel(r'$e_\theta$：另一只轮落地后，摇摆速度剩下几成')
    a.legend(loc='upper right')
    save(fig, 'ec.png')

# ---------------- 流程图 ----------------
if 'flow' in WANT:
    fig, ax = plt.subplots(figsize=(13, 6.0)); ax.set_xlim(0, 13); ax.set_ylim(-0.6, 5.8); ax.axis('off')

    def bx(x, y, w, h, txt, ec='k', fs=17):
        ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle='round,pad=0.05,rounding_size=0.12', fc='white', ec=ec, lw=2))
        ax.text(x, y, txt, ha='center', va='center', fontsize=fs, linespacing=1.5)

    def ar(x0, y0, x1, y1, lab=None, dx=0):
        ax.annotate('', (x1, y1), (x0, y0), arrowprops=dict(arrowstyle='-|>', lw=2, color='k', mutation_scale=20))
        if lab: ax.text((x0 + x1) / 2 + dx, (y0 + y1) / 2, lab, fontsize=17, ha='center', va='center')
    bx(6.5, 5.25, 6.8, 0.75, '路上一颠，箱子歪起来、左右摇')
    bx(6.5, 4.05, 6.8, 0.85, '拖行送进的能量，补得上落地丢的吗？')
    ar(6.5, 4.86, 6.5, 4.5)
    bx(3.15, 1.6, 5.9, 2.75, '不论颠多大，摇几下就停；\n只有一下歪过倾覆角才倒\n例外：重物偏一边、坎 $\\Delta z$ 很小时，\n摆回来可能往重的那边倒', ec='g')
    bx(10.0, 1.6, 5.7, 2.75, '歪得比 $\\eta_t$ 小：摇几下就停\n比 $\\eta_t$ 大：越摇越大，最后\n稳定在摆幅 $\\eta_s$，或一路摇到倒\n拖得越快，$\\eta_t$、$\\eta_s$ 越小', ec='r')
    ar(5.0, 3.62, 3.9, 3.0, '否', -0.7); ar(8.0, 3.62, 9.1, 3.0, '是', 0.7)
    ax.text(3.15, -0.3, '例：均匀装满的登机箱', ha='center', fontsize=16, color='g')
    ax.text(10.0, -0.3, '例：原文铝框；重物分两边的登机箱', ha='center', fontsize=16, color='r')
    save(fig, 'flow.png')

# ---------------- 与原文逐点对照（从原文图读点）----------------
if 'cmp12' in WANT:
    X = lambda c: (c - 150) / 24.16; Y = lambda r: (423.5 - r) / 354.0
    cols = [int(round(150 + F * 24.16)) for F in np.arange(0.8, 25.01, 0.6)]
    masks = [lambda R, G, B: (B > 180) & (R < 60) & (G < 60), lambda R, G, B: (B > 200) & (R > 110) & (R < 190) & (G > 110) & (G < 190),
             lambda R, G, B: (R > 220) & (G > 100) & (G < 150) & (B < 60), lambda R, G, B: (R > 230) & (G > 160) & (G < 210) & (B > 90) & (B < 170)]
    orig = sum((_digit('fig12a.png', mk, X, Y, cols, lambda c, r: 45 < r < 418) for mk in masks), [])
    fig, ax = plt.subplots(figsize=(10, 6.4))
    for tags, c, lab in ((('rho1_Nh327_d1', 'rho1_Nh327_d-1', 'rho1_Nh327low_d1', 'rho1_Nh327low_d-1'), 'b', r'$N_h=3.27$'),
                         (('rho1_Nh121_d1', 'rho1_Nh121_d-1'), 'r', r'$N_h=1.21$'), (('rho1_Nh114_d1', 'rho1_Nh114_d-1'), 'g', r'$N_h=1.14$')):
        for t in tags:
            for F, A, T, st in branches([p for p in load(t) if p['par'] <= 25.5]):
                ax.plot(F, A, color=c, ls='-' if st else '--', lw=2.2)
        ax.plot([], [], color=c, lw=8, label=lab)
    ax.plot(*zip(*orig), 'x', color='k', ms=6, mew=1.4, label='原文（读点）')
    ax.axhline(1.0556, color='m', lw=2); ax.text(25.3, 1.0556, r'$\eta_M$', color='m', va='center', fontsize=18)
    for x, y, t, c in ((3.3, 0.36, r'$\eta_t$', 'r'), (11.7, 0.36, r'$\eta_s$', 'r'), (21.0, 0.97, '越过就翻', 'r'),
                       (1.0, 0.07, r'$\eta_t$（几乎为 0）', 'b'), (21.0, 0.72, r'$\eta_s$', 'b'), (11.9, 0.46, '绿：只有越过就翻这一条', 'g')):
        ax.text(x, y, t, color=c, fontsize=17)
    ax.set_xlim(0, 25); ax.set_ylim(0, 1.12); box(ax); ax.set_xlabel('Fr'); ax.set_ylabel(r'摆幅 $\eta_0\ (\mathrm{rad})$')
    ax.legend(loc='center right', bbox_to_anchor=(1.0, 0.27))
    save(fig, 'cmp12.png')
