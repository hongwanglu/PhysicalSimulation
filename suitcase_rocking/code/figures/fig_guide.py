# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装箱热力图 guide1.png：3 层 × 3 速度，3 kg 重物放在各处时的翻倒临界角 η_c（jet_r）。
数据 results/heat_slices.json（由 node studies/packing_guide/app/heat_dump.js results/heat_slices.json 导出）。
用法: uv run python figures/fig_guide.py"""
import os, sys, json
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from style import plt, box, save
from matplotlib.patches import Rectangle

Dh = json.load(open('results/heat_slices.json'))
y, h = np.array(Dh['y']), np.array(Dh['h'])
lo, hi = np.floor(Dh['range'][0]), np.ceil(Dh['range'][1])
cmap = plt.get_cmap('jet_r').copy(); cmap.set_bad('#cccccc')
rows = [0, 2, 4]
fig, axs = plt.subplots(3, 3, figsize=(12, 15.5), gridspec_kw=dict(wspace=0.08, hspace=0.16))
for r, s in enumerate(rows):
    for c in range(3):
        Ar = np.array(Dh['slices'][s][c], float); ax = axs[r, c]
        
        im = ax.imshow(np.ma.masked_invalid(Ar), cmap=cmap, vmin=lo, vmax=hi, origin='upper', interpolation='bilinear',
                       extent=[y[0] - .5, y[-1] + .5, h[-1] - .5, h[0] + .5])
        cs = ax.contour(y, h, np.ma.masked_invalid(Ar), levels=np.arange(22, 44, 4), colors='k', linewidths=1.0)
        ax.clabel(cs, fmt='%d°', fontsize=12)
        if c == 0:
            for sg in (1, -1):
                ax.add_patch(Rectangle((11 if sg > 0 else -18, 0), 7, 7, fc='#555555', ec='none', zorder=3))
        i, j = np.unravel_index(np.nanargmax(Ar), Ar.shape); ax.plot(y[j], h[i], 'o', ms=12, mfc='white', mec='k', mew=2)
        i, j = np.unravel_index(np.nanargmin(Ar), Ar.shape); ax.plot(y[j], h[i], 'x', ms=12, mec='k', mew=2.5)
        ax.set_xlim(-18, 18); ax.set_ylim(0, 55); ax.set_aspect('equal'); box(ax)
        if c: ax.set_yticklabels([])
        else: ax.set_ylabel(f'${Dh["speeds"][s]:g}\\ \\mathrm{{km/h}}$\n离箱底 $(\\mathrm{{cm}})$')
        if r < 2: ax.set_xticklabels([])
        else: ax.set_xlabel(r'左右 $(\mathrm{cm})$')
        if r == 0: ax.set_title(f'离背面 ${Dh["layers"][c]:g}\\ \\mathrm{{cm}}$', fontsize=17)
cb = fig.colorbar(im, ax=axs, orientation='horizontal', fraction=0.025, pad=0.05, aspect=40)
cb.set_label(r'$\eta_c\ (^\circ)$', fontsize=18); cb.ax.tick_params(labelsize=15, labelfontfamily='Times New Roman')
save(fig, 'guide1.png')
