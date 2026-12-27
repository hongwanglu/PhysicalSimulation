# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""论文作图统一样式（宋体+Times、纯色、四边框，字号放大）。
用法：from style import plt, box, C, save
- 纯色：b 蓝、r 红、g 绿、k 黑、m 品红；四边框，刻度朝内；不填充、不加阴影；图例只写必要项。
- 中文宋体，数字与公式 Times New Roman。
- 宽 9 英寸左右，网页里约按原大显示；字号 16，图例 14，线宽 2。
- 图里只放短标签（符号、"回正""翻倒"这类两三个字），说明放图注。"""
import os
import matplotlib; matplotlib.use('Agg')
import matplotlib.pyplot as plt

plt.rcParams.update({
    "font.family": ["SimSun", "Times New Roman"],
    "mathtext.fontset": "custom", "mathtext.rm": "Times New Roman",
    "mathtext.it": "Times New Roman:italic", "mathtext.bf": "Times New Roman:bold",
    "mathtext.fallback": "stix", "font.size": 16, "legend.fontsize": 14,
    "axes.labelsize": 17, "xtick.labelsize": 15, "ytick.labelsize": 15,
    "axes.linewidth": 1.0, "axes.unicode_minus": False, "lines.linewidth": 2.0,
    "legend.frameon": False, "legend.handlelength": 2.2,
    "savefig.dpi": 200, "savefig.bbox": "tight", "savefig.pad_inches": 0.05,
})
C = dict(b='b', r='r', g='g', k='k', m='m', c='c')
D = os.path.dirname(os.path.abspath(__file__))


def box(ax):
    ax.tick_params(labelfontfamily="Times New Roman", direction="in", top=True, right=True, length=5)
    ax.tick_params(which='minor', direction="in", top=True, right=True, length=3)


def sublabel(ax, s, y=-0.22):
    """子图编号放在子图下方"""
    ax.text(0.5, y, s, transform=ax.transAxes, ha='center', va='top', fontsize=17)


def save(fig, name):
    os.makedirs(os.path.join(D, 'out'), exist_ok=True); fig.savefig(os.path.join(D, 'out', name)); plt.close(fig); print('saved', name)
