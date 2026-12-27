# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""画分岔图：摆幅 η0 与频率 f* 随 Fr 的变化（实线稳定、虚线不稳定），对应原文图 12、13 的计算曲线。
用法: uv run python scripts/plot_bif.py tag1,tag2,... out.png   （读 results/bif_<tag>.pkl）"""
import sys, pickle
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

tags, out = sys.argv[1].split(','), sys.argv[2]
fig, ax = plt.subplots(1, 2, figsize=(10, 4))
for tag in tags:
    pts = pickle.load(open(f'results/bif_{tag}.pkl', 'rb'))['pts']
    Fr = np.array([q['par'] for q in pts]); A = np.array([q['amp'] for q in pts]); T = np.array([q['T'] for q in pts])
    st = np.array([max(abs(q['mults'])) < 1 for q in pts])
    for k in range(len(Fr) - 1):
        ls, col = ('-', 'C0') if st[k] else ('--', 'C1')
        ax[0].plot(Fr[k:k + 2], A[k:k + 2], ls, color=col)
        ax[1].plot(Fr[k:k + 2], 1 / (2 * T[k:k + 2]), ls, color=col)
ax[0].set_xscale('log'); ax[0].set_yscale('log'); ax[0].set_xlabel('Fr'); ax[0].set_ylabel(r'$\eta_0$ (rad)')
ax[1].set_xlabel('Fr'); ax[1].set_ylabel(r'$f^* = f\sqrt{l/2g}$'); ax[1].set_xlim(0, 15); ax[1].set_ylim(0, 0.2)
ax[0].set_title('solid: stable, dashed: unstable')
plt.tight_layout(); plt.savefig(out, dpi=130); print('saved', out)
