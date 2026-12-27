# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装箱：完整模型（μ=0.8）里各装法从"抬起一侧"出发的结局，找持续摇摆。
用法: uv run python studies/packing/scan_rock.py"""
import sys, pickle, numpy as np
sys.path.insert(0, 'studies'); sys.path.insert(0, 'studies/packing')
from common import run_map
from pack import pack, REAL

PACKS = [('均匀装满', REAL), ('50%贴正面', pack(0.5, n=20)), ('70%贴正面+两侧', pack(0.7, n=21, y=15)),
         ('100%贴正面两侧', pack(1.0, n=22, y=16))]
FR = [1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 6.0]
TH = np.geomspace(0.005, 0.5, 30)
if __name__ == '__main__':
    out = {}
    for name, kw in PACKS:
        r = run_map(kw, FR, TH)
        out[name] = r
        pickle.dump(out, open('results/pack_scan.pkl', 'wb'))
        print('==', name, flush=True)
        for i, fr in enumerate(FR):
            c = r['code'][i]
            s = ''.join('.~X?'[k] for k in c)
            rock = [r['amp'][i, j] for j in range(len(TH)) if c[j] == 1]
            print(f'  Fr={fr:3.1f} {s}  摇摆幅值 {np.round(sorted(set(np.round(rock, 3))), 3) if rock else "-"}', flush=True)
    print('图例: . 衰减  ~ 持续摇摆  X 翻倒  ? 未定；θi 从 0.005 到 0.5（对数）')
