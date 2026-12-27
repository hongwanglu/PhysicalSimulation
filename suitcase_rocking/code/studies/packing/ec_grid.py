# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""e_c(κ) 曲线（式 (7)，高速极限），供装法地图插值。→ results/ec_kappa_grid.pkl"""
import sys, pickle, numpy as np
from multiprocessing import Pool
sys.path.insert(0, 'studies/packing')
from ec_kappa import ec
K = np.array([1.0, 3.0, 3.5, 4.0, 4.5, 5.0, 5.5, 6.0, 6.5, 7.0, 8.0, 9.0, 10.0, 12.0])   # 装法地图用 κ=3–12；κ=1 作核对
if __name__ == '__main__':
    with Pool(4) as p:
        E = p.map(ec, K)
    pickle.dump(dict(kappa=K, ec=np.array(E)), open('results/ec_kappa_grid.pkl', 'wb'))
    for k, e in zip(K, E):
        print(f'κ={k:5.2f} e_c={e:.4f}')
