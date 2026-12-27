# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装箱程序用的动态修正表（默认登机箱）：动态门槛 / 静态倾覆角（取左右较小的门槛，各自除以同侧静态值后取较小者），
在 (离背板 D_n, 偏移 e, 横向摊开 s_y, 重心高度 H, 速度 Fr) 网格上用完整模型算。上下、前后摊开取均匀值（图 2：影响小）。
输出 results/guide_dyn_table.json（装箱程序 app/dyn_table.json 用）。
用法: uv run python studies/packing_guide/dyn_table.py"""
import sys, json, time, pickle, numpy as np
from multiprocessing import Pool
sys.path.insert(0, 'studies/packing_guide')
from curves import UNI, kw_of, threshold, eta_of
from suitcase.sim import Suitcase

AX = dict(D=[2, 6, 10, 13, 16, 19, 22], e=[0, 1.5, 3, 4.5, 6, 8], sy=[4, 8, 12, 16], H=[60, 72.5, 85], Fr=[1.0, 1.5, 2.0, 2.5, 3.0])


def job(ix):
    c = dict(UNI, D=AX['D'][ix[0]], e=AX['e'][ix[1]], sy=AX['sy'][ix[2]], H=AX['H'][ix[3]])
    sc = Suitcase(**kw_of(c), Fr=AX['Fr'][ix[4]])
    f = []
    for sgn in ((1, -1) if c['e'] else (1,)):
        try:
            thd, ts = threshold(sc, sgn)
            f.append((np.degrees(eta_of(sc, sgn * thd)), np.degrees(eta_of(sc, sgn * ts))))
        except Exception:
            f.append((np.nan, np.nan))
    thr = min(a for a, b in f); sta = min(b for a, b in f)
    return ix, thr / sta, thr, sta


if __name__ == '__main__':
    shape = [len(v) for v in AX.values()]
    T = list(np.ndindex(*shape))
    t0 = time.time()
    F = np.full(shape, np.nan); THR = np.full(shape, np.nan)
    with Pool(4) as pool:
        for k, (ix, f, thr, sta) in enumerate(pool.imap_unordered(job, T, chunksize=4)):
            F[ix] = f; THR[ix] = thr
            if k % 300 == 0:
                print(f'{k}/{len(T)} {time.time()-t0:.0f}s', flush=True)
    print('nan 个数', int(np.isnan(F).sum()), '；比值 <0.98 的格点比例', float(np.nanmean(F < 0.98)), f'；用时 {time.time()-t0:.0f}s')
    for i, fr in enumerate(AX['Fr']):
        print(f'Fr={fr}: 比值最小 {np.nanmin(F[..., i]):.3f}，<0.98 的比例 {np.nanmean(F[..., i] < 0.98):.2f}')
    json.dump(dict(axes=AX, factor=np.round(np.nan_to_num(F, nan=1.0), 4).tolist()), open('results/guide_dyn_table.json', 'w'))
    pickle.dump(dict(axes=AX, factor=F, thr=THR), open('results/guide_dyn_table.pkl', 'wb'))
