# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""转弯 × 偏载：重物偏一侧（e0），向重侧转（重侧在外）和向轻侧转（重侧在内）。
预期（转弯 = 外偏 e_eq）：重侧在外时总偏载 e0 + e_eq，重侧在内时 e0 − e_eq；翻倒门槛按这个总偏载变化。
真实登机箱均匀装满 + 偏载 e0=0.2（重心偏 3.2 cm），Fr=2，a/g=0.1、0.2。翻倒门槛同 转弯/tip_threshold.py。
用法: uv run python studies/turn_offload/run.py"""
import sys, pickle, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
sys.path.insert(0, 'studies'); sys.path.insert(0, 'studies/packing'); sys.path.insert(0, 'studies/turning')
from tip_threshold import threshold, ELL
from suitcase import newmodel as NM

REAL = dict(NM.REAL); E0, FR = 0.2, 2.0


def job(a):
    label, kw, sgn = a
    return label, sgn, threshold(kw, FR, sgn)


if __name__ == '__main__':
    tasks = []
    for ag in (0.0, 0.1, 0.2):
        Om = ag / FR; R = FR / Om if Om else np.inf
        eeq = ag * REAL['Dn'] / np.sin(REAL['alpha']) * (np.sqrt(1 - (ELL / R) ** 2) if Om else 1.0)
        for turn in ((+1, -1) if ag else (+1,)):      # Om>0：W+ 在外。偏载 ey>0 重侧在 W+
            Om_s = turn * Om
            lab = '直行' if not ag else ('重侧在外' if turn > 0 else '重侧在内')
            for sgn in (-1, 1):
                tasks.append(((lab, ag, eeq, '转弯'), dict(REAL, ey=E0, Om=Om_s), sgn))
                if ag:
                    tasks.append(((lab, ag, eeq, '总偏载'), dict(REAL, ey=E0 + turn * eeq), sgn))
    with Pool(4) as p:
        res = p.map(job, tasks)
    pickle.dump(res, open('results/turn_offload.pkl', 'wb'))
    for (lab, ag, eeq, kind), sgn, (thr, side, ts) in res:
        how = '= 静态倾覆点' if side == 9 else f'动态，倒向{"W+" if side < 0 else "W−"}'
        print(f'{lab:4s} a/g={ag:.1f} {kind:3s}(e_eq={eeq:.3f}) 先靠{"W+重侧" if sgn < 0 else "W−轻侧"}: 门槛 |θi|={thr:.3f}（静态 {ts:.3f}）{how}', flush=True)
