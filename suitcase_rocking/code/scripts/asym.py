# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""不对称装载：先在固定 Fr 沿 dm 延拓（完整周期映射），再沿 Fr 延拓。
用法: uv run python scripts/asym.py dm_target tag [rho Nh Fr_seed src_tag src_idx]"""
import sys, pickle
import numpy as np
from suitcase.sim import Suitcase
from suitcase.poincare import HalfMap, continue_branch, newton_fixed

dm_t = float(sys.argv[1]); tag = sys.argv[2]
src_tag = sys.argv[3] if len(sys.argv) > 3 else 'rho083_d-1'
src_idx = int(sys.argv[4]) if len(sys.argv) > 4 else 0
d = pickle.load(open(f'results/bif_{src_tag}.pkl', 'rb'))
pt = d['pts'][src_idx]
sc = Suitcase(rho=d['rho'], Nh=d['Nh'], Fr=pt['par'])
hm = HalfMap(sc)
z = pt['z']
if dm_t != 0:
    pts = continue_branch(hm, z, 0.0, par_name='dm', ds=0.01 * np.sign(dm_t), n_steps=300,
                          par_range=(min(0, dm_t) - 1e-9, max(0, dm_t) + 1e-9), use_sym=False, verbose=False)
    hm.set(dm=dm_t)
    r = newton_fixed(hm.full, pts[-1]['z'])
    if r is None:
        raise SystemExit('dm 延拓后 Newton 失败')
    z = r[0]
else:
    hm.set(dm=0.0)
print('seed', z, flush=True)
out = {}
for dsgn in (1, -1):
    hm.set(dm=dm_t, Fr=pt['par'])
    out[dsgn] = continue_branch(hm, z, pt['par'], ds=dsgn * 0.02, n_steps=800, par_range=(0.3, 40), par_scale=10.0,
                                amp_max=sc.eta_M - 0.05, use_sym=False, verbose=False)
    b = out[dsgn]
    print('dir', dsgn, len(b), 'Fr range', min(p['par'] for p in b), max(p['par'] for p in b), flush=True)
pickle.dump(dict(rho=sc.rho, Nh=sc.Nh, dm=dm_t, pts=out[-1][::-1] + out[1][1:]), open(f'results/asym_{tag}.pkl', 'wb'))
