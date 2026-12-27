# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""问题讨论共用：从"抬起一侧、速度为零"出发逐个半周期推进，判结局（同 studies/offload/basin_new.py 的判据）。
code：0 衰减/落定；1 摇摆极限环；2 翻倒；3 未定。side = sgn(η_end)（η<0：倒向 W+ 一侧）。"""
import numpy as np, warnings
warnings.filterwarnings('ignore')
from suitcase.sim import Suitcase, rest_state
from suitcase import newmodel as NM


def outcome(sc, th, mu=0.8, max_half=600, damp_tol=2e-4, conv_tol=1e-5, y0=None, mode0=None):
    p = sc.params()
    if y0 is None:
        y, mode = rest_state(sc, th, p)
    else:
        y, mode = y0, mode0
    amps, ts, tf, tt = [], 0.0, 0.0, 0.0
    for k in range(max_half):
        r = NM.simulate(sc, y, mode, mu=mu, t_max=400.0, stop_at_impact=True, damp_tol=damp_tol, max_switch=400,
                        rtol=1e-9, atol=1e-11)
        ts += r.t_slip; tf += r.t_flight; tt += r.t_two
        a = max(r.amps) if r.amps else (amps[-1] if amps else 0.0)
        info = dict(t_slip=ts, t_flight=tf, t_two=tt, n=k, status=r.status, kind=r.kind, amps=amps[-4:] + [a])
        if r.status == 'overturn':
            return 2, int(np.sign(r.eta_end)), a, info
        if r.status in ('damped', 'settled'):
            return 0, 0, a, info
        if r.status != 'impact':
            return 3, 0, a, info
        amps.append(a)
        if a < damp_tol:
            return 0, 0, a, info
        if len(amps) >= 6 and amps[-1] > 10 * damp_tol:
            if all(abs(amps[-i] - amps[-i - 2]) < conv_tol * max(amps[-i], 1e-3) for i in (1, 2, 3, 4)):
                return 1, 0, max(amps[-2:]), info
        y, mode = r.y_end, r.mode_end
    return 3, 0, amps[-1], dict(t_slip=ts, t_flight=tf, t_two=tt, n=max_half, status='max_half', kind=None, amps=amps[-4:])


def job(a):
    kw, fr, th, mu = a
    sc = Suitcase(**kw, Fr=fr)
    try:
        return outcome(sc, th, mu)
    except Exception as e:
        return 3, 0, np.nan, dict(status='error:' + repr(e)[:80])


def run_map(kw, FR, TH, mu=0.8, procs=4):
    from multiprocessing import Pool
    tasks = [(kw, fr, th, mu) for fr in FR for th in TH]
    with Pool(procs) as pool:
        res = pool.map(job, tasks, chunksize=4)
    sh = (len(FR), len(TH))
    return dict(kw=kw, mu=mu, FR=np.array(FR), TH=np.array(TH), code=np.array([r[0] for r in res]).reshape(sh),
                side=np.array([r[1] for r in res]).reshape(sh), amp=np.array([r[2] for r in res]).reshape(sh),
                info=[r[3] for r in res])
