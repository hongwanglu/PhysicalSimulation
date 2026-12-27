# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""偏载结局图：扩展模型（μ=0.8），网格 Fr 1–8 共 36 个，θi ±0.02–0.6 共 50 个。
初始条件：抬起一侧、速度为零（sim.rest_state）。逐个半周期推进，收敛判据同 suitcase/outcome.py。
code：0 衰减/落定；1 摇摆极限环；2 翻倒；3 未定
用法: uv run python studies/offload/basin_new.py dm tag [mu]"""
import sys, pickle, time, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from suitcase.sim import Suitcase, rest_state
from suitcase import newmodel as NM

FR = np.linspace(1.0, 8.0, 36)
TH = np.concatenate([-np.linspace(0.6, 0.02, 25), np.linspace(0.02, 0.6, 25)])
MU = 0.8


def outcome_new(sc, th, mu, max_half=600, damp_tol=2e-4, conv_tol=1e-5):
    p = sc.params()
    y, mode = rest_state(sc, th, p)
    amps, ts, tf, tt, nfl = [], 0.0, 0.0, 0.0, 0
    for k in range(max_half):
        r = NM.simulate(sc, y, mode, mu=mu, t_max=400.0, stop_at_impact=True, damp_tol=damp_tol, max_switch=400,
                        rtol=1e-9, atol=1e-11)
        ts += r.t_slip; tf += r.t_flight; tt += r.t_two
        a = max(r.amps) if r.amps else (amps[-1] if amps else 0.0)
        info = dict(t_slip=ts, t_flight=tf, t_two=tt, n=k, status=r.status, kind=r.kind)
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
    return 3, 0, amps[-1], dict(t_slip=ts, t_flight=tf, t_two=tt, n=max_half, status='max_half', kind=None)


def job(a):
    dm, fr, th, mu = a
    sc = Suitcase(rho=0.83, Fr=fr, dm=dm)
    try:
        return outcome_new(sc, th, mu)
    except Exception as e:
        return 3, 0, np.nan, dict(status='error:' + repr(e)[:80])


if __name__ == '__main__':
    dm, tag = float(sys.argv[1]), sys.argv[2]
    mu = float(sys.argv[3]) if len(sys.argv) > 3 else MU
    tasks = [(dm, fr, th, mu) for fr in FR for th in TH]
    t0 = time.time()
    with Pool(4) as pool:
        res = pool.map(job, tasks, chunksize=4)
    sh = (len(FR), len(TH))
    out = dict(dm=dm, mu=mu, FR=FR, TH=TH, code=np.array([r[0] for r in res]).reshape(sh),
               side=np.array([r[1] for r in res]).reshape(sh), amp=np.array([r[2] for r in res]).reshape(sh),
               info=[r[3] for r in res])
    pickle.dump(out, open(f'results/offload_basin_{tag}.pkl', 'wb'))
    print('done', tag, f'{time.time()-t0:.0f}s', np.bincount(out['code'].ravel(), minlength=4))
