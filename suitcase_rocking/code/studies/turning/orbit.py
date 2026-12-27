# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""转弯 T2：有摇摆的情形下，转弯 vs 直行+等效偏载 e_eq = Fr·Ω·D_n/sinα·cosφ*。
铝框（D_n=0，预期转弯几乎不产生左右差）和铝框 D_n=0.5（预期 = 等效偏载）。Fr=4，μ=0.8。
从直行稳定周期轨道出发，沿 Ω（或 dm）小步推进，每步牛顿求整周期映射不动点。
用法: uv run python studies/turning/orbit.py"""
import pickle, numpy as np, warnings
warnings.filterwarnings('ignore')
from multiprocessing import Pool
from suitcase.sim import Suitcase
from suitcase.poincare import newton_fixed, section_state
from suitcase import newmodel as NM

FR, NH = 4.0, 851 / 260
AG = [0.0, 0.005, 0.01, 0.02, 0.03, 0.04, 0.08, 0.16, 0.33]   # 向心加速度 a/g = Fr·Ω


def seed(Dn):
    """直行稳定周期轨道：在原文模型的分岔数据上取 Fr=4 附近的稳定点，再用扩展模型牛顿迭代到 Dn"""
    P = []
    for d in ('-1', '1'):
        P += pickle.load(open(f'results/bif_rho083_d{d}.pkl', 'rb'))['pts']
    P = [q for q in P if max(abs(q['mults'])) < 1]
    q = min(P, key=lambda q: abs(q['par'] - FR))
    sc = Suitcase(rho=0.83, Fr=q['par'])
    y = section_state(q['z'], -1, sc.params()); z = np.array([y[0], y[5], y[3]])
    hm = NM.HalfMap(sc, 0.8)
    for fr in np.linspace(q['par'], FR, 3)[1:]:
        hm.set(Fr=fr); z = newton_fixed(lambda x: hm.full(x), z)[0]
    for dn in np.linspace(0, Dn, 6)[1:]:
        hm.set(Dn=dn); z = newton_fixed(lambda x: hm.full(x), z)[0]
    return z


def track(Dn, name, vals):
    """name='Om' 或 'dm'，vals 递增序列（从 0 开始）；返回每个值的 (amp1 内侧/轻侧支撑, amp2 外侧/重侧支撑, 乘子模)"""
    z = seed(Dn)
    hm = NM.HalfMap(Suitcase(rho=0.83, Fr=FR, Dn=Dn), 0.8)
    out, prev = [], 0.0
    for v in vals:
        for sub in np.linspace(prev, v, 5)[1:] if v != prev else [v]:
            hm.set(**{name: sub})
            r = newton_fixed(lambda x: hm.full(x), z)
            if r is None:
                return out + [(v, None)]
            z = r[0]
        prev = v
        zz, J, info = r if v != 0 else newton_fixed(lambda x: hm.full(x), z)
        out.append((v, dict(amp1=info['amp1'], amp2=info['amp2'], mult=max(abs(np.linalg.eigvals(J))),
                            t_slip=info['t_slip'], t_flight=info['t_flight'])))
    return out


def job(Dn):
    sc = Suitcase(rho=0.83, Fr=FR, Dn=Dn)
    ell = sc.NL * np.sin(sc.alpha)
    Oms = [ag / FR for ag in AG]
    eeq = [FR * Om * Dn / np.sin(sc.alpha) * np.sqrt(1 - (FR / Om / ell if Om else np.inf) ** -2) if Om else 0.0 for Om in Oms]
    return Dn, Oms, eeq, track(Dn, 'Om', Oms), track(Dn, 'dm', [e / NH for e in eeq]) if Dn > 0 else None


if __name__ == '__main__':
    with Pool(2) as p:
        res = p.map(job, [0.0, 0.5])
    pickle.dump(res, open('results/turn_orbit.pkl', 'wb'))
    for Dn, Oms, eeq, tr, of in res:
        print(f'== 铝框 D_n={Dn}，Fr={FR}')
        for i, ag in enumerate(AG):
            k = FR / Oms[i] / (Suitcase(rho=0.83, Dn=Dn).NL * np.sin(0.92)) if Oms[i] else np.inf
            a = tr[i][1] if i < len(tr) else None
            line = f'  R={k:.1f}ℓ Ω={Oms[i]:.4f} a/g={FR*Oms[i]:.3f}: '
            line += (f'转弯 内侧支撑摆幅 {a["amp1"]:.4f} 外侧 {a["amp2"]:.4f} 比 {a["amp2"]/a["amp1"]:.4f} |μ|max {a["mult"]:.3f} 滑 {a["t_slip"]:.2f}'
                     if a else '转弯 轨道丢失')
            if of is not None:
                b = of[i][1] if i < len(of) else None
                line += (f' || 等效偏载 e_eq={eeq[i]:.4f}: 轻侧 {b["amp1"]:.4f} 重侧 {b["amp2"]:.4f} 比 {b["amp2"]/b["amp1"]:.4f}' if b else ' || 偏载 轨道丢失')
            print(line, flush=True)
