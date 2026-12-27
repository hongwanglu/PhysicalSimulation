# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装箱：各种装法的 e_θ、κ、门槛 e_c(κ)、静态倾覆角。真实登机箱 36(宽)×55(高)×23(厚) cm，箱体沿箱轴距 O 45–100 cm，
背面贴"把手–轮轴"平面（n=0），轮距 32 cm（单位 l/2 = 16 cm）。模型：均匀部分（质量 1−f）+ 一件集中重物（质量 f，按点质量）。
一次只沿一个方向放重物（交叉惯量积为零，Suitcase 的 box 模式能精确表示）。
用法: uv run python studies/packing/pack.py"""
import sys, numpy as np, warnings, pickle
warnings.filterwarnings('ignore')
sys.path.insert(0, 'studies/packing')
from ec_kappa import ec
from suitcase.sim import Suitcase
from suitcase import newmodel as NM

U = 16.0
A0, A1, W2, T = 45.0, 100.0, 18.0, 23.0          # 箱体范围 cm
C0 = np.cos(np.radians(52.7)) ** 2


def pack(f, a=None, n=None, y=None):
    """重物（质量 f）位置：a 沿箱轴（距 O，cm），n 离背面（cm），y=±y 两件对称放（各 f/2）。未给的方向取箱体中心。"""
    ac, nc = (A0 + A1) / 2, T / 2
    a = ac if a is None else a; n = nc if n is None else n; y = 0.0 if y is None else y
    H = (1 - f) * ac + f * a; Dn = (1 - f) * nc + f * n
    sa2 = (1 - f) * ((A1 - A0) ** 2 / 12 + (ac - H) ** 2) + f * (a - H) ** 2
    sn2 = (1 - f) * (T ** 2 / 12 + (nc - Dn) ** 2) + f * (n - Dn) ** 2
    sy2 = (1 - f) * (2 * W2) ** 2 / 12 + f * y ** 2
    return dict(REAL, NH=H / U, Dn=Dn / U, sa=np.sqrt(sa2) / U, sy=np.sqrt(sy2) / U, sn=np.sqrt(sn2) / U)


REAL = dict(NM.REAL)


def numbers(kw):
    sc = Suitcase(**kw, Fr=1.0)
    al, L, H, Dn, sa, sy, sn = sc.alpha, sc.NL, sc.NH, sc.Dn, sc.sa, sc.sy, sc.sn
    Iaa = sy ** 2 + sn ** 2 + Dn ** 2; Iyy = sa ** 2 + sn ** 2 + H ** 2 + Dn ** 2
    eth = (Iaa * L * L - Iyy) / (Iaa * L * L + Iyy)
    kap = np.cos(al) * (np.cos(al) + np.sin(al) * H * Dn / Iaa) / C0
    return eth, kap, NM._eta_tip(sc, 1)


CASES = [('均匀装满', pack(0.0))]
for f in (0.5,):
    CASES += [(f'重物{int(f*100)}% 靠轮（底部）', pack(f, a=92)), (f'重物{int(f*100)}% 靠拉杆（顶部）', pack(f, a=53)),
              (f'重物{int(f*100)}% 贴背面', pack(f, n=3)), (f'重物{int(f*100)}% 贴正面', pack(f, n=20)),
              (f'重物{int(f*100)}% 分放两侧', pack(f, y=14)), (f'重物{int(f*100)}% 居中一条', pack(f, y=0))]

if __name__ == '__main__':
    out = []
    for name, kw in CASES:
        e, k, et = numbers(kw)
        c = ec(k)
        out.append(dict(name=name, kw=kw, eth=e, kappa=k, ec=c, eta_tip=et))
        print(f'{name:14s} H={kw["NH"]*U:5.1f} D_n={kw["Dn"]*U:4.1f} s_y={kw["sy"]*U:4.1f} cm | e_θ={e:.3f} κ={k:.2f} e_c={c:.3f} '
              f'{"能摇" if e > c else "摇不起来"}（差 {e-c:+.3f}） 倾覆角={et:.3f} rad={np.degrees(et):.0f}°', flush=True)
    pickle.dump(out, open('results/pack_numbers.pkl', 'wb'))
