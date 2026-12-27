# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""装法地图：一件重物（占总质量 f）放在箱内不同位置时，判据余量 e_θ − e_c(κ)（>0 判据上可摇，完整模型里表现为"扰动过门槛即翻倒"）。
一般式（r=0）：绕 O 的二阶矩 S_aa、S_yy、S_nn、S_an（箱轴 â、轮轴 ŷ、箱面法向 n̂），
  I_aa = S_yy + S_nn，I_yy = S_aa + S_nn，e_θ = (L²I_aa − I_yy)/(L²I_aa + I_yy)，κ = cosα(cosα + sinα S_an/I_aa)/cos²α0。
（重物只沿一个方向移动时 S_an = H·D_n，与 pack.numbers 相同，脚本里核对。）
用法: uv run python studies/packing/pack_map.py"""
import sys, pickle, numpy as np
sys.path.insert(0, 'studies/packing')
from pack import pack, numbers, U, A0, A1, W2, T

AL, L = np.radians(45), 100 / 16
C0 = np.cos(np.radians(52.7)) ** 2
G = pickle.load(open('results/ec_kappa_grid.pkl', 'rb'))
ec = lambda k: np.interp(k, G['kappa'], G['ec'])


def moments(f, a, n, y):
    ac, nc = (A0 + A1) / 2, T / 2
    Saa = (1 - f) * (ac ** 2 + (A1 - A0) ** 2 / 12) + f * a ** 2
    Snn = (1 - f) * (nc ** 2 + T ** 2 / 12) + f * n ** 2
    Syy = (1 - f) * (2 * W2) ** 2 / 12 + f * y ** 2
    San = (1 - f) * ac * nc + f * a * n
    return Saa / U ** 2, Syy / U ** 2, Snn / U ** 2, San / U ** 2


def criterion(f, a, n, y):
    Saa, Syy, Snn, San = moments(f, a, n, y)
    Iaa, Iyy = Syy + Snn, Saa + Snn
    eth = (L * L * Iaa - Iyy) / (L * L * Iaa + Iyy)
    kap = np.cos(AL) * (np.cos(AL) + np.sin(AL) * San / Iaa) / C0
    return eth, kap, eth - ec(kap)


if __name__ == '__main__':
    for (f, a, n, y) in [(0.0, 72.5, 11.5, 0), (0.5, 92, 11.5, 0), (0.5, 72.5, 20, 0), (0.5, 72.5, 11.5, 14)]:
        kw = pack(f, a=a, n=n, y=y)
        print('核对', (f, a, n, y), np.round(criterion(f, a, n, y)[:2], 4), np.round(numbers(kw)[:2], 4))
    out = {}
    for f in (0.3, 0.5):
        A = np.linspace(A0 + 2, A1 - 2, 60); N = np.linspace(1, T - 1, 50); Y = np.linspace(0, W2 - 2, 40)
        an = np.array([[criterion(f, a, n, 0.0)[2] for n in N] for a in A])
        yn = np.array([[criterion(f, 72.5, n, y)[2] for n in N] for y in Y])
        out[f] = dict(A=A, N=N, Y=Y, an=an, yn=yn)
        kk = [criterion(f, a, n, y)[1] for a in A for n in N for y in (0.0, W2 - 2)]
        print(f'f={f}: κ 范围 {min(kk):.2f}..{max(kk):.2f}（e_c 曲线 3–12）')
        print(f'f={f}: 沿箱轴×法向 余量范围 {an.min():.3f}..{an.max():.3f}；正值格点比例 {np.mean(an > 0):.2f}；'
              f'两侧×法向 {yn.min():.3f}..{yn.max():.3f} 正值比例 {np.mean(yn > 0):.2f}')
        # 法向位置的门槛（重物居中高度、不分两侧时，贴多靠正面才变成可摇）
        nn = np.linspace(1, 22, 2101); m = np.array([criterion(f, 72.5, x, 0)[2] for x in nn])
        print(f'   重物在箱高中部、不分两侧：离背面 > {nn[np.argmax(m > 0)]:.1f} cm 时判据可摇' if (m > 0).any() else '   不分两侧时任何深度都不可摇')
        for y in (8, 12, 16):
            m = np.array([criterion(f, 72.5, x, y)[2] for x in nn])
            print(f'   重物分两侧 y=±{y} cm：离背面 > {nn[np.argmax(m > 0)]:.1f} cm 时可摇' if (m > 0).any() else f'   y=±{y}：任何深度都不可摇')
    pickle.dump(out, open('results/pack_map.pkl', 'wb'))
