# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""任意装法 → 模型参数。箱内坐标（cm）：a 沿箱轴从把手 O 量起，y 沿轮轴（+ 为 W+ 一侧），n 离背板（拖行时背板朝下）。
物品是与箱壁平行的长方块（均匀），给 (质量, 中心 a,y,n, 尺寸 da,dy,dn)。
总质量分布由重心 + 绕重心的二阶矩张量 Σ 决定（模型是刚体，动力学只认这两样）。取 Σ 的主轴 V、主值 λ，
4 个等质量点 G + V·(±√λ1, ±√λ2, ±√λ3)（负号个数为偶数）恰好给出同一个重心和同一个 Σ（交叉项相消）。"""
import numpy as np
from dataclasses import dataclass
from suitcase.sim import Suitcase
from suitcase import newmodel as NM

U = 16.0                                   # 长度单位 l/2（cm）
REAL = dict(NM.REAL)


def moments(blocks):
    """blocks: [(m, (a,y,n), (da,dy,dn))] → (M, G[3], Σ[3x3])，单位 cm，Σ 为单位质量二阶矩。"""
    M = sum(b[0] for b in blocks)
    G = sum(b[0] * np.array(b[1], float) for b in blocks) / M
    S = np.zeros((3, 3))
    for m, c, d in blocks:
        r = np.array(c, float) - G
        S += m * (np.outer(r, r) + np.diag(np.array(d, float) ** 2 / 12))
    return M, G, S / M


def points(blocks):
    """4 个等质量点（箱内坐标 cm）。"""
    M, G, S = moments(blocks)
    lam, V = np.linalg.eigh(S)
    s = np.sqrt(np.clip(lam, 0, None))
    return [G + V @ (np.array(sg) * s) for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]


@dataclass
class Packed(Suitcase):
    """Suitcase，质量分布由 4 个点（箱内坐标，单位 l/2）直接给出。"""
    pts: tuple = ()

    def params(self):
        p = super().params()
        a = self.alpha
        ax = np.array([np.sin(a), 0, -np.cos(a)]); ny = np.array([0, 1.0, 0]); nn = np.array([np.cos(a), 0, np.sin(a)])
        ms = []
        for (pa, py, pn) in self.pts:
            ms += [0.5, *(pa * ax + py * ny + pn * nn)]
        p[5:5 + 16] = ms
        return p


def suitcase(blocks, Fr=1.0, **kw):
    pts = tuple(tuple(x / U) for x in points(blocks))
    base = dict(REAL, sy=1.0, sa=0.0, sn=0.0, Dn=0.0)       # 箱体模式占位，质量点由 pts 覆盖
    base.update(kw)
    return Packed(**base, Fr=Fr, pts=pts)


def summary(blocks):
    """重心 (H, e, D_n) 与绕重心主轴方向的二阶矩（cm）。"""
    M, G, S = moments(blocks)
    return dict(M=M, H=G[0], e=G[1], Dn=G[2], sa=np.sqrt(S[0, 0]), sy=np.sqrt(S[1, 1]), sn=np.sqrt(S[2, 2]),
                Say=S[0, 1], San=S[0, 2], Syn=S[1, 2])


if __name__ == '__main__':
    import sys, warnings
    warnings.filterwarnings('ignore')
    sys.path.insert(0, 'studies')
    from common import outcome
    # 核对 1：均匀箱子用 blocks 表示，与 REAL（箱体模式）逐项一致
    uni = [(1.0, (72.5, 0, 11.5), (55, 36, 23))]
    A = suitcase(uni).params(); B = Suitcase(**REAL, Fr=1.0).params()
    from suitcase import _generated as G
    mA = A[5:21].reshape(4, 4); mB = B[5:21].reshape(4, 4)
    for nm, m in (('blocks', mA), ('REAL', mB)):
        r = m[:, 1:]; w = m[:, 0]
        g = (w[:, None] * r).sum(0) / w.sum(); C = ((w[:, None, None] * np.einsum('ki,kj->kij', r - g, r - g)).sum(0)) / w.sum()
        print(nm, '重心', np.round(g, 6), '二阶矩', np.round(C[np.triu_indices(3)], 6))
    print('η* blocks', NM._eta_tip(suitcase(uni), 1), 'REAL', NM._eta_tip(Suitcase(**REAL, Fr=1.0), 1))
    # 核对 2：带交叉项的装法（重物在右下前角），4 点的重心与二阶矩回到原值
    blk = uni[:1] + [(0.5, (90, 12, 18), (10, 10, 8))]
    M, Gc, S = moments(blk); P = np.array(points(blk))
    print('交叉项装法 重心差', np.abs(P.mean(0) - Gc).max(), '二阶矩差', np.abs((P - Gc).T @ (P - Gc) / 4 - S).max())
    sc = suitcase(blk, Fr=2.0)
    print('该装法 η*(±)', NM._eta_tip(sc, 1), NM._eta_tip(sc, -1), ' 放开 0.3 rad 的结局', outcome(sc, 0.3)[:3])


def from_raw(S):
    """装箱程序输出的原始矩 [M, Σma, Σmy, Σmn, Σma², Σmy², Σmn², Σmay, Σman, Σmyn]（cm, kg）→ Packed 的 4 个点（l/2 单位）。"""
    S = np.asarray(S, float); M = S[0]; G = S[1:4] / M
    Q = np.array([[S[4], S[7], S[8]], [S[7], S[5], S[9]], [S[8], S[9], S[6]]]) / M - np.outer(G, G)
    lam, V = np.linalg.eigh(Q); s = np.sqrt(np.clip(lam, 0, None))
    pts = [G + V @ (np.array(sg) * s) for sg in ((1, 1, 1), (1, -1, -1), (-1, 1, -1), (-1, -1, 1))]
    return tuple(tuple(p / U) for p in pts), G, Q


def suitcase_raw(S, Fr=1.0, **kw):
    pts, G, Q = from_raw(S)
    base = dict(REAL, sy=1.0, sa=0.0, sn=0.0, Dn=0.0); base.update(kw)
    return Packed(**base, Fr=Fr, pts=pts)
