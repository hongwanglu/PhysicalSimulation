# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""用 SymPy 推导行李箱模型（Facchini, Sekimoto & Courrech du Pont 2017, PRSA 473:20170076）
的全部表达式，并生成纯数值的 Python 模块 _generated.py。

模型：无质量刚架 + 若干点质量，绕固定万向节 O 转动，姿态用 Tait-Bryan 角 q = (phi, psi, theta)
（绕 z 偏航、绕 y 俯仰、绕 x 横滚）。两个零半径轮子 W±，跑步机皮带以 V ux 运动。
约束：支撑轮不穿透皮带（完整约束）+ 纯滚动不打滑（非完整约束）。

和原文不同的是：点质量的个数、质量和静止位置都作为参数传入，便于研究左右不对称装载。

运行： python -m suitcase.derive   （会覆盖 suitcase/_generated.py）
"""
import sympy as sp
from pathlib import Path

NMASS = 4  # 点质量个数（原文 2 个；4 个可精确表示任意重心+惯量张量的刚体，质量设 0 即退化为原文）

phi, psi, th = sp.symbols('phi psi theta', real=True)
dphi, dpsi, dth = sp.symbols('dphi dpsi dtheta', real=True)
q = sp.Matrix([phi, psi, th])
qd = sp.Matrix([dphi, dpsi, dth])

alpha, L, l, V, g = sp.symbols('alpha L l V g', positive=True)
ms = sp.symbols(f'm0:{NMASS}', real=True)
Xs = sp.symbols(f'X0:{NMASS}', real=True)
Ys = sp.symbols(f'Y0:{NMASS}', real=True)
Zs = sp.symbols(f'Z0:{NMASS}', real=True)
rw = sp.symbols('rw', nonnegative=True)  # 轮半径（原文模型为 0）；放在参数表末尾
# 转弯：坐标系随 O 平移、并以角速度 Om 绕竖直轴转动（O 沿 −ux 以速度 V 前进，转弯中心在 −(V/Om) uy，
# Om>0 时 W+（+y 侧）是外侧轮）。地面在此系中的速度为 V ux − Om uz×r。φ 是相对此系的偏航角。
# 推导：所有"相对地面/相对非转动系"的速度都把 vel(r) 换成 vel(r) + Om uz×r（等价于 q̇ → q̇ + Om e_φ）。Om=0 退化为原模型。
Om = sp.symbols('Om', real=True)
PARAMS = [alpha, L, l, V, g] + [s for k in range(NMASS) for s in (ms[k], Xs[k], Ys[k], Zs[k])] + [Om, rw]

c, s = sp.cos, sp.sin
T1 = sp.Matrix([[c(phi), s(phi), 0], [-s(phi), c(phi), 0], [0, 0, 1]])
T2 = sp.Matrix([[c(psi), 0, -s(psi)], [0, 1, 0], [s(psi), 0, c(psi)]])
T3 = sp.Matrix([[1, 0, 0], [0, c(th), s(th)], [0, -s(th), c(th)]])
R = (T3 * T2 * T1).T  # R^{-1} = T3 T2 T1，旋转矩阵正交

ux = sp.Matrix([1, 0, 0])
uy = sp.Matrix([0, 1, 0])
uz = sp.Matrix([0, 0, 1])


def vel(r):
    """r(q) 的时间导数 = (dr/dq) qd（实验室系 R，万向节固定）"""
    return r.jacobian(q) * qd


def velu(r):
    """相对"随 O 平移、不转动"的系的速度：vel(r) + Om uz×r（转弯；Om=0 时等于 vel）"""
    return vel(r) + Om * uz.cross(r)


# ---------- 动能、势能（皮带系 Rb：万向节以 -V ux 运动） ----------
T = 0
Vpot = 0
for k in range(NMASS):
    r0 = sp.Matrix([Xs[k], Ys[k], Zs[k]])
    r = R * r0
    vb = velu(r) - V * ux
    T += ms[k] / 2 * (vb.T * vb)[0]
    Vpot += ms[k] * g * r[2]
Lag = T - Vpot

# M(q) qdd + ... ：  d/dt dL/dqd - dL/dq = Q
p_mom = sp.Matrix([sp.diff(Lag, v) for v in qd])  # = M qd + gvec
Mmat = p_mom.jacobian(qd)
# d/dt p = M qdd + (dp/dq) qd ；所以 M qdd = dL/dq - (dp/dq) qd + Q
dLdq = sp.Matrix([sp.diff(Lag, v) for v in q])
f_free = dLdq - p_mom.jacobian(q) * qd

# ---------- 轮子 ----------
def wheel(sign):
    rW0 = sp.Matrix([L * s(alpha), sign * l / 2, -L * c(alpha)])
    rC = R * rW0                       # 轮心
    uyp = R * uy                       # 轮轴方向
    # 接触点 = 轮心沿"轮平面内最陡向下方向"走 r：d = (uz - (uz·uy')uy') / sqrt(1 - uy'_z^2)
    sq = sp.sqrt(1 - uyp[2] ** 2)
    dvec = (uz - uyp[2] * uyp) / sq
    rW = rC - rw * dvec                # 接触点（rw=0 时就是轮心，退化为原文）
    # 接触点高于皮带的高度（皮带平面 z = -L cos alpha - rw）
    A0 = rC[2] - rw * sq + L * c(alpha) + rw
    gradA0 = sp.Matrix([A0]).jacobian(q)  # 1x3
    # d^2A0/dt^2 = gradA0 qdd + qd^T Hess qd
    hessq = (gradA0 * qd)[0]
    quadA0 = sp.Matrix([hessq]).jacobian(q) * qd
    # 非完整约束 (3.15): [(vW - V ux) x (uy' x uz)] . uz = 0
    # vW 是接触点处【轮子材料点】的速度：箱体刚体速度 v_C + Ṙ Rᵀ (P - C)；轮子自转只贡献轮平面内的滚动方向分量，
    # 与 uy' 的水平投影正交，不进入这个约束。
    Rdot = sum((R.diff(qq) * vv for qq, vv in zip(q, qd)), sp.zeros(3, 3))
    vW = velu(rC) + Rdot * R.T * (rW - rC) + Om * uz.cross(rW - rC)
    expr = ((vW - V * ux).cross(uyp.cross(uz))).dot(uz)
    expr = sp.expand(expr)
    a = sp.Matrix([[sp.diff(expr, v) for v in qd]])  # 1x3，expr 对 qd 线性
    b = sp.simplify(expr - (a * qd)[0])
    # d/dt (a qd + b) = a qdd + [(d a/dq qd) qd + db/dq qd]
    adot_qd = (a * qd)[0]
    nh_quad = sp.Matrix([adot_qd]).jacobian(q) * qd + sp.Matrix([b]).jacobian(q) * qd
    return dict(rW=rW, A0=A0, gradA0=gradA0, quadA0=quadA0[0], a=a, b=b, nh_quad=nh_quad[0])


Wp = wheel(+1)
Wm = wheel(-1)

# ---------- 角动量（实验室系 R，关于 O）：Lvec = K(q) qd ----------
Lvec = sp.zeros(3, 1)
for k in range(NMASS):
    r0 = sp.Matrix([Xs[k], Ys[k], Zs[k]])
    r = R * r0
    Lvec += ms[k] * r.cross(vel(r))
Kmat = Lvec.jacobian(qd)
# 转弯时相对非转动系的角动量 = K(q)(qd + Om e_φ)（φ̇ 的转动就是绕 uz 的转动），换轮的 ρ 规则用它（impact_new._couple）

# ---------- 观测量 ----------
eta = sp.asin(c(psi) * s(th))  # (3.8)
uyp = R * uy


def emit():
    out = []
    out.append('# 自动生成：python -m suitcase.derive ；不要手改\n')
    out.append('from math import sin, cos, asin, sqrt\n')
    out.append('import numpy as np\n\n')
    out.append(f'NMASS = {NMASS}\n')
    out.append('PARAM_NAMES = ' + repr([str(x) for x in PARAMS]) + '\n\n')

    unpack_q = '    phi, psi, theta = q[0], q[1], q[2]\n'
    unpack_qd = '    dphi, dpsi, dtheta = qd[0], qd[1], qd[2]\n'
    unpack_p = '    ' + ', '.join(str(x) for x in PARAMS) + ' = p\n'

    def func(name, exprs, args, shape):
        flat = list(exprs)
        repl, red = sp.cse(flat, optimizations='basic')
        body = [f'def {name}({", ".join(args)}):\n', unpack_q]
        if 'qd' in args:
            body.append(unpack_qd)
        body.append(unpack_p)
        for sym, e in repl:
            body.append(f'    {sym} = {sp.pycode(e, fully_qualified_modules=False)}\n')
        vals = [sp.pycode(e, fully_qualified_modules=False) for e in red]
        if shape == ():
            body.append(f'    return {vals[0]}\n\n')
        else:
            body.append(f'    out = np.empty({shape})\n')
            idx = 0
            if len(shape) == 1:
                for i in range(shape[0]):
                    body.append(f'    out[{i}] = {vals[idx]}\n'); idx += 1
            else:
                for i in range(shape[0]):
                    for j in range(shape[1]):
                        body.append(f'    out[{i}, {j}] = {vals[idx]}\n'); idx += 1
            body.append('    return out\n\n')
        out.append(''.join(body))

    func('mass_matrix', Mmat, ['q', 'p'], (3, 3))
    func('f_free', f_free, ['q', 'qd', 'p'], (3,))
    for tag, W in (('p', Wp), ('m', Wm)):
        func(f'A0_{tag}', [W['A0']], ['q', 'p'], ())
        func(f'gradA0_{tag}', W['gradA0'], ['q', 'p'], (3,))
        func(f'quadA0_{tag}', [W['quadA0']], ['q', 'qd', 'p'], ())
        func(f'nh_a_{tag}', W['a'], ['q', 'p'], (3,))
        func(f'nh_b_{tag}', [W['b']], ['q', 'p'], ())
        func(f'nh_quad_{tag}', [W['nh_quad']], ['q', 'qd', 'p'], ())
        func(f'wheelpos_{tag}', W['rW'], ['q', 'p'], (3,))
    func('ang_mom_matrix', Kmat, ['q', 'p'], (3, 3))
    func('eta', [eta], ['q', 'p'], ())
    func('axle_dir', uyp, ['q', 'p'], (3,))
    func('rotmat', R, ['q', 'p'], (3, 3))
    return ''.join(out)


if __name__ == '__main__':
    import sys
    # 自检：和原文给出的显式式子比对
    A0p_paper = l / 2 * s(th) * c(psi) + L * (c(alpha) * (1 - c(th) * c(psi)) - s(alpha) * s(psi))
    print('A0+ (3.14) 差:', sp.simplify(Wp['A0'] - A0p_paper), '或', sp.simplify(Wp['A0'] + A0p_paper))
    A1 = L * (c(alpha) * s(psi) - s(alpha) * c(th) * c(psi))
    B = V * (s(th) * s(psi) * c(phi) - c(th) * s(phi))
    for tag, W, sg in (('+', Wp, 1), ('-', Wm, -1)):
        A2 = -sp.Rational(1, 4) * s(th) * (-4 * L * s(alpha) * s(psi) ** 2 + s(2 * psi) * (sg * l * s(th) - 2 * L * c(alpha) * c(th)))
        A3 = sp.Rational(1, 4) * (sg * l * s(2 * th) * c(psi) ** 2 - L * c(alpha) * (c(2 * th) - 2 * s(th) ** 2 * c(2 * psi) + 3))
        paper = sp.Matrix([[A1, A2, A3]])
        for k in range(3):
            d1 = sp.simplify(sp.expand_trig(W['a'][k] - paper[k]))
            d2 = sp.simplify(sp.expand_trig(W['a'][k] + paper[k]))
            print(f'nh a{k+1}{tag}: 差 {d1} / 和 {d2}')
        print(f'nh B{tag}: 差', sp.simplify(W['b'] - B), '和', sp.simplify(W['b'] + B))
    src = emit()
    hdr = '# SPDX-License-Identifier: GPL-3.0-or-later\n# Copyright (C) 2026 柯叶子鑫, 肖宏伟\n# 本文件由 suitcase/derive.py 自动生成。\n'
    Path(__file__).with_name('_generated.py').write_text(hdr + src)
    print('written', len(src), 'chars')
