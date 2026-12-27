# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""newmodel 的单元测试（连续部分与主循环）。用法: uv run pytest -q tests/test_newmodel.py"""
import numpy as np
import pytest
from suitcase.sim import Suitcase, rest_state, simulate as sim_old, accel
from suitcase import newmodel as NM


def test_stick_equals_paper_accel():
    """粘滞方程 = 原文 (3.20)（sim.accel）"""
    sc = Suitcase(rho=0.83, Fr=2.0); p = sc.params()
    y0, s = rest_state(sc, 0.4); y0[3:] = [0.1, -0.2, 0.3]
    f = NM.forces(y0, p, ('stick', s), 0.8)
    q2, l2, r2 = accel(y0, p, s)
    assert np.allclose(f['qdd'], q2, atol=1e-13) and abs(f['lamP'] - l2) < 1e-13


def test_regression_paper_mu_inf():
    """μ=∞、r=0、ρ=0.83：每个半周期振幅与 sim.simulate 一致（推导"退回原文"）"""
    sc = Suitcase(rho=0.83, Fr=1.5); y0, s0 = rest_state(sc, 0.5)
    r0 = sim_old(sc, y0, s0, t_max=60); r1 = NM.simulate(sc, y0, s0, mu=np.inf, t_max=60)
    n = min(len(r0.amps), len(r1.amps))
    assert n >= 4 and np.max(np.abs(np.array(r0.amps[:n]) - r1.amps[:n]) / np.array(r0.amps[:n])) < 1e-7


@pytest.mark.parametrize('kw', [dict(rho=0.83, rw=0.383), dict(NM.REAL, rw=NM.REAL_RW)])
def test_two_stick_exact_decay(kw):
    """推导 5(d)：两轮粘滞 tan(φ/2)=tan(φ₀/2)e^{−Vt/(L sinα)}，θ=ψ≡0，N±>0"""
    sc = Suitcase(**kw, Fr=1.5); p = sc.params(); L, a, V = p[1], p[0], p[3]
    phi0 = 0.3; y0 = np.array([phi0, 0, 0, -V * np.sin(phi0) / (L * np.sin(a)), 0, 0.])
    f = NM.forces(y0, p, ('two-stick',), 0.8); assert min(f['N']) > 0
    r = NM.simulate(sc, y0, ('two-stick',), mu=0.8, t_max=20, record=True)
    t, Y, _ = r.traj[-1]
    ex = 2 * np.arctan(np.tan(phi0 / 2) * np.exp(-V * t / (L * np.sin(a))))
    assert np.abs(Y[0] - ex).max() < 1e-9 and np.abs(Y[1:3]).max() < 1e-9


def test_two_wheel_lateral_arm_hP():
    """推导 5(d)：θ=ψ=0 时横向力广义方向 ∝ (−L sinα, 0, −(L cosα + r))"""
    sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW)); p = sc.params()
    a = NM._W[+1]['a'](np.zeros(3), p)
    assert abs(a[1]) < 1e-14 and abs(a[2] / a[0] - (p[1] * np.cos(p[0]) + p[-1]) / (p[1] * np.sin(p[0]))) < 1e-12


def test_lcp_classes():
    """推导第 5 节 Painlevé 7 种情形"""
    c = NM.lcp_class
    assert c(1, -1) == 'contact' and c(1, 1) == 'lift' and c(1, 0) == 'contact'
    assert c(-1, -1) == 'none' and c(-1, 1) == 'two' and c(-1, 0) == 'zero'
    assert c(0, 1) == 'lift' and c(0, -1) == 'none' and c(0, 0) == 'indet'


def test_face_up_and_box():
    """k·n̂ 在静止时 = sinα；真实箱子静止时箱体离地间隙 = 轮半径（箱底齐轮轴）"""
    sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW)); p = sc.params()
    assert abs(NM.face_up(np.zeros(3), p) - np.sin(p[0])) < 1e-15
    assert abs(NM.body_clearance(np.zeros(3), p, sc.box) - p[-1]) < 1e-12


def test_overturn_tip_real():
    """真实箱子（r=0）翻倒：只用"重心越过支撑轴"，终止于静态倾覆角"""
    sc = Suitcase(**NM.REAL, Fr=4.0); y0, s0 = rest_state(sc, 0.6)
    r = NM.simulate(sc, y0, s0, mu=0.8, t_max=50)
    assert r.status == 'overturn' and r.kind in ('tip', 'model-failure')
    if r.kind == 'tip':
        assert abs(abs(r.eta_end) - NM._eta_tip(sc, -int(np.sign(r.eta_end)))) < 1e-6
