# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""把 _generated 里的函数用 numba 编译，并提供编译版的加速度 / 右端项。"""
import numpy as np
from numba import njit

from . import _generated as _g

_NAMES = ['mass_matrix', 'f_free', 'ang_mom_matrix', 'eta', 'axle_dir', 'rotmat']
for tag in ('p', 'm'):
    _NAMES += [f'A0_{tag}', f'gradA0_{tag}', f'quadA0_{tag}', f'nh_a_{tag}', f'nh_b_{tag}',
               f'nh_quad_{tag}', f'wheelpos_{tag}']

J = {n: njit(cache=True, fastmath=False)(getattr(_g, n)) for n in _NAMES}
NMASS = _g.NMASS

mass_matrix = J['mass_matrix']
f_free = J['f_free']
A0_p, A0_m = J['A0_p'], J['A0_m']
gradA0_p, gradA0_m = J['gradA0_p'], J['gradA0_m']
quadA0_p, quadA0_m = J['quadA0_p'], J['quadA0_m']
nh_a_p, nh_a_m = J['nh_a_p'], J['nh_a_m']
nh_b_p, nh_b_m = J['nh_b_p'], J['nh_b_m']
nh_quad_p, nh_quad_m = J['nh_quad_p'], J['nh_quad_m']
wheelpos_p, wheelpos_m = J['wheelpos_p'], J['wheelpos_m']
ang_mom_matrix = J['ang_mom_matrix']


@njit(cache=True)
def accel_nb(y, p, s, baum):
    q = y[:3]
    qd = y[3:]
    M = mass_matrix(q, p)
    f = f_free(q, qd, p)
    if s > 0:
        gA = gradA0_p(q, p); a = nh_a_p(q, p); c = A0_p(q, p)
        qA = quadA0_p(q, qd, p); b = nh_b_p(q, p); qn = nh_quad_p(q, qd, p)
    else:
        gA = gradA0_m(q, p); a = nh_a_m(q, p); c = A0_m(q, p)
        qA = quadA0_m(q, qd, p); b = nh_b_m(q, p); qn = nh_quad_m(q, qd, p)
    cd = gA[0] * qd[0] + gA[1] * qd[1] + gA[2] * qd[2]
    cnh = a[0] * qd[0] + a[1] * qd[1] + a[2] * qd[2] + b
    A = np.zeros((5, 5))
    A[:3, :3] = M
    for i in range(3):
        A[i, 3] = -gA[i]
        A[i, 4] = -a[i]
        A[3, i] = gA[i]
        A[4, i] = a[i]
    r = np.empty(5)
    r[:3] = f
    r[3] = -qA - 2 * baum * cd - baum * baum * c
    r[4] = -qn - baum * cnh
    return np.linalg.solve(A, r)


@njit(cache=True)
def rhs_nb(t, y, p, s, baum):
    x = accel_nb(y, p, s, baum)
    out = np.empty(6)
    out[:3] = y[3:]
    out[3:] = x[:3]
    return out


@njit(cache=True)
def other_height(y, p, s):
    """非支撑轮的高度"""
    if s > 0:
        return A0_m(y[:3], p)
    return A0_p(y[:3], p)


@njit(cache=True)
def eta_nb(y):
    return np.arcsin(np.cos(y[1]) * np.sin(y[2]))


@njit(cache=True)
def peak_nb(y):
    return -np.sin(y[1]) * y[4] * np.sin(y[2]) + np.cos(y[1]) * np.cos(y[2]) * y[5]
