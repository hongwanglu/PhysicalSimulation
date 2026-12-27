# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""newmodel 连续部分的 numba 编译版（与 newmodel._single/_two/_flight 逐式相同，只是编译）。
newmodel 在可用时自动改用这里的函数；NM.USE_NB=False 可切回纯 Python 参照实现。"""
import numpy as np
from numba import njit
from .fast import (mass_matrix, f_free, A0_p, A0_m, gradA0_p, gradA0_m, quadA0_p, quadA0_m,
                   nh_a_p, nh_a_m, nh_b_p, nh_b_m, nh_quad_p, nh_quad_m)

BAUM = 8.0


@njit(cache=True)
def gsolve(A, r):
    """小矩阵线性方程组：列主元高斯消元（与 LAPACK gesv 同为部分选主元 LU，只差舍入；
    小矩阵上省掉 LAPACK 调用开销）。A、r 会被改写。完全奇异时抛 LinAlgError。"""
    n = r.shape[0]
    for k in range(n):
        piv = k
        m = abs(A[k, k])
        for i in range(k + 1, n):
            v = abs(A[i, k])
            if v > m:
                m = v; piv = i
        if m == 0.0:
            raise np.linalg.LinAlgError('Matrix is singular.')
        if piv != k:
            for j in range(k, n):
                tmp = A[k, j]; A[k, j] = A[piv, j]; A[piv, j] = tmp
            tmp = r[k]; r[k] = r[piv]; r[piv] = tmp
        inv = 1.0 / A[k, k]
        for i in range(k + 1, n):
            l = A[i, k] * inv
            if l != 0.0:
                for j in range(k + 1, n):
                    A[i, j] -= l * A[k, j]
                r[i] -= l * r[k]
    x = np.empty(n)
    for i in range(n - 1, -1, -1):
        acc = r[i]
        for j in range(i + 1, n):
            acc -= A[i, j] * x[j]
        x[i] = acc / A[i, i]
    return x


@njit(cache=True)
def _rows(q, qd, p, s):
    if s > 0:
        return gradA0_p(q, p), nh_a_p(q, p), nh_b_p(q, p), A0_p(q, p), quadA0_p(q, qd, p), nh_quad_p(q, qd, p)
    return gradA0_m(q, p), nh_a_m(q, p), nh_b_m(q, p), A0_m(q, p), quadA0_m(q, qd, p), nh_quad_m(q, qd, p)


@njit(cache=True)
def single_nb(y, p, s, slip, kappa):
    """返回 [q̈(3), λ_P, λ_R]；slip=False 粘滞 5×5，True 滑动 4×4（λ_R = κλ_P）"""
    q = y[:3].copy(); qd = y[3:].copy()
    M = mass_matrix(q, p); f = f_free(q, qd, p)
    n, a, b, c, qA, qn = _rows(q, qd, p, s)
    rn = -qA - 2 * BAUM * (n @ qd) - BAUM * BAUM * c
    out = np.empty(5)
    if not slip:
        A = np.zeros((5, 5)); r = np.empty(5)
        A[:3, :3] = M
        for i in range(3):
            A[i, 3] = -n[i]; A[i, 4] = -a[i]; A[3, i] = n[i]; A[4, i] = a[i]
        r[:3] = f; r[3] = rn; r[4] = -qn - BAUM * (a @ qd + b)
        x = gsolve(A, r)
        out[:] = x
        return out
    A = np.zeros((4, 4)); r = np.empty(4)
    A[:3, :3] = M
    for i in range(3):
        A[i, 3] = -(n[i] + kappa * a[i]); A[3, i] = n[i]
    r[:3] = f; r[3] = rn
    x = gsolve(A, r)
    out[:4] = x; out[4] = kappa * x[3]
    return out


@njit(cache=True)
def two_nb(y, p, slip, kappa):
    """返回 [q̈(3), N₊, N₋, λ_R]"""
    q = y[:3].copy(); qd = y[3:].copy()
    M = mass_matrix(q, p); f = f_free(q, qd, p)
    n1, a, b, c1, qA1, qn = _rows(q, qd, p, 1)
    n2, a2, b2, c2, qA2, qn2 = _rows(q, qd, p, -1)
    r1 = -qA1 - 2 * BAUM * (n1 @ qd) - BAUM * BAUM * c1
    r2 = -qA2 - 2 * BAUM * (n2 @ qd) - BAUM * BAUM * c2
    out = np.empty(6)
    if not slip:
        A = np.zeros((6, 6)); r = np.empty(6)
        A[:3, :3] = M
        for i in range(3):
            A[i, 3] = -n1[i]; A[i, 4] = -n2[i]; A[i, 5] = -a[i]
            A[3, i] = n1[i]; A[4, i] = n2[i]; A[5, i] = a[i]
        r[:3] = f; r[3] = r1; r[4] = r2; r[5] = -qn - BAUM * (a @ qd + b)
        out[:] = gsolve(A, r)
        return out
    A = np.zeros((5, 5)); r = np.empty(5)
    A[:3, :3] = M
    for i in range(3):
        A[i, 3] = -(n1[i] + kappa * a[i]); A[i, 4] = -(n2[i] + kappa * a[i])
        A[3, i] = n1[i]; A[4, i] = n2[i]
    r[:3] = f; r[3] = r1; r[4] = r2
    x = gsolve(A, r)
    out[:5] = x; out[5] = kappa * (x[3] + x[4])
    return out


@njit(cache=True)
def flight_nb(y, p):
    q = y[:3].copy(); qd = y[3:].copy()
    return gsolve(mass_matrix(q, p), f_free(q, qd, p))
