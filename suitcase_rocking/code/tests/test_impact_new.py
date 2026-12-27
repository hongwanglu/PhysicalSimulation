# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""第 6 节冲击回归。可在项目根目录用 unittest discover 运行。"""

import unittest

import numpy as np

from tests.ref_rho_landing import impact_parts
from suitcase import _generated as G, sim
from suitcase.contact import uh_norm
from suitcase.impact_new import _Contact, _Single, _solve_single, _truncate, impact, routh


class ImpactTests(unittest.TestCase):
    def test_original_aluminium_first_swaps(self):
        largest = 0.0
        count = 0
        for fr in np.linspace(1.0, 5.0, 8):
            sc = sim.Suitcase(Fr=fr, rho=0.83)
            p = sc.params()
            for theta in np.linspace(0.1, 0.8, 25):
                start, old = sim.rest_state(sc, theta, p)
                run = sim.simulate(sc, start, old, max_impacts=1, record=True,
                                   rtol=1e-12, atol=1e-14, p=p)
                self.assertEqual(run.status, 'max_impacts', (fr, theta))
                before = run.traj[0][1][:, -1]
                qd, info = impact(before, p, -old, old, np.inf, sc.rho)
                self.assertTrue(info['ok'], (fr, theta, info))
                self.assertEqual((info['branch'], info['s'], info['binding']), ('swap', 1.0, None))
                reference = sim.impact(before, p, -old, sc.rho)[3:]
                largest = max(largest, np.max(abs(qd - reference)))
                count += 1
        print(f'\n铝框换轮 {count}/200，最大速度分量差 {largest:.3e}')
        self.assertEqual(count, 200)
        self.assertLess(largest, 1e-10)

    def test_routh_sticking_matches_terminal_system(self):
        sc = sim.Suitcase(Fr=2.4, rw=0.22, rho=0.83, sy=0.7, sa=1.0, sn=0.3)
        p = sc.params()
        largest = 0.0
        count = 0
        for landing in (-1, 1):
            wheel, old = sim._W[landing], sim._W[-landing]
            for phi in np.linspace(-0.35, 0.35, 9):
                q = np.array([phi, 0.0, 0.0])
                cos_eta = uh_norm(q, p)
                n = wheel['gA0'](q, p)
                t = -wheel['a'](q, p) / cos_eta
                t0 = -wheel['b'](q, p) / cos_eta
                jac = np.stack((n, t))
                v = np.linalg.solve(np.vstack((jac, old['gA0'](q, p))), [-1.4, -t0, 0.0])
                u = wheel['pos'](q, p)
                u /= np.linalg.norm(u)
                mass, K = G.mass_matrix(q, p), G.ang_mom_matrix(q, p)
                C = -(1 - sc.rho) * (u @ K @ v)
                b = mass @ np.linalg.solve(K, u)
                ref = np.linalg.solve(
                    np.block([[mass, -jac.T], [jac, np.zeros((2, 2))]]),
                    np.r_[mass @ v + b * C, 0.0, -t0],
                )
                self.assertGreater(ref[3], 0.0)
                self.assertLess(abs(ref[4]), 0.8 * ref[3])
                out = impact_parts(np.r_[q, v], p, landing, sc.rho, 0.8, passive=False)
                self.assertEqual(out['info'], 'rho-stick')
                actual, info = routh(q, v, p, landing, 0.8, C)
                self.assertTrue(info['ok'], info)
                self.assertEqual([item['mode'] for item in info['segments']], ['stick'])
                result = np.r_[actual, info['Ln'], info['Lt']]
                largest = max(largest, np.max(abs(result - ref)), np.max(abs(actual - out['qd_new'])))
                count += 1
        print(f'\n全程粘滞 {count}/18，最大速度或冲量分量差 {largest:.3e}')
        self.assertLess(largest, 1e-12)

    def test_two_wheels_stick_at_zero_belt_speed(self):
        p = sim.Suitcase(Fr=0.0).params()
        y = np.array([0.0, 0.0, 0.0, 0.0, 1.0, 0.0])
        qd, info = impact(y, p, +1, None, 0.8, 0.83)
        self.assertTrue(info['ok'], info)
        self.assertEqual((info['branch'], info['C']), ('two', 0.0))
        np.testing.assert_allclose(qd, 0.0, atol=1e-12)
        self.assertAlmostEqual(info['wheels'][+1]['Ln'], info['wheels'][-1]['Ln'])
        self.assertTrue(all(w['Ln'] > 0.0 for w in info['wheels'].values()))
        self.assertAlmostEqual(info['W_tot'], -0.5 * G.mass_matrix(y[:3], p)[1, 1])

    def test_two_wheel_boundary_deduplicates(self):
        p = sim.Suitcase(Fr=0.0).params()
        q = np.zeros(3)
        n = sim._W[1]['gA0'](q, p)
        qd = -np.linalg.solve(G.mass_matrix(q, p), n)
        actual, info = impact(np.r_[q, qd], p, 1, None, 0.8, 0.83)
        self.assertTrue(info['ok'], info)
        self.assertEqual(info['branch'], 'two')
        self.assertAlmostEqual(info['wheels'][1]['Ln'], 1.0)
        self.assertAlmostEqual(info['wheels'][-1]['Ln'], 0.0)
        np.testing.assert_allclose(actual, 0.0, atol=1e-12)

    def test_routh_reverses_when_sticking_outside_cone(self):
        v = np.array([-77 / 72, 0.5, 0.0])
        data = _Single(v[0], v[1], np.array([[1.0, 0.25, 0.0], [0.25, 1.0, -2.0],
                                              [0.0, 0.0, 1.0]]),
                       1.0, 0.25, 1.0, 0.0, -2.0)
        result, reason = _solve_single(data, v, mu=0.5, C=1.0)
        self.assertIsNone(reason)
        qd, normal, lateral, segments = result
        self.assertAlmostEqual(normal, 1.0)
        self.assertAlmostEqual(lateral, 5 / 18)
        self.assertAlmostEqual(segments[0]['p_end'], 2 / 9)
        self.assertEqual([part['sigma'] for part in segments], [1.0, -1.0])
        self.assertAlmostEqual(qd[0], 0.0)

    def test_routh_negative_normal_slope_then_stick(self):
        # 滑动段 dv_n/dp<0 但滑速先过零，不是 jam。
        # σ=+1：dv_n/dp=1−0.9·2=−0.8，v_s 在 p=2/1.1 过零；之后 |k|=0.9≤μ 粘住，dv_n/dp=1−0.81=0.19。
        data = _Single(-1.0, 2.0, np.eye(3), 1.0, 0.9, 1.0, 0.0, 0.0)
        result, reason = _solve_single(data, np.zeros(3), mu=2.0, C=0.0)
        self.assertIsNone(reason)
        _, normal, lateral, segments = result
        p_stop = 2.0 / 1.1
        vn_stop = -1.0 - 0.8 * p_stop
        self.assertAlmostEqual(segments[0]['p_end'], p_stop)
        self.assertEqual([part['mode'] for part in segments], ['slip', 'stick'])
        self.assertAlmostEqual(normal, p_stop - vn_stop / 0.19)
        self.assertAlmostEqual(lateral, -2.0 * p_stop - 0.9 * (normal - p_stop))

    def test_normal_impulse_boundary_turns_off_couple(self):
        v = np.array([-1.0, 0.0, 0.0])
        vel = np.array([[1.0, 0.0, 1.0], [0.0, 1.0, 0.0], [0.0, 0.0, 1.0]])
        data = _Single(-1.0, 0.0, vel, 1.0, 0.0, 1.0, 1.0, 0.0)
        result, reason, scale, binding, warning = _truncate(data, v, 0.8, 2.0, None)
        self.assertEqual((reason, scale, binding, warning), (None, 0.0, 'A', False))
        self.assertEqual(result[1], 1.0)

    def test_truncation_finds_feasible_interval_between_grid_points(self):
        v = np.array([-1.0, 0.0, 0.0])
        offset = -0.324
        vel = np.array([[1.0, 0.4, 0.0], [0.4, 1.0, 1.0],
                        [offset, -1.0 + 0.4 * offset, -0.5]])
        data = _Single(-1.0, 0.0, vel, 1.0, 0.4, 1.0, 0.0, 1.0)
        old = _Contact(np.array([0.0, 0.0, 1.0]), np.zeros(3), 0.0, np.zeros(3))
        result, reason, scale, binding, warning = _truncate(data, v, 0.2, -0.8, old)
        self.assertEqual((reason, binding, warning), (None, 'B', True))
        expected = (offset + 0.4 / 0.84 + 1e-9) / (0.8 * (1 / 0.84 - 0.5))
        self.assertAlmostEqual(scale, expected, places=11)
        self.assertAlmostEqual(result[0][2], -1e-9, places=11)

    def test_failure_returns_preimpact_velocity(self):
        p = sim.Suitcase().params()
        y = np.array([0.0, 0.0, 0.0, 0.1, -1.0, 0.0])
        v, info = impact(y, p, 1, -1, 0.8, 0.83)
        self.assertFalse(info['ok'])
        self.assertEqual(info['reason'], 'not-approaching')
        np.testing.assert_array_equal(v, y[3:])


if __name__ == '__main__':
    unittest.main()
