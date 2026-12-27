# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""新模型回归测试，使用标准库 unittest 运行。"""

import unittest
from types import SimpleNamespace
from unittest.mock import patch

import numpy as np
from scipy.integrate import solve_ivp

from suitcase import newmodel as NM
from suitcase.sim import Suitcase, rest_state


class NewModelRegressTests(unittest.TestCase):
    def test_single_wheel_lifts_without_painleve(self):
        """单轮法向力降到零后继续腾空。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0 = [0.4831588997047754, -0.0144778528764632, -0.3457070027905028,
              0.7352643189049426, 0.080069355853996, -0.5691371650054144]
        result = NM.simulate(sc, y0, ("slip", +1, +1.0), mu=0.05,
                             t_max=0.06, record=True)

        self.assertNotEqual(result.status, "painleve", result.reason)
        lift = next((t for t, name, _ in result.events if name == "lift"), None)
        self.assertIsNotNone(lift, result.events)
        self.assertAlmostEqual(lift, 0.0533737533, delta=1e-6)
        self.assertTrue(
            any(mode == ("flight",) and abs(times[0] - lift) <= 1e-9
                and times[-1] > lift for times, _, mode in result.traj),
            "离地事件后没有继续积分腾空段",
        )

    def test_two_wheel_unloading_keeps_positive_wheel(self):
        """负轮卸载后由正轮单独支撑。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=2, ey=1)
        y0 = [0.6, 0, 0, -0.2555280140054875, 0, 0]
        result = NM.simulate(sc, y0, ("two-stick",), mu=np.inf, t_max=3.28)

        self.assertNotEqual(result.status, "painleve", result.reason)
        self.assertNotEqual(result.reason, "two-wheel-lift")
        positive_support = [t for t, _, info in result.events
                            if info.get("new", ())[:2] in (("stick", +1), ("slip", +1))]
        self.assertTrue(positive_support, result.events)
        self.assertAlmostEqual(positive_support[0], 3.25277, delta=1e-4)

    def test_impact_inside_a_free_flight_step(self):
        """定位同一步内短暂着地的首次冲击。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0 = [0.2000053879191531, -0.0185632724577131, 0.3125972992781735,
              -0.0014498020693002, 0.1086823582524906, 1.0007258691577313]
        result = NM.simulate(sc, y0, ("flight",), mu=0.8, t_max=0.018,
                             stop_at_impact=True)

        self.assertEqual(result.status, "impact", result.events)
        self.assertAlmostEqual(result.t_end, 0.00637919485, delta=1e-6)

    def test_sym_rejects_asymmetric_loads(self):
        """横向偏移、质量差和额外点质量都禁用镜像。"""
        cases = {
            "横向偏移": Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1.5, ey=0.2),
            "左右质量差": Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1.5, dm=0.05),
            "额外点质量": Suitcase(Fr=1.5, extra=((0.05, 0.0, 0.2, 0.0),)),
        }
        for label, sc in cases.items():
            with self.subTest(偏载=label):
                with self.assertRaises(ValueError):
                    NM.HalfMap(sc, mu=0.8).sym(np.array([0.15, 0.2, -0.1]))

    def test_full_matches_two_mirrored_halves_with_symmetric_load(self):
        """均匀装箱时直接积分与两次镜像结果一致。"""
        mapping = NM.HalfMap(Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1.5), mu=0.8)
        z = np.array([0.15, 0.2, -0.1])
        full = getattr(mapping, "full", None)
        self.assertTrue(callable(full), "缺少 HalfMap.full(z, s=-1)")

        first = mapping.sym(z)
        self.assertIsNotNone(first, "第一次对称半周期映射失败")
        second = mapping.sym(first[0])
        self.assertIsNotNone(second, "第二次对称半周期映射失败")
        result = full(z)
        self.assertIsNotNone(result, "整周期映射失败")
        z_next, info = result
        np.testing.assert_allclose(z_next, second[0], rtol=0, atol=1e-9)
        self.assertAlmostEqual(info["T"], first[1]["T"] + second[1]["T"], delta=1e-9)

    def test_full_integrates_both_sides_with_asymmetric_load(self):
        """偏载时实走两次换轮回到出发侧。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1.5, ey=0.2)
        mapping = NM.HalfMap(sc, mu=0.8)
        full = getattr(mapping, "full", None)
        self.assertTrue(callable(full), "缺少 HalfMap.full(z, s=-1)")

        for support in (-1, +1):
            with self.subTest(出发轮=support):
                z = -support * np.array([0.15, 0.2, -0.1])
                result = full(z, s=support)
                self.assertIsNotNone(result, "偏载箱的整周期映射失败")
                z_next, info = result
                first = NM.simulate(sc, mapping.state(z, support), support, mu=0.8,
                                    t_max=5.0, stop_at_impact=True)
                self.assertEqual(first.status, "impact", first.reason)
                self.assertEqual(first.mode_end[1], -support)
                second = NM.simulate(sc, first.y_end, first.mode_end, mu=0.8,
                                     t_max=5.0, stop_at_impact=True)
                self.assertEqual(second.status, "impact", second.reason)
                self.assertEqual(second.mode_end[1], support)
                np.testing.assert_allclose(z_next, second.y_end[[0, 5, 3]], rtol=0, atol=1e-8)
                self.assertAlmostEqual(info["T"], first.t_end + second.t_end, delta=1e-8)

    def test_grazing_negative_wheel_does_not_penetrate(self):
        """擦地样例可继续，且负轮间隙不小于 −1e-9。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0 = [0.2000053879190724, -0.0185634945756918, 0.3125972992774049,
              -0.0014498020471631, 0.1086823328849896, 1.0007258693637413]
        t_max = 0.018
        p = sc.params()
        wheel = NM._W[-1]
        result = NM.simulate(sc, y0, ("flight",), mu=0.8, t_max=t_max, record=True)
        self.assertTrue(result.traj, "擦地样例没有记录轨迹")
        self.assertAlmostEqual(result.traj[-1][0][-1], t_max, delta=1e-12)
        if not any(name == "graze" for _, name, _ in result.events):
            self.assertEqual(result.status, "tmax", result.reason)
            self.assertTrue(all(mode == ("flight",) for _, _, mode in result.traj), result.events)
            self.assertEqual(result.n_impact, 0)

        def normal_speed(t, y, *_):
            return wheel["gA0"](y[:3], p) @ y[3:]

        normal_speed.direction = 1
        for times, states, mode in result.traj:
            checked_states = states.T
            if times[-1] > times[0]:
                # 从已记录的段首复算，定位步内间隙极小点。只查积分步端点会跳过擦地点。
                replay = solve_ivp(NM.mode_rhs, (times[0], times[-1]), states[:, 0],
                                   args=(p, mode, 0.8), method="DOP853", max_step=0.001,
                                   rtol=1e-12, atol=1e-14, events=normal_speed)
                self.assertTrue(replay.success, replay.message)
                if replay.t_events[0].size:
                    checked_states = np.vstack((checked_states, replay.y_events[0]))
            min_gap = min(wheel["A0"](state[:3], p) for state in checked_states)
            self.assertGreaterEqual(min_gap, -1e-9, f"负轮最小间隙为 {min_gap:.3e}")

    def test_initially_stationary_two_wheel_state_is_settled(self):
        """两轮静止着地时立即落定。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        result = NM.simulate(sc, np.zeros(6), ("two-stick",), mu=0.8, t_max=0.01)

        self.assertEqual(result.status, "settled", result.reason)
        self.assertAlmostEqual(result.t_end, 0, delta=1e-9)

    def test_eta_tip_matches_continuous_height_maximum_on_both_sides(self):
        """两侧倾覆角都与独立求导结果一致。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        angles = {support: NM._eta_tip(sc, support) for support in (-1, +1)}
        for support, angle in angles.items():
            with self.subTest(支撑轮=support):
                self.assertLess(abs(angle - 0.59076095), 1e-6, f"倾覆角为 {angle:.8f}")
        self.assertAlmostEqual(angles[-1], angles[+1], delta=1e-9)

    def test_integration_error_is_not_overturn(self):
        """单轮外倾超过倾覆角时仍报告一般积分错误。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0, support = rest_state(sc, 0.65)
        normal = NM._W[support]["gA0"](y0[:3], sc.params())
        y0[5] = 0.1
        y0[4] = -normal[2] * y0[5] / normal[1]
        self.assertGreater(abs(NM.eta(y0)), 0.59076095)
        self.assertGreater(NM.eta(y0) * NM.eta_dot(y0), 0)

        def fail_integration(fun, t_span, y_start, *args, events=(), **kwargs):
            return SimpleNamespace(
                status=-1, success=False, message="受控积分错误", sol=None,
                t=np.array([t_span[0]]), y=y_start[:, None],
                t_events=[np.empty(0) for _ in events],
                y_events=[np.empty((0, y_start.size)) for _ in events],
            )

        def fail_integration_nb(y, t0, t_max, p, mode, mu, codes, *args, **kwargs):     # 编译版后端的同一替身
            return fail_integration(None, (t0, t_max), np.asarray(y, float), events=codes)

        with patch.object(NM, "solve_ivp", side_effect=fail_integration) as solver, \
                patch.object(NM, "_solve_nb", side_effect=fail_integration_nb) as solver_nb:
            result = NM.simulate(sc, y0, support, mu=0.8, t_max=1.0)

        self.assertTrue(solver.called or solver_nb.called)
        self.assertEqual(result.status, "error", (result.kind, result.reason))

    def test_switch_limit_preserves_terminal_fields(self):
        """用完一次切换额度后保留停止状态、模式和时间。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0, support = rest_state(sc, 0.3)   # 0.6 会先翻倒，改用 0.3
        result = NM.simulate(sc, y0, support, mu=0.8, t_max=15.0, max_switch=1)

        self.assertEqual(result.status, "max_switch", result.reason)
        missing = [name for name in ("y_end", "t_end", "mode_end") if getattr(result, name) is None]
        self.assertFalse(missing, f"终止字段为空：{missing}")
        self.assertTrue(result.mode_end, "终止模式为空")
        self.assertGreater(result.t_end, 0)
        self.assertAlmostEqual(result.t_end, result.events[-1][0], delta=1e-9)

    def test_tip_preserves_terminal_time(self):
        """翻倒终止时保存事件时间。翻倒只用"重心越过支撑轴"：终止于静态倾覆角。"""
        sc = Suitcase(**NM.REAL, Fr=4)
        y0, support = rest_state(sc, 0.6)
        result = NM.simulate(sc, y0, support, mu=0.8, t_max=15.0)

        self.assertEqual((result.status, result.kind), ("overturn", "tip"))
        self.assertIsNotNone(result.t_end)
        self.assertAlmostEqual(result.t_end, result.events[-1][0], delta=1e-9)
        side = -int(np.sign(result.eta_end))
        self.assertAlmostEqual(abs(result.eta_end), NM._eta_tip(sc, side), delta=1e-6)

    def test_sym_rejects_section_motion_toward_ground(self):
        """拒绝非支撑轮朝地面运动的截面初值。"""
        mapping = NM.HalfMap(Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1.5), mu=0.8)
        result = mapping.sym(np.array([0.3, -0.2, 0.4]))

        if result is not None:
            self.fail(f"截面入口被接受，半周期 T={result[1]['T']:.3g}")

    def test_two_wheel_sliding_records_no_zero_amplitudes(self):
        """两轮滑动时跳过零侧倾峰值。"""
        sc = Suitcase(**dict(NM.REAL, rw=NM.REAL_RW), Fr=1)
        y0 = [0.2, 0, 0, 0.2, 0, 0]
        result = NM.simulate(sc, y0, ("two-slip", +1.0), mu=0.05, t_max=0.2)

        self.assertEqual(result.status, "tmax", result.reason)
        zero_amps = [float(amp) for amp in result.amps if abs(amp) < 1e-12]
        self.assertFalse(zero_amps, f"记录到零侧倾峰值：{zero_amps}")
