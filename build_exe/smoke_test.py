"""无头冒烟测试：把界面里所有会触发重计算/重绘的代码路径跑一遍。

用 os.environ["QT_QPA_PLATFORM"]="offscreen"，不弹窗口，可在任何环境跑。
目的不是看画面，而是抓 Python 层的异常——打包成 exe 后这类异常会被
--windowed 吞掉，只表现为「窗口一闪就没」。

    .venv\\Scripts\\python.exe build_exe\\smoke_test.py
"""

from __future__ import annotations

import os
import sys
import traceback
from pathlib import Path

os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")

ROOT = Path(__file__).resolve().parent.parent
sys.path.insert(0, str(ROOT))

import numpy as np
from PySide6 import QtWidgets

import fdtd_frame
from fdtd_frame import FDTDFrame, SCENES

FAILS: list[str] = []


def check(name, fn):
    try:
        fn()
        print(f"  ok   {name}")
    except Exception:
        FAILS.append(name)
        print(f"  FAIL {name}")
        traceback.print_exc()


def main() -> int:
    app = QtWidgets.QApplication(sys.argv)
    w = FDTDFrame()
    w._timer.stop()          # 自己手动驱动，避免定时器干扰

    def pump(n=3):
        for _ in range(n):
            app.processEvents()

    def run_scene(name):
        def _():
            w.apply_scene(name)
            for _ in range(6):
                w._on_tick()
            pump()
            assert w.image.image is not None
        return _

    print("1) 五个场景各自推进 + 重绘")
    for name in SCENES:
        check(f"场景 {name}", run_scene(name))

    print("2) 显示模式切换")
    def modes():
        w.apply_scene("点源辐射")
        for idx in (1, 0):
            w.mode_box.setCurrentIndex(idx)
            for _ in range(3):
                w._on_tick()
            pump()
    check("瞬时/强度切换", modes)

    print("3) 波长、增益、速度、介电常数、笔刷")
    def knobs():
        for v in (25, 60, 100, 160):
            w.wl_slider.setValue(v)
            w._on_tick()
        for v in (10, 1000):
            w.gain_point.setValue(v)
            w.gain_line.setValue(v)
        for v in (1, 12):
            w.speed_slider.setValue(v)
        for v in (1, 120):
            w.eps_slider.setValue(v)
        for v in (4, 80):
            w.brush_slider.setValue(v)
        pump()
    check("各项滑块极值", knobs)

    print("4) 三种形状 × 实心/空心 × 介质/墙壁 的绘制与撤销")
    def draw_all():
        w.apply_scene("介质平板")
        w._stroke = None
        for layer in ("介质", "墙壁"):
            for shape in ("自由绘制", "矩形", "圆形"):
                for fill in ("实心", "空心"):
                    w.layer_box.setCurrentText(layer)
                    w.shape_box.setCurrentText(shape)
                    w.fill_box.setCurrentText(fill)
                    w._push_undo()
                    w._stroke = {
                        "anchor": (120, 120), "last": (120, 120),
                        "erase": False,
                        "value": w.eps_slider.value() / 10.0,
                        "wall": layer == "墙壁",
                        "base": w.sim.eps.copy(), "base_pec": w.sim.pec.copy(),
                    }
                    if shape == "自由绘制":
                        w._paint_free((160, 160), fdtd_frame.QtCore.Qt.NoModifier)
                        w._paint_free((200, 140), fdtd_frame.QtCore.Qt.ControlModifier)
                    else:
                        w._update_preview((180, 170), fdtd_frame.QtCore.Qt.NoModifier)
                        w._commit_mask(w._shape_mask((180, 170)))
                    w._stroke = None
                    w._preview = None
                    w._refresh_overlay(force=True)
                    w._on_tick()
                    pump()
        # 撤销到底
        for _ in range(fdtd_frame.UNDO_DEPTH + 2):
            w._undo_step()
            pump()
    check("绘制/预览/撤销", draw_all)

    print("5) 叠加规则 + 擦除")
    def overlap():
        w.layer_box.setCurrentText("介质")
        w.shape_box.setCurrentText("矩形")
        for idx in (0, 1):
            w.overlap_box.setCurrentIndex(idx)
            w._push_undo()
            w._stroke = {"anchor": (100, 100), "last": (100, 100), "erase": False,
                         "value": 6.0, "wall": False,
                         "base": w.sim.eps.copy(), "base_pec": w.sim.pec.copy()}
            w._commit_mask(w._rect_mask((100, 100), (220, 200), True))
            w._stroke = None
            w._refresh_overlay(force=True)
            w._on_tick()
            pump()
        # Shift 擦除
        w._push_undo()
        w._stroke = {"anchor": (100, 100), "last": (100, 100), "erase": True,
                     "value": 1.0, "wall": False,
                     "base": w.sim.eps.copy(), "base_pec": w.sim.pec.copy()}
        w._commit_mask(w._rect_mask((100, 100), (160, 160), True))
        w._stroke = None
        w._refresh_overlay(force=True)
    check("重叠规则/擦除", overlap)

    print("6) 激励源增删（右键加源、Shift 删除）")
    def sources():
        w.apply_scene("点源辐射")
        for i in range(4):
            w.sim.add_source("point", i=100 + i * 10, j=200, wavelength=w.wavelength)
        for mode in ("point", "line"):
            w.source_box.setCurrentIndex(0 if mode == "point" else 1)
            w.sim.add_source(mode, i=150, j=150, wavelength=w.wavelength)
        w._refresh_overlay(force=True)
        for _ in range(3):
            w._on_tick()
        assert w.sim.remove_source_near(100, 200)
        w._refresh_overlay(force=True)
        pump()
    check("多源/删源", sources)

    print("7) 清除介质、重置场、暂停")
    def cleanups():
        w._clear_medium()
        w._reset_fields()
        w._toggle_pause()
        w._on_tick()   # 暂停时应当直接返回
        w._toggle_pause()
        w._on_tick()
        pump()
    check("清除/重置/暂停", cleanups)

    print("8) 事件过滤器路径（模拟鼠标坐标换算）")
    def mapping():
        w._scene_to_index(None)
        w._scene_to_index(w.plot.sceneBoundingRect().center())
        w._scene_to_index(w.plot.sceneBoundingRect().center(), interior_only=True)
        fdtd_frame._snap_point((200, 200), (260, 205))
        fdtd_frame._snap_point((200, 200), (200, 200))
        fdtd_frame._level_from_percentile(np.random.rand(50, 50).astype(np.float32), 99.0)
        pump()
    check("坐标/吸附/分位数", mapping)

    w._timer.stop()
    w.close()

    print("\n" + "=" * 50)
    if FAILS:
        print(f"失败 {len(FAILS)} 项: {FAILS}")
        return 1
    print("全部通过：界面代码路径没有 Python 异常")
    return 0


if __name__ == "__main__":
    sys.exit(main())
