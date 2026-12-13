"""二维电磁波传播（FDTD）交互界面。

可以单独运行看效果::

    python fdtd_frame.py

也可以被主程序 Physical_Simulation.py 调起来放进 "电动力学" 菜单。
"""

from __future__ import annotations

import math
import sys
import time
from collections import deque

import numpy as np
from PySide6 import QtCore, QtWidgets
import pyqtgraph as pg

from fdtd_core import FDTD2D

# 网格与物理单位：1 格 = 1 mm，光速 2.9979e8 m/s
DX_MM = 1.0
C_LIGHT = 2.9979e8

SCENES = ["点源辐射", "双缝干涉", "单缝衍射", "介质平板", "介质透镜"]
SHAPES = ["自由绘制", "矩形", "圆形"]
FILLS = ["实心", "空心"]
LAYERS = ["介质", "墙壁"]

# 介电常数的颜色：1.5 是浅黄，12 是深琥珀
EPS_LO = np.array([255, 246, 205], dtype=np.float32)
EPS_HI = np.array([168, 92, 0], dtype=np.float32)
EPS_SPAN = 10.5  # 1.5 -> 12
EPS_EDGE_COLOR = (255, 205, 40, 235)
PREVIEW_FILL = (80, 220, 255, 110)
PREVIEW_EDGE = (0, 190, 255, 255)
ERASE_PREVIEW_EDGE = (255, 255, 255, 220)
WALL_PREVIEW_FILL = (120, 120, 130, 130)
WALL_PREVIEW_EDGE = (200, 200, 210, 255)

UNDO_DEPTH = 3


def _diverging_colormap():
    """蓝-白-红发散色标，零场是白色，正负场一眼能分开。"""
    pos = np.array([0.0, 0.25, 0.5, 0.75, 1.0])
    colors = np.array(
        [
            [10, 30, 120, 255],
            [95, 155, 235, 255],
            [255, 255, 255, 255],
            [240, 140, 95, 255],
            [130, 15, 15, 255],
        ],
        dtype=np.ubyte,
    )
    return pg.ColorMap(pos, colors)


def _sequential_colormap():
    """强度图用的顺序色标，黑→紫红→橙→白，零强度是黑的。"""
    pos = np.array([0.0, 0.25, 0.5, 0.78, 1.0])
    colors = np.array(
        [
            [4, 4, 10, 255],
            [90, 10, 80, 255],
            [205, 55, 30, 255],
            [250, 175, 50, 255],
            [255, 250, 225, 255],
        ],
        dtype=np.ubyte,
    )
    return pg.ColorMap(pos, colors)


def _level_from_percentile(arr, pct, stride=3):
    """用降采样后的分位数定显示标尺，避开驻波腹点把整幅图压黑。"""
    sub = np.abs(arr[::stride, ::stride])
    return max(float(np.percentile(sub, pct)), 1e-9)


def _erode_mask(mask):
    """四邻域腐蚀一次，配合原图就能取出区域边缘。"""
    out = mask.copy()
    out[1:, :] &= mask[:-1, :]
    out[:-1, :] &= mask[1:, :]
    out[:, 1:] &= mask[:, :-1]
    out[:, :-1] &= mask[:, 1:]
    return out


def _stamp_marker(rgba, ci, cj, radius=8):
    """白圈加实心黑点，标记激励源。"""
    nx, ny = rgba.shape[0], rgba.shape[1]
    x0, x1 = max(0, ci - radius - 1), min(nx, ci + radius + 2)
    y0, y1 = max(0, cj - radius - 1), min(ny, cj + radius + 2)
    if x1 <= x0 or y1 <= y0:
        return
    ii, jj = np.ogrid[x0:x1, y0:y1]
    d2 = (ii - ci) ** 2 + (jj - cj) ** 2
    ring = (d2 <= radius * radius) & (d2 >= (radius - 2.2) ** 2)
    dot = d2 <= 4.0
    sub = rgba[x0:x1, y0:y1]
    sub[ring] = (255, 255, 255, 255)
    sub[dot] = (0, 0, 0, 255)
    rgba[x0:x1, y0:y1] = sub


def _snap_point(anchor, idx, threshold_deg=8.0):
    """角度接近水平、垂直或 45 度时吸附，其余情况保持任意方向。"""
    di = idx[0] - anchor[0]
    dj = idx[1] - anchor[1]
    if di == 0 and dj == 0:
        return idx
    ang = math.degrees(math.atan2(dj, di))
    for target in (0.0, 45.0, 90.0, 135.0, 180.0, -135.0, -90.0, -45.0):
        diff = (ang - target + 180.0) % 360.0 - 180.0
        if abs(diff) <= threshold_deg:
            r = math.hypot(di, dj)
            rad = math.radians(target)
            return (int(round(anchor[0] + r * math.cos(rad))),
                    int(round(anchor[1] + r * math.sin(rad))))
    return idx


class FDTDFrame(QtWidgets.QWidget):
    """左侧场分布 + 右侧控制面板。"""

    def __init__(self, parent=None):
        super().__init__(parent)

        self.nx = 400
        self.ny = 400
        self.sim = FDTD2D(self.nx, self.ny, pml=20, cfl=0.95, pml_strength=2.5)
        self.scene_name = SCENES[0]
        self.wavelength = 100.0  # 以格点数计
        self.display_mode = "instant"
        self.paused = False
        self.steps_per_frame = 4
        self.shape = SHAPES[0]
        self.filled = True
        self.layer = LAYERS[0]
        self.overlap_mode = "new"
        self._levels_hi = 1.0
        self._stroke = None
        self._preview = None
        self._preview_erase = False
        self._preview_wall = False
        self.overlap_mode = "new"
        self._last_overlay_t = 0.0
        self._frame_count = 0
        self._fps_t = time.time()
        self._undo = deque(maxlen=UNDO_DEPTH)
        self._restoring = False

        self._build_ui()
        self.apply_scene(SCENES[0])

        self._timer = QtCore.QTimer(self)
        self._timer.timeout.connect(self._on_tick)
        self._timer.start(10)

    # ------------------------------------------------------------------ 界面
    def _build_ui(self):
        self.setMinimumSize(880, 640)
        root = QtWidgets.QHBoxLayout(self)
        root.setContentsMargins(6, 6, 6, 6)

        # 左：图像
        self.view = pg.GraphicsLayoutWidget()
        self.plot = self.view.addPlot()
        self.plot.setAspectLocked(True)
        self.plot.hideAxis("left")
        self.plot.hideAxis("bottom")
        self.plot.invertY(True)
        self.plot.setMenuEnabled(False)
        # 左键要用来画介质，视框不能再响应拖动
        self.plot.getViewBox().setMouseEnabled(x=False, y=False)

        # 不要调用 setRect：图像还没有数据时它会附带一个按比例放大的变换，
        # 结果图被摆到 (0,0)-(160000,160000)，视框范围和鼠标坐标全乱。
        self.image = pg.ImageItem()
        self.image.setColorMap(_diverging_colormap())
        self.plot.addItem(self.image)

        self.overlay = pg.ImageItem()
        self.overlay.setZValue(10)
        self.plot.addItem(self.overlay)

        root.addWidget(self.view, 1)

        # 右：控制面板
        panel = QtWidgets.QWidget()
        panel.setFixedWidth(252)
        col = QtWidgets.QVBoxLayout(panel)
        col.setSpacing(4)

        col.addWidget(self._label("<b>场景</b>"))
        self.scene_box = QtWidgets.QComboBox()
        self.scene_box.addItems(SCENES)
        self.scene_box.currentTextChanged.connect(self._on_scene_changed)
        col.addWidget(self.scene_box)

        col.addWidget(self._label("<b>波长 / 频率</b>"))
        self.wl_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.wl_slider.setRange(25, 160)
        self.wl_slider.setValue(int(self.wavelength))
        self.wl_slider.sliderPressed.connect(self._push_undo)
        self.wl_slider.valueChanged.connect(self._on_wavelength)
        self.wl_spin = QtWidgets.QSpinBox()
        self.wl_spin.setRange(25, 160)
        self.wl_spin.setValue(int(self.wavelength))
        self.wl_spin.setSuffix(" 格")
        self.wl_spin.valueChanged.connect(self._on_wavelength_spin)
        col.addLayout(self._slider_row(self.wl_slider, self.wl_spin))
        self.wl_label = self._label("")
        col.addWidget(self.wl_label)

        col.addWidget(self._label("<b>显示</b>"))
        self.mode_box = QtWidgets.QComboBox()
        self.mode_box.addItems(["瞬时电场 Ez", "时间平均强度"])
        self.mode_box.currentIndexChanged.connect(self._on_mode)
        col.addWidget(self.mode_box)

        col.addWidget(self._label("<b>绘制</b>"))
        grid = QtWidgets.QGridLayout()
        grid.setSpacing(3)
        self.layer_box = QtWidgets.QComboBox()
        self.layer_box.addItems(LAYERS)
        self.layer_box.currentTextChanged.connect(self._on_layer)
        grid.addWidget(self.layer_box, 0, 0)
        self.shape_box = QtWidgets.QComboBox()
        self.shape_box.addItems(SHAPES)
        self.shape_box.currentTextChanged.connect(self._on_shape)
        grid.addWidget(self.shape_box, 0, 1)
        self.fill_box = QtWidgets.QComboBox()
        self.fill_box.addItems(FILLS)
        self.fill_box.currentTextChanged.connect(self._on_fill)
        grid.addWidget(self.fill_box, 1, 0)
        col.addLayout(grid)

        overlap_row = QtWidgets.QHBoxLayout()
        overlap_row.setSpacing(4)
        overlap_row.addWidget(self._label("重叠时"))
        self.overlap_box = QtWidgets.QComboBox()
        self.overlap_box.addItems(["用新值覆盖", "保留原来的"])
        self.overlap_box.currentIndexChanged.connect(self._on_overlap)
        overlap_row.addWidget(self.overlap_box, 1)
        col.addLayout(overlap_row)

        self.eps_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.eps_slider.setRange(1, 120)  # 数值 = 显示值 × 10
        self.eps_slider.setValue(40)
        self.eps_slider.valueChanged.connect(self._on_eps)
        self.eps_spin = QtWidgets.QDoubleSpinBox()
        self.eps_spin.setRange(0.1, 12.0)
        self.eps_spin.setDecimals(1)
        self.eps_spin.setSingleStep(0.1)
        self.eps_spin.setValue(4.0)
        self.eps_spin.valueChanged.connect(self._on_eps_spin)
        col.addLayout(self._slider_row(self.eps_slider, self.eps_spin))
        self.eps_label = self._label("介电常数（墙壁笔刷下不生效）")
        col.addWidget(self.eps_label)

        self.brush_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.brush_slider.setRange(4, 80)
        self.brush_slider.setValue(20)
        self.brush_slider.valueChanged.connect(self._on_brush)
        self.brush_spin = QtWidgets.QSpinBox()
        self.brush_spin.setRange(4, 80)
        self.brush_spin.setValue(20)
        self.brush_spin.setSuffix(" 格")
        self.brush_spin.valueChanged.connect(self._on_brush_spin)
        col.addLayout(self._slider_row(self.brush_slider, self.brush_spin))
        self.brush_label = self._label("笔刷半径 / 墙壁厚度")
        col.addWidget(self.brush_label)

        col.addWidget(self._label("<b>激励源</b>"))
        self.source_box = QtWidgets.QComboBox()
        self.source_box.addItems(["点源", "线源"])
        col.addWidget(self.source_box)
        gains = QtWidgets.QHBoxLayout()
        gains.setSpacing(4)
        self.gain_point = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.gain_point.setRange(10, 1000)
        self.gain_point.setValue(100)
        self.gain_point.valueChanged.connect(self._on_gain)
        gains.addWidget(self.gain_point, 1)
        self.gain_point_spin = QtWidgets.QDoubleSpinBox()
        self.gain_point_spin.setRange(0.1, 10.0)
        self.gain_point_spin.setDecimals(2)
        self.gain_point_spin.setSingleStep(0.1)
        self.gain_point_spin.setValue(1.0)
        self.gain_point_spin.valueChanged.connect(self._on_gain_spin)
        gains.addWidget(self.gain_point_spin)
        self._style_spin(self.gain_point_spin)
        col.addLayout(gains)

        gains2 = QtWidgets.QHBoxLayout()
        gains2.setSpacing(4)
        self.gain_line = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.gain_line.setRange(10, 1000)
        self.gain_line.setValue(100)
        self.gain_line.valueChanged.connect(self._on_gain)
        gains2.addWidget(self.gain_line, 1)
        self.gain_line_spin = QtWidgets.QDoubleSpinBox()
        self.gain_line_spin.setRange(0.1, 10.0)
        self.gain_line_spin.setDecimals(2)
        self.gain_line_spin.setSingleStep(0.1)
        self.gain_line_spin.setValue(1.0)
        self.gain_line_spin.valueChanged.connect(self._on_gain_spin)
        gains2.addWidget(self.gain_line_spin)
        self._style_spin(self.gain_line_spin)
        col.addLayout(gains2)
        self.gain_label = self._label("点源 ×1.00   线源 ×1.00")
        col.addWidget(self.gain_label)

        col.addWidget(self._label("<b>速度</b>"))
        self.speed_slider = QtWidgets.QSlider(QtCore.Qt.Horizontal)
        self.speed_slider.setRange(1, 12)
        self.speed_slider.setValue(self.steps_per_frame)
        self.speed_slider.valueChanged.connect(self._on_speed)
        self.speed_spin = QtWidgets.QSpinBox()
        self.speed_spin.setRange(1, 12)
        self.speed_spin.setValue(self.steps_per_frame)
        self.speed_spin.setSuffix(" 步/帧")
        self.speed_spin.valueChanged.connect(self._on_speed_spin)
        col.addLayout(self._slider_row(self.speed_slider, self.speed_spin))

        row = QtWidgets.QHBoxLayout()
        row.setSpacing(4)
        self.pause_btn = QtWidgets.QPushButton("暂停")
        self.pause_btn.clicked.connect(self._toggle_pause)
        row.addWidget(self.pause_btn)
        reset_btn = QtWidgets.QPushButton("重置场")
        reset_btn.clicked.connect(self._reset_fields)
        row.addWidget(reset_btn)
        col.addLayout(row)

        row2 = QtWidgets.QHBoxLayout()
        row2.setSpacing(4)
        self.undo_btn = QtWidgets.QPushButton("撤销")
        self.undo_btn.setEnabled(False)
        self.undo_btn.clicked.connect(self._undo_step)
        row2.addWidget(self.undo_btn)
        clear_btn = QtWidgets.QPushButton("清除介质")
        clear_btn.clicked.connect(self._clear_medium)
        row2.addWidget(clear_btn)
        col.addLayout(row2)

        col.addStretch(1)
        self.status = self._label("")
        col.addWidget(self.status)
        self.note = self._label("")
        self.note.setStyleSheet("color: #0a6;")
        self.note.setWordWrap(True)
        col.addWidget(self.note)

        hint = self._label(
            "左键画，Shift 擦，右键加源。\nCtrl 画直线（近水平/垂直/45°吸附）。\n滑块右边的数字框可以直接输入数值。"
        )
        hint.setWordWrap(True)
        hint.setStyleSheet("color: #666; font-size: 11px;")
        col.addWidget(hint)

        root.addWidget(panel)

        # 鼠标事件直接过滤视口，比 pyqtgraph 的信号更好控制按下/拖动/松开
        viewport = self.view.viewport()
        viewport.setMouseTracking(True)
        viewport.installEventFilter(self)

        self._on_wavelength(self.wl_slider.value())
        self._refresh_overlay(force=True)

    @staticmethod
    def _label(text):
        lab = QtWidgets.QLabel(text)
        lab.setWordWrap(False)
        return lab

    @staticmethod
    def _style_spin(spin):
        spin.setFixedWidth(72)
        spin.setButtonSymbols(QtWidgets.QAbstractSpinBox.NoButtons)
        spin.setAlignment(QtCore.Qt.AlignRight)

    @classmethod
    def _slider_row(cls, slider, spin):
        """滑块和数字框并排：拖也能调，直接输数值也能调。"""
        row = QtWidgets.QHBoxLayout()
        row.setSpacing(4)
        row.addWidget(slider, 1)
        cls._style_spin(spin)
        row.addWidget(spin)
        return row

    # ------------------------------------------------------------------ 撤销
    def _snapshot(self):
        return {
            "eps": self.sim.eps.copy(),
            "pec": self.sim.pec.copy(),
            "sources": [dict(s) for s in self.sim.sources],
            "wavelength": self.wavelength,
            "display": self.display_mode,
            "scene": self.scene_name,
            "gains": dict(self.sim.source_gain),
        }

    def _push_undo(self, *_):
        if self._restoring:
            return
        self._undo.append(self._snapshot())
        self._update_undo_btn()

    def _update_undo_btn(self):
        try:
            self.undo_btn.setEnabled(len(self._undo) > 0)
            self.undo_btn.setText(f"撤销({len(self._undo)})")
        except Exception:
            pass

    def _undo_step(self):
        if not self._undo:
            return
        st = self._undo.pop()
        self._restoring = True
        try:
            sim = self.sim
            sim.eps[:] = st["eps"]
            sim.ce[:] = sim.dt / st["eps"]
            sim.pec[:] = st["pec"]
            sim.sources = [dict(s) for s in st["sources"]]
            sim.source_gain.update(st["gains"])

            self.wavelength = st["wavelength"]
            sim.set_wavelength(self.wavelength)
            self.wl_slider.blockSignals(True)
            self.wl_spin.blockSignals(True)
            self.wl_slider.setValue(int(self.wavelength))
            self.wl_spin.setValue(int(self.wavelength))
            self.wl_slider.blockSignals(False)
            self.wl_spin.blockSignals(False)
            self._update_wl_label()

            self.display_mode = st["display"]
            self.mode_box.blockSignals(True)
            self.mode_box.setCurrentIndex(0 if self.display_mode == "instant" else 1)
            self.mode_box.blockSignals(False)
            self.image.setColorMap(
                _diverging_colormap() if self.display_mode == "instant" else _sequential_colormap()
            )

            self.scene_name = st["scene"]
            self.scene_box.blockSignals(True)
            self.scene_box.setCurrentText(st["scene"])
            self.scene_box.blockSignals(False)

            self.gain_point.blockSignals(True)
            self.gain_line.blockSignals(True)
            self.gain_point_spin.blockSignals(True)
            self.gain_line_spin.blockSignals(True)
            self.gain_point.setValue(int(round(sim.source_gain["point"] * 100)))
            self.gain_line.setValue(int(round(sim.source_gain["line"] * 100)))
            self.gain_point_spin.setValue(sim.source_gain["point"])
            self.gain_line_spin.setValue(sim.source_gain["line"])
            self.gain_point.blockSignals(False)
            self.gain_line.blockSignals(False)
            self.gain_point_spin.blockSignals(False)
            self.gain_line_spin.blockSignals(False)
            self._update_gain_label()

            self._stroke = None
            self._preview = None
            self._refresh_overlay(force=True)
            self.note.setText("已撤销一步")
        finally:
            self._restoring = False
            self._update_undo_btn()

    # ------------------------------------------------------------------ 场景
    def _on_scene_changed(self, name):
        if self._restoring:
            return
        self._push_undo()
        self.apply_scene(name)

    def apply_scene(self, name):
        self.scene_name = name
        sim = self.sim
        sim.reset_fields(keep_medium=False)
        sim.clear_sources()

        if name == "点源辐射":
            sim.set_source("point", i=self.nx // 2, j=self.ny // 2,
                           wavelength=self.wavelength, amplitude=1.0)
        elif name == "双缝干涉":
            wall_x = int(self.nx * 0.38)
            sim.set_pec_box(wall_x, wall_x + 6, 0, self.ny)
            for cy in (int(self.ny * 0.33), int(self.ny * 0.67)):
                sim.set_pec_box(wall_x, wall_x + 6, cy - 10, cy + 10, False)
            sim.set_source("line", i=int(self.nx * 0.10), wavelength=self.wavelength)
        elif name == "单缝衍射":
            wall_x = int(self.nx * 0.38)
            sim.set_pec_box(wall_x, wall_x + 6, 0, self.ny)
            sim.set_pec_box(wall_x, wall_x + 6, self.ny // 2 - 10, self.ny // 2 + 10, False)
            sim.set_source("line", i=int(self.nx * 0.10), wavelength=self.wavelength)
        elif name == "介质平板":
            x0 = int(self.nx * 0.60)
            sim.set_eps_box(x0, x0 + 40, 0, self.ny, 4.0)
            sim.set_source("line", i=int(self.nx * 0.20), wavelength=self.wavelength)
        elif name == "介质透镜":
            sim.set_eps_gradient(int(self.nx * 0.50), self.ny // 2, 70, 4.0, 1.0)
            sim.set_source("line", i=int(self.nx * 0.15), wavelength=self.wavelength)

        self._preview = None
        self._stroke = None
        self._refresh_overlay(force=True)

    # ------------------------------------------------------------------ 回调
    def _update_wl_label(self):
        f_ghz = C_LIGHT / (self.wavelength * DX_MM * 1e-3) / 1e9
        self.wl_label.setText(
            f"λ = {self.wavelength:.0f} 格 = {self.wavelength * DX_MM:.0f} mm   f ≈ {f_ghz:.2f} GHz"
        )

    def _on_wavelength(self, value):
        self.wavelength = float(value)
        self.wl_spin.blockSignals(True)
        self.wl_spin.setValue(int(value))
        self.wl_spin.blockSignals(False)
        self._update_wl_label()
        self.sim.set_wavelength(self.wavelength)

    def _on_mode(self, index):
        self._push_undo()
        self.display_mode = "instant" if index == 0 else "intensity"
        self.image.setColorMap(
            _diverging_colormap() if index == 0 else _sequential_colormap()
        )
        self._levels_hi = 0.05

    def _on_eps(self, value):
        self.eps_spin.blockSignals(True)
        self.eps_spin.setValue(value / 10.0)
        self.eps_spin.blockSignals(False)

    def _on_eps_spin(self, value):
        self.eps_slider.blockSignals(True)
        self.eps_slider.setValue(int(round(value * 10)))
        self.eps_slider.blockSignals(False)

    def _on_brush(self, value):
        self.brush_spin.blockSignals(True)
        self.brush_spin.setValue(int(value))
        self.brush_spin.blockSignals(False)

    def _on_brush_spin(self, value):
        self.brush_slider.blockSignals(True)
        self.brush_slider.setValue(int(value))
        self.brush_slider.blockSignals(False)

    def _on_gain(self, *_):
        self.gain_point_spin.blockSignals(True)
        self.gain_line_spin.blockSignals(True)
        self.gain_point_spin.setValue(self.gain_point.value() / 100.0)
        self.gain_line_spin.setValue(self.gain_line.value() / 100.0)
        self.gain_point_spin.blockSignals(False)
        self.gain_line_spin.blockSignals(False)
        self.sim.set_source_gain("point", self.gain_point.value() / 100.0)
        self.sim.set_source_gain("line", self.gain_line.value() / 100.0)
        self._update_gain_label()

    def _on_gain_spin(self, *_):
        self.gain_point.blockSignals(True)
        self.gain_line.blockSignals(True)
        self.gain_point.setValue(int(round(self.gain_point_spin.value() * 100)))
        self.gain_line.setValue(int(round(self.gain_line_spin.value() * 100)))
        self.gain_point.blockSignals(False)
        self.gain_line.blockSignals(False)
        self._on_gain()

    def _update_gain_label(self):
        self.gain_label.setText(
            f"点源 ×{self.sim.source_gain['point']:.2f}   "
            f"线源 ×{self.sim.source_gain['line']:.2f}"
        )

    def _on_overlap(self, index):
        self.overlap_mode = "new" if index == 0 else "old"

    def _on_layer(self, name):
        self.layer = name
        self.eps_slider.setEnabled(name == "介质")
        self.eps_spin.setEnabled(name == "介质")

    def _on_shape(self, name):
        self.shape = name
        self._preview = None
        self._stroke = None
        self._refresh_overlay(force=True)

    def _on_fill(self, name):
        self.filled = name == "实心"

    def _on_speed(self, value):
        self.steps_per_frame = int(value)
        self.speed_spin.blockSignals(True)
        self.speed_spin.setValue(int(value))
        self.speed_spin.blockSignals(False)

    def _on_speed_spin(self, value):
        self.speed_slider.blockSignals(True)
        self.speed_slider.setValue(int(value))
        self.speed_slider.blockSignals(False)
        self.steps_per_frame = int(value)

    def _on_wavelength_spin(self, value):
        self.wl_slider.blockSignals(True)
        self.wl_slider.setValue(int(value))
        self.wl_slider.blockSignals(False)
        self._on_wavelength(int(value))

    def _toggle_pause(self):
        self.paused = not self.paused
        self.pause_btn.setText("继续" if self.paused else "暂停")

    def _reset_fields(self):
        self._push_undo()
        self.apply_scene(self.scene_name)
        self.note.setText("已重置到场景初始状态")

    def _clear_medium(self):
        self._push_undo()
        self.sim.reset_medium()
        self._refresh_overlay(force=True)
        self.note.setText("介质和墙壁已清空")

    # ------------------------------------------------------------------ 鼠标
    def eventFilter(self, obj, event):
        if obj is not self.view.viewport():
            return super().eventFilter(obj, event)

        etype = event.type()
        if etype == QtCore.QEvent.MouseButtonPress:
            pos = self.view.mapToScene(event.position().toPoint())
            if event.button() == QtCore.Qt.LeftButton:
                self._begin_stroke(pos, event.modifiers())
                return True
            if event.button() == QtCore.Qt.RightButton:
                self._source_click(pos, event.modifiers())
                return True
        elif etype == QtCore.QEvent.MouseMove and self._stroke is not None:
            pos = self.view.mapToScene(event.position().toPoint())
            self._move_stroke(pos, event.modifiers())
            return True
        elif etype == QtCore.QEvent.MouseButtonRelease:
            if event.button() == QtCore.Qt.LeftButton and self._stroke is not None:
                pos = self.view.mapToScene(event.position().toPoint())
                self._end_stroke(pos, event.modifiers())
                return True

        return super().eventFilter(obj, event)

    def _scene_to_index(self, pos, interior_only=False):
        if pos is None:
            return None
        vb = self.plot.getViewBox()
        if not self.plot.sceneBoundingRect().contains(pos):
            return None
        pt = vb.mapSceneToView(pos)
        x, y = float(pt.x()), float(pt.y())
        if interior_only:
            margin = self.sim.pml + 4
            if not (margin <= x < self.nx - margin and margin <= y < self.ny - margin):
                return None
        i = int(np.clip(np.floor(x), 0, self.nx - 1))
        j = int(np.clip(np.floor(y), 0, self.ny - 1))
        return i, j

    # ---- 绘制笔画 ----
    def _begin_stroke(self, scene_pos, mods):
        idx = self._scene_to_index(scene_pos)
        if idx is None:
            return
        erase = bool(mods & QtCore.Qt.ShiftModifier)
        is_wall = self.layer == "墙壁"
        value = 1.0 if erase else self.eps_slider.value() / 10.0
        if not is_wall and not erase and value <= 1.0:
            self.note.setText("εr <= 1.0 画了等于没画，先把滑块调高")
            return

        self._push_undo()
        self._stroke = {
            "anchor": idx,
            "last": idx,
            "erase": erase,
            "value": value,
            "wall": is_wall,
            "base": self.sim.eps.copy(),
            "base_pec": self.sim.pec.copy(),
        }

        if self.shape == "自由绘制":
            self._paint_free(idx, mods)
        else:
            self._update_preview(idx, mods)
        self._refresh_overlay(force=True)

    def _move_stroke(self, scene_pos, mods):
        idx = self._scene_to_index(scene_pos)
        if idx is None:
            return
        if self.shape == "自由绘制":
            self._paint_free(idx, mods)
        else:
            self._update_preview(idx, mods)
        self._refresh_overlay()

    def _end_stroke(self, scene_pos, mods):
        stroke = self._stroke
        if stroke is None:
            return
        idx = self._scene_to_index(scene_pos) or stroke["last"]
        if self.shape == "自由绘制":
            self._paint_free(idx, mods)
        else:
            mask = self._shape_mask(idx)
            self._commit_mask(mask)
        self._stroke = None
        self._preview = None
        self._refresh_overlay(force=True)

    def _apply_region(self, mask):
        s = self._stroke
        # 面板上的重叠规则：选「保留原来的」时只往空格子里写，墙壁和介质都算已占用
        if self.overlap_mode == "old" and not s["erase"]:
            empty = (self.sim.eps <= 1.05) & (~self.sim.pec)
            mask = mask & empty
            if not mask.any():
                return 0
        if s["wall"]:
            self.sim.set_pec_mask(mask, not s["erase"])
        else:
            self.sim.set_eps_mask(mask, 1.0 if s["erase"] else s["value"])
        return int(mask.sum())

    def _paint_free(self, idx, mods):
        s = self._stroke
        radius = self.brush_slider.value()
        if mods & QtCore.Qt.ControlModifier:
            # 按住 Ctrl：从落笔点拉一条直线，实时按吸附后的方向重画。
            # 重画前必须把这一笔改动过的层整体恢复，否则上一帧的痕迹会留下，
            # 画墙壁时就会变成整条鼠标轨迹都是墙。
            target = _snap_point(s["anchor"], idx)
            if s["wall"]:
                self.sim.pec[:] = s["base_pec"]
            else:
                self.sim.restore_eps(s["base"])
            self._apply_region(self._segment_mask(s["anchor"], target, radius))
            s["last"] = target
        else:
            self._apply_region(self._segment_mask(s["last"], idx, radius))
            s["last"] = idx
        self._refresh_overlay()

    def _update_preview(self, idx, mods):
        self._preview = self._shape_mask(idx)
        self._preview_erase = bool(mods & QtCore.Qt.ShiftModifier)
        self._preview_wall = self.layer == "墙壁"
        self._refresh_overlay()

    def _shape_mask(self, idx):
        anchor = self._stroke["anchor"]
        if self.shape == "矩形":
            return self._rect_mask(anchor, idx, self.filled)
        if self.shape == "圆形":
            return self._circle_mask(anchor, idx, self.filled)
        return self._segment_mask(anchor, idx, self.brush_slider.value())

    def _thickness(self):
        return max(2, self.brush_slider.value() // 4)

    def _rect_mask(self, a, b, filled):
        i0, i1 = sorted((a[0], b[0]))
        j0, j1 = sorted((a[1], b[1]))
        i1 += 1
        j1 += 1
        mask = np.zeros((self.nx, self.ny), dtype=bool)
        mask[i0:i1, j0:j1] = True
        if not filled:
            t = self._thickness()
            inner = np.zeros_like(mask)
            inner[i0 + t:i1 - t, j0 + t:j1 - t] = True
            mask &= ~inner
        return mask

    def _circle_mask(self, center, edge, filled):
        r = int(round(math.hypot(edge[0] - center[0], edge[1] - center[1])))
        r = max(r, 2)
        i0, i1 = max(0, center[0] - r - 1), min(self.nx, center[0] + r + 2)
        j0, j1 = max(0, center[1] - r - 1), min(self.ny, center[1] + r + 2)
        mask = np.zeros((self.nx, self.ny), dtype=bool)
        ii, jj = np.ogrid[i0:i1, j0:j1]
        d2 = (ii - center[0]) ** 2 + (jj - center[1]) ** 2
        if filled:
            sub = d2 <= r * r
        else:
            t = self._thickness()
            sub = (d2 <= r * r) & (d2 >= (r - t) ** 2)
        mask[i0:i1, j0:j1] = sub
        return mask

    def _segment_mask(self, a, b, radius):
        i0 = int(max(0, min(a[0], b[0]) - radius))
        i1 = int(min(self.nx, max(a[0], b[0]) + radius + 1))
        j0 = int(max(0, min(a[1], b[1]) - radius))
        j1 = int(min(self.ny, max(a[1], b[1]) + radius + 1))
        mask = np.zeros((self.nx, self.ny), dtype=bool)
        ii, jj = np.ogrid[i0:i1, j0:j1]
        di, dj = b[0] - a[0], b[1] - a[1]
        norm = di * di + dj * dj
        if norm == 0:
            sub = (ii - a[0]) ** 2 + (jj - a[1]) ** 2 <= radius * radius
        else:
            t = ((ii - a[0]) * di + (jj - a[1]) * dj) / float(norm)
            t = np.clip(t, 0.0, 1.0)
            dd = (ii - a[0] - t * di) ** 2 + (jj - a[1] - t * dj) ** 2
            sub = dd <= radius * radius
        mask[i0:i1, j0:j1] = sub
        return mask

    def _commit_mask(self, mask):
        s = self._stroke
        if not mask.any():
            return
        count = self._apply_region(mask)
        if s["wall"]:
            self.note.setText(f"已画 {'墙壁' if not s['erase'] else '（擦除墙壁）'} {count} 格")
        else:
            self.note.setText(f"已{'擦除' if s['erase'] else '绘制'} {count} 格介质")

    # ---- 激励源 ----
    def _source_click(self, scene_pos, mods):
        idx = self._scene_to_index(scene_pos, interior_only=True)
        if idx is None:
            self.note.setText("吸收层里不能放源，请点在内部区域")
            return
        self._push_undo()
        if mods & QtCore.Qt.ShiftModifier:
            if self.sim.remove_source_near(idx[0], idx[1], max_dist=50):
                self.note.setText(f"已删除最近的源，还剩 {len(self.sim.sources)} 个")
            else:
                self.note.setText("这附近没有可删除的源")
                self._undo.pop()
                self._update_undo_btn()
        else:
            mode = "point" if self.source_box.currentIndex() == 0 else "line"
            self.sim.add_source(mode, i=idx[0], j=idx[1], wavelength=self.wavelength)
            self.note.setText(
                f"新增{'点源' if mode == 'point' else '线源'}，共 {len(self.sim.sources)} 个"
            )
        self._refresh_overlay(force=True)

    # ------------------------------------------------------------------ 叠加层
    def _refresh_overlay(self, force=False):
        now = time.time()
        if not force and now - self._last_overlay_t < 0.03:
            return
        self._last_overlay_t = now

        sim = self.sim
        eps = sim.eps
        mask = eps > 1.05
        pec = sim.pec
        sources = sim.sources
        if not mask.any() and not pec.any() and not sources and self._preview is None:
            self.overlay.setImage(np.zeros((1, 1, 4), dtype=np.ubyte))
            return

        rgba = np.zeros((self.nx, self.ny, 4), dtype=np.ubyte)
        if mask.any():
            t = np.clip((eps - 1.5) / EPS_SPAN, 0.0, 1.0)[..., None]
            color = EPS_LO + (EPS_HI - EPS_LO) * t
            rgba[..., :3] = color.astype(np.ubyte)
            rgba[..., 3] = np.where(mask, 95, 0)
            edge = mask & ~_erode_mask(mask)
            rgba[edge] = EPS_EDGE_COLOR
        if pec.any():
            rgba[pec] = (70, 70, 80, 190)
        if self._preview is not None:
            pm = self._preview
            if self._preview_erase:
                rgba[pm] = (255, 255, 255, 150)
                edge_color = ERASE_PREVIEW_EDGE
            elif self._preview_wall:
                rgba[pm] = WALL_PREVIEW_FILL
                edge_color = WALL_PREVIEW_EDGE
            else:
                rgba[pm] = PREVIEW_FILL
                edge_color = PREVIEW_EDGE
            pedge = pm & ~_erode_mask(pm)
            rgba[pedge] = edge_color
        for s in sources:
            if s["mode"] == "line":
                rgba[s["i"], ::3] = (255, 255, 255, 110)
            _stamp_marker(rgba, s["i"], s["j"], radius=8)
        self.overlay.setImage(rgba)

    # ------------------------------------------------------------------ 主循环
    def _on_tick(self):
        if self.paused:
            return

        sim = self.sim
        for n in range(self.steps_per_frame):
            sim.step(1)
            if n % 4 == 0:
                sim.accumulate_ema(0.02)

        if self.display_mode == "instant":
            # 开方压缩：墙前驻波能比缝隙后的衍射场强几十倍，
            # 线性映射下弱场会整片发白，压缩后两边都能看清。
            mag = np.abs(sim.Ez)
            disp = np.sign(sim.Ez) * np.sqrt(mag)
            target = _level_from_percentile(mag, 99.0) ** 0.5
            self._levels_hi = 0.8 * self._levels_hi + 0.2 * max(target, 1e-6)
            self.image.setImage(disp, autoLevels=False,
                                levels=(-self._levels_hi, self._levels_hi))
        else:
            ema = sim.ema
            disp = np.sqrt(np.sqrt(ema))  # 四次方根，两次开方比 pow 快 20 倍
            target = _level_from_percentile(ema, 98.0) ** 0.25
            self._levels_hi = 0.8 * self._levels_hi + 0.2 * max(target, 1e-6)
            self.image.setImage(disp, autoLevels=False,
                                levels=(0.0, self._levels_hi))

        self._frame_count += 1
        now = time.time()
        if now - self._fps_t > 0.5:
            fps = self._frame_count / (now - self._fps_t)
            self._fps_t = now
            self._frame_count = 0
            self.status.setText(
                f"步数 {sim.steps}   源 {len(sim.sources)} 个\n"
                f"每波长 {self.wavelength:.0f} 格   {fps:.0f} fps"
            )


def main():
    app = QtWidgets.QApplication(sys.argv)
    w = FDTDFrame()
    w.setWindowTitle("二维电磁波传播（FDTD）")
    w.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
