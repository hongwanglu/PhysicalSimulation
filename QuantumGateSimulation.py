# /// script
# requires-python = ">=3.14"
# dependencies = ["numpy>=2.4", "PySide6-Essentials>=6.10.1"]
# ///
# SPDX-License-Identifier: GPL-3.0-only
# Copyright (C) 2026 高鹏
# This program is free software: you can redistribute it and/or modify it
# under the terms of the GNU General Public License version 3 as published
# by the Free Software Foundation. It is provided WITHOUT ANY WARRANTY,
# including the implied warranties of MERCHANTABILITY or FITNESS FOR A
# PARTICULAR PURPOSE. See https://www.gnu.org/licenses/gpl-3.0.html .
"""三能级开放系统中 X 门的抗噪声模拟 | 计算物理案例

平台  uv run --locked Physical_Simulation.py → 量子力学 → 量子计算
单独  uv run --python 3.14 QuantumGateSimulation.py
论文  点击“查看论文”，打开 doc 中的配套 PDF。单独使用时也可把 PDF 与脚本放在一起。
校验  python QuantumGateSimulation.py --check    （只需 NumPy）
集成  from QuantumGateSimulation import quantum_gate_frame
      self.add_simulation_window(quantum_gate_frame, "三能级量子门")

全部数据由下列函数生成。频率以 Ω 为单位，时间以 1/Ω 为单位，ℏ=1。
噪声和脉冲对照参照 P. Z. Zhao & L. Qiao, Phys. Rev. A 112, 032428 (2025)
https://doi.org/10.1103/39d3-xmkh 。脉冲保护已适配到本文的 X 门。
"""
from __future__ import annotations

import csv
import sys
from dataclasses import dataclass
from pathlib import Path

import numpy as np

# 三个分量按 |0>, |e>, |1> 排列。只比较指定初态的末态保真度。
T = np.pi
W = 5.588553210
PEAK = 18 * W / T
G = np.arange(31) / 100
NAMES = ("连续控制", "脉冲保护", "无保护")
SX = np.array([[0, 1, 0], [1, 0, 1], [0, 1, 0]], complex) / np.sqrt(2)
SY = np.array([[0, -1j, 0], [1j, 0, -1j], [0, 1j, 0]]) / np.sqrt(2)
E = np.array([[-1, 1+1j, 0], [1-1j, 2, 1-1j], [0, 1+1j, -1]])
INITIAL = np.array([1, 0, 1j]) / np.sqrt(2)
TARGET = np.array([1j, 0, 1]) / np.sqrt(2)

# 对应表 1 的 (p, q, c, 方向)。q 是右侧常量旋转，在求 H_c 时消去。
PATH = ((0,0,2,1), (2,2,2,-1), (1,0,1,1), (2,1,2,-1), (1,2,2,1),
        (2,0,1,-1), (0,2,2,1), (1,0,1,-1), (0,1,2,1), (2,0,1,-1), (1,1,2,1))


def kappa(t):
    """积分核的解析值。用 sinc 写法避免接近零时两个相近数相减。"""
    x = np.asarray(t) / 2
    return (np.pi / 4) * (np.sinc(x) - np.sinc(x / 2)**2 / 2)


def continuous(n=240):
    """每段将角度等分为 n 份，返回各步的时长与控制项中点值。"""
    da = np.pi / n
    s = np.sin((np.arange(n) + 0.5) * da)
    w = 1 + 0.01 * s**(-2/3) + 2.763702239 * s**8
    w *= W / (da * w.sum())
    dt, h = [], []
    for p, _, c, sign in PATH:
        phi = p * 2 * np.pi / 3
        axis = np.cos(phi) * SY - np.sin(phi) * SX
        dt.append(c * w * da / PEAK)
        h.append((sign * PEAK / (c * w))[:, None, None] * axis)
    return np.concatenate(dt), np.concatenate(h)


def pulsed():
    """12 个有限宽度方波脉冲和 6 个门演化区间，忽略脉冲分解耗时。"""
    eye = np.eye(3)
    r = np.diag([-1, 1, -1])
    tp = np.pi / PEAK
    free = T - 12 * tp
    gate = np.pi / free * SY
    dt, h = [], []

    def block(op, duration, n):
        dt.extend([duration / n] * n)
        h.extend([op] * n)

    def pulse(p):
        block((eye - p) * np.pi / (2 * tp), tp, 36)

    for perm in ([2, 1, 0], [1, 0, 2], [0, 2, 1]):
        p = eye[perm]
        pulse(p)
        block(p @ gate @ p, free / 6, 96)
        pulse(r)
        block(r @ p @ gate @ p @ r, free / 6, 96)
        pulse(r)
        pulse(p)
    return np.asarray(dt), np.asarray(h)


def bare():
    """无保护方案在 T 内绕 y 轴转过 π。"""
    n = 2640
    return np.full(n, T / n), np.broadcast_to(SY, (n, 3, 3))


@dataclass
class Run:
    times: np.ndarray          # 时间，含初态时刻
    states: np.ndarray         # [时间点, 噪声幅度, 基矢]
    fidelity: np.ndarray       # 每个幅度对应的末态保真度


def solve(grid, amplitudes=G):
    """指数中点迭代。沿时间逐步推进，同时计算各个噪声幅度。

    对厄米矩阵 H=V diag(d) V†，矩阵指数为 V diag(exp(-i d Δt)) V†。
    将所有步分批对角化，避免逐个调用矩阵指数以及构造超大数组。
    """
    dt, control = grid
    times = np.r_[0., np.cumsum(dt)]
    mid = times[:-1] + dt/2
    amplitudes = np.atleast_1d(amplitudes)
    states = np.empty((len(times), len(amplitudes), 3), dtype=complex)
    states[0] = INITIAL
    for start in range(0, len(dt), 256):
        sl = slice(start, start + 256)
        coeff = kappa(mid[sl])[:, None] * amplitudes[None, :]
        h = control[sl, None] + coeff[..., None, None] * E
        d, v = np.linalg.eigh(h)
        phase = np.exp(-1j * d * dt[sl, None, None])
        steps = (v * phase[..., None, :]) @ v.conj().swapaxes(-2, -1)
        for j, u in enumerate(steps, start):
            states[j + 1] = (u @ states[j, :, :, None])[:, :, 0]
    f = np.abs(states[-1] @ TARGET.conj())**2
    return Run(times, states, f)


def scan():
    return [solve(grid()) for grid in (continuous, pulsed, bare)]


def check():
    results = scan()
    for name, row in zip(NAMES, results):
        np.testing.assert_allclose(row.times[-1], T, atol=1e-11, rtol=0)
        np.testing.assert_allclose(row.states[-1, 0], TARGET, atol=1e-10, rtol=0)
        dev = np.max(np.abs((abs(row.states)**2).sum(axis=2)-1))
        assert dev < 1e-9 and np.all(np.diff(row.times) > 0)
        print(name, "步数", len(row.times)-1, "范数平方最大偏差", f"{dev:.2e}",
              "F(0.10), F(0.30)", row.fidelity[[10,30]])
    pick = [10, 20, 30]
    for n in (240, 480, 960):
        print("连续控制", 11*n, "步", solve(continuous(n), G[pick]).fidelity)
    np.testing.assert_allclose([r.fidelity[-1] for r in results],
                               [0.996823157, 0.986200081, 0.898853427], atol=1e-8, rtol=0)


def export_csv(path, runs):
    with Path(path).open("w", newline="", encoding="utf-8-sig") as f:
        writer = csv.writer(f)
        writer.writerow(["g_over_Omega", "F_continuous", "F_Zhao_Qiao", "F_bare"])
        writer.writerows(zip(G, *(run.fidelity for run in runs)))


if __name__ == "__main__" and "--check" in sys.argv:
    check()
    raise SystemExit(0)


try:
    from PySide6 import QtCore as C, QtGui as Q, QtWidgets as Wd
except ImportError as err:
    if __name__ == "__main__":
        raise SystemExit("请运行 uv run QuantumGateSimulation.py，或先安装 PySide6-Essentials。") from err
    raise

BLUE, GREEN, CLAY = "#1859B8", "#00816E", "#BD541D"
COLORS = (BLUE, GREEN, CLAY)
INK, GRAY = "#142D47", "#526C82"
LEVELS = ("|0⟩", "|e⟩", "|1⟩")
ALIGN = C.Qt.AlignmentFlag


def label(text, size=13, color=INK, weight=500):
    w = Wd.QLabel(text)
    w.setStyleSheet(f"color:{color}; font-size:{size}px; font-weight:{weight};")
    return w


def row(*items, gap=10):
    layout = Wd.QHBoxLayout()
    layout.setSpacing(gap)
    layout.setContentsMargins(0, 0, 0, 0)
    for item in items:
        if item is None:
            layout.addStretch()
        else:
            layout.addWidget(item)
    return layout


def panel():
    w = Wd.QFrame()
    w.setObjectName("panel")
    lay = Wd.QVBoxLayout(w)
    lay.setContentsMargins(18, 14, 18, 14)
    lay.setSpacing(8)
    return w, lay


class Plot(Wd.QWidget):
    """折线图。直接使用数值网格作横坐标，拖动定位到对应的数据点。"""
    picked = C.Signal(float)

    def __init__(self, mode):
        super().__init__()
        self.mode = mode
        self.setMinimumSize(220, 100)
        self.setCursor(C.Qt.CursorShape.CrossCursor)
        self.series = []
        self.left = 59 if mode == "scan" else 46
        self.setToolTip("点击或拖动选择噪声幅度" if mode == "scan" else "点击或拖动定位到相应时刻")

    def set_data(self, x, series, ticks, colors):
        self.x, self.series, self.ticks, self.colors = x, series, ticks, colors
        self.index = 0
        self.cache = None
        self.update()

    def select(self, i):
        self.index = i
        self.update()

    def mousePressEvent(self, event):
        if event.buttons() & C.Qt.MouseButton.LeftButton:
            frac = (event.position().x() - self.left) / (self.width() - 17 - self.left)
            self.picked.emit(min(1., max(0., frac)))

    mouseMoveEvent = mousePressEvent

    def paintEvent(self, event):
        if not self.series:
            return
        l, r, top, b = self.left, self.width()-17, 14, self.height()-27
        lo, hi = self.ticks[0], self.ticks[-1]
        scan_mode = self.mode == "scan"
        p = Q.QPainter(self)
        p.setRenderHint(Q.QPainter.RenderHint.Antialiasing)
        ft = p.font()
        ft.setPixelSize(12)
        p.setFont(ft)

        def pen(color, width=1, style=C.Qt.PenStyle.SolidLine):
            p.setPen(Q.QPen(Q.QColor(color), width, style))

        def line(x, y, xx, yy):
            p.drawLine(C.QLineF(x, y, xx, yy))

        def ymap(y):
            return b - (y-lo)/(hi-lo)*(b-top)

        def xmap(x):
            return l + x*(r-l)/self.x[-1]

        for val in self.ticks:
            yy = ymap(val)
            pen("#BECEDB" if abs(val) < 1e-9 else "#E1E9F1")
            line(l, yy, r, yy)
            pen(GRAY)
            if scan_mode:
                valstr = (f"{val:.1f}" if hi-lo < 2 else f"{val:.0f}") + "%"
            else:
                valstr = f"{val:.2f}" if self.mode == "noise" else f"{val:.0%}"
            p.drawText(C.QRectF(0, yy-10, l-8, 20), ALIGN.AlignVCenter | ALIGN.AlignRight, valstr)
        for xx in np.linspace(0, self.x[-1], 7 if scan_mode and self.width()>405 else (4 if scan_mode else 5)):
            pos = xmap(xx)
            txt = f"{xx:.2f}" if scan_mode else f"{xx:.0%}"
            p.drawText(C.QRectF(pos-21, b+5, 42, 20), ALIGN.AlignCenter, txt)
        if self.cache is None or self.cache[0] != self.size():
            xs = xmap(self.x)
            paths = []
            for data in self.series:
                path = Q.QPainterPath()
                ys = ymap(data)
                path.moveTo(xs[0], ys[0])
                for x, y in zip(xs[1:], ys[1:]):
                    path.lineTo(x, y)
                paths.append(path)
            self.cache = self.size(), paths
        x0 = xmap(self.x[self.index])
        pen("#809BB2", 1.25, C.Qt.PenStyle.DashLine)
        line(x0, top-4, x0, b+2)
        for c, path in zip(self.colors, self.cache[1]):
            pen(c, 2.25)
            p.drawPath(path)
        for data, c in zip(self.series, self.colors):
            pen("#FFFFFF", 1.6)
            p.setBrush(Q.QColor(c))
            p.drawEllipse(C.QPointF(x0, ymap(data[self.index])), 4.8, 4.8)
        p.end()


class quantum_gate_frame(Wd.QWidget):
    """可直接嵌入 PhysicalSimulation 平台，也可单独运行。"""
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("三能级系统中的 X 门 · 计算物理")
        self.setAttribute(C.Qt.WidgetAttribute.WA_StyledBackground)
        self.setObjectName("root")
        self.setMinimumSize(826, 630)
        self.setStyleSheet("""
        #root { background:#F1F5F9; }
        QWidget {font-family:'Microsoft YaHei UI','PingFang SC','Noto Sans CJK SC',sans-serif;
                 font-size:13px; color:#15334D;}
        QFrame#panel {background:white; border:1px solid #DBE4ED; border-radius:12px;}
        QPushButton,QComboBox,QDoubleSpinBox {background:white; border:1px solid #C6D5E3;
            border-radius:6px; padding:5px 10px; min-height:20px;}
        QPushButton:hover,QComboBox:hover {background:#EBF4FF; border-color:#7B9DC9;}
        QPushButton#play {background:#1456B6; color:white; border-color:#1456B6; font-weight:600;}
        QPushButton#play:hover {background:#0F469C;}
        QSlider::groove:horizontal {background:#DAE5F1; height:5px; border-radius:2px;}
        QSlider::sub-page:horizontal {background:#2866BF; border-radius:2px;}
        QSlider::handle:horizontal {background:white; border:3px solid #1859B8;
            width:11px; margin:-6px 0; border-radius:8px;}
        QDoubleSpinBox {font-weight:600; color:#1652AA; font-size:15px;}
        """)
        self.runs = scan()
        self.timer = C.QTimer(self)
        self.timer.setInterval(35)
        self.timer.timeout.connect(self.advance)
        self.elapsed = C.QElapsedTimer()
        outer = Wd.QVBoxLayout(self)
        outer.setContentsMargins(20, 14, 20, 12)
        outer.setSpacing(12)
        paper = Wd.QPushButton("查看论文")
        paper.setToolTip("打开《基于三能级开放系统的量子门实现和抗噪声研究》PDF")
        paper.clicked.connect(self.open_paper)
        reset = Wd.QPushButton("重置")
        reset.clicked.connect(self.reset)
        save = Wd.QPushButton("导出曲线 CSV")
        save.clicked.connect(self.save_data)
        outer.addLayout(row(label("三能级系统中的 X 门", 22, INK, 700), None, paper, reset, save))
        bar, controls = panel()
        controls.setContentsMargins(16, 10, 16, 10)
        self.slider = Wd.QSlider(C.Qt.Orientation.Horizontal)
        self.slider.setRange(0, 30)
        self.slider.setValue(10)
        self.g = Wd.QDoubleSpinBox()
        self.g.setRange(0, .30)
        self.g.setSingleStep(.01)
        self.g.setValue(.10)
        self.g.setKeyboardTracking(False)
        self.g.setMinimumWidth(86)
        self.g.setButtonSymbols(Wd.QAbstractSpinBox.ButtonSymbols.NoButtons)
        self.model = Wd.QComboBox()
        self.model.addItems(["连续控制", "脉冲保护 · Zhao–Qiao", "无保护"])
        self.model.setMinimumWidth(168)
        controls.addLayout(row(label("噪声幅度  g / Ω", 14, INK, 600), label("0",12,GRAY),
                               self.slider, label("0.30",12,GRAY), self.g,
                               label("    演化方案",14,INK,600), self.model))
        outer.addWidget(bar)
        body = Wd.QHBoxLayout()
        body.setSpacing(12)
        outer.addLayout(body, 1)
        left, plots = panel()
        right, report = panel()
        body.addWidget(left, 11)
        body.addWidget(right, 10)
        self.wave = Plot("noise")
        self.orbit = Plot("pop")
        self.curves = Plot("scan")
        self.wave_text = label("", 13, BLUE, 600)
        plots.addLayout(row(label("含时噪声", 16, INK, 700), None, self.wave_text))
        plots.addWidget(self.wave, 3)
        plots.addLayout(row(label("量子态演化", 16, INK, 700), None,
                            *[label("● "+n, 14, c, 600) for n, c in zip(LEVELS, COLORS)]))
        plots.addWidget(self.orbit, 4)
        self.amp = [label("", 12, c, 600) for c in COLORS]
        for x in self.amp:
            x.setAlignment(ALIGN.AlignCenter)
        plots.addLayout(row(*self.amp, gap=4))
        self.play = Wd.QPushButton("播放")
        self.play.setObjectName("play")
        self.play.setMinimumWidth(66)
        self.play.clicked.connect(self.toggle)
        self.time = Wd.QSlider(C.Qt.Orientation.Horizontal)
        self.time.setRange(0, 10000)
        self.time.setValue(10000)
        self.clock = label("", 13, INK, 600)
        self.clock.setMinimumWidth(94)
        plots.addLayout(row(self.play, self.time, self.clock))
        self.step_text = label("", 12, GRAY)
        plots.addWidget(self.step_text)
        self.zoom = Wd.QCheckBox("放大连续控制")
        report.addLayout(row(label("末态保真度", 16, INK, 700), None, self.zoom))
        report.addWidget(label("同一初态、相同门时长  ·  31 个噪声幅度", 12, GRAY))
        report.addWidget(self.curves, 1)
        hint = label("噪声幅度  g / Ω     ·     点击曲线区域可选取幅度", 12, GRAY)
        hint.setAlignment(ALIGN.AlignCenter)
        report.addWidget(hint)
        self.results = []
        for i, (name, color) in enumerate(zip(NAMES, COLORS)):
            value = label("", 19, color, 650)
            self.results.append(value)
            name = name if i != 1 else "脉冲保护 · Zhao–Qiao"
            report.addLayout(row(label("●  "+name, 14, color, 600), None, value))
        self.compare = label("", 13, INK, 600)
        self.compare.setWordWrap(True)
        report.addWidget(self.compare)
        outer.addLayout(row(label("初态   (|0⟩ + i|1⟩) / √2       目标态   (i|0⟩ + |1⟩) / √2",12,GRAY),
                            None, label("指数中点法    ·    ΩT = π", 12, GRAY)))
        self.g.valueChanged.connect(lambda v: self.slider.setValue(round(100*v)))
        self.slider.valueChanged.connect(self.refresh)
        self.model.currentIndexChanged.connect(self.refresh)
        self.zoom.toggled.connect(self.redraw_scan)
        self.curves.picked.connect(lambda x:self.slider.setValue(round(30*x)))
        self.time.valueChanged.connect(self.locate)
        self.time.sliderPressed.connect(self.pause)
        self.time.actionTriggered.connect(self.pause)
        self.wave.picked.connect(self.seek)
        self.orbit.picked.connect(self.seek)
        self.redraw_scan()
        self.refresh()

    def redraw_scan(self):
        zoom = self.zoom.isChecked()
        n = 1 if zoom else 3
        ticks = np.linspace(99.6,100,5) if zoom else np.linspace(88,100,7)
        self.curves.set_data(G, [r.fidelity*100 for r in self.runs[:n]], ticks, COLORS[:n])
        self.curves.select(self.slider.value())

    def refresh(self):
        self.k = k = self.slider.value()
        self.g.setValue(float(G[k]))
        self.active = run = self.runs[self.model.currentIndex()]
        self.curves.select(k)
        self.wave.set_data(run.times/T, [G[k]*kappa(run.times)],
                           np.linspace(-.12, .12, 5), [BLUE])
        self.orbit.set_data(run.times/T, list((abs(run.states[:, k])**2).T),
                            np.linspace(0, 1, 5), COLORS)
        for r, v in zip(self.runs, self.results):
            v.setText(f"{100*r.fidelity[k]:.4f}%")
        diff = 100 * (self.runs[0].fidelity[k] - self.runs[2].fidelity[k])
        digits = 3 if diff < 0.01 else 2
        self.compare.setText(f"连续控制比无保护高 {diff:.{digits}f} 个百分点" if k else "无噪声时，三种方案均到达目标态。")
        self.locate()

    def locate(self):
        t = self.time.value() / 10000 * T
        n = int(np.argmin(abs(self.active.times - t)))
        now = self.active.times[n]
        self.wave.select(n)
        self.orbit.select(n)
        self.clock.setText(f"t / T   {now/T:.3f}")
        self.wave_text.setText(f"gκ(t) / Ω    {G[self.k]*kappa(now):+.5f}")
        for name, val, widget in zip(LEVELS, self.active.states[n, self.k], self.amp):
            real, imag = [0 if abs(x)<.0005 else x for x in (val.real,val.imag)]
            widget.setText(f"{name}  {real:.3f}{imag:+.3f}i")
        self.step_text.setText(f"第 {n:,} / {len(self.active.times)-1:,} 步    ·    曲线为布居，数值为复振幅")

    def seek(self, frac):
        self.pause()
        self.time.setValue(round(frac*10000))

    def toggle(self):
        if self.timer.isActive():
            self.pause()
            return
        if self.time.value() == 10000:
            self.time.setValue(0)
        self.start_time = self.time.value()
        self.elapsed.start()
        self.timer.start()
        self.play.setText("暂停")

    def advance(self):
        self.time.setValue(min(10000, self.start_time + self.elapsed.elapsed()))
        if self.time.value() == 10000:
            self.pause()

    def pause(self):
        self.timer.stop()
        self.play.setText("播放")

    def hideEvent(self, event):
        self.pause()
        super().hideEvent(event)

    def reset(self):
        self.seek(1.)
        self.slider.setValue(10)
        self.model.setCurrentIndex(0)
        self.zoom.setChecked(False)

    def open_paper(self):
        """优先读取平台 doc 目录，独立运行时兼容同目录 PDF。"""
        root = Path(__file__).resolve().parent
        filename = "基于三能级开放系统的量子门实现和抗噪声研究.pdf"
        for path in (root / "doc" / filename, root / filename):
            if path.is_file():
                if not Q.QDesktopServices.openUrl(C.QUrl.fromLocalFile(str(path))):
                    Wd.QMessageBox.warning(self, "无法打开论文", f"请用 PDF 阅读器打开文件：\n{path}")
                return
        Wd.QMessageBox.information(self, "未找到配套论文",
                                 f"请将 {filename} 放在平台的 doc 目录或本程序所在目录。")

    def save_data(self):
        name, _ = Wd.QFileDialog.getSaveFileName(self, "导出 31 个噪声幅度的末态保真度",
                                               "X_gate_fidelity.csv", "CSV (*.csv)")
        if name:
            try:
                export_csv(name, self.runs)
            except OSError as exc:
                Wd.QMessageBox.warning(self, "写入失败", str(exc))


if __name__ == "__main__":
    app = Wd.QApplication(sys.argv)
    window = quantum_gate_frame()
    area = app.primaryScreen().availableGeometry()
    window.resize(min(1160, area.width()-40), min(780, area.height()-65))
    window.show()
    sys.exit(app.exec())
