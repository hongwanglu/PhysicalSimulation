"""腔磁振子稳态响应交互演示。"""

from pathlib import Path

import numpy as np
import pyqtgraph as pg
from PySide6 import QtWidgets as W
from PySide6.QtCore import QSignalBlocker, Qt, QUrl
from PySide6.QtGui import QDesktopServices

from cavity_magnon import KerrModel


STABLE, UNSTABLE, CRITICAL = "#00796b", "#bf4b21", "#6338a0"
TOL = 1e-8
PAPER = Path(__file__).resolve().parents[1] / "doc" / "腔磁振子系统Kerr非线性双稳态与动力学调控的数值研究.pdf"


class KerrFrame(W.QWidget):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("腔磁振子 Kerr 双稳态")
        layout = W.QVBoxLayout(self)
        layout.setSpacing(12)
        header = W.QHBoxLayout()
        header.addWidget(W.QLabel("<h2>腔磁振子稳态响应</h2>"))
        header.addStretch()
        header.addWidget(W.QLabel("占政诚、李俊成　"))
        paper = W.QPushButton("打开课程论文")
        paper.clicked.connect(self.open_paper)
        header.addWidget(paper)
        layout.addLayout(header)

        body = W.QHBoxLayout()
        layout.addLayout(body, 1)
        self.graph = pg.PlotWidget(background="white")
        self.graph.setMinimumSize(410, 320)
        self.graph.setMouseEnabled(x=False, y=False)
        self.graph.hideButtons()
        self.graph.setMenuEnabled(False)
        self.graph.showGrid(x=True, y=True, alpha=0.16)
        for side, label in [("bottom", "驱动功率  P"), ("left", "磁子强度  x = |B|²")]:
            axis = self.graph.getAxis(side)
            axis.enableAutoSIPrefix(False)
            axis.setPen("#64748b")
            axis.setTextPen("#334155")
            axis.setLabel(label, color="#334155", **{"font-size": "11pt"})
        self.graph.scene().sigMouseClicked.connect(self.pick_power)
        body.addWidget(self.graph, 1)

        panel = W.QVBoxLayout()
        body.addLayout(panel)
        params = W.QGroupBox("无量纲参数")
        params.setMinimumWidth(268)
        form = W.QFormLayout(params)
        self.delta = W.QDoubleSpinBox()
        self.delta.setRange(-4, 2)
        self.delta.setSingleStep(0.1)
        self.kerr = W.QDoubleSpinBox()
        self.kerr.setRange(-3, 3)
        self.kerr.setSingleStep(0.1)
        form.addRow("磁子失谐 δₘ", self.delta)
        form.addRow("Kerr 系数 K", self.kerr)
        form.addRow(W.QLabel("δc = 2　g = 0.5　κ = 0.5　γₘ = 0.2"))
        reset = W.QPushButton("恢复论文参数")
        reset.clicked.connect(self.reset)
        form.addRow(reset)
        panel.addWidget(params)

        points = W.QGroupBox("临界功率")
        buttons = W.QVBoxLayout(points)
        self.lower, self.upper = W.QPushButton(), W.QPushButton()
        self.lower.clicked.connect(lambda: self.set_power(self.thresholds[0]))
        self.upper.clicked.connect(lambda: self.set_power(self.thresholds[-1]))
        buttons.addWidget(self.lower)
        buttons.addWidget(self.upper)
        self.window_width = W.QLabel()
        buttons.addWidget(self.window_width)
        panel.addWidget(points)

        states = W.QGroupBox("当前功率下的固定点")
        info = W.QVBoxLayout(states)
        self.status = W.QLabel()
        self.results = W.QLabel()
        info.addWidget(self.status)
        info.addWidget(self.results)
        info.addStretch()
        note = W.QLabel("最大实部取自双模雅可比矩阵。\n负值表示微扰衰减，正值表示微扰增长。")
        note.setWordWrap(True)
        info.addWidget(note)
        panel.addWidget(states, 1)

        power_row = W.QHBoxLayout()
        self.power = W.QLabel()
        self.power.setMinimumWidth(150)
        power_row.addWidget(self.power)
        self.slider = W.QSlider(Qt.Horizontal)
        self.slider.setRange(0, 2000)
        self.slider.valueChanged.connect(
            lambda v: self.set_power(self.limit * v / self.slider.maximum()))
        power_row.addWidget(self.slider, 1)
        layout.addLayout(power_row)
        layout.addWidget(W.QLabel(
            "拖动滑块或点击图中位置选择功率。实线表示稳定，虚线表示失稳，菱形标出折叠点，浅色区域内有三个解。"))
        self.delta.valueChanged.connect(self.rebuild)
        self.kerr.valueChanged.connect(self.rebuild)
        self.reset()

    def open_paper(self):
        if not PAPER.is_file() or not QDesktopServices.openUrl(QUrl.fromLocalFile(str(PAPER))):
            W.QMessageBox.warning(self, "课程论文", f"请手动打开 {PAPER}")

    def reset(self):
        with QSignalBlocker(self.delta), QSignalBlocker(self.kerr):
            self.delta.setValue(-2)
            self.kerr.setValue(1)
        self.rebuild()

    def rebuild(self):
        self.model = model = KerrModel(self.delta.value(), self.kerr.value())
        turns = model.turning_points()
        self.thresholds = sorted(model.response(x) for x in turns)
        self.graph.clear()
        if len(turns) == 2:
            lo, hi = self.thresholds
            self.limit = 1.12 * hi
            initial = (lo + hi) / 2
            band = pg.LinearRegionItem((lo, hi), movable=False, pen="#b3cee9", brush="#eaf3fc")
            band.setZValue(-1)
            self.graph.addItem(band)
            self.lower.setText(f"下临界功率　{lo:.6g}")
            self.upper.setText(f"上临界功率　{hi:.6g}")
            self.window_width.setText(f"三解区间宽度　{hi - lo:.6g}")
        else:
            self.limit = 0.8
            initial = self.limit / 2
            self.lower.setText("无下折叠点")
            self.upper.setText("无上折叠点")
            self.window_width.setText("线性响应" if model.kerr == 0 else "无三解区间")
        for button in (self.lower, self.upper):
            button.setEnabled(len(turns) == 2)

        # 按强度采样，折叠附近不丢失陡峭分支。
        xmax = model.roots(self.limit)[-1]
        x = np.unique(np.r_[np.linspace(0, xmax, 1200), turns])
        p = model.response(x)
        rate = model.growth_rate(x)
        for mask, color, style in [(rate <= TOL, STABLE, Qt.SolidLine),
                                   (rate >= -TOL, UNSTABLE, Qt.DashLine)]:
            self.graph.plot(p, np.where(mask, x, np.nan), connect="finite", antialias=True,
                            pen=pg.mkPen(color, width=2.6, style=style))
        if turns:
            self.graph.plot(model.response(np.array(turns)), np.array(turns),
                            pen=None, symbol="d", symbolSize=14, symbolBrush=CRITICAL)
        self.cursor = pg.InfiniteLine(angle=90, pen=pg.mkPen("#475569", style=Qt.DotLine))
        self.graph.addItem(self.cursor)
        self.markers = self.graph.plot(pen=None, symbol="o", symbolSize=11,
                                       symbolPen=pg.mkPen("white", width=1.5))
        self.graph.setRange(xRange=(-0.02 * self.limit, self.limit * 1.02),
                            yRange=(-0.03 * xmax, xmax * 1.06), padding=0)
        self.set_power(initial)

    def pick_power(self, event):
        view = self.graph.getViewBox()
        if event.button() == Qt.LeftButton and view.sceneBoundingRect().contains(event.scenePos()):
            self.set_power(view.mapSceneToView(event.scenePos()).x())

    def set_power(self, power):
        power = min(max(power, 0), self.limit)
        with QSignalBlocker(self.slider):
            self.slider.setValue(round(power / self.limit * self.slider.maximum()))
        self.power.setText(f"<b>P = {power:.8g}</b>")
        self.cursor.setValue(power)
        roots = self.model.roots(power)
        rates = self.model.growth_rate(roots)
        count = np.count_nonzero(rates < -TOL)
        label = "双稳态" if count == 2 else f"{count} 个稳定解"
        self.status.setText(f"<b>{label}　共 {len(roots)} 个不同解</b>")
        rows = ["<tr><th>强度 x</th><th>最大实部</th><th>判定</th></tr>"]
        colors = []
        for x, rate in zip(roots, rates):
            if abs(rate) <= TOL:
                state, color = "临界", CRITICAL
                rate = 0
            elif rate < 0:
                state, color = "稳定", STABLE
            else:
                state, color = "失稳", UNSTABLE
            colors.append(pg.mkBrush(color))
            rows.append(f"<tr><td>{x:.6g}</td><td>{rate:+.5g}</td><td>{state}</td></tr>")
        self.results.setText("<table width='100%' cellspacing='5' align='center'>" +
                             "".join(rows) + "</table>")
        self.markers.setData(np.full_like(roots, power), roots, symbolBrush=colors)
