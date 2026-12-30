# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 计算物理课程小组（本案例作者）
# This program is free software under the GNU General Public License v3
# or any later version, without any warranty. https://www.gnu.org/licenses/
"""双势阱的布局与绘图控件，不导入求解器或主程序。"""
from math import isfinite, pi
from pathlib import Path
import sys

import numpy as np
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from PySide6.QtCore import Qt, QPointF, QRectF

G_MIN, G_MAX = 0.10, 2.50
INK, SOFT, BLUE, TEAL, RUST = '#142C40', '#50687D', '#205689', '#08766D', '#AD472C'
CENTER = Qt.AlignmentFlag.AlignCenter
LEFT = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
RIGHT = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


def label(text, role='', align=LEFT):
    item = W.QLabel(text)
    item.setObjectName(role)
    item.setAlignment(align)
    return item


def button(text, role=''):
    b = W.QPushButton(text)
    b.setObjectName(role)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setAutoDefault(False)
    return b


def line(p, x1, y1, x2, y2, color, width=1, dash=False):
    p.setPen(G.QPen(G.QColor(color), width, Qt.PenStyle.DashLine if dash else Qt.PenStyle.SolidLine))
    p.drawLine(QPointF(x1, y1), QPointF(x2, y2))


def caption(p, rect, value, size=12, color=SOFT, align=CENTER, strong=False):
    f = p.font()
    f.setPixelSize(size)
    f.setBold(strong)
    p.setFont(f)
    p.setPen(G.QColor(color))
    p.drawText(QRectF(*rect), align, value)


def dot(p, x, y, radius, fill, edge, width=1.6):
    p.setPen(G.QPen(G.QColor(edge), width))
    p.setBrush(G.QColor(fill))
    p.drawEllipse(QPointF(x, y), radius, radius)
    p.setBrush(Qt.BrushStyle.NoBrush)


class WellPicture(W.QWidget):
    """两个势阱等深。左、右波函数的符号不同不意味着势能异号。"""
    s, g = 8., 1.

    def paintEvent(self, event):
        with G.QPainter(self) as p:
            p.setRenderHint(G.QPainter.RenderHint.Antialiasing)
            w, h = self.width(), self.height()
            c, y = w / 2, (h - 6) / 2
            a = min((w - 56) / (self.s + 2), (h - 56) / 2)
            dx = self.s * a / 2
            caption(p, (14, 2, 140, 22), '双圆势阱   V = −D', 13, INK, LEFT, True)
            caption(p, (w-195, 2, 181, 22), f'边缘间距  {(self.s-2):.5f} a', 12, SOFT, RIGHT)
            caption(p, (c-76, 2, 152, 22), '节线  x = 0', 12, RUST)
            line(p, 16, y, w-14, y, '#90A5B7')
            line(p, c, 24, c, h-34, RUST, 1.2, True)
            caption(p, (w-20, y-21, 16, 20), 'x', 12)
            for sign in (-1, 1):
                xc = c + sign*dx
                color = G.QColor.fromRgbF(.86-.24*self.g, .94-.155*self.g, .99-.10*self.g)
                dot(p, xc, y, a, color, BLUE)
                caption(p, (xc-19, y-11, 38, 22), 'B−' if sign < 0 else 'B+', 13, INK, CENTER, True)
                line(p, xc, y+a+2, xc, h-22, SOFT)
            line(p, c-dx, h-26, c+dx, h-26, SOFT)
            caption(p, (c-106, h-24, 212, 19), f'd = {self.s:.5f} a', 12, INK)


class PhasePlane(W.QWidget):
    """曲线按采样点连线，所有数值读数都直接求解，不从图上插值。"""
    picked = C.Signal(float, float)
    s, g, gc, sc, curve = 8., 1., 1., None, ()

    def __init__(self):
        super().__init__()
        self.setMinimumSize(410, 210)
        self.setCursor(Qt.CursorShape.CrossCursor)
        self.setToolTip('在相图内单击或拖动，同时指定间距比和阱深。')

    def bounds(self):
        return QRectF(53, 39, self.width()-82, self.height()-79)

    def mousePressEvent(self, event):
        b = self.bounds()
        if event.buttons() & Qt.MouseButton.LeftButton and b.contains(event.position()):
            s = 2 + (event.position().x() - b.left()) / b.width() * 18
            g = G_MAX * (b.bottom() - event.position().y()) / b.height()
            self.picked.emit(round(s, 3), max(G_MIN, round(g, 3)))

    mouseMoveEvent = mousePressEvent

    def paintEvent(self, event):
        with G.QPainter(self) as p:
            p.setRenderHint(G.QPainter.RenderHint.Antialiasing)
            b = self.bounds()
            w, h = self.width(), self.height()
            def x(s):
                return b.left() + (s-2)/18 * b.width()
            def y(g):
                return b.bottom() - g/G_MAX * b.height()
            caption(p, (14, 4, 245, 24), '临界曲线   g = 1 / μ(s)', 13, INK, LEFT, True)
            caption(p, (w-247, 4, 231, 24), '单击或拖动相图，改变 s 和 g', 12, SOFT, RIGHT)
            p.fillRect(b, G.QColor('#F3F6F9'))
            if self.curve:
                points = dict(self.curve)
                points[self.s] = self.gc
                if self.sc and isfinite(self.sc):
                    points[self.sc] = self.g
                path = G.QPainterPath()
                for i, (s, g) in enumerate(sorted(points.items())):
                    (path.lineTo if i else path.moveTo)(x(s), y(g))
                above = G.QPainterPath(path)
                above.lineTo(b.topRight())
                above.lineTo(b.topLeft())
                above.closeSubpath()
                p.fillRect(b, G.QColor('#FCF4EC'))
                p.fillPath(above, G.QColor('#E3F4F1'))
            for tick in range(2, 21, 2):
                xx = x(tick)
                line(p, xx, b.top(), xx, b.bottom(), '#CFDDE0', .75)
                caption(p, (xx-16, b.bottom()+2, 32, 18), str(tick), 11)
            for tick in np.arange(0., 2.51, 0.5):
                yy = y(tick)
                line(p, b.left(), yy, b.right(), yy, '#CFDDE0', .75)
                caption(p, (16, yy-10, 30, 20), f'{tick:.1f}', 11, SOFT, RIGHT)
            caption(p, (b.center().x()-80, h-21, 160, 20), 's = d / a', 12, INK)
            p.save()
            p.translate(10, b.center().y())
            p.rotate(-90)
            caption(p, (-55, -10, 110, 20), 'g = D / Eₐ', 12, INK)
            p.restore()
            if self.curve:
                p.setPen(G.QPen(G.QColor(BLUE), 2.5))
                p.drawPath(path)
                for level, text, color in [(1.83, '存在负能奇态   gμ > 1', TEAL),
                                           (0.30, '无负能奇态   gμ ≤ 1', RUST)]:
                    # 把区域标注放到当前点另一侧，避免遮挡。
                    if abs(level - self.g) < .15:
                        level = level + .30 if level > 1 else .46
                    cx = x(13.5 if self.s < 10 else 6.8)
                    caption(p, (cx-94, y(level)-11, 188, 22), text, 12, color, CENTER, True)
            else:
                caption(p, (b.left(), b.top(), b.width(), b.height()), '正在计算所选网格的临界线…', 13)
            xx, yy = x(self.s), y(self.g)
            line(p, b.left(), yy, b.right(), yy, '#596F80', 1, True)
            line(p, xx, b.bottom(), xx, yy, '#596F80', 1, True)
            if self.sc and isfinite(self.sc):
                dot(p, x(self.sc), yy, 5.3, '#FFFFFF', BLUE, 2.2)
            dot(p, xx, yy, 6.8, '#E06022', 'white', 2.2)
            dot(p, xx, yy, 7.6, 'transparent', '#9A411A', .85)


class ModeView(W.QWidget):
    """延迟创建 Matplotlib 画布；3D 视角由用户拖动，更新参数时保留视角。"""
    def __init__(self):
        super().__init__()
        self.box = W.QVBoxLayout(self)
        self.box.setContentsMargins(12, 10, 12, 10)
        self.top = label('', 'section')
        self.tip = label('', 'tip')
        self.tip.setWordWrap(True)
        self.canvas = self.key = self.axes = None
        self.box.addWidget(self.top)
        self.box.addWidget(self.tip)

    def show_field(self, s, n, method, surface, field):
        if self.key == (s, n, method, surface):
            return
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.colors import LinearSegmentedColormap
        if self.canvas is None:
            self.canvas = FigureCanvasQTAgg(Figure(figsize=(5, 3), dpi=100))
            self.canvas.setSizePolicy(W.QSizePolicy.Policy.Ignored, W.QSizePolicy.Policy.Ignored)
            self.box.insertWidget(1, self.canvas, 1)
        x, y, z = field
        az, el = -59., 26.
        if self.key and self.key[-1] and surface:
            az, el = self.axes.azim, self.axes.elev
        fig = self.canvas.figure
        fig.clear()
        cm = LinearSegmentedColormap.from_list('odd', ['#155592', '#69B1D8', '#FBFCFA', '#F6B470', '#B33D27'])
        a = self.axes = fig.add_axes([.114, .145, .744, .81] if not surface else [.018, .08, .824, .86],
                                     projection='3d' if surface else None)
        X, Y = np.meshgrid(x, y)
        if surface:
            a.set_box_aspect((x[-1], y[-1], y[-1]*.85), zoom=1.04)
            a.set_proj_type('ortho')
            a.view_init(el, az)
            plot = a.plot_surface(X, Y, z, cmap=cm, vmin=-1, vmax=1, rcount=90, ccount=160,
                                  linewidth=0, antialiased=False)
            plot.set_clip_on(False)  # 旋转时，避免长方形的边角被坐标框裁切
            a.set_zlim(-1.05, 1.05)
            a.set_zticks([-1, 0, 1])
            a.set_yticks(np.linspace(-int(y[-1]), int(y[-1]), 5))
            a.grid(False)
        else:
            plot = a.contourf(X, Y, z, levels=np.linspace(-1, 1, 61), cmap=cm, vmin=-1, vmax=1)
            a.contour(X, Y, z, levels=np.arange(-.9, .91, .2), colors=['#203E54'], linewidths=.48, alpha=.55)
            a.axvline(0, color='#526578', lw=1.05, ls='--')
            angle = np.linspace(0, 2*pi, 200)
            for c in (-s/2, s/2):
                a.plot(c+np.cos(angle), np.sin(angle), color=INK, lw=1.5)
            a.set_aspect('equal')
            a.spines[:].set_color('#B9CEDA')
        a.set(xlim=(x[0], x[-1]), ylim=(y[0], y[-1]), xlabel='x / a', ylabel='y / a')
        a.tick_params(labelsize=8, colors=SOFT, pad=1)
        a.xaxis.labelpad = 2
        a.yaxis.labelpad = 2
        bar = fig.colorbar(plot, cax=fig.add_axes([.89, .18, .02, .66]), ticks=[-1, -.5, 0, .5, 1])
        bar.ax.tick_params(labelsize=8, colors=SOFT)
        bar.ax.set_title('u', fontsize=10, color=INK)
        bar.outline.set_visible(False)
        self.top.setText('零能主模态   /   ' + ('拖动旋转三维曲面' if surface else '等值线与两井边界'))
        self.tip.setText('按对应临界阱深延拓到盘外，峰值归一为 1。蓝、橙代表相反符号。固定 s 时，改变 g 只改变判据；图中不是负能波函数或概率密度。')
        self.key = s, n, method, surface
        self.canvas.draw_idle()


# 窗口样式与布局
_STYLE = """
QWidget#DoubleWell { background: #F0F4F8; }
QLabel, QPushButton, QComboBox, QDoubleSpinBox, QTabBar, QTextBrowser {
    color: #162F44; font-size: 13px; background: transparent;
}
QFrame#panel, QFrame#stats { background: white; border: 1px solid #D6E0E8; border-radius: 12px; }
QLabel#title { font-size: 21px; font-weight: 700; }
QLabel#sub { color: #536C7F; font-size: 14px; }
QLabel#section { font-size: 14px; font-weight: 600; }
QLabel#tip, QLabel#legend { color: #51697A; font-size: 12px; }
QLabel#number { font-size: 17px; font-weight: 600; }
QLabel#explain { background: #EEF5FA; border-radius: 7px; color: #234860; padding: 7px 10px; font-size: 12px; }
QPushButton, QComboBox, QDoubleSpinBox {
    background: white; border: 1px solid #C3D2DD; border-radius: 6px; min-height: 28px; padding: 1px 7px;
}
QComboBox QAbstractItemView { color: #142C40; background: white; selection-color: white; selection-background-color: #216095; }
QPushButton:hover, QComboBox:hover, QDoubleSpinBox:hover { border-color: #3780B0; background: #F0F7FB; }
QPushButton:pressed { background: #DFECF5; }
QPushButton:disabled { color: #8796A3; background-color: #F1F5F8; border-color: #E0E8EE; }
QPushButton#primary { background: #174B76; color: white; border: none; font-weight: 600; min-height: 34px; }
QPushButton#primary:hover { background: #236695; }
QPushButton#reset { border: 0; color: #1D6091; }
QPushButton#current { background: #E8F2F9; color: #17578A; border-color: #C4DDEC; }
QDoubleSpinBox:focus { border-color:#246490; background:#F1F7FC; }
QDoubleSpinBox { font-weight: 600; color: #164D75; }
QSlider:horizontal { height: 22px; }
QSlider::groove:horizontal { background: #E3EBF1; height: 5px; border-radius: 2px; }
QSlider::sub-page:horizontal { background: #2E7799; border-radius: 2px; }
QSlider::handle:horizontal { background: white; border: 3px solid #23628A; width: 10px; margin: -6px 0; border-radius: 8px; }
QFrame#rule { background: #DFE7ED; border: none; max-height: 1px; min-height: 1px; }
QTabBar::tab { padding: 9px 14px 8px; color: #526779; border: none; border-bottom: 2px solid white; }
QTabBar::tab:hover { color: #14507D; background: #F4F9FB; }
QTabBar::tab:selected { color: #115382; border-bottom: 2px solid #146194; font-weight: 600; }
QTextBrowser { background:white; border:none; padding: 4px 10px; selection-background-color:#2E7799; }
"""


def rule():
    bar = W.QFrame()
    bar.setObjectName('rule')
    return bar


def panel(role='panel'):
    frame = W.QFrame()
    frame.setObjectName(role)
    return frame


class Ui_DoubleWell:
    """与 QWidget 组合使用；信号连接由 DoubleWellFrame 负责。"""
    def setupUi(self, grids):
        self.setObjectName('DoubleWell')
        # Windows 的离屏渲染插件可能未列出系统字体。
        if sys.platform == 'win32' and not G.QFontDatabase.families():
            import os
            for filename in ('msyh.ttc', 'msyhbd.ttc', 'seguisym.ttf'):
                font_path = Path(os.environ.get('WINDIR', 'C:/Windows')) / 'Fonts' / filename
                if font_path.is_file():
                    G.QFontDatabase.addApplicationFont(str(font_path))
        available = set(G.QFontDatabase.families())
        for name in ('Microsoft YaHei UI', 'Microsoft YaHei', 'PingFang SC', 'Noto Sans CJK SC'):
            if name in available:
                self.setFont(G.QFont(name))
                break
        self.setStyleSheet(_STYLE)
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(14, 10, 14, 14)
        layout.setSpacing(10)
        head = W.QHBoxLayout()
        head.setSpacing(10)
        head.addWidget(label('二维双势阱', 'title'))
        head.addWidget(label('反对称束缚态的临界条件', 'sub'))
        head.addStretch(1)
        self.explain_button = button('原理说明')
        head.addWidget(self.explain_button)
        self.paper_button = button('查看论文  PDF', 'current')
        head.addWidget(self.paper_button)
        layout.addLayout(head)
        row = W.QHBoxLayout()
        row.setSpacing(12)
        row.addWidget(self._controls(grids))
        right = W.QVBoxLayout()
        right.setSpacing(10)
        right.addWidget(self._metrics())
        right.addWidget(self._views(), 1)
        row.addLayout(right, 1)
        layout.addLayout(row, 1)

    def _controls(self, grids):
        card = panel()
        card.setFixedWidth(238)
        col = W.QVBoxLayout(card)
        col.setContentsMargins(15, 10, 15, 14)
        col.setSpacing(6)
        name = W.QHBoxLayout()
        name.addWidget(label('模型参数', 'section'))
        name.addStretch()
        self.reset_button = button('重置', 'reset')
        name.addWidget(self.reset_button)
        col.addLayout(name)
        col.addWidget(rule())

        def make_parameter(name, lo, hi, places, step, help_text):
            line_edit = W.QHBoxLayout()
            line_edit.addWidget(label(name))
            v = W.QDoubleSpinBox()
            v.setDecimals(places)
            v.setRange(lo, hi)
            v.setSingleStep(step)
            v.setButtonSymbols(W.QAbstractSpinBox.ButtonSymbols.NoButtons)
            v.setAlignment(CENTER)
            v.setFixedWidth(96)
            v.setKeyboardTracking(False)
            v.setAccessibleName(name)
            v.setToolTip(help_text)
            line_edit.addWidget(v)
            col.addLayout(line_edit)
            slider = W.QSlider(Qt.Orientation.Horizontal)
            slider.setAccessibleName(name)
            slider.setRange(round(1000*lo), round(1000*hi))
            slider.setSingleStep(round(step*1000))
            slider.setPageStep(round(step*10000))
            col.addWidget(slider)
            return v, slider

        self.sbox, self.sslider = make_parameter('间距  s = d/a', 2., 20., 5, .05, '中心距 d 与半径 a 之比，须不小于 2')
        shortcuts = W.QHBoxLayout()
        self.near_button = button('相切  2')
        shortcuts.addWidget(self.near_button)
        self.far_button = button('远距  20')
        shortcuts.addWidget(self.far_button)
        col.addLayout(shortcuts)
        col.addSpacing(7)
        self.gbox, self.gslider = make_parameter('阱深  g = D/Eₐ', G_MIN, G_MAX, 4, .01, 'Eₐ = ℏ²/(2ma²)，两口井等深')
        limits = W.QHBoxLayout()
        limits.addWidget(label('0.10   浅', 'tip'))
        limits.addWidget(label('深   2.50', 'tip', RIGHT))
        col.addLayout(limits)
        col.addStretch(1)
        col.addWidget(rule())
        col.addWidget(label('数值离散', 'section'))
        self.grid = W.QComboBox()
        self.grid.addItems([f'{n} 个圆环   /   {4*n*n} 格点' for n in grids])
        self.grid.setAccessibleName('圆环网格')
        self.method = W.QComboBox()
        self.method.addItems(['A   奇异性减除法', 'B   等面积小圆盘法'])
        self.method.setAccessibleName('对角元处理方案')
        for choice in (self.grid, self.method):
            col.addWidget(choice)
        self.grid_note = label('', 'tip')
        self.grid_note.setWordWrap(True)
        col.addWidget(self.grid_note)
        col.addStretch(1)
        col.addWidget(rule())
        self.seek = button('定位临界间距', 'current')
        self.play = button('演示两井靠近', 'primary')
        col.addWidget(self.seek)
        col.addWidget(self.play)
        desc = label('固定阱深，让两井从远处靠近。越过临界线时，观察奇态判据的变化。', 'tip')
        desc.setWordWrap(True)
        col.addWidget(desc)
        return card

    def _metrics(self):
        frame = panel('stats')
        row = W.QHBoxLayout(frame)
        row.setContentsMargins(11, 10, 11, 10)
        row.setSpacing(4)
        self.badge = label('', align=CENTER)
        self.badge.setFixedSize(132, 56)
        row.addWidget(self.badge)
        self.values = []
        for name in ('最大本征值 μ', '判据 gμ', '临界阱深 g<sub>c</sub>', '临界间距 s<sub>c</sub>'):
            pair = W.QVBoxLayout()
            pair.setSpacing(2)
            pair.addWidget(label(name, 'tip', CENTER))
            value = label('—', 'number', CENTER)
            self.values.append(value)
            pair.addWidget(value)
            row.addLayout(pair, 1)
        return frame

    def _views(self):
        frame = panel()
        col = W.QVBoxLayout(frame)
        col.setContentsMargins(10, 3, 10, 10)
        col.setSpacing(5)
        self.tabs = W.QTabBar()
        self.tabs.setDrawBase(False)
        self.tabs.setExpanding(False)
        for name in ('临界相图', '二维等值线', '三维曲面', '论文复算'):
            self.tabs.addTab(name)
        col.addWidget(self.tabs)
        col.addWidget(rule())
        self.stack = W.QStackedWidget()
        col.addWidget(self.stack, 1)
        phase = W.QWidget()
        box = W.QVBoxLayout(phase)
        box.setContentsMargins(0, 0, 0, 0)
        box.setSpacing(5)
        self.disks = WellPicture()
        self.disks.setMinimumHeight(106)
        self.disks.setMaximumHeight(175)
        box.addWidget(self.disks, 2)
        box.addWidget(rule())
        self.plane = PhasePlane()
        box.addWidget(self.plane, 5)
        legend = W.QHBoxLayout()
        for text in ('<b style="color:#D55C22">●</b>　当前参数', '<b style="color:#205689">○</b>　临界点',
                     '虚线：当前阱深与间距'):
            legend.addWidget(label(text, 'legend', CENTER))
        box.addLayout(legend)
        self.advice = label('', 'explain')
        self.advice.setWordWrap(True)
        self.advice.setMinimumHeight(42)
        box.addWidget(self.advice)
        self.stack.addWidget(phase)
        self.mode = ModeView()
        self.stack.addWidget(self.mode)
        self.report = W.QTextBrowser()
        self.stack.addWidget(self.report)
        return frame
