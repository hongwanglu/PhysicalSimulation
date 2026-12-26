# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 计算物理课程小组（本案例作者）
# This program is free software under the GNU General Public License v3
# or any later version, without any warranty. https://www.gnu.org/licenses/
"""二维双圆势阱：反对称负能束缚态能否存在？

在仓库中运行 uv run python double_well.py，或从“量子力学”菜单打开。
加 --check 可在终端复算论文的两张表（这一路径只需 NumPy）。

长度单位 a，能量单位 Ea = ℏ²/(2ma²)。限定 s = d/a ≥ 2，g = D/Ea > 0。
右半平面的零能镜像核为 ln(|r-r'像| / |r-r'|)/(2π)。在右圆盘上求
最大本征值 μ(s)；存在至少一个负能奇态的充要条件为 g μ(s) > 1。
等号是零能阈值。程序不求有限负能量，不把零能模态当作归一化波函数。
"""
from functools import lru_cache
from time import perf_counter
from math import isfinite, log, pi, sqrt
from pathlib import Path
import sys

import numpy as np


PAPER = Path(__file__).resolve().parent / 'doc' / '二维双浅势阱反对称束缚态.pdf'
TITLE = '二维双势阱：反对称束缚态的临界条件'
GRIDS = (8, 12, 16, 20)
METHODS = ('subtract', 'disk')
S_MIN, S_MAX = 2.0, 20.0
G_MIN, G_MAX = 0.10, 2.50


# 一、零能积分算子的数值离散（论文第 3、4 节）
@lru_cache(maxsize=4)
def _geometry(n):
    """每环 4(2k+1) 格，等面积 ΔA=π/(4n²)。只存 y>0 的一半节点。"""
    if not isinstance(n, (int, np.integer)) or not 1 <= n <= 24:
        raise ValueError('径向环数须为 1–24 的整数')
    k = np.arange(n)
    counts = 2 * (2 * k + 1)
    r = np.repeat((k + 0.5) / n, counts)
    theta = np.concatenate([(np.arange(m) + 0.5) * pi / m for m in counts])
    u, y = r * np.cos(theta), r * np.sin(theta)  # 以右井中心为原点
    dx2 = (u[:, None] - u) ** 2
    direct = dx2 + (y[:, None] - y) ** 2
    reflected = dx2 + (y[:, None] + y) ** 2
    np.fill_diagonal(direct, np.inf)  # 自作用项单独处理，1/∞=0
    return u, y, 1 / direct, 1 / reflected


def _matrix(s, n, method):
    """关于 y=0 偶对称约化；并未改变论文的总格点数、权重或对角方案。"""
    if not isfinite(s) or s < 2:
        raise ValueError('中心距比 s 必须有限且不小于 2')
    u, y, inv1, inv2 = _geometry(n)
    x = u + s / 2
    N = 4 * n**2
    # 主模态可取正，故关于 y→−y 为偶。把上下两半的源点贡献相加。
    # 式 (15) 的距离平方比为 1 + 4 x_i x_j / |r_i-r_j|²。
    z = np.multiply.outer(2 * x, 2 * x)
    M = np.log1p(z * inv1)
    M += np.log1p(z * inv2)
    M /= 4 * N
    if method == 'subtract':
        h = 0.5 * np.log(np.hypot(s + u, y)) + (1 - u*u - y*y) / 4
        diag = h - M.sum(axis=1)
    elif method == 'disk':
        rho = 1 / sqrt(N)
        diag = (np.log(2 * x / rho) + 0.5) / (2 * N)
    else:
        raise ValueError('未知的对角元处理方案')
    # 已存在的对角值来自 (x_i,−y_i)，不能用 fill_diagonal 将其覆盖。
    M[np.diag_indices_from(M)] += diag
    return M


@lru_cache(maxsize=320)
def principal(s, n=16, method='subtract'):
    """返回最大本征值和峰值归一化的上半盘主模态；不缓存稠密矩阵。"""
    M = _matrix(s, n, method)
    v = np.full(len(M), 1 / sqrt(len(M)))
    shift = max(0.0, -float(M.diagonal().min()))
    for _ in range(300):
        w = np.einsum('ij,j->i', M, v)
        mu = float(v @ w)
        if np.linalg.norm(w - mu*v) <= 1e-11 * max(1.0, abs(mu)):
            break
        w += shift * v  # 若需平移到非负矩阵，瑞利商仍对原矩阵计算
        v = w / np.linalg.norm(w)
    else:
        values, vectors = np.linalg.eigh(M)
        mu, v = float(values[-1]), vectors[:, -1]
    v = v / v[np.argmax(np.abs(v))]
    v.flags.writeable = False
    return mu, v


def compute_mu(s, Nr, diag_method='subtract'):
    return principal(float(s), Nr, diag_method)[0]


def _root_steps(g, n, method, lo=S_MIN, hi=S_MAX, tol=1e-8):
    """二分步骤。返回 0 表示相切仍有奇态；∞ 是‘超出本搜索区间’的标记。"""
    if not (0 < g < np.inf and 2 <= lo < hi < np.inf and 0 < tol < np.inf):
        raise ValueError('要求 g>0，2≤下限<上限且容差为正，所有数均须有限')
    for s in (lo, hi):
        f = g * compute_mu(s, n, method) - 1
        yield
        if abs(f) <= 2e-14:
            return s
        if s == lo and f > 0:
            return 0.0
        if s == hi and f < 0:
            return np.inf
    while hi - lo > tol:
        mid = (lo + hi) / 2
        if mid in (lo, hi):
            break
        if g * compute_mu(mid, n, method) < 1:
            lo = mid
        else:
            hi = mid
        yield
    return (lo + hi) / 2


def _finish(gen):
    while True:
        try:
            next(gen)
        except StopIteration as result:
            return result.value


def find_critical_s(g_target, Nr, s_low=2., s_high=20., tol=1e-7, diag_method='subtract'):
    sc = _finish(_root_steps(g_target, Nr, diag_method, s_low, s_high, tol))
    if sc == 0:
        raise ValueError('搜索下限已满足 gμ>1，区间内无根')
    if not isfinite(sc):
        raise ValueError('搜索上限仍满足 gμ<1，请增大上限')
    return sc


def _benchmark():
    """表 1、2 及二阶外推；分步计算，便于界面在两步间响应操作。"""
    checks = []
    for s in (2., 20.):
        checks.append((s, 0.5 * log(s) + 0.125, compute_mu(s, 12), 0.5 * log(s+1) + 0.25))
        yield
    rows = []
    for n in GRIDS:
        a = yield from _root_steps(1, n, 'subtract', 3., 7., 1e-7)
        b = yield from _root_steps(1, n, 'disk', 3., 7., 1e-7)
        rows.append((n, a, b))
    r2 = (GRIDS[-1] / GRIDS[-2])**2
    extrap = [(r2 * rows[-1][i] - rows[-2][i]) / (r2 - 1) for i in (1, 2)]
    return checks, rows, extrap


def self_check():
    checks, rows, extrap = _finish(_benchmark())
    for s, lo, mu, hi in checks:
        print(f's = {s:4.1f} : {lo:.5f} ≤ μ = {mu:.5f} ≤ {hi:.5f}')
        if not lo <= mu <= hi:
            raise ArithmeticError('双点校验超出解析界')
    print(' Nr     N       s_c (A)      s_c (B)')
    for n, a, b in rows:
        print(f'{n:3d} {4*n*n:5d} {a:13.7f} {b:12.7f}')
    print('Richardson (A, B):', *(f'{v:.6f}' for v in extrap))
    if not (checks[0][2] < 1 < checks[1][2]) or max(abs(v-5.6644) for v in extrap) > 0.0001:
        raise ArithmeticError('临界值与论文不符，请检查计算环境')


if __name__ == '__main__' and '--check' in sys.argv:
    self_check()
    raise SystemExit(0)


# 二、模态的可视化。只使用主本征向量，不构造有限负能态。
@lru_cache(maxsize=5)
def mode_field(s, n, method):
    """用临界耦合 1/μ 将盘内主模态延拓到盘外，计算第一象限后反射。

    仅对绘图中的近奇异求积，以半径 ρ 的等面积小圆盘替代点源。
    当 R<ρ，ln R² 的圆盘平均为 ln ρ² + R²/ρ² − 1；其余点取 ln R²。
    这种可视化平滑不参与 μ、临界曲线或临界间距的计算。
    """
    mu, v = principal(s, n, method)
    u, y, _, _ = _geometry(n)
    xp = np.tile(u + s/2, 2)
    yp = np.r_[y, -y]
    weights = np.tile(v, 2) / (4 * len(xp) * mu)
    rho2 = 1 / len(xp)

    def disk_log(d2):
        near = d2 < rho2
        cell = log(rho2) + d2[near] / rho2 - 1
        np.log(d2, out=d2, where=~near)
        d2[near] = cell
        return d2

    xmax = s/2 + 2.3
    ymax = max(2.15, xmax/2.35)
    x = np.linspace(0, xmax, max(66, round(10*xmax)))
    y = np.linspace(0, ymax, 50)
    X, Y = (a.reshape(-1, 1) for a in np.meshgrid(x, y))
    z = np.empty(X.size)
    for start in range(0, z.size, 96):  # 分块限制内存占用
        rows = slice(start, start + 96)
        dy2 = (Y[rows] - yp)**2
        kernel = disk_log((X[rows] + xp)**2 + dy2)
        kernel -= disk_log((X[rows] - xp)**2 + dy2)
        z[rows] = np.einsum('ij,j->i', kernel, weights)
    z = z.reshape(len(y), len(x)) / np.max(np.abs(z))
    z = np.vstack([z[:0:-1], z])
    return np.r_[-x[:0:-1], x], np.r_[-y[:0:-1], y], np.hstack([-z[:, :0:-1], z])


# 三、PySide6 界面。与宿主共用 QApplication，不更改其全局绘图或字体设置。
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from PySide6.QtCore import Qt, QPointF, QRectF

INK, SOFT, BLUE, TEAL, RUST = '#142C40', '#50687D', '#205689', '#08766D', '#AD472C'
CENTER = Qt.AlignmentFlag.AlignCenter
LEFT = Qt.AlignmentFlag.AlignLeft | Qt.AlignmentFlag.AlignVCenter
RIGHT = Qt.AlignmentFlag.AlignRight | Qt.AlignmentFlag.AlignVCenter


def label(text, role='', align=LEFT):
    item = W.QLabel(text)
    item.setObjectName(role)
    item.setAlignment(align)
    return item


def button(text, action, role=''):
    b = W.QPushButton(text)
    b.setObjectName(role)
    b.setCursor(Qt.CursorShape.PointingHandCursor)
    b.setAutoDefault(False)
    b.clicked.connect(action)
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

    def show_field(self, s, n, method, surface):
        if self.key == (s, n, method, surface):
            return
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_qtagg import FigureCanvasQTAgg
        from matplotlib.colors import LinearSegmentedColormap
        if self.canvas is None:
            self.canvas = FigureCanvasQTAgg(Figure(figsize=(5, 3), dpi=100))
            self.canvas.setSizePolicy(W.QSizePolicy.Policy.Ignored, W.QSizePolicy.Policy.Ignored)
            self.box.insertWidget(1, self.canvas, 1)
        x, y, z = mode_field(s, n, method)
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


# 四、界面布局与交互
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


def _curve_steps(n, method):
    samples = np.r_[np.linspace(2, 6, 25), np.linspace(6, 20, 35)[1:]]
    points = []
    for s in samples:
        points.append((s, 1 / compute_mu(s, n, method)))
        yield
    return points


class DoubleWellFrame(W.QWidget):
    """既能单独运行，也能作为平台中 QDialog 的子控件。"""
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setObjectName('DoubleWell')
        self.setWindowTitle(TITLE)
        if isinstance(parent, W.QDialog):
            parent.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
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
        self.curves = {}
        self.jobs = {}
        self.grid_key = self.root_key = self.sc = self.bench = None
        self.job_timer = C.QTimer(self, interval=4)
        self.job_timer.timeout.connect(self._step)
        self.play_timer = C.QTimer(self, interval=42)
        self.play_timer.timeout.connect(self._advance)
        self.plot_timer = C.QTimer(self, interval=130, singleShot=True)
        self.plot_timer.timeout.connect(self._plot_mode)
        layout = W.QVBoxLayout(self)
        layout.setContentsMargins(14, 10, 14, 14)
        layout.setSpacing(10)
        head = W.QHBoxLayout()
        head.setSpacing(10)
        head.addWidget(label('二维双势阱', 'title'))
        head.addWidget(label('反对称束缚态的临界条件', 'sub'))
        head.addStretch(1)
        head.addWidget(button('原理说明', self._explain))
        head.addWidget(button('查看论文  PDF', self._open_paper, 'current'))
        layout.addLayout(head)
        row = W.QHBoxLayout()
        row.setSpacing(12)
        row.addWidget(self._controls())
        right = W.QVBoxLayout()
        right.setSpacing(10)
        right.addWidget(self._metrics())
        right.addWidget(self._views(), 1)
        row.addLayout(right, 1)
        layout.addLayout(row, 1)
        self.reset()

    def _controls(self):
        card = panel()
        card.setFixedWidth(238)
        col = W.QVBoxLayout(card)
        col.setContentsMargins(15, 10, 15, 14)
        col.setSpacing(6)
        name = W.QHBoxLayout()
        name.addWidget(label('模型参数', 'section'))
        name.addStretch()
        name.addWidget(button('重置', self.reset, 'reset'))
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
            v.valueChanged.connect(lambda val: self._edit(v, slider, val))
            slider.valueChanged.connect(lambda i: self._edit(v, slider, i/1000))
            col.addWidget(slider)
            return v, slider

        self.sbox, self.sslider = make_parameter('间距  s = d/a', 2., 20., 5, .05, '中心距 d 与半径 a 之比，须不小于 2')
        shortcuts = W.QHBoxLayout()
        shortcuts.addWidget(button('相切  2', lambda: self.select(2., self.gbox.value())))
        shortcuts.addWidget(button('远距  20', lambda: self.select(20., self.gbox.value())))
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
        self.grid.addItems([f'{n} 个圆环   /   {4*n*n} 格点' for n in GRIDS])
        self.grid.setAccessibleName('圆环网格')
        self.method = W.QComboBox()
        self.method.addItems(['A   奇异性减除法', 'B   等面积小圆盘法'])
        self.method.setAccessibleName('对角元处理方案')
        for choice in (self.grid, self.method):
            choice.currentIndexChanged.connect(self._manual)
            col.addWidget(choice)
        self.grid_note = label('', 'tip')
        self.grid_note.setWordWrap(True)
        col.addWidget(self.grid_note)
        col.addStretch(1)
        col.addWidget(rule())
        self.seek = button('定位临界间距', self._seek, 'current')
        self.play = button('演示两井靠近', self._toggle_run, 'primary')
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
        self.plane.picked.connect(self.select)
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
        self.tabs.currentChanged.connect(self._tab_changed)
        return frame

    # 所有操作（滑块、输入框、点击相图和演示）均走同一条更新路径。
    @staticmethod
    def _sync(box, slider, value):
        with C.QSignalBlocker(box), C.QSignalBlocker(slider):
            box.setValue(value)
            slider.setValue(round(1000 * box.value()))

    def _edit(self, box, slider, value):
        self._sync(box, slider, value)
        self._manual()

    def _manual(self):
        self._pause()
        self._refresh()

    def select(self, s, g):
        self._sync(self.sbox, self.sslider, s)
        self._sync(self.gbox, self.gslider, g)
        self._manual()

    def reset(self):
        with C.QSignalBlocker(self.grid), C.QSignalBlocker(self.method):
            self.grid.setCurrentIndex(2)
            self.method.setCurrentIndex(0)
        self.select(8., 1.)
        self.tabs.setCurrentIndex(0)

    def _refresh(self):
        s, g = self.sbox.value(), self.gbox.value()
        key = GRIDS[self.grid.currentIndex()], METHODS[self.method.currentIndex()]
        self.disks.s = self.plane.s = s
        self.disks.g = self.plane.g = g
        self.disks.update()
        mu = compute_mu(s, *key)
        self.plane.gc = 1 / mu
        if key != self.grid_key:
            self.grid_key = key
            self.grid_note.setText('以解析行和修正奇异项，适合定位临界间距。' if key[1] == 'subtract'
                                   else '以等面积圆盘近似自作用项，与方案 A 交叉验证。')
            self.jobs.pop('curve', None)
            self.plane.curve = self.curves.get(key, ())
            if not self.plane.curve:
                self.jobs['curve'] = _curve_steps(*key)
        if (g, key) != self.root_key:
            self.root_key = (g, key)
            self.sc = None
            self.jobs['root'] = _root_steps(g, *key)
        if self.jobs:
            self.job_timer.start()
        if self.tabs.currentIndex() in (1, 2):
            self._schedule_mode()
        self._status()

    def _status(self):
        p = self.plane
        p.sc = self.sc
        p.update()
        mu, ratio = 1 / p.gc, p.g / p.gc
        # 当 gμ 显示到五位小数已不能和 1 区分时，单列为临界附近。
        if abs(ratio - 1) <= 5e-6:
            title, formula = '临界附近', 'gμ ≈ 1'
            fg, bg = '#825300', '#FFF1CC'
        elif ratio > 1:
            title, formula = '存在负能奇态', 'gμ &gt; 1'
            fg, bg = TEAL, '#DCF3ED'
        else:
            title, formula = '无负能奇态', 'gμ &lt; 1'
            fg, bg = RUST, '#FCEDE5'
        self.badge.setStyleSheet(f'color:{fg}; background:{bg}; border-radius:8px;')
        self.badge.setText(f'<b>{title}</b><br>{formula}')
        self.values[1].setStyleSheet('color:'+fg+';')
        valid = self.sc is not None and self.sc > 0 and isfinite(self.sc)
        self.seek.setEnabled(valid)
        if self.sc is None:
            root, tip = '…', '正在二分求解所选网格的临界间距。'
        elif not self.sc:
            root, tip = '无', '阱深超过相切时的临界阱深。两井从远处靠近至相切，负能奇态始终存在。'
        elif not isfinite(self.sc):
            root, tip = '> 20', '阱深较浅，临界间距在图示范围以外。继续增大间距才可能找到负能奇态。'
        else:
            root = f'{self.sc:.5f}'
            tip = f'当前网格的临界间距约为 {root}。仅当 s 大于临界间距时存在负能奇态；等号不计入。'
        self.advice.setText(tip)
        self.seek.setToolTip('保持 g 不变，通过二分法定位 s' if valid else tip)
        for item, val in zip(self.values, [f'{mu:.5f}', f'{ratio:.5f}', f'{p.gc:.5f}', root]):
            item.setText(val)

    def _step(self):
        # 有限时间片：一次只推进少数个矩阵。改参数时直接替换旧任务，避免旧值回写。
        until = perf_counter() + .010
        while self.jobs and perf_counter() < until:
            key = next(k for k in ('root', 'curve', 'bench') if k in self.jobs)
            try:
                next(self.jobs[key])
            except StopIteration as done:
                del self.jobs[key]
                if key == 'root':
                    self.sc = done.value
                    self._status()
                elif key == 'curve':
                    self.curves[self.grid_key] = self.plane.curve = done.value
                    self.plane.update()
                else:
                    self.bench = done.value
                    self._results()
        if not self.jobs:
            self.job_timer.stop()

    def _seek(self):
        if self.sc and isfinite(self.sc):
            self.select(self.sc, self.gbox.value())

    def _pause(self):
        self.play_timer.stop()
        self.play.setText('演示两井靠近')

    def _toggle_run(self):
        if self.play_timer.isActive():
            self._pause()
            return
        self.tabs.setCurrentIndex(0)
        if self.sbox.value() <= 2.00001:
            self.select(20., self.gbox.value())
        self.speed = max(.012, (self.sbox.value()-2) / 175)
        self.hold = 0
        self.play.setText('暂停演示')
        self.play_timer.start()

    def _advance(self):
        if self.hold:
            self.hold -= 1
            return
        s = self.sbox.value()
        new = max(2., s - self.speed)
        if self.sc and new <= self.sc < s-1e-5:
            new, self.hold = self.sc, 22  # 接近临界线时短暂停留
        self._sync(self.sbox, self.sslider, new)
        self._refresh()
        if self.sbox.value() <= 2.:
            self._pause()

    def hideEvent(self, event):
        self._pause()
        super().hideEvent(event)

    def _tab_changed(self, index):
        self._pause()
        self.plot_timer.stop()
        self.stack.setCurrentIndex((0, 1, 1, 2)[index])
        if index in (1, 2):
            self._schedule_mode()
        elif index == 3 and self.bench is None and 'bench' not in self.jobs:
            self.report.setHtml('<h3>正在复算论文表 1、表 2…</h3><p>固定 g = 1，使用两种对角元处理方案，分别求解四组网格的临界间距。</p>')
            self.jobs['bench'] = _benchmark()
            self.job_timer.start()

    def _schedule_mode(self):
        key = (self.plane.s, *self.grid_key, self.tabs.currentIndex() == 2)
        if self.mode.key != key:
            self.mode.top.setText('计算零能模态中…')
            self.plot_timer.start()
        else:
            self.plot_timer.stop()
            self.mode.top.setText('零能主模态   /   ' + ('拖动旋转三维曲面' if key[-1] else '等值线与两井边界'))

    def _plot_mode(self):
        self.mode.show_field(self.plane.s, *self.grid_key, self.tabs.currentIndex() == 2)

    def _results(self):
        def table(names, values):
            html = '<table width="100%" cellpadding="5" cellspacing="0"><tr bgcolor="#E4EFF7">'
            html += ''.join(f'<th>{name}</th>' for name in names) + '</tr>'
            for i, row in enumerate(values):
                color = '#F4F8FA' if i % 2 else '#FFFFFF'
                html += f'<tr bgcolor="{color}">' + ''.join(f'<td align="center">{v}</td>' for v in row) + '</tr>'
            return html + '</table>'
        checks, rows, extrap = self.bench
        values = [(f'{s:.0f}', f'{lo:.5f}', f'{mu:.5f}', f'{hi:.5f}', '存在' if mu > 1 else '不存在')
                  for s, lo, mu, hi in checks]
        conv = [(n, 4*n*n, f'{a:.5f}', f'{b:.5f}', '—' if i == 0 else f'{abs(a-rows[i-1][1]):.5f}')
                for i, (n, a, b) in enumerate(rows)]
        err = abs(extrap[0] - rows[-1][1])
        self.report.setHtml(f'''
          <p style="color:#18547D"><b>固定 g = 1 的独立复算</b>　下表按论文参数计算，不随左侧滑块改变。</p>
          <p><b>表 1　双点检验</b>　576 格点，方案 A</p>
          {table(['s','解析下界','μ(s)','解析上界','负能奇态'], values)}
          <p><b>表 2　网格收敛</b>　A：奇异性减除；B：等面积圆盘。二分区间 [3, 7]。</p>
          {table(['环数','总格点','临界间距 A','临界间距 B','A 相邻差'], conv)}
          <p><b>二阶 Richardson 外推</b>　加密比 r = 20/16，S∞ ≈ (r² S₂₀ − S₁₆) / (r² − 1)。</p>
          <p style="color:#08766D"><b>方案 A：{extrap[0]:.6f}　　 方案 B：{extrap[1]:.6f}</b></p>
          <p>方案 A 最细网格的剩余误差估计为 {err:.5f}。上方的实时读数是单个网格的数值，不是外推值。</p>''')

    def _open_paper(self):
        self._pause()
        if not PAPER.is_file() or not G.QDesktopServices.openUrl(C.QUrl.fromLocalFile(str(PAPER))):
            W.QMessageBox.information(self, '配套论文', f'请检查 doc 目录及系统的 PDF 阅读器：\n{PAPER}')

    def _explain(self):
        self._pause()
        W.QMessageBox.information(self, '为什么两井靠近，反而可能失去奇态？',
            '两个圆井的半径均为 a、深度均为 D。s = d/a ≥ 2 表示两井不重叠，'
            'g = D/Eₐ，Eₐ = ℏ²/(2ma²)。\n\n'
            '反对称条件 ψ(−x, y) = −ψ(x, y) 迫使波函数在中线上为零。两井越近，'
            '节线对井内波函数的限制越强。利用半平面的镜像格林函数，问题可约化到右圆盘。\n\n'
            'μ(s) 是零能积分算子的最大本征值，只取决于几何。存在负能奇态当且仅当 gμ(s) > 1。'
            '蓝线表示临界阱深 1/μ(s)。显示到五位小数时无法与 1 区分的结果标为“临界附近”，'
            '不能据此断言连续问题正好临界。\n\n'
            '试一试：重置后演示靠近，再把 g 调至 2.1 重试。注意相切处的差异。'
            '更换网格可观察临界点的数值漂移。“论文复算”始终使用文中固定参数。')


if __name__ == '__main__':
    app = W.QApplication(sys.argv)
    window = DoubleWellFrame()
    area = app.primaryScreen().availableGeometry()
    window.resize(min(1130, area.width()-36), min(775, area.height()-64))
    window.show()
    sys.exit(app.exec())
