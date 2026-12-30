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


def _curve_steps(n, method):
    samples = np.r_[np.linspace(2, 6, 25), np.linspace(6, 20, 35)[1:]]
    points = []
    for s in samples:
        points.append((s, 1 / compute_mu(s, n, method)))
        yield
    return points


# 三、控制器：连接界面与数值计算，管理计算任务和演示进度。
from PySide6 import QtCore as C, QtGui as G, QtWidgets as W
from PySide6.QtCore import Qt
from ui.double_well_ui import RUST, TEAL, Ui_DoubleWell


class DoubleWellFrame(W.QWidget, Ui_DoubleWell):
    """既能单独运行，也能作为平台中 QDialog 的子控件。"""
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle(TITLE)
        if isinstance(parent, W.QDialog):
            parent.setAttribute(Qt.WidgetAttribute.WA_DeleteOnClose)
        self.curves = {}
        self.jobs = {}
        self.grid_key = self.root_key = self.sc = self.bench = None
        self.job_timer = C.QTimer(self, interval=4)
        self.job_timer.timeout.connect(self._step)
        self.play_timer = C.QTimer(self, interval=42)
        self.play_timer.timeout.connect(self._advance)
        self.plot_timer = C.QTimer(self, interval=130, singleShot=True)
        self.plot_timer.timeout.connect(self._plot_mode)
        self.setupUi(GRIDS)
        self._connect_controls()
        self.reset()

    def _connect_controls(self):
        self.explain_button.clicked.connect(self._explain)
        self.paper_button.clicked.connect(self._open_paper)
        self.reset_button.clicked.connect(self.reset)
        self.near_button.clicked.connect(lambda: self.select(S_MIN, self.gbox.value()))
        self.far_button.clicked.connect(lambda: self.select(S_MAX, self.gbox.value()))
        self.seek.clicked.connect(self._seek)
        self.play.clicked.connect(self._toggle_run)
        self.grid.currentIndexChanged.connect(self._manual)
        self.method.currentIndexChanged.connect(self._manual)
        self.plane.picked.connect(self.select)
        self.tabs.currentChanged.connect(self._tab_changed)
        self._bind_parameter(self.sbox, self.sslider)
        self._bind_parameter(self.gbox, self.gslider)

    def _bind_parameter(self, box, slider):
        box.valueChanged.connect(lambda value: self._edit(box, slider, value))
        slider.valueChanged.connect(lambda pos: self._edit(box, slider, pos / 1000))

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
        s = self.plane.s
        surface = self.tabs.currentIndex() == 2
        field = mode_field(s, *self.grid_key)
        self.mode.show_field(s, *self.grid_key, surface, field)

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
