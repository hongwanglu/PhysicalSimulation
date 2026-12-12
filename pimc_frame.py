# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU Lesser General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU Lesser General Public License for more details.
#
# You should have received a copy of the GNU Lesser General Public License
# along with this program.  If not, see <https://www.gnu.org/licenses/>.
#
# Copyright (C) 2026 HongwangLu
# Copyright (C) 2026 zhaoyang-phy

"""PIMC 一维量子谐振子案例的图形界面：参数面板 + 后台采样 + 运行报告与结果图。

计算核心在 pimc/pimc_harmonic.py；
本模块只做参数收集、QThread 调度与结果展示，不改动采样逻辑。
"""

import io
import os
import shutil
import sys
import tempfile
import traceback

from PySide6 import QtCore, QtWidgets, QtGui
from PySide6.QtCore import QThread, Signal

from pimc import pimc_harmonic as pimc

_HERE = os.path.dirname(os.path.abspath(__file__))
_DEFAULT_OUTDIR = os.path.join(_HERE, "pimc", "output_gui")
_REPORT_HTML = os.path.join(_HERE, "pimc", "PIMC_report.html")

_FIG_TITLES = {
    "fig1_position_distribution.png": "图1 位置分布",
    "fig2_imaginary_time_paths.png": "图2 虚时路径",
    "fig3_energy_estimators.png": "图3 能量估计子",
    "fig4_convergence_in_N.png": "图4 N 收敛",
    "fig5_blocking_curve.png": "图5 blocking 曲线",
    "fig6_thermalization.png": "图6 热化诊断",
}


def _safe_disconnect(signal, slot):
    try:
        signal.disconnect(slot)
    except (RuntimeError, TypeError):
        pass


class PIMCWorker(QThread):
    """后台只做采样与报告文本；绘图在主线程 on_done 中完成。"""

    progress = Signal(str)
    done = Signal(str, object)
    failed = Signal(str)
    stopped = Signal()

    def __init__(self, params, outdir, diag, run_scan, parent=None):
        super().__init__(parent)
        self.params = params
        self.outdir = outdir
        self.diag = diag
        self.run_scan = run_scan
        self._stop = False

    def stop(self):
        self._stop = True

    def run(self):
        try:
            p = self.params
            results = []
            for i in range(p["chains"]):
                if self._stop:
                    raise pimc.StopRequested("已手动停止")
                self.progress.emit(f"正在运行第 {i + 1}/{p['chains']} 条链（种子 {pimc.chain_seed(p['seed'], i)}）…")
                results.append(pimc.run_pimc(
                    p["beads"], p["beta"], p["delta"], p["thermal"], p["samples"],
                    seed=pimc.chain_seed(p["seed"], i), shift_step=p["shift_step"],
                    record_thermal=self.diag,
                    stop_check=lambda: self._stop,
                    progress=lambda d, t: self.progress.emit(
                        f"第 {i + 1}/{p['chains']} 条链：采样 {d}/{t} 轮…")))

            exact = pimc.exact_discrete(p["beads"], p["beta"], pimc.OMEGA_DEFAULT)
            buf = io.StringIO()
            pimc.print_report(results, exact, thermal=p["thermal"], samples=p["samples"],
                              stream=buf)
            pimc.acceptance_advice(results, stream=buf)
            report = buf.getvalue()

            records = None
            if self.run_scan:
                self.progress.emit(f"正在做 N 收敛扫描（{pimc.SCAN_N_CHAINS} 链 × {pimc.SCAN_N_SAMPLE} 轮，较慢）…")
                records = pimc.scan_convergence(
                    beta=p["beta"], delta=p["delta"], omega=pimc.OMEGA_DEFAULT,
                    shift_step=p["shift_step"],
                    stop_check=lambda: self._stop,
                    progress=lambda k, n, nb: self.progress.emit(f"N 收敛扫描：{k}/{n}（N={nb}）…"),
                    round_progress=lambda nb, d, t: self.progress.emit(
                        f"N 收敛扫描（N={nb}）：采样 {d}/{t} 轮…"))
                report += "\nN 收敛扫描：\n" + pimc.format_scan_table(records) + "\n"
            self.done.emit(report, {"results": results, "exact": exact, "records": records,
                                    "diag": self.diag, "outdir": self.outdir, "params": p})
        except pimc.StopRequested:
            self.stopped.emit()
        except Exception:
            self.failed.emit(traceback.format_exc())


class pimc_frame(QtWidgets.QFrame):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setWindowTitle("路径积分蒙特卡洛：一维量子谐振子")
        self.worker = None
        self._plotting = False

        layout = QtWidgets.QVBoxLayout(self)
        layout.addWidget(QtWidgets.QLabel(
            "PIMC：primitive 作用量 + Metropolis 采样（单珠更新 + 整体平移），"
            "维里 / 配置热 / 朴素三种估计子，blocking 与多链误差分析。ω 固定为 1，Δτ = β/N 为派生量。"))

        grid = QtWidgets.QGridLayout()
        self.spins = {}
        specs = [
            ("beads", "珠链数目 N", pimc.MIN_BEADS, pimc.MAX_BEADS, 1, pimc.N_DEFAULT),
            ("beta", "逆温 beta", 0.1, 100.0, 0.5, pimc.BETA_DEFAULT),
            ("delta", "试探位移 delta", 0.05, 5.0, 0.05, pimc.DELTA_DEFAULT),
            ("shift_step", "整体平移步长", 0.05, 5.0, 0.05, pimc.SHIFT_STEP_DEFAULT),
            ("thermal", "热化轮数", 0, 100000, 100, pimc.N_THERMAL_DEFAULT),
            ("samples", "采样轮数", pimc.MIN_SAMPLES, pimc.MAX_SAMPLES, 500, pimc.N_SAMPLE_DEFAULT),
            ("chains", "独立链数", 1, pimc.MAX_CHAINS, 1, pimc.CHAINS_REPORT),
            ("seed", "起始种子", 0, 1000000, 1, pimc.SEED_DEFAULT),
        ]
        float_keys = {"beta", "delta", "shift_step"}
        for i, (key, label, lo, hi, step, default) in enumerate(specs):
            if key in float_keys:
                spin = QtWidgets.QDoubleSpinBox()
                spin.setDecimals(3)
            else:
                spin = QtWidgets.QSpinBox()
            spin.setRange(lo, hi)
            spin.setSingleStep(step)
            spin.setValue(default)
            if key == "delta":
                spin.setToolTip("单珠试探位移半宽；接受率宜 40%–60%")
            if key == "shift_step":
                spin.setToolTip("高斯标准差，只加速质心（k=0 模）扩散；接受率宜 30%–80%")
            if key == "samples":
                spin.setToolTip(f"下限 {pimc.MIN_SAMPLES} 为图 3 滑窗所需；n<64 时 blocking 平台判据不可用")
            grid.addWidget(QtWidgets.QLabel(label), i // 4, (i % 4) * 2)
            grid.addWidget(spin, i // 4, (i % 4) * 2 + 1)
            self.spins[key] = spin
        layout.addLayout(grid)

        opts = QtWidgets.QHBoxLayout()
        self.chk_diag = QtWidgets.QCheckBox("诊断图（blocking 曲线 + 热化诊断）")
        self.chk_diag.setChecked(True)
        self.chk_scan = QtWidgets.QCheckBox(f"N 收敛扫描（{pimc.SCAN_N_CHAINS} 链 × {pimc.SCAN_N_SAMPLE} 轮，较慢）")
        self.chk_scan.setChecked(True)
        opts.addWidget(self.chk_diag)
        opts.addWidget(self.chk_scan)
        opts.addStretch()
        layout.addLayout(opts)

        buttons = QtWidgets.QHBoxLayout()
        self.btn_run = QtWidgets.QPushButton("运行")
        self.btn_stop = QtWidgets.QPushButton("停止")
        self.btn_stop.setEnabled(False)
        self.btn_stop.setToolTip("每 256 轮检查点停止（单条链内即可响应）")
        self.btn_report = QtWidgets.QPushButton("打开汇报幻灯片")
        self.btn_report.setToolTip("浏览器打开 pimc/PIMC_report.html（离线汇报幻灯片）")
        self.btn_cleanup = QtWidgets.QPushButton("清理旧结果")
        self.btn_cleanup.setToolTip(
            f"删除 {os.path.relpath(_DEFAULT_OUTDIR, _HERE)} 下全部 run_* 子目录"
            "（不影响 output/ 基准产物）")
        buttons.addWidget(self.btn_run)
        buttons.addWidget(self.btn_stop)
        buttons.addWidget(self.btn_report)
        buttons.addWidget(self.btn_cleanup)
        buttons.addStretch()
        layout.addLayout(buttons)

        self.status = QtWidgets.QLabel("就绪。默认参数即报告口径（6 链 × 6000 轮；含 N 收敛扫描约 4–5 分钟）。")
        layout.addWidget(self.status)

        self.tabs = QtWidgets.QTabWidget()
        self.report_view = QtWidgets.QTextBrowser()
        # NSimSun 中文等宽（CJK 恰为 ASCII 两倍宽）
        self.report_view.setFont(QtGui.QFont("NSimSun", 10))
        self.tabs.addTab(self.report_view, "运行报告")
        layout.addWidget(self.tabs, stretch=1)

        self.btn_run.clicked.connect(self.start_run)
        self.btn_stop.clicked.connect(self.stop_run)
        self.btn_report.clicked.connect(self.open_report)
        self.btn_cleanup.clicked.connect(self._cleanup_runs)

        # 集成运行时本控件嵌在 QDialog 里，收不到 closeEvent；拦截顶层窗口的关闭事件
        self._win = self.window()
        # 宿主不持有顶层窗口的引用，而 QDialog 关闭时默认不销毁，因此设为关闭即销毁
        self._win.setAttribute(QtCore.Qt.WA_DeleteOnClose, True)
        if self._win is not self:
            self._win.installEventFilter(self)
        app = QtWidgets.QApplication.instance()
        if app is not None:
            conn = app.aboutToQuit.connect(self._shutdown)
            # 保存连接对象，销毁阶段按对象断开（此时绑定方法可能无法断开）
            self.destroyed.connect(lambda: _safe_disconnect(app, conn))

    def eventFilter(self, obj, event):
        if obj is self._win and event.type() == QtCore.QEvent.Close:
            if not self._stop_and_wait():
                event.ignore()
                return True
        return super().eventFilter(obj, event)

    def _shutdown(self):
        w = self.worker
        if w is None:
            return
        try:
            if w.isRunning():
                w.stop()
                if not w.wait(10000) and not w.wait(3000):
                    print("[警告] 后台采样线程等待超时仍未退出，强行退出可能触发 Qt 线程中止。",
                          file=sys.stderr)
        except RuntimeError:
            pass

    def _stop_and_wait(self) -> bool:
        if self._plotting:
            self.status.setText("正在绘图，请稍候再关闭窗口。")
            return False
        w = self.worker
        if w is None:
            return True
        try:
            if not w.isRunning():
                return True
            w.stop()
            self.status.setText("正在停止后台采样…")
            ok = w.wait(3000)
        except RuntimeError:
            return True
        if not ok:
            self.status.setText("后台采样未在 3 秒内停止，请稍候再关闭窗口。")
            return False
        return True

    def _worker_finished(self):
        if self.sender() is not self.worker:
            return
        self.worker = None
        self._finish()

    def start_run(self):
        if self.worker is not None and self.worker.isRunning():
            self.status.setText("上一次运行尚未结束，请先停止或等待完成。")
            return
        if self._plotting:
            self.status.setText("正在绘图，请稍候再运行。")
            return
        params = {k: (s.value() if isinstance(s, QtWidgets.QDoubleSpinBox) else int(s.value()))
                  for k, s in self.spins.items()}
        est = pimc.peak_bytes(params["chains"], params["beads"], params["thermal"],
                              params["samples"], diag=self.chk_diag.isChecked())
        if est > (1 << 30):
            ret = QtWidgets.QMessageBox.warning(
                self, "内存估算",
                f"当前参数保存构型与估计子序列峰值约需 {est / 2**30:.1f} GB 内存，"
                "可能导致系统换页卡顿甚至运行失败。仍要继续吗？",
                QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
                QtWidgets.QMessageBox.No)
            if ret != QtWidgets.QMessageBox.Yes:
                return
        try:
            os.makedirs(_DEFAULT_OUTDIR, exist_ok=True)
            outdir = tempfile.mkdtemp(prefix="run_", dir=_DEFAULT_OUTDIR)
        except OSError as e:
            self.status.setText(f"无法创建输出目录：{e}")
            return
        self._clear_results()
        self.btn_run.setEnabled(False)
        self.btn_cleanup.setEnabled(False)
        self.btn_stop.setEnabled(True)
        self.tabs.setCurrentWidget(self.report_view)
        # parent 设为 None：窗口销毁不会连带销毁仍在运行的 QThread
        self.worker = PIMCWorker(params, outdir,
                                 self.chk_diag.isChecked(), self.chk_scan.isChecked())
        self.worker.progress.connect(self.status.setText)
        self.worker.done.connect(self.on_done)
        self.worker.failed.connect(self.on_failed)
        self.worker.stopped.connect(self.on_stopped)
        self.worker.finished.connect(self.worker.deleteLater)
        self.worker.finished.connect(self._worker_finished)
        self.worker.start()

    def stop_run(self):
        w = self.worker
        if w is not None:
            try:
                w.stop()
            except RuntimeError:
                pass
            self.status.setText("已请求停止，将在最近检查点退出…")

    def _finish(self):
        self.btn_run.setEnabled(True)
        self.btn_stop.setEnabled(False)
        self.btn_cleanup.setEnabled(True)

    def _clear_results(self):
        self.report_view.clear()
        while self.tabs.count() > 1:
            w = self.tabs.widget(1)
            self.tabs.removeTab(1)
            w.deleteLater()

    def _cleanup_runs(self):
        if self.worker is not None and self.worker.isRunning():
            self.status.setText("运行中不可清理，请先停止或等待完成。")
            return
        if self._plotting:
            self.status.setText("正在绘图，请稍候再清理。")
            return
        try:
            with os.scandir(_DEFAULT_OUTDIR) as it:
                runs = [e.path for e in it if e.name.startswith("run_") and e.is_dir()]
        except OSError:
            runs = []
        if not runs:
            self.status.setText("没有可清理的旧结果。")
            return
        ret = QtWidgets.QMessageBox.question(
            self, "清理旧结果",
            f"将删除 {len(runs)} 个 run_* 子目录（图形界面历史结果），不影响 output/ 基准产物。确定吗？",
            QtWidgets.QMessageBox.Yes | QtWidgets.QMessageBox.No,
            QtWidgets.QMessageBox.No)
        if ret != QtWidgets.QMessageBox.Yes:
            return
        removed, failed = 0, []
        for path in runs:
            try:
                shutil.rmtree(path)
                removed += 1
            except OSError:
                failed.append(os.path.basename(path))
        msg = f"已清理 {removed} 个旧结果目录。"
        if failed:
            msg += f" {len(failed)} 个删除失败（可能被占用）：{', '.join(failed)}"
        self.status.setText(msg)

    def on_done(self, report, payload):
        self._plotting = True
        try:
            results = payload["results"]
            exact = payload["exact"]
            outdir = payload["outdir"]
            first = results[0]
            diag = payload["diag"]
            has_thermal = all(r.thermal_x2 is not None and r.thermal_x2.size for r in results)
            figs = []
            plot_err = None
            self.status.setText("正在绘图…")
            QtWidgets.QApplication.processEvents()
            try:
                figs.append(pimc.plot_position_distribution(results, outdir, oo=True))
                figs.append(pimc.plot_paths(first, outdir, oo=True))
                figs.append(pimc.plot_energy_estimators(first, outdir, exact, oo=True))
                if payload["records"] is not None:
                    figs.append(pimc.plot_convergence_records(
                        payload["records"], outdir, beta=payload["params"]["beta"],
                        omega=pimc.OMEGA_DEFAULT, oo=True))
                if diag:
                    figs.append(pimc.plot_blocking_curve(
                        {"E_vir": first.e_vir, "E_conf": first.e_conf, "E_naive": first.e_naive},
                        outdir, oo=True))
                    if has_thermal:
                        tbuf = io.StringIO()
                        figs.append(pimc.plot_thermalization(results, outdir, oo=True, stream=tbuf))
                        report += tbuf.getvalue()
            except Exception as e:
                plot_err = str(e)
            QtWidgets.QApplication.processEvents()
            if plot_err:
                report += f"\n绘图失败：{plot_err}\n"
            if diag and not has_thermal:
                report += "\n[提示] 热化轮数为 0，无热化数据，跳过图 6。\n"
            self.report_view.setPlainText(report)
            missing = []
            for path in figs:
                name = os.path.basename(path)
                if not os.path.isfile(path):
                    missing.append(name)
                    continue
                label = QtWidgets.QLabel()
                label.setPixmap(QtGui.QPixmap(path).scaledToWidth(
                    860, QtCore.Qt.SmoothTransformation))
                scroll = QtWidgets.QScrollArea()
                scroll.setWidget(label)
                scroll.setWidgetResizable(True)
                self.tabs.addTab(scroll, _FIG_TITLES.get(name, name))
            msg = f"完成。图片已写入 {os.path.relpath(outdir, _HERE)}，运行报告见「运行报告」页"
            if missing:
                msg += f"；以下图片缺失：{', '.join(missing)}"
            if plot_err:
                msg += f"；绘图失败：{plot_err}"
            self.status.setText(msg + "。")
        finally:
            self._plotting = False

    def on_stopped(self):
        self.status.setText("已停止。")

    def on_failed(self, msg):
        self.report_view.setPlainText("运行异常终止：\n\n" + msg)
        self.tabs.setCurrentWidget(self.report_view)
        self.status.setText("运行失败，traceback 见「运行报告」页。")

    def open_report(self):
        if not os.path.isfile(_REPORT_HTML):
            self.status.setText(f"汇报幻灯片不存在：{_REPORT_HTML}")
            return
        QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(_REPORT_HTML))

    def closeEvent(self, event):
        if self._stop_and_wait():
            event.accept()
        else:
            event.ignore()


if __name__ == "__main__":
    app = QtWidgets.QApplication(sys.argv)
    window = pimc_frame()
    window.resize(970, 770)
    window.show()
    sys.exit(app.exec())