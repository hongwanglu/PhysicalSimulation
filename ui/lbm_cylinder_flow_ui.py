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
# Copyright (C) 2026 农子升、庞代焱

"""二维柱体绕流模拟（LBM）的图形界面：UI 布局 + 交互承载。

本模块将自包含的 WebAssembly 二维绕流实验室（二维绕流实验室.html）嵌入
PySide6 窗口中直接运行，并支持 PNG/CSV 文件导出、外部浏览器打开与查看
doc/ 下的配套课程论文；若当前环境缺少 QtWebEngine，自动回退为系统浏览器模式。

可独立运行：uv run ui/lbm_cylinder_flow_ui.py；亦由 Physical_Simulation.py 导入承载。
"""

import os
from pathlib import Path
import sys

_HERE = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.dirname(_HERE)
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from PySide6 import QtCore, QtGui, QtWidgets

try:
    from PySide6.QtWebEngineCore import QWebEnginePage, QWebEngineProfile, QWebEngineSettings
    from PySide6.QtWebEngineWidgets import QWebEngineView

    HAS_WEBENGINE = True
except ImportError:
    QWebEnginePage = None
    QWebEngineProfile = None
    QWebEngineSettings = None
    QWebEngineView = None
    HAS_WEBENGINE = False

import lbm_cylinder_flow as lbm_lab


def _safe_disconnect(signal, slot) -> None:
    try:
        signal.disconnect(slot)
    except (RuntimeError, TypeError):
        pass


class Ui_LbmCylinderFlowFrame:
    """纯 UI 布局：顶部操作栏 + 嵌入实验室视图区（或浏览器回退提示）+ 状态提示栏。"""

    def setupUi(self, frame: QtWidgets.QFrame) -> None:
        frame.setWindowTitle("二维柱体绕流模拟（LBM）")

        root_layout = QtWidgets.QVBoxLayout(frame)
        root_layout.setContentsMargins(0, 0, 0, 0)
        root_layout.setSpacing(0)

        # 顶部精简工具栏（与内嵌实验室的浅灰青绿风格协调）
        frame.header_bar = QtWidgets.QFrame(frame)
        frame.header_bar.setObjectName("lbmHeaderBar")
        frame.header_bar.setStyleSheet(
            """
            #lbmHeaderBar {
                background-color: #f3f6f8;
                border-bottom: 1px solid #dfe6ec;
            }
            #lbmHeaderBar QLabel {
                color: #142a40;
                font-size: 13px;
            }
            #lbmHeaderBar QPushButton {
                background-color: #ffffff;
                color: #142a40;
                border: 1px solid #cfdbe4;
                border-radius: 6px;
                padding: 5px 12px;
                font-size: 13px;
            }
            #lbmHeaderBar QPushButton:hover {
                background-color: #e9f7f5;
                border-color: #087c77;
                color: #046762;
            }
            #lbmHeaderBar QPushButton#btnPaper {
                background-color: #087c77;
                color: #ffffff;
                border-color: #087c77;
            }
            #lbmHeaderBar QPushButton#btnPaper:hover {
                background-color: #046762;
                border-color: #046762;
            }
            """
        )

        bar_layout = QtWidgets.QHBoxLayout(frame.header_bar)
        bar_layout.setContentsMargins(12, 8, 12, 8)
        bar_layout.setSpacing(8)

        frame.title_label = QtWidgets.QLabel(
            "二维柱体绕流的正则化格子玻尔兹曼模拟（D2Q9 LBM）｜ 农子升、庞代焱"
        )
        frame.status_label = QtWidgets.QLabel("")
        frame.status_label.setStyleSheet("color: #607286; font-size: 12px;")

        frame.btn_reload = QtWidgets.QPushButton("重新加载")
        frame.btn_reload.setToolTip("重新载入交互式绕流实验室")
        frame.btn_browser = QtWidgets.QPushButton("在浏览器中打开")
        frame.btn_browser.setToolTip("使用系统默认浏览器打开二维绕流实验室")
        frame.btn_paper = QtWidgets.QPushButton("查看相关论文（PDF）")
        frame.btn_paper.setObjectName("btnPaper")
        frame.btn_paper.setToolTip(str(lbm_lab.PAPER_PDF))

        bar_layout.addWidget(frame.title_label)
        bar_layout.addSpacing(8)
        bar_layout.addWidget(frame.status_label)
        bar_layout.addStretch(1)
        bar_layout.addWidget(frame.btn_reload)
        bar_layout.addWidget(frame.btn_browser)
        bar_layout.addWidget(frame.btn_paper)
        root_layout.addWidget(frame.header_bar)

        # 主内容容器：承载 QWebEngineView 或缺失回退界面
        frame.content_host = QtWidgets.QWidget(frame)
        frame.content_layout = QtWidgets.QVBoxLayout(frame.content_host)
        frame.content_layout.setContentsMargins(0, 0, 0, 0)
        frame.content_layout.setSpacing(0)
        root_layout.addWidget(frame.content_host, stretch=1)


class lbm_cylinder_flow_frame(QtWidgets.QFrame, Ui_LbmCylinderFlowFrame):
    """二维柱体绕流（D2Q9 LBM）交互实验室承载窗口。"""

    def __init__(self, parent=None):
        super().__init__(parent)
        self.setupUi(self)

        self._server: lbm_lab.LocalLabServer | None = None
        self._profile = None
        self._page = None
        self._web_view = None
        self._lab_url: str | None = None
        self._closed = False

        self.btn_reload.clicked.connect(self._reload_lab)
        self.btn_browser.clicked.connect(self._open_in_browser)
        self.btn_paper.clicked.connect(self._open_paper)

        # 宿主以独立 QDialog 承载案例时：设置合理展示尺寸并确保关闭窗口即释放 WebEngine 与本地服务
        self._win = self.window()
        if isinstance(self._win, QtWidgets.QDialog) and self._win is not self:
            self._win.setAttribute(QtCore.Qt.WA_DeleteOnClose, True)
            self._win.installEventFilter(self)
            self._fit_host_dialog(self._win)

        app = QtWidgets.QApplication.instance()
        if app is not None:
            conn = app.aboutToQuit.connect(self._cleanup)
            self.destroyed.connect(lambda: _safe_disconnect(app, conn))

        self._init_lab()

    @staticmethod
    def _fit_host_dialog(dialog: QtWidgets.QDialog) -> None:
        screen = dialog.screen() or QtWidgets.QApplication.primaryScreen()
        target_w, target_h = 1380, 860
        if screen is not None:
            avail = screen.availableGeometry()
            target_w = min(target_w, max(960, int(avail.width() * 0.90)))
            target_h = min(target_h, max(700, int(avail.height() * 0.88)))
        if dialog.width() < target_w or dialog.height() < target_h:
            dialog.resize(target_w, target_h)

    def _init_lab(self) -> None:
        html_path = lbm_lab.resolve_lab_html()
        if html_path is None:
            self.btn_reload.setEnabled(False)
            self.btn_browser.setEnabled(False)
            self._show_fallback(
                f"未找到交互实验室文件：\n{lbm_lab.LAB_HTML}\n\n请确认仓库根目录包含 二维绕流实验室.html。"
            )
            self.status_label.setText("未找到实验室 HTML 文件")
            return

        try:
            self._server = lbm_lab.LocalLabServer(html_path)
            self._lab_url = self._server.start()
        except OSError as exc:
            self._server = None
            self._lab_url = QtCore.QUrl.fromLocalFile(str(html_path)).toString()
            self.status_label.setText(f"本地服务启动失败（已改用文件模式）：{exc}")

        if not HAS_WEBENGINE:
            self.btn_reload.setEnabled(False)
            self._show_fallback(
                "当前 Python 环境未安装 QtWebEngine 组件，无法在窗口内嵌显示 HTML5/WebAssembly 实验室。\n\n"
                "请点击上方「在浏览器中打开」按钮在系统浏览器中体验完整实时模拟。"
            )
            self.status_label.setText("已就绪（浏览器模式）")
            return

        # 使用独立的匿名 Profile，避免写入持久化缓存并便于接管导出下载
        self._profile = QWebEngineProfile(self)
        self._profile.downloadRequested.connect(self._handle_download)

        self._web_view = QWebEngineView(self.content_host)
        self._page = QWebEnginePage(self._profile, self._web_view)
        settings = self._page.settings()
        settings.setAttribute(QWebEngineSettings.WebAttribute.JavascriptEnabled, True)
        settings.setAttribute(QWebEngineSettings.WebAttribute.LocalContentCanAccessFileUrls, True)
        self._web_view.setPage(self._page)
        self._web_view.loadStarted.connect(lambda: self.status_label.setText("正在载入实时流场…"))
        self._web_view.loadFinished.connect(self._on_load_finished)
        self.content_layout.addWidget(self._web_view)

        self._web_view.setUrl(QtCore.QUrl(self._lab_url))

    def _show_fallback(self, message: str) -> None:
        box = QtWidgets.QWidget(self.content_host)
        layout = QtWidgets.QVBoxLayout(box)
        layout.setAlignment(QtCore.Qt.AlignCenter)
        layout.setSpacing(14)

        label = QtWidgets.QLabel(message)
        label.setAlignment(QtCore.Qt.AlignCenter)
        label.setWordWrap(True)
        label.setStyleSheet("color: #294358; font-size: 14px; padding: 12px;")
        layout.addWidget(label)

        btn_row = QtWidgets.QHBoxLayout()
        btn_row.setAlignment(QtCore.Qt.AlignCenter)
        open_btn = QtWidgets.QPushButton("在系统浏览器中打开实验室")
        open_btn.clicked.connect(self._open_in_browser)
        open_btn.setEnabled(self._lab_url is not None)
        btn_row.addWidget(open_btn)
        layout.addLayout(btn_row)

        self.content_layout.addWidget(box)

    def _on_load_finished(self, ok: bool) -> None:
        if ok:
            self.status_label.setText("已就绪 · 实时 D2Q9 LBM（WebAssembly）")
        else:
            self.status_label.setText("内嵌视图加载失败，可点击「在浏览器中打开」")

    def _reload_lab(self) -> None:
        if self._web_view is not None and self._lab_url:
            self._web_view.setUrl(QtCore.QUrl(self._lab_url))

    def _open_in_browser(self) -> None:
        target = self._lab_url
        if not target:
            html_path = lbm_lab.resolve_lab_html()
            if html_path is None:
                QtWidgets.QMessageBox.information(
                    self, "二维绕流实验室", f"没有找到实验室文件：\n{lbm_lab.LAB_HTML}"
                )
                return
            url = QtCore.QUrl.fromLocalFile(str(html_path))
        else:
            url = QtCore.QUrl(target)
        if not QtGui.QDesktopServices.openUrl(url):
            QtWidgets.QMessageBox.warning(
                self, "二维绕流实验室", f"无法自动打开浏览器，请手动访问：\n{url.toString()}"
            )

    def _open_paper(self) -> None:
        """用系统默认 PDF 阅读器打开 doc 文件夹中的配套课程论文。"""
        paper = lbm_lab.resolve_paper_pdf()
        if paper is None:
            QtWidgets.QMessageBox.information(
                self, "相关论文", f"没有找到论文文件：\n{lbm_lab.PAPER_PDF}"
            )
            return
        self.btn_paper.setToolTip(str(paper))
        if not QtGui.QDesktopServices.openUrl(QtCore.QUrl.fromLocalFile(str(paper))):
            QtWidgets.QMessageBox.warning(
                self, "相关论文", f"无法自动打开，请手动打开文件：\n{paper}"
            )

    def _handle_download(self, download) -> None:
        """接管页面中导出 PNG / CSV 触发的浏览器下载请求。"""
        suggested = download.downloadFileName() or "lbm_export"
        suffix = Path(suggested).suffix.lower()
        if suffix == ".png":
            file_filter = "PNG 图像 (*.png);;所有文件 (*)"
        elif suffix == ".csv":
            file_filter = "CSV 数据 (*.csv);;所有文件 (*)"
        else:
            file_filter = "所有文件 (*)"

        default_dir = QtCore.QStandardPaths.writableLocation(
            QtCore.QStandardPaths.StandardLocation.DownloadLocation
        ) or str(Path.home())
        save_path, _ = QtWidgets.QFileDialog.getSaveFileName(
            self,
            "导出流场文件",
            str(Path(default_dir) / suggested),
            file_filter,
        )
        if not save_path:
            download.cancel()
            return

        target = Path(save_path)
        download.setDownloadDirectory(str(target.parent))
        download.setDownloadFileName(target.name)
        download.isFinishedChanged.connect(
            lambda d=download, p=target: self._on_download_finished(d, p)
        )
        download.accept()
        self.status_label.setText(f"正在导出 {target.name}…")

    def _on_download_finished(self, download, target: Path) -> None:
        if getattr(download, "isFinished", lambda: False)():
            self.status_label.setText(f"已导出：{target.name}")

    def eventFilter(self, obj, event):
        if obj is self._win and event.type() == QtCore.QEvent.Type.Close:
            self._cleanup()
        return super().eventFilter(obj, event)

    def closeEvent(self, event):
        self._cleanup()
        super().closeEvent(event)

    def _cleanup(self) -> None:
        if self._closed:
            return
        self._closed = True

        # 先销毁 View 与 Page（终止 WASM Web Worker），再释放 Profile 与 HTTP 服务
        if self._web_view is not None:
            try:
                self._web_view.stop()
                self._web_view.setUrl(QtCore.QUrl("about:blank"))
                self._web_view.setPage(None)
            except RuntimeError:
                pass
        if self._page is not None:
            try:
                self._page.deleteLater()
            except RuntimeError:
                pass
            self._page = None
        if self._web_view is not None:
            try:
                self._web_view.deleteLater()
            except RuntimeError:
                pass
            self._web_view = None
        if self._profile is not None:
            try:
                self._profile.deleteLater()
            except RuntimeError:
                pass
            self._profile = None
        if self._server is not None:
            self._server.stop()
            self._server = None


if __name__ == "__main__":
    app = QtWidgets.QApplication(sys.argv)
    frame = lbm_cylinder_flow_frame()
    frame.resize(1380, 860)
    frame.show()
    sys.exit(app.exec())
