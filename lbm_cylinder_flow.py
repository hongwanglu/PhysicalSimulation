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

"""二维柱体绕流的正则化格子玻尔兹曼模拟（D2Q9 LBM）入口模块。

本模块负责定位交互式前端实验室（二维绕流实验室.html）与配套课程论文 PDF，
并提供仅监听本机回环地址（127.0.0.1）的轻量静态服务，使内嵌 WebEngine 与
外部浏览器在安全上下文下稳定运行 WebAssembly 求解器与 Web Worker。

图形界面布局与交互逻辑位于 ui/lbm_cylinder_flow_ui.py。
可独立运行：uv run lbm_cylinder_flow.py；亦由 Physical_Simulation.py 导入承载。
"""

from functools import partial
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
from pathlib import Path
import shutil
import sys
import threading
from urllib.parse import unquote, urlsplit

ROOT_DIR = Path(__file__).resolve().parent
LAB_HTML = ROOT_DIR / "二维绕流实验室.html"
PAPER_PDF = ROOT_DIR / "doc" / "二维柱体绕流的正则化格子玻尔兹曼模拟.pdf"
_PAPER_GLOB = "二维柱体绕流*.pdf"


def resolve_lab_html() -> Path | None:
    """返回交互实验室 HTML 文件路径，缺失时返回 None。"""
    return LAB_HTML if LAB_HTML.is_file() else None


def resolve_paper_pdf() -> Path | None:
    """优先返回精确命名的配套论文 PDF；缺失时按前缀在 doc/ 下兜底。"""
    if PAPER_PDF.is_file():
        return PAPER_PDF
    matches = sorted((ROOT_DIR / "doc").glob(_PAPER_GLOB))
    return matches[0] if len(matches) == 1 else None


class _SingleHtmlHandler(BaseHTTPRequestHandler):
    """仅提供单个 HTML 文件的最小请求处理器（禁止访问任何其他路径）。"""

    def __init__(self, *args, html_path: Path, **kwargs):
        self._html_path = html_path
        super().__init__(*args, **kwargs)

    def _is_allowed_path(self) -> bool:
        req_path = unquote(urlsplit(self.path).path)
        return req_path in ("", "/", "/index.html", f"/{self._html_path.name}")

    def _send_html(self, send_body: bool) -> None:
        req_path = unquote(urlsplit(self.path).path)
        if req_path == "/favicon.ico":
            self.send_response(HTTPStatus.NO_CONTENT)
            self.end_headers()
            return
        if not self._is_allowed_path():
            self.send_error(HTTPStatus.NOT_FOUND)
            return
        if not self._html_path.is_file():
            self.send_error(HTTPStatus.NOT_FOUND)
            return
        size = self._html_path.stat().st_size
        self.send_response(HTTPStatus.OK)
        self.send_header("Content-Type", "text/html; charset=utf-8")
        self.send_header("Content-Length", str(size))
        self.send_header("Cache-Control", "no-store")
        self.end_headers()
        if send_body:
            with self._html_path.open("rb") as fh:
                shutil.copyfileobj(fh, self.wfile, length=256 * 1024)

    def do_GET(self) -> None:  # noqa: N802
        try:
            self._send_html(send_body=True)
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            pass

    def do_HEAD(self) -> None:  # noqa: N802
        try:
            self._send_html(send_body=False)
        except (BrokenPipeError, ConnectionResetError, ConnectionAbortedError):
            pass

    def log_message(self, format: str, *args) -> None:  # noqa: A002
        # 静默常规访问日志，避免污染主程序终端输出
        return


class LocalLabServer:
    """在 127.0.0.1 随机空闲端口上托管单页 HTML 实验室的轻量服务。"""

    def __init__(self, html_path: Path):
        self._html_path = html_path
        self._server: ThreadingHTTPServer | None = None
        self._thread: threading.Thread | None = None
        self._url: str | None = None

    @property
    def url(self) -> str | None:
        return self._url

    def start(self) -> str:
        if self._server is not None and self._url is not None:
            return self._url
        handler = partial(_SingleHtmlHandler, html_path=self._html_path)
        server = ThreadingHTTPServer(("127.0.0.1", 0), handler)
        server.daemon_threads = True
        port = server.server_address[1]
        thread = threading.Thread(
            target=server.serve_forever,
            kwargs={"poll_interval": 0.2},
            name="lbm-lab-http",
            daemon=True,
        )
        thread.start()
        self._server = server
        self._thread = thread
        self._url = f"http://127.0.0.1:{port}/"
        return self._url

    def stop(self) -> None:
        server, self._server = self._server, None
        thread, self._thread = self._thread, None
        self._url = None
        if server is not None:
            try:
                server.shutdown()
            except Exception:
                pass
            try:
                server.server_close()
            except Exception:
                pass
        if thread is not None and thread.is_alive():
            thread.join(timeout=2.0)


def __getattr__(name: str):
    if name == "lbm_cylinder_flow_frame":
        from ui.lbm_cylinder_flow_ui import lbm_cylinder_flow_frame

        return lbm_cylinder_flow_frame
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def main() -> int:
    from PySide6 import QtWidgets
    from ui.lbm_cylinder_flow_ui import lbm_cylinder_flow_frame

    app = QtWidgets.QApplication(sys.argv)
    frame = lbm_cylinder_flow_frame()
    frame.resize(1380, 860)
    frame.show()
    return app.exec()


if __name__ == "__main__":
    sys.exit(main())
