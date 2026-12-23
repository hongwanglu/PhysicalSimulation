"""RainbowMC-NN 彩虹工作台。直接运行或从平台打开。源码见同目录 Rainbow_Source.zip。
依赖平台已有的 NumPy、SciPy、Matplotlib 和 Python 自带的 Tk 界面。
"""
from pathlib import Path
import os
import subprocess
import sys
import tempfile
import zipfile

HERE = Path(__file__).resolve().parent


def run():
    # 在独立的进程中运行原工作台，避免 Qt 和 Tk 共用事件循环。
    with tempfile.TemporaryDirectory(prefix="RainbowMC-") as folder:
        with zipfile.ZipFile(HERE / "Rainbow_Source.zip") as archive:
            archive.extractall(folder)
        env = os.environ.copy()
        env["RAINBOW_PAPER"] = str(HERE / "doc" / "彩虹多阶散射.pdf")
        return subprocess.call([sys.executable, "-B", "-m", "rainbowmc.research_workspace",
                                "--workspace", str(Path.home() / "RainbowMC-Teaching"), "gui"],
                               cwd=folder, env=env)


if __name__ == "__main__":
    sys.exit(run())
else:
    from PySide6.QtWidgets import QWidget, QVBoxLayout, QPushButton, QLabel
    from PySide6.QtGui import QDesktopServices
    from PySide6.QtCore import QUrl

    class RainbowFrame(QWidget):
        def __init__(self, parent=None):
            super().__init__(parent)
            layout = QVBoxLayout(self)
            layout.addStretch()
            layout.addWidget(QLabel("<h2>RainbowMC-NN　彩虹光学工作台</h2>"))
            layout.addWidget(QLabel("从主虹与副虹出发，比较水滴形状、粒径和观察位置对彩虹的影响。"))
            layout.addWidget(QLabel("进入工作台后，选中球滴光路，点击「复算」。计算完成后可打开三维查看器。"))
            start = QPushButton("打开原工作台（独立窗口）")
            start.clicked.connect(self.launch)
            layout.addWidget(start)
            paper = QPushButton("阅读论文")
            paper.clicked.connect(lambda: QDesktopServices.openUrl(
                QUrl.fromLocalFile(str(HERE / "doc" / "彩虹多阶散射.pdf"))))
            layout.addWidget(paper)
            layout.addStretch()

        def launch(self):
            subprocess.Popen([sys.executable, "-B", str(HERE)])
