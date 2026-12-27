# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
"""PySide6 图形界面，用于运行一次拉杆行李箱摇摆结局判定。"""

from __future__ import annotations

import sys

from PySide6.QtCore import QObject, QThread, Signal
from PySide6.QtWidgets import (
    QApplication,
    QDoubleSpinBox,
    QFormLayout,
    QLabel,
    QMainWindow,
    QPushButton,
    QTextEdit,
    QVBoxLayout,
    QWidget,
)

from .outcome import outcome
from .sim import Suitcase


class _OutcomeWorker(QObject):
    finished = Signal(int, int, float, int)
    failed = Signal(str)

    def __init__(self, fr: float, theta: float) -> None:
        super().__init__()
        self.fr = fr
        self.theta = theta

    def run(self) -> None:
        try:
            result = outcome(Suitcase(Fr=self.fr), self.theta, max_half=120)
        except Exception as exc:  # pragma: no cover - displayed by the GUI
            self.failed.emit(f"{type(exc).__name__}: {exc}")
            return
        self.finished.emit(*result)


class SuitcaseWindow(QMainWindow):
    """单次模拟窗口，避免在主线程中运行耗时的积分。"""

    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("拉杆行李箱摇摆动力学")
        self.resize(520, 320)
        self._thread: QThread | None = None

        self.fr = QDoubleSpinBox()
        self.fr.setRange(0.01, 100.0)
        self.fr.setValue(5.0)
        self.fr.setDecimals(3)
        self.theta = QDoubleSpinBox()
        self.theta.setRange(-1.2, 1.2)
        self.theta.setValue(0.4)
        self.theta.setDecimals(3)

        form = QFormLayout()
        form.addRow("无量纲速度 Fr", self.fr)
        form.addRow("初始扰动 θ", self.theta)

        self.run_button = QPushButton("运行结局判定")
        self.run_button.clicked.connect(self.start_simulation)
        self.status = QLabel("请输入参数后运行。")
        self.output = QTextEdit()
        self.output.setReadOnly(True)

        layout = QVBoxLayout()
        layout.addLayout(form)
        layout.addWidget(self.run_button)
        layout.addWidget(self.status)
        layout.addWidget(self.output)
        root = QWidget()
        root.setLayout(layout)
        self.setCentralWidget(root)

    def start_simulation(self) -> None:
        if self._thread is not None and self._thread.isRunning():
            return
        self.run_button.setEnabled(False)
        self.status.setText("正在计算……")
        self.output.clear()
        self._thread = QThread(self)
        worker = _OutcomeWorker(self.fr.value(), self.theta.value())
        worker.moveToThread(self._thread)
        self._thread.started.connect(worker.run)
        worker.finished.connect(self.show_result)
        worker.failed.connect(self.show_error)
        worker.finished.connect(self._thread.quit)
        worker.failed.connect(self._thread.quit)
        self._thread.finished.connect(worker.deleteLater)
        self._thread.finished.connect(self.thread_finished)
        self._thread.start()

    def show_result(self, code: int, direction: int, amplitude: float, steps: int) -> None:
        labels = {0: "衰减到静止", 1: "收敛到摇摆极限环", 2: "翻倒", 3: "达到步数上限", 4: "支撑轮离地"}
        self.status.setText("计算完成")
        self.output.setPlainText(
            f"结局：{labels.get(code, f'未知（{code}）')}\n"
            f"翻倒方向：{direction}\n"
            f"最后振幅：{amplitude:.6g}\n"
            f"半周期步数：{steps}"
        )

    def show_error(self, message: str) -> None:
        self.status.setText("计算失败")
        self.output.setPlainText(message)

    def thread_finished(self) -> None:
        self.run_button.setEnabled(True)
        self._thread = None


def main() -> int:
    app = QApplication(sys.argv)
    window = SuitcaseWindow()
    window.show()
    return app.exec()


if __name__ == "__main__":
    raise SystemExit(main())
