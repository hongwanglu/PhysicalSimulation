# -*- coding: utf-8 -*-
"""PySide6 UI for the BEMT hover-performance platform example.

This file contains only the widget layout.  The physical computation and the
plot interaction live in ``bemt_data.py`` and ``bemt_frame.py``.
"""

from PySide6 import QtWidgets
import pyqtgraph as pg


class Ui_Frame:
    def setupUi(self, Frame):
        Frame.setObjectName("bemt_frame")
        Frame.resize(1080, 700)

        self.verticalLayout = QtWidgets.QVBoxLayout(Frame)
        self.verticalLayout.setContentsMargins(10, 10, 10, 10)
        self.verticalLayout.setSpacing(8)

        self.controlLayout = QtWidgets.QHBoxLayout()

        self.rpm_label = QtWidgets.QLabel("转速 n")
        self.rpm_spin = QtWidgets.QDoubleSpinBox()
        self.rpm_spin.setRange(500.0, 15000.0)
        self.rpm_spin.setDecimals(0)
        self.rpm_spin.setSingleStep(100.0)
        self.rpm_spin.setValue(5011.0)
        self.rpm_spin.setSuffix(" rpm")
        self.rpm_spin.setMinimumWidth(110)
        self.controlLayout.addWidget(self.rpm_label)
        self.controlLayout.addWidget(self.rpm_spin)

        self.pitch_label = QtWidgets.QLabel("总距增量")
        self.pitch_spin = QtWidgets.QDoubleSpinBox()
        self.pitch_spin.setRange(-20.0, 20.0)
        self.pitch_spin.setDecimals(1)
        self.pitch_spin.setSingleStep(0.5)
        self.pitch_spin.setValue(0.0)
        self.pitch_spin.setSuffix(" °")
        self.pitch_spin.setMinimumWidth(90)
        self.controlLayout.addWidget(self.pitch_label)
        self.controlLayout.addWidget(self.pitch_spin)

        self.n_label = QtWidgets.QLabel("叶素数 N")
        self.n_spin = QtWidgets.QSpinBox()
        self.n_spin.setRange(5, 100)
        self.n_spin.setValue(24)
        self.n_spin.setSuffix(" 个")
        self.controlLayout.addWidget(self.n_label)
        self.controlLayout.addWidget(self.n_spin)

        self.method_label = QtWidgets.QLabel("方法")
        self.method_combo = QtWidgets.QComboBox()
        self.method_combo.addItems(["牛顿法", "松弛不动点"])
        self.controlLayout.addWidget(self.method_label)
        self.controlLayout.addWidget(self.method_combo)

        self.compute_button = QtWidgets.QPushButton("计算当前工况")
        self.compute_button.setMinimumWidth(110)
        self.controlLayout.addWidget(self.compute_button)

        self.curve_button = QtWidgets.QPushButton("生成转速数据")
        self.curve_button.setMinimumWidth(110)
        self.controlLayout.addWidget(self.curve_button)
        self.controlLayout.addStretch(1)

        self.verticalLayout.addLayout(self.controlLayout)

        self.bodyLayout = QtWidgets.QHBoxLayout()

        self.result_text = QtWidgets.QTextEdit()
        self.result_text.setReadOnly(True)
        self.result_text.setMinimumWidth(280)
        self.result_text.setMaximumWidth(320)
        self.result_text.setPlainText("点击“计算当前工况”查看结果。")
        self.bodyLayout.addWidget(self.result_text)

        self.plot_widget = pg.PlotWidget()
        self.plot_widget.setBackground("w")
        self.plot_widget.showGrid(x=True, y=True, alpha=0.25)
        self.plot_widget.setLabel("left", "推力 T / N")
        self.plot_widget.setLabel("bottom", "转速 n / rpm")
        self.bodyLayout.addWidget(self.plot_widget, 1)

        self.verticalLayout.addLayout(self.bodyLayout, 1)

        self.status_label = QtWidgets.QLabel("就绪")
        self.verticalLayout.addWidget(self.status_label)
