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

# -*- coding: utf-8 -*-

################################################################################
## Form generated from reading UI file 'transmission_line.ui'
##
## Created by: Qt User Interface Compiler version 6.10.1
##
## WARNING! All changes made in this file will be lost when recompiling UI file!
################################################################################

from PySide6.QtCore import (QCoreApplication, QDate, QDateTime, QLocale,
    QMetaObject, QObject, QPoint, QRect,
    QSize, QTime, QUrl, Qt)
from PySide6.QtGui import (QBrush, QColor, QConicalGradient, QCursor,
    QFont, QFontDatabase, QGradient, QIcon,
    QImage, QKeySequence, QLinearGradient, QPainter,
    QPalette, QPixmap, QRadialGradient, QTransform)
from PySide6.QtWidgets import (QApplication, QCheckBox, QComboBox, QGridLayout,
    QGroupBox, QHBoxLayout, QLabel, QPushButton,
    QScrollArea, QSizePolicy, QSlider, QSpacerItem,
    QVBoxLayout, QWidget)

from pyqtgraph.opengl import GLViewWidget

class Ui_TransmissionLine(object):
    def setupUi(self, TransmissionLine):
        if not TransmissionLine.objectName():
            TransmissionLine.setObjectName(u"TransmissionLine")
        TransmissionLine.resize(1300, 850)
        self.layout_main = QHBoxLayout(TransmissionLine)
        self.layout_main.setObjectName(u"layout_main")
        self.layout_main.setContentsMargins(0, 0, 0, 0)
        self.layout_left = QVBoxLayout()
        self.layout_left.setObjectName(u"layout_left")
        self.lbl_header = QLabel(TransmissionLine)
        self.lbl_header.setObjectName(u"lbl_header")
        self.lbl_header.setStyleSheet(u"background:#0c101c; color:#e8e8e8; padding:6px; font-size:13px;")
        self.lbl_header.setTextFormat(Qt.TextFormat.RichText)
        self.lbl_header.setWordWrap(True)

        self.layout_left.addWidget(self.lbl_header)

        self.view = GLViewWidget(TransmissionLine)
        self.view.setObjectName(u"view")
        sizePolicy = QSizePolicy(QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Expanding)
        sizePolicy.setHorizontalStretch(0)
        sizePolicy.setVerticalStretch(0)
        sizePolicy.setHeightForWidth(self.view.sizePolicy().hasHeightForWidth())
        self.view.setSizePolicy(sizePolicy)
        self.view.setMinimumSize(QSize(420, 320))

        self.layout_left.addWidget(self.view)

        self.lbl_tip = QLabel(TransmissionLine)
        self.lbl_tip.setObjectName(u"lbl_tip")
        self.lbl_tip.setStyleSheet(u"color:#555; font-size:11px;")

        self.layout_left.addWidget(self.lbl_tip)

        self.layout_left.setStretch(1, 1)

        self.layout_main.addLayout(self.layout_left)

        self.scroll_panel = QScrollArea(TransmissionLine)
        self.scroll_panel.setObjectName(u"scroll_panel")
        self.scroll_panel.setMinimumSize(QSize(360, 0))
        self.scroll_panel.setMaximumSize(QSize(360, 16777215))
        self.scroll_panel.setHorizontalScrollBarPolicy(Qt.ScrollBarPolicy.ScrollBarAlwaysOff)
        self.scroll_panel.setWidgetResizable(True)
        self.panel = QWidget()
        self.panel.setObjectName(u"panel")
        self.panel.setGeometry(QRect(0, 0, 344, 1200))
        self.layout_panel = QVBoxLayout(self.panel)
        self.layout_panel.setObjectName(u"layout_panel")
        self.layout_panel.setContentsMargins(4, 0, 4, 0)
        self.group_shape = QGroupBox(self.panel)
        self.group_shape.setObjectName(u"group_shape")
        self.layout_shape = QVBoxLayout(self.group_shape)
        self.layout_shape.setObjectName(u"layout_shape")
        self.combo_shape = QComboBox(self.group_shape)
        self.combo_shape.addItem("")
        self.combo_shape.addItem("")
        self.combo_shape.setObjectName(u"combo_shape")

        self.layout_shape.addWidget(self.combo_shape)

        self.param_a = QWidget(self.group_shape)
        self.param_a.setObjectName(u"param_a")
        self.layout_a = QVBoxLayout(self.param_a)
        self.layout_a.setSpacing(0)
        self.layout_a.setObjectName(u"layout_a")
        self.layout_a.setContentsMargins(0, 2, 0, 2)
        self.row_a = QHBoxLayout()
        self.row_a.setObjectName(u"row_a")
        self.lbl_a = QLabel(self.param_a)
        self.lbl_a.setObjectName(u"lbl_a")

        self.row_a.addWidget(self.lbl_a)

        self.val_a = QLabel(self.param_a)
        self.val_a.setObjectName(u"val_a")
        self.val_a.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_a.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_a.addWidget(self.val_a)

        self.row_a.setStretch(1, 1)

        self.layout_a.addLayout(self.row_a)

        self.slider_a = QSlider(self.param_a)
        self.slider_a.setObjectName(u"slider_a")
        self.slider_a.setMaximum(280)
        self.slider_a.setOrientation(Qt.Orientation.Horizontal)

        self.layout_a.addWidget(self.slider_a)


        self.layout_shape.addWidget(self.param_a)

        self.param_b = QWidget(self.group_shape)
        self.param_b.setObjectName(u"param_b")
        self.layout_b = QVBoxLayout(self.param_b)
        self.layout_b.setSpacing(0)
        self.layout_b.setObjectName(u"layout_b")
        self.layout_b.setContentsMargins(0, 2, 0, 2)
        self.row_b = QHBoxLayout()
        self.row_b.setObjectName(u"row_b")
        self.lbl_b = QLabel(self.param_b)
        self.lbl_b.setObjectName(u"lbl_b")

        self.row_b.addWidget(self.lbl_b)

        self.val_b = QLabel(self.param_b)
        self.val_b.setObjectName(u"val_b")
        self.val_b.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_b.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_b.addWidget(self.val_b)

        self.row_b.setStretch(1, 1)

        self.layout_b.addLayout(self.row_b)

        self.slider_b = QSlider(self.param_b)
        self.slider_b.setObjectName(u"slider_b")
        self.slider_b.setMaximum(300)
        self.slider_b.setOrientation(Qt.Orientation.Horizontal)

        self.layout_b.addWidget(self.slider_b)


        self.layout_shape.addWidget(self.param_b)

        self.param_D = QWidget(self.group_shape)
        self.param_D.setObjectName(u"param_D")
        self.layout_D = QVBoxLayout(self.param_D)
        self.layout_D.setSpacing(0)
        self.layout_D.setObjectName(u"layout_D")
        self.layout_D.setContentsMargins(0, 2, 0, 2)
        self.row_D = QHBoxLayout()
        self.row_D.setObjectName(u"row_D")
        self.lbl_D = QLabel(self.param_D)
        self.lbl_D.setObjectName(u"lbl_D")

        self.row_D.addWidget(self.lbl_D)

        self.val_D = QLabel(self.param_D)
        self.val_D.setObjectName(u"val_D")
        self.val_D.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_D.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_D.addWidget(self.val_D)

        self.row_D.setStretch(1, 1)

        self.layout_D.addLayout(self.row_D)

        self.slider_D = QSlider(self.param_D)
        self.slider_D.setObjectName(u"slider_D")
        self.slider_D.setMaximum(300)
        self.slider_D.setOrientation(Qt.Orientation.Horizontal)

        self.layout_D.addWidget(self.slider_D)


        self.layout_shape.addWidget(self.param_D)

        self.param_eps = QWidget(self.group_shape)
        self.param_eps.setObjectName(u"param_eps")
        self.layout_eps = QVBoxLayout(self.param_eps)
        self.layout_eps.setSpacing(0)
        self.layout_eps.setObjectName(u"layout_eps")
        self.layout_eps.setContentsMargins(0, 2, 0, 2)
        self.row_eps = QHBoxLayout()
        self.row_eps.setObjectName(u"row_eps")
        self.lbl_eps = QLabel(self.param_eps)
        self.lbl_eps.setObjectName(u"lbl_eps")

        self.row_eps.addWidget(self.lbl_eps)

        self.val_eps = QLabel(self.param_eps)
        self.val_eps.setObjectName(u"val_eps")
        self.val_eps.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_eps.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_eps.addWidget(self.val_eps)

        self.row_eps.setStretch(1, 1)

        self.layout_eps.addLayout(self.row_eps)

        self.slider_eps = QSlider(self.param_eps)
        self.slider_eps.setObjectName(u"slider_eps")
        self.slider_eps.setMaximum(180)
        self.slider_eps.setOrientation(Qt.Orientation.Horizontal)

        self.layout_eps.addWidget(self.slider_eps)


        self.layout_shape.addWidget(self.param_eps)


        self.layout_panel.addWidget(self.group_shape)

        self.group_work = QGroupBox(self.panel)
        self.group_work.setObjectName(u"group_work")
        self.layout_work = QVBoxLayout(self.group_work)
        self.layout_work.setObjectName(u"layout_work")
        self.param_f = QWidget(self.group_work)
        self.param_f.setObjectName(u"param_f")
        self.layout_f = QVBoxLayout(self.param_f)
        self.layout_f.setSpacing(0)
        self.layout_f.setObjectName(u"layout_f")
        self.layout_f.setContentsMargins(0, 2, 0, 2)
        self.row_f = QHBoxLayout()
        self.row_f.setObjectName(u"row_f")
        self.lbl_f = QLabel(self.param_f)
        self.lbl_f.setObjectName(u"lbl_f")

        self.row_f.addWidget(self.lbl_f)

        self.val_f = QLabel(self.param_f)
        self.val_f.setObjectName(u"val_f")
        self.val_f.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_f.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_f.addWidget(self.val_f)

        self.row_f.setStretch(1, 1)

        self.layout_f.addLayout(self.row_f)

        self.slider_f = QSlider(self.param_f)
        self.slider_f.setObjectName(u"slider_f")
        self.slider_f.setMaximum(600)
        self.slider_f.setOrientation(Qt.Orientation.Horizontal)

        self.layout_f.addWidget(self.slider_f)


        self.layout_work.addWidget(self.param_f)

        self.param_len = QWidget(self.group_work)
        self.param_len.setObjectName(u"param_len")
        self.layout_len = QVBoxLayout(self.param_len)
        self.layout_len.setSpacing(0)
        self.layout_len.setObjectName(u"layout_len")
        self.layout_len.setContentsMargins(0, 2, 0, 2)
        self.row_len = QHBoxLayout()
        self.row_len.setObjectName(u"row_len")
        self.lbl_len = QLabel(self.param_len)
        self.lbl_len.setObjectName(u"lbl_len")

        self.row_len.addWidget(self.lbl_len)

        self.val_len = QLabel(self.param_len)
        self.val_len.setObjectName(u"val_len")
        self.val_len.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_len.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_len.addWidget(self.val_len)

        self.row_len.setStretch(1, 1)

        self.layout_len.addLayout(self.row_len)

        self.slider_len = QSlider(self.param_len)
        self.slider_len.setObjectName(u"slider_len")
        self.slider_len.setMaximum(380)
        self.slider_len.setOrientation(Qt.Orientation.Horizontal)

        self.layout_len.addWidget(self.slider_len)


        self.layout_work.addWidget(self.param_len)

        self.param_R = QWidget(self.group_work)
        self.param_R.setObjectName(u"param_R")
        self.layout_R = QVBoxLayout(self.param_R)
        self.layout_R.setSpacing(0)
        self.layout_R.setObjectName(u"layout_R")
        self.layout_R.setContentsMargins(0, 2, 0, 2)
        self.row_R = QHBoxLayout()
        self.row_R.setObjectName(u"row_R")
        self.lbl_R = QLabel(self.param_R)
        self.lbl_R.setObjectName(u"lbl_R")

        self.row_R.addWidget(self.lbl_R)

        self.val_R = QLabel(self.param_R)
        self.val_R.setObjectName(u"val_R")
        self.val_R.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_R.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_R.addWidget(self.val_R)

        self.row_R.setStretch(1, 1)

        self.layout_R.addLayout(self.row_R)

        self.slider_R = QSlider(self.param_R)
        self.slider_R.setObjectName(u"slider_R")
        self.slider_R.setMaximum(1000)
        self.slider_R.setOrientation(Qt.Orientation.Horizontal)

        self.layout_R.addWidget(self.slider_R)


        self.layout_work.addWidget(self.param_R)

        self.layout_load_buttons = QHBoxLayout()
        self.layout_load_buttons.setObjectName(u"layout_load_buttons")
        self.btn_match = QPushButton(self.group_work)
        self.btn_match.setObjectName(u"btn_match")

        self.layout_load_buttons.addWidget(self.btn_match)

        self.btn_short = QPushButton(self.group_work)
        self.btn_short.setObjectName(u"btn_short")

        self.layout_load_buttons.addWidget(self.btn_short)

        self.btn_open = QPushButton(self.group_work)
        self.btn_open.setObjectName(u"btn_open")

        self.layout_load_buttons.addWidget(self.btn_open)


        self.layout_work.addLayout(self.layout_load_buttons)

        self.param_Rp = QWidget(self.group_work)
        self.param_Rp.setObjectName(u"param_Rp")
        self.layout_Rp = QVBoxLayout(self.param_Rp)
        self.layout_Rp.setSpacing(0)
        self.layout_Rp.setObjectName(u"layout_Rp")
        self.layout_Rp.setContentsMargins(0, 2, 0, 2)
        self.row_Rp = QHBoxLayout()
        self.row_Rp.setObjectName(u"row_Rp")
        self.lbl_Rp = QLabel(self.param_Rp)
        self.lbl_Rp.setObjectName(u"lbl_Rp")

        self.row_Rp.addWidget(self.lbl_Rp)

        self.val_Rp = QLabel(self.param_Rp)
        self.val_Rp.setObjectName(u"val_Rp")
        self.val_Rp.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_Rp.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_Rp.addWidget(self.val_Rp)

        self.row_Rp.setStretch(1, 1)

        self.layout_Rp.addLayout(self.row_Rp)

        self.slider_Rp = QSlider(self.param_Rp)
        self.slider_Rp.setObjectName(u"slider_Rp")
        self.slider_Rp.setMaximum(400)
        self.slider_Rp.setOrientation(Qt.Orientation.Horizontal)

        self.layout_Rp.addWidget(self.slider_Rp)


        self.layout_work.addWidget(self.param_Rp)


        self.layout_panel.addWidget(self.group_work)

        self.group_display = QGroupBox(self.panel)
        self.group_display.setObjectName(u"group_display")
        self.layout_display = QGridLayout(self.group_display)
        self.layout_display.setObjectName(u"layout_display")
        self.chk_E = QCheckBox(self.group_display)
        self.chk_E.setObjectName(u"chk_E")
        self.chk_E.setChecked(True)

        self.layout_display.addWidget(self.chk_E, 0, 0, 1, 1)

        self.chk_H = QCheckBox(self.group_display)
        self.chk_H.setObjectName(u"chk_H")
        self.chk_H.setChecked(True)

        self.layout_display.addWidget(self.chk_H, 0, 1, 1, 1)

        self.chk_S = QCheckBox(self.group_display)
        self.chk_S.setObjectName(u"chk_S")
        self.chk_S.setChecked(True)

        self.layout_display.addWidget(self.chk_S, 1, 0, 1, 1)

        self.chk_Q = QCheckBox(self.group_display)
        self.chk_Q.setObjectName(u"chk_Q")
        self.chk_Q.setChecked(True)

        self.layout_display.addWidget(self.chk_Q, 1, 1, 1, 1)

        self.chk_curve = QCheckBox(self.group_display)
        self.chk_curve.setObjectName(u"chk_curve")
        self.chk_curve.setChecked(True)

        self.layout_display.addWidget(self.chk_curve, 2, 0, 1, 1)

        self.chk_shield = QCheckBox(self.group_display)
        self.chk_shield.setObjectName(u"chk_shield")
        self.chk_shield.setChecked(True)

        self.layout_display.addWidget(self.chk_shield, 2, 1, 1, 1)

        self.btn_play = QPushButton(self.group_display)
        self.btn_play.setObjectName(u"btn_play")

        self.layout_display.addWidget(self.btn_play, 3, 0, 1, 1)

        self.btn_view = QPushButton(self.group_display)
        self.btn_view.setObjectName(u"btn_view")

        self.layout_display.addWidget(self.btn_view, 3, 1, 1, 1)

        self.param_speed = QWidget(self.group_display)
        self.param_speed.setObjectName(u"param_speed")
        self.layout_speed = QVBoxLayout(self.param_speed)
        self.layout_speed.setSpacing(0)
        self.layout_speed.setObjectName(u"layout_speed")
        self.layout_speed.setContentsMargins(0, 2, 0, 2)
        self.row_speed = QHBoxLayout()
        self.row_speed.setObjectName(u"row_speed")
        self.lbl_speed = QLabel(self.param_speed)
        self.lbl_speed.setObjectName(u"lbl_speed")

        self.row_speed.addWidget(self.lbl_speed)

        self.val_speed = QLabel(self.param_speed)
        self.val_speed.setObjectName(u"val_speed")
        self.val_speed.setAlignment(Qt.AlignmentFlag.AlignRight|Qt.AlignmentFlag.AlignVCenter)
        self.val_speed.setStyleSheet(u"font-weight: bold; color: #1a4f8a;")

        self.row_speed.addWidget(self.val_speed)

        self.row_speed.setStretch(1, 1)

        self.layout_speed.addLayout(self.row_speed)

        self.slider_speed = QSlider(self.param_speed)
        self.slider_speed.setObjectName(u"slider_speed")
        self.slider_speed.setMaximum(290)
        self.slider_speed.setOrientation(Qt.Orientation.Horizontal)

        self.layout_speed.addWidget(self.slider_speed)


        self.layout_display.addWidget(self.param_speed, 4, 0, 1, 2)


        self.layout_panel.addWidget(self.group_display)

        self.group_cs = QGroupBox(self.panel)
        self.group_cs.setObjectName(u"group_cs")
        self.layout_cs_group = QVBoxLayout(self.group_cs)
        self.layout_cs_group.setObjectName(u"layout_cs_group")
        self.cs_container = QWidget(self.group_cs)
        self.cs_container.setObjectName(u"cs_container")
        self.cs_container.setMinimumSize(QSize(0, 250))
        self.layout_cs = QVBoxLayout(self.cs_container)
        self.layout_cs.setObjectName(u"layout_cs")
        self.layout_cs.setContentsMargins(0, 0, 0, 0)

        self.layout_cs_group.addWidget(self.cs_container)


        self.layout_panel.addWidget(self.group_cs)

        self.group_info = QGroupBox(self.panel)
        self.group_info.setObjectName(u"group_info")
        self.layout_info = QVBoxLayout(self.group_info)
        self.layout_info.setObjectName(u"layout_info")
        self.lbl_info = QLabel(self.group_info)
        self.lbl_info.setObjectName(u"lbl_info")
        self.lbl_info.setTextFormat(Qt.TextFormat.RichText)
        self.lbl_info.setWordWrap(True)
        self.lbl_info.setTextInteractionFlags(Qt.TextInteractionFlag.TextSelectableByMouse)

        self.layout_info.addWidget(self.lbl_info)


        self.layout_panel.addWidget(self.group_info)

        self.group_paper = QGroupBox(self.panel)
        self.group_paper.setObjectName(u"group_paper")
        self.layout_paper = QVBoxLayout(self.group_paper)
        self.layout_paper.setObjectName(u"layout_paper")
        self.lbl_paper = QLabel(self.group_paper)
        self.lbl_paper.setObjectName(u"lbl_paper")
        self.lbl_paper.setWordWrap(True)

        self.layout_paper.addWidget(self.lbl_paper)

        self.btn_paper = QPushButton(self.group_paper)
        self.btn_paper.setObjectName(u"btn_paper")

        self.layout_paper.addWidget(self.btn_paper)


        self.layout_panel.addWidget(self.group_paper)

        self.spacer_panel = QSpacerItem(20, 40, QSizePolicy.Policy.Minimum, QSizePolicy.Policy.Expanding)

        self.layout_panel.addItem(self.spacer_panel)

        self.scroll_panel.setWidget(self.panel)

        self.layout_main.addWidget(self.scroll_panel)

        self.layout_main.setStretch(0, 1)

        self.retranslateUi(TransmissionLine)

        QMetaObject.connectSlotsByName(TransmissionLine)
    # setupUi

    def retranslateUi(self, TransmissionLine):
        TransmissionLine.setWindowTitle(QCoreApplication.translate("TransmissionLine", u"\u4f20\u8f93\u7ebf\u95ee\u9898\u6a21\u62df", None))
        self.lbl_header.setText(QCoreApplication.translate("TransmissionLine", u"<b>\u7535\u62a5\u65b9\u7a0b</b>\u3000\u2202v/\u2202z = \u2212R\u2032i \u2212 L\u2032\u2202i/\u2202t\uff0c\u3000\u2202i/\u2202z = \u2212C\u2032\u2202v/\u2202t\u3000\u3000<span style='color:#ffd21a'>\u25a0 \u7535\u573a E</span>\u3000<span style='color:#26e6ff'>\u25a0 \u78c1\u573a H</span>\u3000<span style='color:#ff4de6'>\u25a0 \u80fd\u6d41 S</span>\u3000\u5bfc\u4f53\uff1a<span style='color:#ff4030'>\u7ea2 = \u6b63\u7535\u8377</span>\u3000<span style='color:#4d7dff'>\u84dd = \u8d1f\u7535\u8377</span>", None))
        self.lbl_tip.setText(QCoreApplication.translate("TransmissionLine", u"\u9f20\u6807\u5de6\u952e\u62d6\u52a8\uff1a\u65cb\u8f6c\u89c6\u89d2\u3000\u6eda\u8f6e\uff1a\u7f29\u653e\u3000Ctrl/\u4e2d\u952e + \u62d6\u52a8\uff1a\u5e73\u79fb\u3000\uff08\u6a2a\u622a\u9762\u5df2\u653e\u5927\u663e\u793a\uff1b\u52a8\u753b\u4e3a\u6162\u653e\uff0c\u5b9e\u9645\u632f\u8361\u5feb\u5f97\u591a\uff09", None))
        self.group_shape.setTitle(QCoreApplication.translate("TransmissionLine", u"\u2460 \u7535\u7f06\u5f62\u72b6\u4e0e\u5c3a\u5bf8", None))
        self.combo_shape.setItemText(0, QCoreApplication.translate("TransmissionLine", u"\u540c\u8f74\u7535\u7f06", None))
        self.combo_shape.setItemText(1, QCoreApplication.translate("TransmissionLine", u"\u5e73\u884c\u53cc\u7ebf", None))

        self.lbl_a.setText(QCoreApplication.translate("TransmissionLine", u"\u5bfc\u4f53\u534a\u5f84 a", None))
        self.val_a.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.lbl_b.setText(QCoreApplication.translate("TransmissionLine", u"\u5916\u5bfc\u4f53\u5185\u534a\u5f84 b", None))
        self.val_b.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.lbl_D.setText(QCoreApplication.translate("TransmissionLine", u"\u4e24\u7ebf\u4e2d\u5fc3\u8ddd D", None))
        self.val_D.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.lbl_eps.setText(QCoreApplication.translate("TransmissionLine", u"\u7edd\u7f18\u4ecb\u8d28 \u03b5r", None))
        self.val_eps.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.group_work.setTitle(QCoreApplication.translate("TransmissionLine", u"\u2461 \u5de5\u4f5c\u6761\u4ef6", None))
        self.lbl_f.setText(QCoreApplication.translate("TransmissionLine", u"\u4fe1\u53f7\u9891\u7387 f", None))
        self.val_f.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
#if QT_CONFIG(tooltip)
        self.slider_f.setToolTip(QCoreApplication.translate("TransmissionLine", u"\u5bf9\u6570\u523b\u5ea6\uff1a1 MHz ~ 1 GHz", None))
#endif // QT_CONFIG(tooltip)
        self.lbl_len.setText(QCoreApplication.translate("TransmissionLine", u"\u7535\u7f06\u957f\u5ea6 l", None))
        self.val_len.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.lbl_R.setText(QCoreApplication.translate("TransmissionLine", u"\u8d1f\u8f7d\u7535\u963b R", None))
        self.val_R.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
#if QT_CONFIG(tooltip)
        self.slider_R.setToolTip(QCoreApplication.translate("TransmissionLine", u"\u6700\u5de6 = \u77ed\u8def (0 \u03a9)\uff0c\u6700\u53f3 = \u5f00\u8def (\u221e)\uff0c\u4e2d\u95f4 1 \u03a9 ~ 10 k\u03a9 \u5bf9\u6570\u523b\u5ea6", None))
#endif // QT_CONFIG(tooltip)
        self.btn_match.setText(QCoreApplication.translate("TransmissionLine", u"\u5339\u914d R=Z0", None))
#if QT_CONFIG(tooltip)
        self.btn_match.setToolTip(QCoreApplication.translate("TransmissionLine", u"\u628a\u8d1f\u8f7d\u7535\u963b\u8bbe\u4e3a\u5f53\u524d\u7535\u7f06\u7684\u7279\u6027\u963b\u6297 Z0", None))
#endif // QT_CONFIG(tooltip)
        self.btn_short.setText(QCoreApplication.translate("TransmissionLine", u"\u77ed\u8def", None))
        self.btn_open.setText(QCoreApplication.translate("TransmissionLine", u"\u5f00\u8def", None))
        self.lbl_Rp.setText(QCoreApplication.translate("TransmissionLine", u"\u5bfc\u7ebf\u7535\u963b R\u2032\uff08\u635f\u8017\uff09", None))
        self.val_Rp.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.group_display.setTitle(QCoreApplication.translate("TransmissionLine", u"\u2462 \u663e\u793a", None))
        self.chk_E.setText(QCoreApplication.translate("TransmissionLine", u"\u7535\u573a E", None))
        self.chk_H.setText(QCoreApplication.translate("TransmissionLine", u"\u78c1\u573a H", None))
        self.chk_S.setText(QCoreApplication.translate("TransmissionLine", u"\u80fd\u6d41 S", None))
        self.chk_Q.setText(QCoreApplication.translate("TransmissionLine", u"\u5bfc\u4f53\u7535\u8377", None))
        self.chk_curve.setText(QCoreApplication.translate("TransmissionLine", u"\u7535\u538b/\u7535\u6d41\u66f2\u7ebf", None))
        self.chk_shield.setText(QCoreApplication.translate("TransmissionLine", u"\u5916\u5bfc\u4f53(\u534a\u900f\u660e)", None))
        self.btn_play.setText(QCoreApplication.translate("TransmissionLine", u"\u6682\u505c", None))
        self.btn_view.setText(QCoreApplication.translate("TransmissionLine", u"\u91cd\u7f6e\u89c6\u89d2", None))
        self.lbl_speed.setText(QCoreApplication.translate("TransmissionLine", u"\u52a8\u753b\u901f\u5ea6", None))
        self.val_speed.setText(QCoreApplication.translate("TransmissionLine", u"\u2014", None))
        self.group_cs.setTitle(QCoreApplication.translate("TransmissionLine", u"\u6a2a\u622a\u9762\u4e0a\u7684\u573a\uff08\u9759\u6b62\u622a\u56fe\uff09", None))
        self.group_info.setTitle(QCoreApplication.translate("TransmissionLine", u"\u2463 \u8bfb\u6570\u4e0e\u89e3\u91ca", None))
        self.group_paper.setTitle(QCoreApplication.translate("TransmissionLine", u"\u2464 \u76f8\u5173\u8bba\u6587", None))
        self.lbl_paper.setText(QCoreApplication.translate("TransmissionLine", u"\u539f\u7406\u63a8\u5bfc\u3001\u7b97\u6cd5\u8bf4\u660e\u3001\u8bfe\u5802\u6f14\u793a\u6d41\u7a0b\u4e0e\u6570\u503c\u9a8c\u8bc1\u89c1\u914d\u5957\u8bba\u6587\u3002", None))
        self.btn_paper.setText(QCoreApplication.translate("TransmissionLine", u"\u67e5\u770b\u76f8\u5173\u8bba\u6587\uff08PDF\uff09", None))
    # retranslateUi

