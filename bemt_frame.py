# -*- coding: utf-8 -*-
"""BEMT 旋翼悬停性能计算平台示例。

界面只负责输入与展示；BEMT 计算和数据生成在 ``bemt_data.py`` 中。
"""

from __future__ import annotations

from PySide6.QtWidgets import QFrame, QMessageBox
import pyqtgraph as pg

from bemt_data import generate_rpm_curve, simulate_case
from ui.bemt_frame_ui import Ui_Frame


class bemt_frame(QFrame, Ui_Frame):
    def __init__(self, parent=None):
        super().__init__(parent)
        self.setupUi(self)
        self.compute_button.clicked.connect(self.compute_current)
        self.curve_button.clicked.connect(self.draw_rpm_curve)
        self.draw_rpm_curve()

    def _method(self) -> str:
        return "newton" if self.method_combo.currentIndex() == 0 else "fixed"

    @staticmethod
    def _method_label(method: str) -> str:
        return "牛顿法" if method == "newton" else "松弛不动点"

    @staticmethod
    def _format_result(row: dict) -> str:
        induced = (
            row["P_induced_W"] / row["P_W"] * 100.0 if row["P_W"] > 0 else float("nan")
        )
        profile = (
            row["P_profile_W"] / row["P_W"] * 100.0 if row["P_W"] > 0 else float("nan")
        )
        return (
            f"求解方法 : {bemt_frame._method_label(row['method'])}\n"
            f"收敛状态 : {'是' if row['converged'] else '否'}"
            f"（{row['iterations']} 步）\n"
            f"转速 / 总距: {row['rpm']:.0f} rpm / "
            f"{row['collective_offset_deg']:+.1f}°\n"
            f"叶素数   : {row['n_elements']}\n"
            "\n"
            f"推力 T   : {row['T_N']:.6f} N\n"
            f"轴功率 P : {row['P_W']:.6f} W\n"
            f"扭矩 Q   : {row['Q_Nm']:.6f} N·m\n"
            f"CT       : {row['CT']:.6f}\n"
            f"CP       : {row['CP']:.6f}\n"
            f"FM       : {row['FM']:.6f}\n"
            "\n"
            f"诱导功率 : {row['P_induced_W']:.3f} W ({induced:.1f}%)\n"
            f"型阻功率 : {row['P_profile_W']:.3f} W ({profile:.1f}%)\n"
        )

    def compute_current(self) -> None:
        try:
            row = simulate_case(
                rpm=float(self.rpm_spin.value()),
                collective_offset_deg=float(self.pitch_spin.value()),
                n_elements=int(self.n_spin.value()),
                method=self._method(),
            )
            self.result_text.setPlainText(self._format_result(row))
            self.status_label.setText(
                f"计算完成：T={row['T_N']:.4f} N，P={row['P_W']:.3f} W，"
                f"FM={row['FM']:.4f}"
            )
        except Exception as exc:
            QMessageBox.critical(self, "BEMT 计算失败", str(exc))

    def draw_rpm_curve(self) -> None:
        try:
            data = generate_rpm_curve(
                collective_offset_deg=float(self.pitch_spin.value()),
                n_elements=int(self.n_spin.value()),
                method=self._method(),
            )
            self.plot_widget.clear()
            self.plot_widget.plot(
                data["rpm"],
                data["T_N"],
                pen=pg.mkPen("#2E5A88", width=2),
                symbol="o",
                symbolSize=5,
                symbolBrush="#2E5A88",
                symbolPen=pg.mkPen("#2E5A88"),
            )
            self.plot_widget.setTitle(
                f"BEMT 悬停推力—转速曲线（总距增量 {self.pitch_spin.value():+.1f}°）"
            )
            self.status_label.setText(
                f"已生成 {len(data['rpm'])} 个转速点的数据"
                f"（{data['rpm'][0]:.0f}–{data['rpm'][-1]:.0f} rpm）"
            )
        except Exception as exc:
            QMessageBox.critical(self, "BEMT 数据生成失败", str(exc))


if __name__ == "__main__":
    import sys

    from PySide6.QtWidgets import QApplication

    app = QApplication(sys.argv)
    window = bemt_frame()
    window.resize(1080, 700)
    window.show()
    sys.exit(app.exec())
