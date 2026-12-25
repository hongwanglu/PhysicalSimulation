# -*- coding: utf-8 -*-
"""绘制不同网格下的最大 von Mises 应力和强度安全系数。

数据依据用户提供的五个工况、三种网格结果录入。
安全系数使用用户提供的数值（由 1205 MPa / 最大应力得到；原始应力
显示为整数，安全系数可能根据未舍入应力计算，因此保留所给值）。

运行后在脚本所在目录创建“网格应力安全系数结果”，分别输出厚度对比图和载荷对比图：
  1. 最大应力_厚度对比.png
  2. 最大应力_载荷对比.png
  3. 安全系数_厚度对比.png
  4. 安全系数_载荷对比.png
  5. 网格应力安全系数数据.csv

依赖：matplotlib
运行：python 网格应力与安全系数绘图.py
"""

from pathlib import Path
import csv

import matplotlib.pyplot as plt
from matplotlib import font_manager


MESHES = ["极细网格", "更细网格", "常规网格"]
YIELD_STRENGTH_MPA = 1205.0

# 每个工况按 MESHES 顺序记录，单位 MPa。
STRESS_MPA = {
    "0.10 mm / 3 N": [948, 1050, 504],
    "0.15 mm / 3 N": [675, 822, 679],
    "0.20 mm / 3 N": [469, 415, 427],
    "0.15 mm / 1 N": [225, 274, 226],
    "0.15 mm / 2 N": [450, 548, 453],
}

# 使用用户给出的安全系数，保留其基于未舍入应力得到的数值。
SAFETY_FACTOR = {
    "0.10 mm / 3 N": [1.271, 1.148, 2.391],
    "0.15 mm / 3 N": [1.785, 1.465, 1.775],
    "0.20 mm / 3 N": [2.569, 2.904, 2.822],
    "0.15 mm / 1 N": [5.353, 4.398, 5.332],
    "0.15 mm / 2 N": [2.678, 2.199, 2.660],
}

OUTPUT_DIR = Path(__file__).resolve().parent / "网格应力安全系数结果"


def set_chinese_font() -> None:
    candidates = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Source Han Sans CN"]
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in installed:
            plt.rcParams["font.sans-serif"] = [name]
            break
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 300


def save_csv() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    path = OUTPUT_DIR / "网格应力安全系数数据.csv"
    with path.open("w", newline="", encoding="utf-8-sig") as file:
        writer = csv.writer(file)
        writer.writerow(["工况", "网格类型", "最大vonMises应力_MPa", "屈服强度_MPa", "安全系数"])
        for case, stresses in STRESS_MPA.items():
            for i, mesh in enumerate(MESHES):
                writer.writerow([case, mesh, stresses[i], YIELD_STRENGTH_MPA, SAFETY_FACTOR[case][i]])


def plot_comparison(cases: list[str], x_values: list[float], x_label: str,
                    data: dict[str, list[float]], y_label: str, title: str,
                    output_name: str, value_format: str) -> None:
    """按工况变量作图，三条曲线分别代表三种网格。"""
    colors = ["#1769aa", "#db6b32", "#38865b"]
    markers = ["o", "s", "^", "D", "v"]
    fig, ax = plt.subplots(figsize=(8.5, 5.8))

    for mesh_index, mesh in enumerate(MESHES):
        values = [data[case][mesh_index] for case in cases]
        ax.plot(x_values, values, marker=markers[mesh_index], linewidth=2.2,
                markersize=7, label=mesh, color=colors[mesh_index])
        for x, y in zip(x_values, values):
            ax.annotate(value_format.format(y), (x, y), xytext=(0, 8),
                        textcoords="offset points", ha="center", fontsize=9,
                        color=colors[mesh_index])

    ax.set_title(title)
    ax.set_xlabel(x_label)
    ax.set_ylabel(y_label)
    ax.set_xticks(x_values)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend(title="网格类型")
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / output_name, bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    set_chinese_font()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    # 厚度组：固定载荷 3 N，横轴为厚度，三条线分别代表三种网格。
    thickness_cases = ["0.10 mm / 3 N", "0.15 mm / 3 N", "0.20 mm / 3 N"]
    plot_comparison(
        thickness_cases, [0.10, 0.15, 0.20], "最小厚度 t (mm)", STRESS_MPA,
        "最大 von Mises 应力 (MPa)", "3 N 下不同厚度的网格应力对比",
        "最大应力_厚度对比.png", "{:.0f}",
    )
    plot_comparison(
        thickness_cases, [0.10, 0.15, 0.20], "最小厚度 t (mm)", SAFETY_FACTOR,
        "安全系数 n = 1205 / σmax", "3 N 下不同厚度的网格安全系数对比",
        "安全系数_厚度对比.png", "{:.3f}",
    )

    # 载荷组：固定厚度 0.15 mm，横轴为载荷，三条线分别代表三种网格。
    force_cases = ["0.15 mm / 1 N", "0.15 mm / 2 N", "0.15 mm / 3 N"]
    plot_comparison(
        force_cases, [1, 2, 3], "载荷 F (N)", STRESS_MPA,
        "最大 von Mises 应力 (MPa)", "0.15 mm 下不同载荷的网格应力对比",
        "最大应力_载荷对比.png", "{:.0f}",
    )
    plot_comparison(
        force_cases, [1, 2, 3], "载荷 F (N)", SAFETY_FACTOR,
        "安全系数 n = 1205 / σmax", "0.15 mm 下不同载荷的网格安全系数对比",
        "安全系数_载荷对比.png", "{:.3f}",
    )

    save_csv()
    print("绘图完成，结果目录：", OUTPUT_DIR)
    print("输出：厚度和载荷分开的应力/安全系数图，共 4 张 PNG，并导出 CSV 数据表。")


if __name__ == "__main__":
    main()
