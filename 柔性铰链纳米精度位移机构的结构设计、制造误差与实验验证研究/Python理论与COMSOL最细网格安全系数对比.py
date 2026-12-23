# -*- coding: utf-8 -*-
"""Python 理论安全系数与 COMSOL 极细网格安全系数对比。

输出内容：
  - 厚度对比：F=3 N，t=0.10/0.15/0.20 mm；
  - 载荷对比：t=0.15 mm，F=1/2/3 N；
  - 两组结果绘制在同一张双面板图中，并导出 CSV。

理论安全系数 = 屈服强度 / AB 段理论名义弯曲应力。
COMSOL 安全系数采用用户提供的极细网格数据（屈服强度 1205 MPa）。
理论名义应力与 COMSOL 最大 von Mises 应力定义不同，图表用于结果对照。

依赖：numpy、pandas、matplotlib
运行：python Python理论与COMSOL最细网格安全系数对比.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager


# 材料与机构参数
YIELD_STRENGTH_MPA = 1205.0
CONNECTING_ROD_LENGTH_MM = 6.33
MECHANISM_WIDTH_MM = 1.52
HINGE_PAIR_COUNT = 4

THICKNESSES_MM = [0.10, 0.15, 0.20]
FORCES_N = [1.0, 2.0, 3.0]

# COMSOL 极细网格安全系数，按用户提供的数据录入。
COMSOL_FINE_SF_BY_THICKNESS = {0.10: 1.271, 0.15: 1.785, 0.20: 2.569}
COMSOL_FINE_SF_BY_FORCE = {1.0: 5.353, 2.0: 2.678, 3.0: 1.785}

OUTPUT_DIR = Path(__file__).resolve().parent / "安全系数对比结果"


def theory_bending_stress(force_n: float, thickness_mm: float) -> float:
    """AB 段理论名义最大弯曲应力，返回 MPa。"""
    return (
        3 * force_n * CONNECTING_ROD_LENGTH_MM
        / (HINGE_PAIR_COUNT * MECHANISM_WIDTH_MM * thickness_mm**2)
    )


def theory_safety_factor(force_n: float, thickness_mm: float) -> float:
    """由屈服强度和理论名义弯曲应力计算理论安全系数。"""
    stress = theory_bending_stress(force_n, thickness_mm)
    return YIELD_STRENGTH_MPA / stress


def build_comparison_data() -> pd.DataFrame:
    rows = []

    # 固定 3 N，比较不同厚度。
    for thickness in THICKNESSES_MM:
        theoretical_sf = theory_safety_factor(3.0, thickness)
        comsol_sf = COMSOL_FINE_SF_BY_THICKNESS[thickness]
        rows.append({
            "对比组": "厚度扫描", "载荷_N": 3.0, "厚度_mm": thickness,
            "理论名义弯曲应力_MPa": theory_bending_stress(3.0, thickness),
            "理论安全系数": theoretical_sf,
            "COMSOL极细网格安全系数": comsol_sf,
            "COMSOL减理论": comsol_sf - theoretical_sf,
            "COMSOL相对理论差异_pct": (comsol_sf / theoretical_sf - 1) * 100,
        })

    # 固定 0.15 mm，比较不同载荷。
    for force in FORCES_N:
        theoretical_sf = theory_safety_factor(force, 0.15)
        comsol_sf = COMSOL_FINE_SF_BY_FORCE[force]
        rows.append({
            "对比组": "载荷扫描", "载荷_N": force, "厚度_mm": 0.15,
            "理论名义弯曲应力_MPa": theory_bending_stress(force, 0.15),
            "理论安全系数": theoretical_sf,
            "COMSOL极细网格安全系数": comsol_sf,
            "COMSOL减理论": comsol_sf - theoretical_sf,
            "COMSOL相对理论差异_pct": (comsol_sf / theoretical_sf - 1) * 100,
        })

    return pd.DataFrame(rows)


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


def draw_panel(ax, x_values, theory_values, comsol_values, x_label, title, tick_labels) -> None:
    ax.plot(x_values, theory_values, marker="o", linewidth=2.2, markersize=7,
            color="#1769aa", label="Python 理论")
    ax.plot(x_values, comsol_values, marker="s", linestyle="--", linewidth=2.2,
            markersize=7, color="#d3652f", label="COMSOL 极细网格")
    for x, y in zip(x_values, theory_values):
        ax.annotate(f"{y:.3f}", (x, y), xytext=(0, 8), textcoords="offset points",
                    ha="center", fontsize=8, color="#1769aa")
    for x, y in zip(x_values, comsol_values):
        ax.annotate(f"{y:.3f}", (x, y), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8, color="#b34e21")
    ax.axhline(1.0, color="#777777", linestyle=":", linewidth=1.2, label="屈服边界 n=1")
    ax.set_title(title)
    ax.set_xlabel(x_label)
    ax.set_ylabel("安全系数")
    ax.set_xticks(x_values, tick_labels)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend()


def main() -> None:
    set_chinese_font()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    data = build_comparison_data()
    data.to_csv(OUTPUT_DIR / "理论与COMSOL极细网格安全系数对比.csv",
                index=False, encoding="utf-8-sig")

    thickness_data = data[data["对比组"] == "厚度扫描"]
    force_data = data[data["对比组"] == "载荷扫描"]

    fig, axes = plt.subplots(1, 2, figsize=(12.5, 5.8))
    draw_panel(
        axes[0], thickness_data["厚度_mm"], thickness_data["理论安全系数"],
        thickness_data["COMSOL极细网格安全系数"], "最小厚度 t (mm)",
        "(a) 载荷 3 N：不同厚度", ["0.10", "0.15", "0.20"],
    )
    draw_panel(
        axes[1], force_data["载荷_N"], force_data["理论安全系数"],
        force_data["COMSOL极细网格安全系数"], "载荷 F (N)",
        "(b) 厚度 0.15 mm：不同载荷", ["1", "2", "3"],
    )
    fig.suptitle("理论安全系数与 COMSOL 极细网格结果对比", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUTPUT_DIR / "理论_COMSOL极细网格安全系数对比.png", bbox_inches="tight")
    plt.close(fig)

    print("安全系数对比图和 CSV 已生成：", OUTPUT_DIR)
    print(data[["对比组", "载荷_N", "厚度_mm", "理论安全系数", "COMSOL极细网格安全系数", "COMSOL相对理论差异_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
