# -*- coding: utf-8 -*-
"""直圆型柔性铰链平行连杆机构的理论分析。

计算内容
--------
1. 基准工况下 AB 段、OB 段和整体理论位移；
2. 不同最小厚度下的理论位移、AB 段名义弯曲应力和安全系数；
3. 不同驱动力下的上述指标；
4. 输出 CSV 数据表和 PNG 曲线图。

依赖：numpy、pandas、matplotlib
运行：python 柔性铰链机构_Python理论分析.py

模型关系沿用参考文献中的等效梁理论：x = 2(x1+x2)。应力公式得到的是
AB 段名义最大弯曲应力，不是圆弧缺口处局部 von Mises 应力。
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager


# ============================ 可编辑参数 ============================
# 材料参数
ELASTIC_MODULUS_MPA = 203400.0   # 17-7PH，203.4 GPa = 203400 MPa
YIELD_STRENGTH_MPA = 1205.0      # 屈服强度

# 机构几何参数（长度统一为 mm，力为 N，应力为 MPa）
HINGE_RADIUS_MM = 1.62           # 直圆铰链切割半径 Rf
CONNECTING_ROD_LENGTH_MM = 6.33  # 连杆长度 L
MECHANISM_WIDTH_MM = 1.52        # 机构整体厚度 w
HINGE_PAIR_COUNT = 4             # 铰链对数 n（铰链总数为 2n）

# 基准工况
BASE_FORCE_N = 3.0
BASE_THICKNESS_MM = 0.15

# 参数扫描：厚度影响（固定 3 N）；载荷影响（固定 0.15 mm）
THICKNESS_VALUES_MM = np.array([0.10, 0.15, 0.20], dtype=float)
FORCE_VALUES_N = np.array([1.0, 2.0, 3.0], dtype=float)

# 结果输出到脚本同目录下
OUTPUT_DIR = Path(__file__).resolve().parent / "柔性铰链理论分析结果"


def calculate_ob_displacement(force_n: float, thickness_mm: float, pair_count: int) -> float:
    """按参考文献式（2）计算 OB 段位移 x2，单位 mm。"""
    if thickness_mm <= 0 or pair_count <= 0:
        raise ValueError("厚度和铰链对数必须大于 0。")

    s = HINGE_RADIUS_MM / thickness_mm
    force_per_pair = force_n / pair_count

    term_1 = (
        s * (24*s**4 + 24*s**3 + 22*s**2 + 8*s + 1)
        / (2 * (2*s + 1) * (4*s + 1)**2)
    )
    term_2_coefficient = (
        (2*s + 1) * (24*s**4 + 8*s**3 - 14*s**2 - 8*s - 1)
        / (2 * (4*s + 1)**2.5)
    )
    # 保持原理论表达式的括号关系：反正切项与 pi/8 相加。
    bracket = term_1 + term_2_coefficient * np.arctan(np.sqrt(4*s + 1)) + np.pi/8
    return float(12 * force_per_pair / (ELASTIC_MODULUS_MPA * MECHANISM_WIDTH_MM) * bracket)


def calculate_theory(force_n: float, thickness_mm: float, pair_count: int = HINGE_PAIR_COUNT) -> dict:
    """计算位移、AB 段名义弯曲应力和理论安全系数。"""
    if thickness_mm <= 0 or pair_count <= 0:
        raise ValueError("厚度和铰链对数必须大于 0。")

    # AB 段等效悬臂梁位移。
    x_ab = force_n * CONNECTING_ROD_LENGTH_MM**3 / (
        2 * pair_count * ELASTIC_MODULUS_MPA * MECHANISM_WIDTH_MM * thickness_mm**3
    )
    # OB 段圆弧柔性铰链位移。
    x_ob = calculate_ob_displacement(force_n, thickness_mm, pair_count)
    # 整体输出位移，采用参考文献式（4）。
    x_total = 2 * (x_ab + x_ob)

    # AB 段名义最大弯曲应力，单位 MPa。
    bending_stress = 3 * force_n * CONNECTING_ROD_LENGTH_MM / (
        pair_count * MECHANISM_WIDTH_MM * thickness_mm**2
    )
    safety_factor = YIELD_STRENGTH_MPA / bending_stress if bending_stress > 0 else np.inf

    return {
        "AB段理论位移_mm": x_ab,
        "OB段理论位移_mm": x_ob,
        "整体理论位移_mm": x_total,
        "AB段名义弯曲应力_MPa": bending_stress,
        "材料屈服强度_MPa": YIELD_STRENGTH_MPA,
        "理论安全系数": safety_factor,
    }


def set_plot_font() -> None:
    """尽量选择可显示中文的字体。"""
    candidates = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Source Han Sans CN", "Arial Unicode MS"]
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in installed:
            plt.rcParams["font.sans-serif"] = [name]
            break
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 300


def calculate_sweeps() -> tuple[pd.DataFrame, pd.DataFrame]:
    """生成固定载荷的厚度扫描表和固定厚度的载荷扫描表。"""
    thickness_rows = []
    for thickness in THICKNESS_VALUES_MM:
        thickness_rows.append({
            "载荷_N": BASE_FORCE_N,
            "最小厚度_mm": float(thickness),
            "铰链对数": HINGE_PAIR_COUNT,
            **calculate_theory(BASE_FORCE_N, float(thickness)),
        })

    force_rows = []
    for force in FORCE_VALUES_N:
        force_rows.append({
            "载荷_N": float(force),
            "最小厚度_mm": BASE_THICKNESS_MM,
            "铰链对数": HINGE_PAIR_COUNT,
            **calculate_theory(float(force), BASE_THICKNESS_MM),
        })
    return pd.DataFrame(thickness_rows), pd.DataFrame(force_rows)


def make_plots(thickness_df: pd.DataFrame, force_df: pd.DataFrame) -> None:
    """绘制厚度、载荷对位移、应力和安全系数的影响。"""
    set_plot_font()

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    axes[0].plot(thickness_df["最小厚度_mm"], thickness_df["整体理论位移_mm"], "o-", linewidth=2)
    axes[0].set(title=f"{BASE_FORCE_N:g} N 下厚度对理论位移的影响", xlabel="最小厚度 (mm)", ylabel="整体理论位移 (mm)")
    axes[1].plot(thickness_df["最小厚度_mm"], thickness_df["AB段名义弯曲应力_MPa"], "s-", color="#b4473d", linewidth=2)
    axes[1].set(title=f"{BASE_FORCE_N:g} N 下厚度对应力的影响", xlabel="最小厚度 (mm)", ylabel="AB 段名义弯曲应力 (MPa)")
    for ax in axes:
        ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "厚度对理论位移和应力的影响.png", bbox_inches="tight")
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(12, 5))
    axes[0].plot(force_df["载荷_N"], force_df["整体理论位移_mm"], "o-", linewidth=2)
    axes[0].set(title=f"{BASE_THICKNESS_MM:g} mm 下载荷对理论位移的影响", xlabel="驱动力 (N)", ylabel="整体理论位移 (mm)")
    axes[1].plot(force_df["载荷_N"], force_df["AB段名义弯曲应力_MPa"], "s-", color="#b4473d", linewidth=2)
    axes[1].set(title=f"{BASE_THICKNESS_MM:g} mm 下载荷对应力的影响", xlabel="驱动力 (N)", ylabel="AB 段名义弯曲应力 (MPa)")
    for ax in axes:
        ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "载荷对理论位移和应力的影响.png", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(thickness_df["最小厚度_mm"], thickness_df["理论安全系数"], "o-", color="#34845a", linewidth=2)
    ax.set(title=f"{BASE_FORCE_N:g} N 下厚度对理论安全系数的影响", xlabel="最小厚度 (mm)", ylabel="理论安全系数")
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "厚度对理论安全系数的影响.png", bbox_inches="tight")
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(7, 5))
    ax.plot(force_df["载荷_N"], force_df["理论安全系数"], "o-", color="#34845a", linewidth=2)
    ax.set(title=f"{BASE_THICKNESS_MM:g} mm 下驱动力对理论安全系数的影响", xlabel="驱动力 (N)", ylabel="理论安全系数")
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "载荷对理论安全系数的影响.png", bbox_inches="tight")
    plt.close(fig)


def main() -> None:
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    baseline = calculate_theory(BASE_FORCE_N, BASE_THICKNESS_MM)
    thickness_df, force_df = calculate_sweeps()

    baseline_df = pd.DataFrame([{
        "驱动力_N": BASE_FORCE_N,
        "最小厚度_mm": BASE_THICKNESS_MM,
        "铰链对数": HINGE_PAIR_COUNT,
        "弹性模量_MPa": ELASTIC_MODULUS_MPA,
        "切割半径_mm": HINGE_RADIUS_MM,
        "连杆长度_mm": CONNECTING_ROD_LENGTH_MM,
        "机构整体厚度_mm": MECHANISM_WIDTH_MM,
        **baseline,
    }])
    baseline_df.to_csv(OUTPUT_DIR / "基准工况理论计算.csv", index=False, encoding="utf-8-sig")
    thickness_df.to_csv(OUTPUT_DIR / "不同厚度影响.csv", index=False, encoding="utf-8-sig")
    force_df.to_csv(OUTPUT_DIR / "不同载荷影响.csv", index=False, encoding="utf-8-sig")
    make_plots(thickness_df, force_df)

    print("理论分析完成。输出目录：", OUTPUT_DIR)
    print("\n基准工况：")
    for key, value in baseline.items():
        print(f"{key}: {value:.6f}")
    print("\n输出文件：基准工况理论计算.csv、不同厚度影响.csv、不同载荷影响.csv，以及 4 张 PNG 曲线图。")


if __name__ == "__main__":
    main()

