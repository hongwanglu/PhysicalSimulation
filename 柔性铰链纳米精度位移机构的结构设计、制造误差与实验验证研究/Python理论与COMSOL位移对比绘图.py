# -*- coding: utf-8 -*-
"""将 Python 理论位移与 COMSOL 仿真位移绘制在同一张图中。

图中包含两个面板：
  (a) 载荷 3 N 下，不同厚度的理论/COMSOL 位移；
  (b) 厚度 0.15 mm 下，不同载荷的理论/COMSOL 位移。

输入：桌面/计算物理/comsol仿真 下的 5 份 COMSOL Excel 工作簿。
输出：与本脚本同目录的“理论_COMSOL位移对比结果”文件夹，包括一张汇总图
和一份逐工况对比 CSV。程序仅展示位移对照，不将不同定义的应力混合比较。

依赖：numpy、pandas、matplotlib、openpyxl
运行：python Python理论与COMSOL位移对比绘图.py
"""

from pathlib import Path

import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager


# ------------------------- 理论模型参数 -------------------------
ELASTIC_MODULUS_MPA = 203400.0
HINGE_RADIUS_MM = 1.62
CONNECTING_ROD_LENGTH_MM = 6.33
MECHANISM_WIDTH_MM = 1.52
HINGE_PAIR_COUNT = 4

COMSOL_ROOT = Path.home() / "Desktop" / "计算物理" / "comsol仿真"
OUTPUT_DIR = Path(__file__).resolve().parent / "理论_COMSOL位移对比结果"


def theory_displacement(force_n: float, thickness_mm: float) -> float:
    """按 AB 梁段 + OB 圆弧铰链模型计算整体理论位移，单位 mm。"""
    if thickness_mm <= 0:
        raise ValueError("厚度必须大于 0。")

    n = HINGE_PAIR_COUNT
    # AB 段等效悬臂梁位移。
    x_ab = force_n * CONNECTING_ROD_LENGTH_MM**3 / (
        2 * n * ELASTIC_MODULUS_MPA * MECHANISM_WIDTH_MM * thickness_mm**3
    )

    # OB 段位移，按参考文献式（2）。
    s = HINGE_RADIUS_MM / thickness_mm
    force_per_pair = force_n / n
    term_1 = (
        s * (24*s**4 + 24*s**3 + 22*s**2 + 8*s + 1)
        / (2 * (2*s + 1) * (4*s + 1)**2)
    )
    term_2_coefficient = (
        (2*s + 1) * (24*s**4 + 8*s**3 - 14*s**2 - 8*s - 1)
        / (2 * (4*s + 1)**2.5)
    )
    bracket = term_1 + term_2_coefficient * np.arctan(np.sqrt(4*s + 1)) + np.pi/8
    x_ob = 12 * force_per_pair / (ELASTIC_MODULUS_MPA * MECHANISM_WIDTH_MM) * bracket

    return float(2 * (x_ab + x_ob))


def find_excel(folder: Path, exact_name: str | None = None, pattern: str | None = None) -> Path:
    if exact_name:
        path = folder / exact_name
        if path.is_file():
            return path
    if pattern:
        matches = sorted(p for p in folder.glob(pattern) if p.is_file() and p.suffix.lower() == ".xlsx")
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise RuntimeError(f"{folder} 下匹配到多个 Excel 文件：{matches}")
    raise FileNotFoundError(f"找不到 COMSOL 工作簿：{folder}，候选名={exact_name or pattern}")


def read_comsol_displacement(path: Path) -> float:
    """读取 COMSOL 导出工作簿第一张表 A2 的位移，单位 mm。"""
    sheet = pd.read_excel(path, sheet_name=0, header=None, engine="openpyxl")
    if sheet.shape[0] < 2 or sheet.shape[1] < 1:
        raise ValueError(f"工作簿缺少 A2 位移值：{path}")
    value = pd.to_numeric(sheet.iat[1, 0], errors="coerce")
    if pd.isna(value):
        raise ValueError(f"无法读取 A2 位移值：{path}")
    return float(value)


def load_data() -> tuple[pd.DataFrame, pd.DataFrame]:
    """读取两组 COMSOL 位移，并配对计算理论位移。"""
    thickness_specs = [
        (0.10, COMSOL_ROOT / "0.1mm", "数据3N*.xlsx"),
        (0.15, COMSOL_ROOT / "0.15mm", "数据3N*.xlsx"),
        (0.20, COMSOL_ROOT / "0.2mm", "数据3N*.xlsx"),
    ]
    thickness_rows = []
    for thickness, folder, pattern in thickness_specs:
        source = find_excel(folder, pattern=pattern)
        force = 3.0
        theory = theory_displacement(force, thickness)
        comsol = read_comsol_displacement(source)
        thickness_rows.append({
            "对比组": "厚度扫描", "载荷_N": force, "厚度_mm": thickness,
            "Python理论位移_mm": theory, "COMSOL仿真位移_mm": comsol,
            "COMSOL相对理论差异_pct": (comsol/theory - 1)*100,
            "COMSOL数据文件": source.name,
        })

    force_specs = [
        (1.0, COMSOL_ROOT / "0.15mm - 不同F" / "0.15mm-1N", "数据0.15mm-1N.xlsx"),
        (2.0, COMSOL_ROOT / "0.15mm - 不同F" / "0.15mm-2N", "数据0.15mm-2N.xlsx"),
        # 3 N 工作簿取自 0.15 mm 基准目录。
        (3.0, COMSOL_ROOT / "0.15mm", "数据3N-0.15mm.xlsx"),
    ]
    force_rows = []
    for force, folder, filename in force_specs:
        source = find_excel(folder, exact_name=filename)
        thickness = 0.15
        theory = theory_displacement(force, thickness)
        comsol = read_comsol_displacement(source)
        force_rows.append({
            "对比组": "载荷扫描", "载荷_N": force, "厚度_mm": thickness,
            "Python理论位移_mm": theory, "COMSOL仿真位移_mm": comsol,
            "COMSOL相对理论差异_pct": (comsol/theory - 1)*100,
            "COMSOL数据文件": source.name,
        })
    return pd.DataFrame(thickness_rows), pd.DataFrame(force_rows)


def configure_chinese_font() -> None:
    candidates = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Source Han Sans CN"]
    installed = {font.name for font in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in installed:
            plt.rcParams["font.sans-serif"] = [name]
            break
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 300


def plot_panel(ax, x, theory, comsol, xlabel: str, title: str, xticks) -> None:
    ax.plot(x, theory, marker="o", linewidth=2.2, markersize=7,
            color="#1769aa", label="Python 理论")
    ax.plot(x, comsol, marker="s", linestyle="--", linewidth=2.2, markersize=7,
            color="#d3652f", label="COMSOL 仿真")
    for xv, yv in zip(x, theory):
        ax.annotate(f"{yv:.4f}", (xv, yv), xytext=(0, 8), textcoords="offset points",
                    ha="center", fontsize=8, color="#1769aa")
    for xv, yv in zip(x, comsol):
        ax.annotate(f"{yv:.4f}", (xv, yv), xytext=(0, -14), textcoords="offset points",
                    ha="center", fontsize=8, color="#b34e21")
    ax.set_title(title)
    ax.set_xlabel(xlabel)
    ax.set_ylabel("输出位移 (mm)")
    ax.set_xticks(xticks)
    ax.grid(True, linestyle="--", alpha=0.35)
    ax.legend()


def main() -> None:
    configure_chinese_font()
    thickness_df, force_df = load_data()
    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)

    comparison = pd.concat([thickness_df, force_df], ignore_index=True)
    comparison.to_csv(OUTPUT_DIR / "Python理论与COMSOL位移对照.csv", index=False, encoding="utf-8-sig")

    fig, axes = plt.subplots(1, 2, figsize=(13, 5.8))
    plot_panel(
        axes[0], thickness_df["厚度_mm"], thickness_df["Python理论位移_mm"],
        thickness_df["COMSOL仿真位移_mm"], "最小厚度 t (mm)",
        "(a) 载荷 3 N：不同厚度", [0.10, 0.15, 0.20],
    )
    plot_panel(
        axes[1], force_df["载荷_N"], force_df["Python理论位移_mm"],
        force_df["COMSOL仿真位移_mm"], "驱动力 F (N)",
        "(b) 厚度 0.15 mm：不同载荷", [1, 2, 3],
    )
    fig.suptitle("Python 理论与 COMSOL 仿真位移对比", fontsize=15)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(OUTPUT_DIR / "Python理论与COMSOL位移对比.png", bbox_inches="tight")
    plt.close(fig)

    print("位移对比图和数据表已生成：", OUTPUT_DIR)
    print(comparison[["对比组", "载荷_N", "厚度_mm", "Python理论位移_mm", "COMSOL仿真位移_mm", "COMSOL相对理论差异_pct"]].to_string(index=False))


if __name__ == "__main__":
    main()
