# -*- coding: utf-8 -*-
"""读取 COMSOL 导出的 Excel 数据，绘制厚度/载荷与位移关系图。

输入工况：
  - 厚度扫描：3 N，t = 0.1、0.15、0.2 mm
  - 载荷扫描：t = 0.15 mm，F = 1、2、3 N

程序会在 COMSOL 仿真目录下创建“位移绘图结果”文件夹，输出两张单独图、
一张双面板汇总图，以及两份对应的 CSV 数据表。

依赖：pandas、matplotlib、openpyxl
运行：python COMSOL位移结果绘图.py
"""

from pathlib import Path

import pandas as pd
import matplotlib.pyplot as plt
from matplotlib import font_manager


# 默认 COMSOL 数据目录：桌面/计算物理/comsol仿真
COMSOL_ROOT = Path.home() / "Desktop" / "计算物理" / "comsol仿真"
OUTPUT_DIR = COMSOL_ROOT / "位移绘图结果"


def find_excel(folder: Path, exact_name: str | None = None, pattern: str | None = None) -> Path:
    """按明确文件名或通配符查找 Excel 文件。"""
    if exact_name:
        path = folder / exact_name
        if path.is_file():
            return path
    if pattern:
        matches = sorted(folder.glob(pattern))
        matches = [p for p in matches if p.is_file() and p.suffix.lower() == ".xlsx"]
        if len(matches) == 1:
            return matches[0]
        if len(matches) > 1:
            raise RuntimeError(f"{folder} 下匹配到多个文件，请确认数据文件：{matches}")
    raise FileNotFoundError(f"找不到 Excel 数据：目录={folder}, 文件名={exact_name}, 匹配式={pattern}")


def read_displacement(path: Path) -> float:
    """读取 COMSOL 工作簿第一张表的 A2 单元格，单位 mm。"""
    sheet = pd.read_excel(path, sheet_name=0, header=None, engine="openpyxl")
    if sheet.shape[0] < 2 or sheet.shape[1] < 1:
        raise ValueError(f"工作簿没有位移数据单元格 A2：{path}")
    value = pd.to_numeric(sheet.iat[1, 0], errors="coerce")
    if pd.isna(value):
        raise ValueError(f"无法从 A2 读取位移数值：{path}")
    return float(value)


def configure_chinese_font() -> None:
    """选择系统中可用的中文字体。"""
    candidates = ["Microsoft YaHei", "SimHei", "Noto Sans CJK SC", "Source Han Sans CN"]
    available = {font.name for font in font_manager.fontManager.ttflist}
    for name in candidates:
        if name in available:
            plt.rcParams["font.sans-serif"] = [name]
            break
    plt.rcParams["axes.unicode_minus"] = False
    plt.rcParams["figure.dpi"] = 120
    plt.rcParams["savefig.dpi"] = 300


def add_point_labels(ax, xs, ys, fmt: str = "{:.5f}") -> None:
    """在每个数据点旁标注位移数值。"""
    for x, y in zip(xs, ys):
        ax.annotate(fmt.format(y), (x, y), textcoords="offset points", xytext=(0, 8),
                    ha="center", fontsize=9)


def main() -> None:
    configure_chinese_font()

    # 3 N 下厚度扫描。0.1 mm 文件名含有特殊间隔符，使用目录内唯一匹配。
    thickness_cases = [
        (0.10, COMSOL_ROOT / "0.1mm", "数据3N*.xlsx"),
        (0.15, COMSOL_ROOT / "0.15mm", "数据3N*.xlsx"),
        (0.20, COMSOL_ROOT / "0.2mm", "数据3N*.xlsx"),
    ]
    thickness_rows = []
    for thickness, folder, pattern in thickness_cases:
        workbook = find_excel(folder, pattern=pattern)
        thickness_rows.append({
            "载荷_N": 3.0,
            "厚度_mm": thickness,
            "COMSOL位移_mm": read_displacement(workbook),
            "数据文件": workbook.name,
        })
    thickness_df = pd.DataFrame(thickness_rows).sort_values("厚度_mm")

    # 0.15 mm 下载荷扫描。3 N 工况使用 0.15mm 基准工作簿。
    force_cases = [
        (1.0, COMSOL_ROOT / "0.15mm - 不同F" / "0.15mm-1N", "数据0.15mm-1N.xlsx"),
        (2.0, COMSOL_ROOT / "0.15mm - 不同F" / "0.15mm-2N", "数据0.15mm-2N.xlsx"),
        (3.0, COMSOL_ROOT / "0.15mm", "数据3N-0.15mm.xlsx"),
    ]
    force_rows = []
    for force, folder, filename in force_cases:
        workbook = find_excel(folder, exact_name=filename)
        force_rows.append({
            "厚度_mm": 0.15,
            "载荷_N": force,
            "COMSOL位移_mm": read_displacement(workbook),
            "数据文件": workbook.name,
        })
    force_df = pd.DataFrame(force_rows).sort_values("载荷_N")

    OUTPUT_DIR.mkdir(parents=True, exist_ok=True)
    thickness_df.to_csv(OUTPUT_DIR / "COMSOL_不同厚度位移数据.csv", index=False, encoding="utf-8-sig")
    force_df.to_csv(OUTPUT_DIR / "COMSOL_不同载荷位移数据.csv", index=False, encoding="utf-8-sig")

    # 图 1：不同厚度下的 COMSOL 位移。
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    xs, ys = thickness_df["厚度_mm"], thickness_df["COMSOL位移_mm"]
    ax.plot(xs, ys, marker="o", markersize=7, linewidth=2.2, color="#1769aa")
    add_point_labels(ax, xs, ys)
    ax.set_title("COMSOL 仿真：3 N 下厚度对位移的影响")
    ax.set_xlabel("最小厚度 t (mm)")
    ax.set_ylabel("最大位移 (mm)")
    ax.set_xticks(xs)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "COMSOL_厚度与位移.png", bbox_inches="tight")
    plt.close(fig)

    # 图 2：不同载荷下的 COMSOL 位移。
    fig, ax = plt.subplots(figsize=(7.5, 5.2))
    xs, ys = force_df["载荷_N"], force_df["COMSOL位移_mm"]
    ax.plot(xs, ys, marker="s", markersize=7, linewidth=2.2, color="#d3652f")
    add_point_labels(ax, xs, ys)
    ax.set_title("COMSOL 仿真：0.15 mm 下载荷对位移的影响")
    ax.set_xlabel("驱动力 F (N)")
    ax.set_ylabel("最大位移 (mm)")
    ax.set_xticks(xs)
    ax.grid(True, linestyle="--", alpha=0.4)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "COMSOL_载荷与位移.png", bbox_inches="tight")
    plt.close(fig)

    # 图 3：两种参数扫描汇总在同一张图中。
    fig, axes = plt.subplots(1, 2, figsize=(12, 5.2))
    axes[0].plot(thickness_df["厚度_mm"], thickness_df["COMSOL位移_mm"],
                 marker="o", markersize=7, linewidth=2.2, color="#1769aa")
    add_point_labels(axes[0], thickness_df["厚度_mm"], thickness_df["COMSOL位移_mm"])
    axes[0].set_title("3 N：厚度扫描")
    axes[0].set_xlabel("最小厚度 t (mm)")
    axes[0].set_ylabel("最大位移 (mm)")
    axes[0].set_xticks(thickness_df["厚度_mm"])
    axes[1].plot(force_df["载荷_N"], force_df["COMSOL位移_mm"],
                 marker="s", markersize=7, linewidth=2.2, color="#d3652f")
    add_point_labels(axes[1], force_df["载荷_N"], force_df["COMSOL位移_mm"])
    axes[1].set_title("0.15 mm：载荷扫描")
    axes[1].set_xlabel("驱动力 F (N)")
    axes[1].set_ylabel("最大位移 (mm)")
    axes[1].set_xticks(force_df["载荷_N"])
    for ax in axes:
        ax.grid(True, linestyle="--", alpha=0.4)
    fig.suptitle("COMSOL 位移结果", fontsize=15)
    fig.tight_layout()
    fig.savefig(OUTPUT_DIR / "COMSOL_厚度与载荷位移汇总.png", bbox_inches="tight")
    plt.close(fig)

    print("绘图完成，结果保存至：", OUTPUT_DIR)
    print("输出：两张单独位移图、一张双面板汇总图，以及两份 CSV 数据表。")


if __name__ == "__main__":
    main()
