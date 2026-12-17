"""Publication-quality figures for the BEMT hover-performance study."""

from __future__ import annotations

import csv
import json
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import LogLocator, NullFormatter

# ---------------------------------------------------------------------------
# Global style
# ---------------------------------------------------------------------------

BLUE = "#2E5A88"
RED = "#C0392B"
ORANGE = "#D9822B"
GREEN = "#2E8B57"
GRAY = "#6B7280"
LIGHT_BLUE = "#7FA6C9"
PURPLE = "#6A4C93"

plt.rcParams.update(
    {
        "font.family": "sans-serif",
        "font.sans-serif": ["Microsoft YaHei", "SimHei", "DejaVu Sans"],
        "axes.unicode_minus": False,
        "font.size": 9.5,
        "axes.labelsize": 10.5,
        "axes.titlesize": 11,
        "legend.fontsize": 8.5,
        "xtick.labelsize": 9,
        "ytick.labelsize": 9,
        "axes.linewidth": 0.8,
        "figure.dpi": 120,
        "savefig.dpi": 220,
        "savefig.bbox": "tight",
        "savefig.facecolor": "white",
        "axes.grid": True,
        "grid.alpha": 0.25,
        "grid.linewidth": 0.6,
        "legend.frameon": False,
        "mathtext.fontset": "dejavusans",
    }
)


def _read_csv(path: Path) -> list[dict[str, float]]:
    rows: list[dict[str, float]] = []
    with open(path, newline="", encoding="utf-8-sig") as fh:
        for raw in csv.DictReader(fh):
            row: dict[str, float] = {}
            for key, value in raw.items():
                try:
                    row[key] = float(value)
                except (TypeError, ValueError):
                    row[key] = value  # type: ignore[assignment]
            rows.append(row)
    return rows


def _panel_label(ax, text: str) -> None:
    ax.set_title(text, loc="left", fontsize=10.5, fontweight="bold", pad=6)


def _save(fig, path: Path) -> None:
    """Save the current figure without closing it, so plt.show() can display it."""
    path.parent.mkdir(parents=True, exist_ok=True)
    fig.savefig(path)


# ---------------------------------------------------------------------------
# Individual figures
# ---------------------------------------------------------------------------


def plot_thrust_vs_rpm(results: Path, figures: Path) -> Path:
    sweep = _read_csv(results / "rpm_sweep.csv")
    validation = _read_csv(results / "uiuc_validation.csv")

    rpm = np.array([r["rpm"] for r in sweep])
    thrust = np.array([r["T_N"] for r in sweep])
    rpm_m = np.array([r["rpm"] for r in validation])
    thrust_m = np.array([r["T_measured_N"] for r in validation])
    cal = next(r for r in validation if abs(r["rpm"] - 5011.0) < 1e-9)

    fig = plt.figure(figsize=(6.4, 3.7))
    ax = fig.add_subplot(111)
    ax.plot(rpm, thrust, color=BLUE, lw=2.0, label="BEMT 计算")
    ax.scatter(
        rpm_m,
        thrust_m,
        s=34,
        facecolor="white",
        edgecolor=RED,
        linewidth=1.1,
        zorder=4,
        label="UIUC 实测（静态）",
    )
    ax.scatter(
        [cal["rpm"]],
        [cal["T_measured_N"]],
        marker="*",
        s=150,
        color=ORANGE,
        edgecolor="black",
        linewidth=0.4,
        zorder=5,
        label="标定点 (5011 rpm)",
    )
    ax.set_xlabel("转速 $n$ / rpm")
    ax.set_ylabel("推力 $T$ / N")
    ax.set_xlim(1500, 6600)
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper left")
    ax.text(
        0.97,
        0.06,
        r"$C_T=0.1071$（计算值，随转速近似不变）",
        transform=ax.transAxes,
        ha="right",
        va="bottom",
        fontsize=8.5,
        color=GRAY,
    )
    path = figures / "fig02_thrust_vs_rpm.png"
    _save(fig, path)
    return path


def plot_power_vs_thrust(results: Path, figures: Path) -> Path:
    sweep = _read_csv(results / "rpm_sweep.csv")
    validation = _read_csv(results / "uiuc_validation.csv")

    thrust = np.array([r["T_N"] for r in sweep])
    power = np.array([r["P_W"] for r in sweep])
    thrust_m = np.array([r["T_measured_N"] for r in validation])
    power_m = np.array([r["P_measured_W"] for r in validation])
    cal = next(r for r in validation if abs(r["rpm"] - 5011.0) < 1e-9)

    fig = plt.figure(figsize=(6.4, 3.7))
    ax = fig.add_subplot(111)
    ax.plot(thrust, power, color=BLUE, lw=2.0, label="BEMT 计算")
    ax.scatter(
        thrust_m,
        power_m,
        s=34,
        facecolor="white",
        edgecolor=RED,
        linewidth=1.1,
        zorder=4,
        label="UIUC 实测（静态）",
    )
    ax.scatter(
        [cal["T_measured_N"]],
        [cal["P_measured_W"]],
        marker="*",
        s=150,
        color=ORANGE,
        edgecolor="black",
        linewidth=0.4,
        zorder=5,
        label="标定点",
    )
    ax.set_xlabel("推力 $T$ / N")
    ax.set_ylabel("轴功率 $P$ / W")
    ax.set_xlim(left=0)
    ax.set_ylim(bottom=0)
    ax.legend(loc="upper left")
    path = figures / "fig03_power_vs_thrust.png"
    _save(fig, path)
    return path


def plot_fm_vs_pitch(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "pitch_sweep.csv")
    fixed_t = [r for r in rows if r["case"] == "fixed_thrust"]
    fixed_n = [r for r in rows if r["case"] == "fixed_rpm"]

    theta_t = np.array([r["theta_75_deg"] for r in fixed_t])
    fm_t = np.array([r["FM"] for r in fixed_t])
    theta_n = np.array([r["theta_75_deg"] for r in fixed_n])
    fm_n = np.array([r["FM"] for r in fixed_n])
    i_peak = int(np.argmax(fm_t))
    peak = fixed_t[i_peak]

    fig = plt.figure(figsize=(6.4, 3.8))
    ax = fig.add_subplot(111)
    ax.plot(
        theta_t,
        fm_t,
        color=BLUE,
        lw=2.0,
        marker="o",
        ms=2.8,
        markevery=2,
        label=r"定推力 $T=4$ N（调节转速）",
    )
    ax.plot(
        theta_n,
        fm_n,
        color=GREEN,
        lw=1.7,
        ls="--",
        label=r"定转速 $n=5011$ rpm",
    )
    ax.scatter(
        [peak["theta_75_deg"]],
        [peak["FM"]],
        marker="D",
        s=55,
        color=ORANGE,
        edgecolor="black",
        linewidth=0.5,
        zorder=5,
    )
    ax.axvline(16.74, color=GRAY, lw=0.9, ls=":", alpha=0.8)
    ax.text(16.9, ax.get_ylim()[0] + 0.006, "原始几何\n(75% 站位)", fontsize=8, color=GRAY)
    ax.annotate(
        f"峰值 $FM$={peak['FM']:.3f}\n$\\theta_{{75}}$={peak['theta_75_deg']:.1f}°, "
        f"$n$={peak['rpm']:.0f} rpm",
        xy=(peak["theta_75_deg"], peak["FM"]),
        xytext=(peak["theta_75_deg"] + 2.6, peak["FM"] + 0.008),
        fontsize=8.5,
        arrowprops=dict(arrowstyle="->", color=ORANGE, lw=1.0),
        color=ORANGE,
    )
    ax.set_xlabel(r"总距（75% 半径处几何桨距角）$\theta_{75}$ / (°)")
    ax.set_ylabel("悬停效率（品质因数）$FM$")
    ax.legend(loc="upper right")
    path = figures / "fig04_fm_vs_pitch.png"
    _save(fig, path)
    return path


def plot_grid_convergence(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "grid_convergence.csv")
    orders = json.loads((results / "summary.json").read_text(encoding="utf-8"))[
        "grid_orders"
    ]

    fig = plt.figure(figsize=(7.4, 3.5))
    axes = [fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)]
    ax = axes[0]
    tip_rows = [r for r in rows if r["grid"] == "tip"]
    n = np.array([r["n_elements"] for r in tip_rows])
    T = np.array([r["T_N"] for r in tip_rows])
    P = np.array([r["P_W"] for r in tip_rows])
    T_ref = T[-1]
    P_ref = P[-1]
    ax.plot(n, T, "o-", color=BLUE, lw=1.8, ms=4, label="推力 $T$")
    ax.axhline(T_ref, color=BLUE, lw=0.9, ls=":", alpha=0.8)
    ax.set_xscale("log")
    ax.set_xlabel("叶素数 $N$")
    ax.set_ylabel("推力 $T$ / N", color=BLUE)
    ax.tick_params(axis="y", labelcolor=BLUE)
    ax2 = ax.twinx()
    ax2.plot(n, P, "s--", color=RED, lw=1.6, ms=4, label="功率 $P$")
    ax2.axhline(P_ref, color=RED, lw=0.9, ls=":", alpha=0.8)
    ax2.set_ylabel("轴功率 $P$ / W", color=RED)
    ax2.tick_params(axis="y", labelcolor=RED)
    ax2.grid(False)
    for x in (5, 10, 20, 40):
        ax.axvline(x, color=GRAY, lw=0.6, ls=":", alpha=0.55)
    _panel_label(ax, "(a) 积分量随叶素数变化")
    ax.text(0.04, 0.06, "叶尖加密网格", transform=ax.transAxes, fontsize=8, color=GRAY)

    ax = axes[1]
    styles = {
        "uniform": dict(color=GRAY, ls="--", marker="s", label_prefix="均匀"),
        "tip": dict(color=BLUE, ls="-", marker="o", label_prefix="叶尖加密"),
    }
    for distribution, style in styles.items():
        subset = [r for r in rows if r["grid"] == distribution]
        nn = np.array([r["n_elements"] for r in subset], dtype=float)
        eT = np.maximum(np.array([r["T_rel_error"] for r in subset]), 1e-7)
        eP = np.maximum(np.array([r["P_rel_error"] for r in subset]), 1e-7)
        ax.loglog(
            nn,
            eT,
            color=style["color"],
            ls=style["ls"],
            marker=style["marker"],
            ms=4,
            lw=1.5,
            label=f"{style['label_prefix']}—$T$",
        )
        ax.loglog(
            nn,
            eP,
            color=style["color"],
            ls=style["ls"],
            marker=style["marker"],
            ms=4,
            mfc="white",
            lw=1.2,
            alpha=0.85,
            label=f"{style['label_prefix']}—$P$",
        )
    n_guide = np.array([5.0, 640.0])
    ax.loglog(n_guide, 0.03 * (n_guide / 5.0) ** -1.0, color="black", lw=0.8, ls=":")
    ax.text(90, 0.0045, r"$\propto N^{-1}$", fontsize=8, color=GRAY)
    ax.loglog(n_guide, 0.002 * (n_guide / 5.0) ** -2.0, color="black", lw=0.8, ls="-.")
    ax.text(90, 0.00035, r"$\propto N^{-2}$", fontsize=8, color=GRAY)
    for x in (5, 10, 20, 40):
        ax.axvline(x, color=GRAY, lw=0.6, ls=":", alpha=0.55)
    ax.set_xlabel("叶素数 $N$")
    ax.set_ylabel("相对误差（以 $N=1280$ 为参考）")
    ax.set_xlim(4, 800)
    ax.set_ylim(2e-7, 5e-2)
    ax.yaxis.set_major_locator(LogLocator(base=10, numticks=6))
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.legend(loc="lower left", ncol=2, fontsize=7.5)
    ax.text(
        0.97,
        0.95,
        f"tip: $p_T$={orders['tip']['T_order']:.2f}, $p_P$={orders['tip']['P_order']:.2f}\n"
        f"uniform: $p_T$={orders['uniform']['T_order']:.2f}, "
        f"$p_P$={orders['uniform']['P_order']:.2f}",
        transform=ax.transAxes,
        ha="right",
        va="top",
        fontsize=7.5,
        color=GRAY,
    )
    _panel_label(ax, "(b) 收敛阶")
    fig.tight_layout()
    path = figures / "fig05_grid_convergence.png"
    _save(fig, path)
    return path


def plot_iteration_convergence(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "iteration_history.csv")
    summary = _read_csv(results / "iteration_summary.csv")
    main_summary = [r for r in summary if abs(r["n_elements"] - 24.0) < 1e-9]

    fig = plt.figure(figsize=(7.4, 3.4))
    axes = [fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)]
    ax = axes[0]
    for method, color, marker, label in [
        ("fixed", ORANGE, "o", "不动点迭代（ω=0.5）"),
        ("newton", BLUE, "s", "牛顿法"),
    ]:
        subset = [r for r in rows if r["method"] == method]
        it = np.array([r["iteration"] for r in subset])
        res = np.maximum(np.array([r["residual_norm"] for r in subset]), 1e-15)
        ax.semilogy(it, res, color=color, marker=marker, ms=3.8, lw=1.6, label=label)
    ax.set_xlabel("迭代步数")
    ax.set_ylabel(r"最大无量纲残差 $\|f\|_\infty$")
    ax.set_xlim(0, 33)
    ax.set_ylim(1e-15, 1e-1)
    ax.legend(loc="upper right")
    _panel_label(ax, "(a) 残差历史")

    ax = axes[1]
    methods = [r["method"] for r in main_summary]
    iters = [r["iterations"] for r in main_summary]
    evals = [r["function_evaluations"] for r in main_summary]
    x = np.arange(len(methods))
    width = 0.34
    bars1 = ax.bar(x - width / 2, iters, width, color=BLUE, label="迭代步数")
    bars2 = ax.bar(x + width / 2, evals, width, color=LIGHT_BLUE, label="残差评估次数")
    ax.set_xticks(x, ["不动点", "牛顿法"])
    ax.set_ylabel("次数")
    ax.set_ylim(0, max(max(iters), max(evals)) * 1.28)
    for bars in (bars1, bars2):
        for bar in bars:
            height = bar.get_height()
            ax.annotate(
                f"{int(height)}",
                xy=(bar.get_x() + bar.get_width() / 2, height),
                xytext=(0, 3),
                textcoords="offset points",
                ha="center",
                va="bottom",
                fontsize=8.5,
            )
    ax.legend(loc="upper right")
    _panel_label(ax, "(b) $N=24$ 时的收敛步数")

    fig.tight_layout()
    path = figures / "fig06_iteration_convergence.png"
    _save(fig, path)
    return path


def plot_uiuc_ct_cp(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "uiuc_validation.csv")
    rpm = np.array([r["rpm"] for r in rows])
    ct_m = np.array([r["CT_measured"] for r in rows])
    ct_p = np.array([r["CT_predicted"] for r in rows])
    cp_m = np.array([r["CP_measured"] for r in rows])
    cp_p = np.array([r["CP_predicted"] for r in rows])
    cal = next(r for r in rows if abs(r["rpm"] - 5011.0) < 1e-9)

    fig = plt.figure(figsize=(7.4, 3.4))
    axes = [fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)]
    for ax, y_m, y_p, ylabel, letter in [
        (axes[0], ct_m, ct_p, r"推力系数 $C_T$", "(a)"),
        (axes[1], cp_m, cp_p, r"功率系数 $C_P$", "(b)"),
    ]:
        ax.plot(rpm, y_p, color=BLUE, lw=1.9, label="BEMT")
        ax.scatter(
            rpm,
            y_m,
            s=30,
            facecolor="white",
            edgecolor=RED,
            linewidth=1.0,
            zorder=4,
            label="UIUC 实测",
        )
        ax.scatter(
            [cal["rpm"]],
            [cal["CT_measured"] if letter == "(a)" else cal["CP_measured"]],
            marker="*",
            s=150,
            color=ORANGE,
            edgecolor="black",
            linewidth=0.4,
            zorder=5,
            label="标定点",
        )
        ax.set_xlabel("转速 $n$ / rpm")
        ax.set_ylabel(ylabel)
        ax.set_xlim(1700, 6800)
        _panel_label(ax, letter)
    axes[0].legend(loc="lower right")
    fig.tight_layout()
    path = figures / "fig07_uiuc_ct_cp.png"
    _save(fig, path)
    return path


def plot_error_analysis(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "uiuc_validation.csv")
    rpm = np.array([r["rpm"] for r in rows])
    err_ct = np.array([r["CT_error_percent"] for r in rows])
    err_cp = np.array([r["CP_error_percent"] for r in rows])
    err_fm = np.array([r["FM_error_percent"] for r in rows])
    fm_m = np.array([r["FM_measured"] for r in rows])
    fm_p = np.array([r["FM_predicted"] for r in rows])

    fig = plt.figure(figsize=(7.4, 3.5))
    axes = [fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)]
    ax = axes[0]
    ax.axhline(0, color="black", lw=0.8)
    ax.plot(rpm, err_ct, "o-", color=BLUE, ms=3.5, lw=1.3, label=r"$C_T$")
    ax.plot(rpm, err_cp, "s--", color=GREEN, ms=3.5, lw=1.3, label=r"$C_P$")
    ax.plot(rpm, err_fm, "^-.", color=RED, ms=3.5, lw=1.3, label=r"$FM$")
    ax.axvline(5011, color=ORANGE, lw=0.9, ls=":", alpha=0.9)
    ax.text(5070, 21.5, "标定点", fontsize=8, color=ORANGE, va="top")
    ax.set_xlabel("转速 $n$ / rpm")
    ax.set_ylabel("相对误差 / %")
    ax.set_xlim(1700, 6800)
    ax.set_ylim(-22, 24)
    ax.legend(loc="lower left", ncol=3)
    _panel_label(ax, "(a) 误差随转速的变化")

    ax = axes[1]
    lim = [0.40, 0.65]
    ax.plot(lim, lim, color="black", lw=0.8, ls="--", label="$y=x$")
    sc = ax.scatter(
        fm_m,
        fm_p,
        c=rpm,
        cmap="viridis",
        s=36,
        edgecolor="white",
        linewidth=0.4,
        zorder=4,
    )
    ax.set_xlim(lim)
    ax.set_ylim(lim)
    ax.set_xlabel("UIUC 实测 $FM$")
    ax.set_ylabel("BEMT 计算 $FM$")
    cbar = fig.colorbar(sc, ax=ax, pad=0.02, fraction=0.05)
    cbar.set_label("转速 / rpm", fontsize=8.5)
    ax.legend(loc="upper left")
    _panel_label(ax, "(b) 悬停效率一致性")
    fig.tight_layout()
    path = figures / "fig08_error_analysis.png"
    _save(fig, path)
    return path


def plot_blade_loading(results: Path, figures: Path) -> Path:
    rows = _read_csv(results / "blade_loading.csv")
    r = np.array([row["r_R"] for row in rows])
    theta = np.array([row["theta_deg"] for row in rows])
    phi = np.array([row["phi_deg"] for row in rows])
    alpha = np.array([row["alpha_deg"] for row in rows])
    F = np.array([row["F_tip"] for row in rows])
    dT = np.array([row["dT_dr_N_per_m"] for row in rows])
    dQ = np.array([row["dQ_dr_Nm_per_m"] for row in rows])

    fig = plt.figure(figsize=(7.4, 3.4))
    axes = [fig.add_subplot(1, 2, 1), fig.add_subplot(1, 2, 2)]
    ax = axes[0]
    ax.plot(r, theta, color=BLUE, lw=1.7, label=r"几何角 $\theta$")
    ax.plot(r, phi, color=RED, lw=1.7, label=r"入流角 $\phi$")
    ax.plot(r, alpha, color=GREEN, lw=1.7, label=r"迎角 $\alpha$")
    ax.set_xlabel("无量纲半径 $r/R$")
    ax.set_ylabel("角度 / (°)")
    ax.set_xlim(0.15, 1.0)
    ax.legend(loc="lower left", ncol=3, fontsize=7.5, columnspacing=0.8)
    ax2 = ax.twinx()
    ax2.plot(r, F, color=GRAY, lw=1.1, ls="--", alpha=0.9, label="叶尖损失 $F$")
    ax2.set_ylabel("叶尖损失因子 $F$", color=GRAY, labelpad=2)
    ax2.set_ylim(0, 1.05)
    ax2.tick_params(axis="y", labelcolor=GRAY)
    ax2.grid(False)
    _panel_label(ax, "(a) 展向角度与叶尖损失")

    ax = axes[1]
    ax.plot(r, dT, color=BLUE, lw=1.8, label=r"$dT/dr$")
    ax.set_xlabel("无量纲半径 $r/R$")
    ax.set_ylabel(r"推力线密度 $dT/dr$ / (N·m$^{-1}$)", color=BLUE)
    ax.tick_params(axis="y", labelcolor=BLUE)
    ax.set_xlim(0.15, 1.0)
    ax2 = ax.twinx()
    ax2.plot(r, dQ, color=RED, lw=1.6, ls="--", label=r"$dQ/dr$")
    ax2.set_ylabel(r"扭矩线密度 $dQ/dr$ / (N·m·m$^{-1}$)", color=RED)
    ax2.tick_params(axis="y", labelcolor=RED)
    ax2.grid(False)
    _panel_label(ax, "(b) 展向载荷分布")
    fig.tight_layout()
    path = figures / "fig09_blade_loading.png"
    _save(fig, path)
    return path


def make_all_figures(
    results: str | Path,
    figures: str | Path,
    show: bool = True,
) -> list[Path]:
    """Generate all figures, optionally display them with ``plt.show()``.

    Parameters
    ----------
    results, figures:
        Result and output directories.
    show:
        If True (default), keep the figures open and call ``plt.show()`` at the
        end, matching the interactive plotting style used in the course
        examples.  Pass ``False`` for headless batch generation.
    """
    results = Path(results)
    figures = Path(figures)
    figures.mkdir(parents=True, exist_ok=True)
    paths = [
        plot_thrust_vs_rpm(results, figures),
        plot_power_vs_thrust(results, figures),
        plot_fm_vs_pitch(results, figures),
        plot_grid_convergence(results, figures),
        plot_iteration_convergence(results, figures),
        plot_uiuc_ct_cp(results, figures),
        plot_error_analysis(results, figures),
        plot_blade_loading(results, figures),
    ]
    if show:
        plt.show()
    else:
        plt.close("all")
    return paths
