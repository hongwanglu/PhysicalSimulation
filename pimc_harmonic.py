#!/usr/bin/env python3
# -*- coding: utf-8 -*-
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
# Copyright (C) 2026 zhaoyang-phy
"""路径积分蒙特卡罗（PIMC）—— 一维量子谐振子的数值模拟。

物理模型（无量纲单位 hbar = m = 1，势能 V = w^2 x^2 / 2）
--------------------------------------------------------
虚时路径积分把量子配分函数映射为经典环聚合物的正则系综：
    Z = Tr exp(-beta H) = ∫ Dx(tau) exp(-S_E[x]),   tau ∈ [0, beta]
把虚时段切成 N 个时间片 dtau = beta/N，路径离散为 N 颗珠子 x_0..x_{N-1}，并由取迹条件 x_N ≡ x_0 闭合为环聚合物。
离散欧氏作用量：
    S_E = dtau * Σ_j [ (x_{j+1} - x_j)^2 / (2 dtau^2) + w^2 x_j^2 / 2 ]
位形权重 W ∝ exp(-S_E)，用 Metropolis 算法采样。

估计量与恒等式
--------------
    位力估计量 E_vir = w^2 <x^2>；朴素估计量 E_naive = T + V；热力学估计量 E_conf = 1/(2 dtau) - T + V
二次型作用量的高斯涨落使谐振子环聚合物每个傅里叶模平均贡献 1/2，故 ⟨T+V⟩ ≡ 1/(2 dtau)（与 w 无关）；
代入 E_conf = 1/(2 dtau) − T + V = 2V = w^2<x^2> 即得 E_conf ≡ E_vir。
故 E_naive 对能量零信息量；E_conf 与 E_vir 期望严格相等，可用来交叉验证采样是否正确。
离散化误差 O(dtau^2)，由 N -> ∞ 外推消除。

统计方法
--------
Metropolis 链的相邻样本强相关，sigma/sqrt(n) 会系统性低估误差。
本程序提供 分块平均标准误、Sokal 截断窗积分自相关时间 tau_int、有效样本量 N_eff = n/(2 tau_int)，
以及多条独立链（相邻种子）的链间标准误——多链运行时以其为最终报告误差，分块平均曲线仅作自相关诊断。

复核基准
--------
primitive 作用量（primitive approximation，Trotter 分解最低阶截断的离散作用量）可解析对角化：lambda_k = 4 sin^2(pi k/N)/dtau + dtau w^2，
<x^2> = mean_k(1/lambda_k)。用于绘制理论曲线、打印对照表，并在 --selftest 中校验采样结果。

运行
----
    python pimc_harmonic.py                  # 交互式参数向导（TTY 下）
    python pimc_harmonic.py --chains 8       # 8 条独立链，给出链间误差
    python pimc_harmonic.py --selftest       # 只跑正确性自检
    python pimc_harmonic.py --diag           # 额外输出分块曲线与热化诊断图
    python pimc_harmonic.py --no-show        # 无窗口批处理（Agg 后端）
不带参数且在终端（TTY）下运行会进入交互式向导，其提示值与命令行默认值不同
（如链数提示 6、命令行默认 1；诊断图提示开、命令行默认关）；非 TTY 自动跳过向导。
依赖：numpy、matplotlib（版本由仓库 uv.lock 锁定）。图与运行日志在运行时生成，
默认写入仓库根目录 pimc_output/（该目录不入库）；仓库不附带任何数据文件。
图形界面见 ui/pimc_frame.py，配套论文见 doc/ 目录。

参考文献：Feynman & Hibbs, Quantum Mechanics and Path Integrals;
          Ceperley, Rev. Mod. Phys. 67, 279 (1995).
"""
from __future__ import annotations

import argparse
import builtins
import functools
import os
import sys
import unicodedata
from dataclasses import dataclass
from typing import Any, Callable, Dict, List, Optional, Sequence, TextIO, Tuple

import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.figure import Figure
from matplotlib.backends.backend_agg import FigureCanvasAgg


def _select_backend(no_show: bool) -> None:
    """no_show 为真或环境变量 PIMC_BACKEND=agg 时切换 Agg 后端；在 main() 内、绘图前调用。"""
    if no_show or os.environ.get("PIMC_BACKEND", "").lower() == "agg":
        matplotlib.use("Agg")


def _new_figure(figsize, *, oo: bool = False, **subplots_kw):
    """oo=True 用 Figure+FigureCanvasAgg，不触碰 pyplot 全局状态；默认走 pyplot。"""
    if oo:
        fig = Figure(figsize=figsize)
        FigureCanvasAgg(fig)
        return fig, fig.subplots(**subplots_kw)
    return plt.subplots(figsize=figsize, **subplots_kw)


# 图内全部为英文与数学符号，固定图内字体，避免受宿主其他案例 rcParams 影响。
_PIMC_RC = {"font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"],
            "mathtext.fontset": "dejavusans"}


def _pimc_font(fn):
    @functools.wraps(fn)
    def wrapper(*args, **kwargs):
        with matplotlib.rc_context(_PIMC_RC):
            return fn(*args, **kwargs)
    return wrapper


# ---- 一、默认参数与预设 ----
# 无量纲单位：hbar = 1, m = 1。omega 默认取 1，此时基态能量 E0 = 1/2、<x^2> = 1/2。
OMEGA_DEFAULT = 1.0
BETA_DEFAULT = 10.0          # 温度倒数；beta*omega = 10 时激发态权重 e^-10 ≈ 4.5e-5
N_DEFAULT = 40

# delta：单珠试探位移半宽；shift_step：整体平移的高斯标准差（默认值接受率约 0.55 / 0.65）。
DELTA_DEFAULT = 0.9
SHIFT_STEP_DEFAULT = 0.4

N_THERMAL_DEFAULT = 1500     # 热化轮数（每轮 = N 次单珠更新 + 1 次整体平移）
N_SAMPLE_DEFAULT = 6000      # 采样轮数（每轮记录一次）
SEED_DEFAULT = 0
CHAINS_REPORT = 6            # 交互向导提示值（推荐展示口径）；命令行默认 1
INIT_SIGMA = 0.3             # 初始位形各珠独立取 x ~ N(0, INIT_SIGMA^2)：宽度窄于平衡值（σ≈0.7）且珠间无关联，靠热化收敛
# 运行产物（图与日志）默认写入仓库根目录 pimc_output/，不入库
OUTDIR_DEFAULT = os.path.join(os.path.dirname(os.path.abspath(__file__)), "pimc_output")

# 参数上下限单一事实源：MIN_* 用于 CLI、向导校验与 GUI SpinBox 下限；MAX_* 仅作 GUI SpinBox 上限，
# CLI 故意不校验上限（大参数组合由 peak_bytes 内存警告兜底），以免拒绝可跑的组合。
MIN_BEADS = 2
MIN_SAMPLES = 20
MAX_BEADS = 256
MAX_SAMPLES = 100000
MAX_CHAINS = 32

# N 扫描固定设置（独立于主运行）：链数少时链间 sd 低估误差，故用更多链与更长采样。
SCAN_NS: Tuple[int, ...] = (4, 6, 8, 12, 16, 24, 32, 48, 64)
SCAN_N_THERMAL = 2000
SCAN_N_SAMPLE = 10000
SCAN_N_CHAINS = 8
SCAN_SEED = 1

HIST_BINS = 60
HIST_N_BLOCKS = 20           # 每根柱统计误差的分块数上限；实际块数按块长 ≳20τ 自适应缩减


def peak_bytes(n_chains: int, n_beads: int, n_thermal: int, n_sample: int, *, diag: bool) -> int:
    """峰值内存估算（字节）：位形按预分配单份计，另加 3 条估计量序列与热化序列。"""
    return n_chains * (n_sample * n_beads * 8 + 3 * n_sample * 8
                       + (n_thermal * 8 if diag else 0))


# ---- 二、作用量与 Metropolis 更新 ----
def local_action(x: np.ndarray, k: int, n_beads: int, dtau: float, omega: float) -> float:
    """珠子 k 的局部作用量：相连两键的动能 + 自身势能。单珠更新只改变这三项，
    其前后之差即 Delta S，无需重算整条链。"""
    kp, km = (k + 1) % n_beads, (k - 1) % n_beads
    dx_left, dx_right = x[k] - x[km], x[kp] - x[k]
    kinetic = 0.5 * (dx_left / dtau) ** 2 + 0.5 * (dx_right / dtau) ** 2
    potential = 0.5 * omega ** 2 * x[k] ** 2
    return dtau * (kinetic + potential)


def total_action(x: np.ndarray, dtau: float, omega: float) -> float:
    """整条环聚合物的离散欧氏作用量（周期性边界 x_N ≡ x_0）。"""
    dx = np.roll(x, -1) - x
    kinetic = 0.5 * np.sum((dx / dtau) ** 2)
    potential = 0.5 * omega ** 2 * np.sum(x ** 2)
    return dtau * (kinetic + potential)


def try_local_move(x: np.ndarray, rng: np.random.Generator, n_beads: int,
                   delta: float, dtau: float, omega: float) -> bool:
    """单珠 Metropolis 更新：随机挑一颗珠子做一次均匀随机位移，按 exp(-Delta S) 判据接受。
    提议分布对称（[-delta, delta] 上的均匀分布），满足细致平衡。
    随机数消耗顺序固定（选珠 → 位移 → 判定），更改会破坏复现。"""
    k = int(rng.integers(0, n_beads))
    old_x, old_local = x[k], local_action(x, k, n_beads, dtau, omega)
    x[k] += delta * (2.0 * rng.random() - 1.0)
    delta_s = local_action(x, k, n_beads, dtau, omega) - old_local
    if delta_s <= 0.0 or rng.random() < np.exp(-delta_s):
        return True
    x[k] = old_x
    return False


def try_global_shift(x: np.ndarray, rng: np.random.Generator, dtau: float,
                     omega: float, shift_step: float) -> bool:
    """整体平移（collective move）：整条链同向平移一个高斯随机量。

    平移不改变任何键长，因此动能项不变，只有势能项改变；单珠更新对长波模式
    （尤其是质心模）混合很慢，整体平移只加速质心（k=0 模）扩散，不改变链的内部形状。
    返回 True 表示接受。"""
    old_x = x.copy()
    old_action = total_action(x, dtau, omega)
    x[:] = x + rng.normal(0.0, shift_step)
    delta_s = total_action(x, dtau, omega) - old_action
    if delta_s <= 0.0 or rng.random() < np.exp(-delta_s):
        return True
    x[:] = old_x
    return False


# ---- 三、采样主循环 ----
@dataclass
class PIMCResult:
    """一条马尔可夫链一次采样的全部结果。"""

    samples: Optional[np.ndarray]      # (n_sample, N) 位形；record_paths=False 时为 None
    e_vir: np.ndarray                  # 位力估计量序列
    e_naive: np.ndarray                # 朴素估计量序列
    e_conf: np.ndarray                 # 热力学估计量序列
    accept_local: float                # 单珠更新接受率（仅统计采样阶段）
    accept_shift: float                # 整体平移接受率（仅统计采样阶段）
    n_beads: int
    beta: float
    dtau: float
    delta: float
    omega: float
    shift_step: float
    seed: int
    thermal_x2: Optional[np.ndarray] = None   # 热化阶段逐轮 <x^2>（record_thermal=True）


class StopRequested(Exception):
    """调用方请求停止采样；故意不继承 OSError，系统错误不会被误判为主动停止。"""


def run_pimc(n_beads: int, beta: float, delta: float, n_thermal: int, n_sample: int,
             seed: int = 0, *, omega: float = OMEGA_DEFAULT,
             shift_step: float = SHIFT_STEP_DEFAULT,
             record_paths: bool = True,
             record_thermal: bool = False,
             stop_check: Optional[Callable[[], bool]] = None,
             progress: Optional[Callable[[int, int], None]] = None) -> PIMCResult:
    """一条完整的马尔可夫链：初始化 -> 热化 -> 采样。
    随机数消耗顺序固定，相同参数与种子下结果可复现。
    stop_check 每 256 轮检查一次；progress 每 256 轮及采样结束时调用，不消耗随机数，不影响复现。"""
    if n_beads < MIN_BEADS:
        raise ValueError(f"n_beads 必须 >= {MIN_BEADS}（N=1 时环聚合物退化，动能项恒 0）")
    if n_sample <= 0:
        raise ValueError("n_sample 必须 >= 1（接受率与估计量序列均按采样轮数归一）")
    if not (0 < beta < float("inf")) or not (0 < omega < float("inf")):
        raise ValueError("beta 与 omega 必须为有限正数")
    if not (0 < delta < float("inf")) or not (0 < shift_step < float("inf")):
        raise ValueError("delta 与 shift_step 必须为有限正数")
    if n_thermal < 0:
        raise ValueError("n_thermal 必须 >= 0")
    rng = np.random.default_rng(seed)
    dtau = beta / n_beads
    x = rng.normal(0.0, INIT_SIGMA, size=n_beads)

    # 热化：丢弃，只为让链进入目标分布
    thermal_x2: Optional[List[float]] = [] if record_thermal else None
    for it in range(n_thermal):
        if it % 256 == 0 and stop_check is not None and stop_check():
            raise StopRequested("已手动停止")
        for _ in range(n_beads):
            try_local_move(x, rng, n_beads, delta, dtau, omega)
        try_global_shift(x, rng, dtau, omega, shift_step)
        if thermal_x2 is not None:
            thermal_x2.append(float(np.mean(x ** 2)))

    # 采样：每轮 N 次单珠更新 + 1 次整体平移，记录一次
    samples: Optional[np.ndarray] = np.empty((n_sample, n_beads)) if record_paths else None
    e_vir = np.empty(n_sample)
    e_naive = np.empty(n_sample)
    e_conf = np.empty(n_sample)
    n_accept_local = 0
    n_accept_shift = 0

    for it in range(n_sample):
        if it % 256 == 0:
            if stop_check is not None and stop_check():
                raise StopRequested("已手动停止")
            if progress is not None:
                progress(it, n_sample)
        for _ in range(n_beads):
            n_accept_local += int(try_local_move(x, rng, n_beads, delta, dtau, omega))
        n_accept_shift += int(try_global_shift(x, rng, dtau, omega, shift_step))

        dx = np.roll(x, -1) - x
        t_naive = np.mean(dx ** 2) / (2.0 * dtau ** 2)   # 朴素动能，含 1/(2 dtau) 发散项
        v_mean = 0.5 * omega ** 2 * np.mean(x ** 2)

        e_naive[it] = t_naive + v_mean
        e_conf[it] = 1.0 / (2.0 * dtau) - t_naive + v_mean   # 显式扣除发散项
        e_vir[it] = omega ** 2 * np.mean(x ** 2)
        if samples is not None:
            samples[it] = x

    if progress is not None:
        progress(n_sample, n_sample)

    return PIMCResult(
        samples=samples,
        e_vir=e_vir,
        e_naive=e_naive,
        e_conf=e_conf,
        accept_local=n_accept_local / (n_sample * n_beads),
        accept_shift=n_accept_shift / n_sample,
        n_beads=n_beads, beta=beta, dtau=dtau, delta=delta, omega=omega,
        shift_step=shift_step, seed=seed,
        thermal_x2=np.array(thermal_x2) if thermal_x2 is not None else None,
    )


def chain_seed(seed: int, i: int) -> int:
    """第 i 条独立链的种子（相邻种子约定）。"""
    return seed + i


def run_chains(n_chains: int, n_beads: int, beta: float, delta: float,
               n_thermal: int, n_sample: int, *, seed: int = SEED_DEFAULT,
               chain_progress: Optional[Callable[[int, int], None]] = None,
               **kwargs) -> List[PIMCResult]:
    """用 n_chains 个相邻种子独立跑多条链，返回结果列表。
    chain_progress(i, n) 在每条链开始前调用（i 从 0 起），供调用方显示链序号或抛出停止异常。"""
    results: List[PIMCResult] = []
    for i in range(n_chains):
        if chain_progress is not None:
            chain_progress(i, n_chains)
        results.append(run_pimc(n_beads, beta, delta, n_thermal, n_sample,
                                seed=chain_seed(seed, i), **kwargs))
    return results


# ---- 四、统计分析 ----
def naive_se(y: np.ndarray) -> float:
    """把样本当独立时的标准误 sigma/sqrt(n)；样本自相关时会被系统性低估。"""
    if len(y) < 2:
        return float("nan")
    return float(y.std(ddof=1) / np.sqrt(len(y)))


def blocking_se(y: np.ndarray, min_blocks: int = 8) -> Tuple[np.ndarray, np.ndarray]:
    """分块平均（blocking）：返回 (块大小数组, 对应标准误数组)。

    把 n 个样本依次切成 n/b 个长度为 b 的块，块均值的标准差除以 sqrt(块数) 即标准误。
    b 逐步加倍，直到剩余块数不足 min_blocks。b 足够大时块均值近似独立，标准误趋于平台。
    """
    block_sizes: List[int] = []
    se_values: List[float] = []
    b = 1
    while len(y) // b >= min_blocks:
        n_blocks = len(y) // b
        block_means = y[:n_blocks * b].reshape(n_blocks, b).mean(axis=1)
        block_sizes.append(b)
        se_values.append(float(block_means.std(ddof=1) / np.sqrt(n_blocks)))
        b *= 2
    return np.array(block_sizes), np.array(se_values)


def blocking_plateau_reached(block_sizes: np.ndarray, se_values: np.ndarray,
                             n_samples: int, k: float = 2.0) -> bool:
    """最后至多 4 级相邻标准误的相对变化均在 k 倍块数噪声容差内即判为平台。

    块数 m 的标准误估计自身相对噪声约 1/sqrt(2(m-1))，相邻两级之差取两者平方和根。
    相邻级共享数据、正相关（白噪声下实测 ρ≈0.7），平方和根是差值噪声的上界
    （真噪声约为其 0.6 倍），判据因此偏保守：宁可漏报中等自相关，不轻易提示平台未达。
    不足 4 级（n<64）时容差过宽、判据无判别力，返回 False；
    调用方应区分"判据不可用"与"平台未进入"两种情形。
    """
    if len(se_values) < 4:
        return False
    tail = slice(-min(4, len(se_values)), None)
    bs, sv = block_sizes[tail], se_values[tail]
    m = n_samples // bs
    noise = np.sqrt(1.0 / (2 * (m[:-1] - 1)) + 1.0 / (2 * (m[1:] - 1)))
    rel = np.abs(np.diff(sv)) / np.maximum(sv[:-1], np.finfo(float).tiny)
    return bool(np.all(rel <= k * noise))


def blocking_platform_se(y: np.ndarray, se_values: Optional[np.ndarray] = None) -> float:
    """单链误差：取 分块平均末至多 4 级标准误的最大值，避免末级噪声低估；与交叉核对值 sd*sqrt(2*tau_int/n) 的偏差可正可负。无曲线时返回 nan。
    传入已算好的 se_values 可避免重复计算 分块平均曲线。"""
    se = blocking_se(y)[1] if se_values is None else se_values
    return float(se[-min(4, se.size):].max()) if se.size else float("nan")


def autocorrelation_time(y: np.ndarray, window_factor: float = 5.0) -> float:
    """积分自相关时间 tau_int = 1/2 + Σ_{k>=1} C(k)，用 Sokal 自动截断窗。

    自相关用无偏归一化 C(k)*n/(n-k)：FFT 给出的是除以 n 的有偏估计，
    大滞后处系统性偏低，会把 tau_int 压低（tau/n 越大越明显）。
    截断条件 k >= window_factor * tau_int，可避免长程噪声把求和拖长。
    """
    y = np.asarray(y, dtype=float)
    n = len(y)
    centered = y - y.mean()
    # 极端参数下原始序列量级可达 1e300，FFT 功率谱会溢出；抑制 over/invalid 警告，τ 记 nan
    with np.errstate(over="ignore", invalid="ignore"):
        spectrum = np.fft.rfft(centered, 2 * n)
        acf = np.fft.irfft(spectrum * np.conjugate(spectrum))[:n]
        if acf[0] <= 0.0:
            return float("nan")  # 零方差（冻结链）或采样轮数不足：τ 无定义，不当作白噪声
        acf = acf / acf[0] * (n / (n - np.arange(n)))

    tau = 0.5
    for k in range(1, n):
        tau += acf[k]
        if k >= window_factor * tau:
            break
    # 下限 0.5 对应白噪声（N_eff=n）；反相关序列本可算出更小的 tau，此处统一截断到 0.5
    return float(max(tau, 0.5))


def effective_sample_size(n_samples: int, tau_int: float) -> float:
    """有效独立样本数 N_eff = n / (2 tau_int)；tau_int 下限 0.5（独立样本时 N_eff = n）。"""
    return float(n_samples / (2.0 * max(tau_int, 0.5)))


def moving_average(y: np.ndarray, window: int) -> Tuple[np.ndarray, np.ndarray]:
    """移动平均，返回 (横坐标, 平滑值)。横坐标与原序列严格对齐（起点为 window-1）。"""
    window = int(max(1, window))
    if window > len(y):
        return np.array([]), np.array([])
    smooth = np.convolve(y, np.ones(window) / window, mode="valid")
    return np.arange(window - 1, len(y)), smooth


def summarize_chains(results: Sequence[PIMCResult], attr: str) -> Dict[str, float]:
    """合并多条链：返回链均值、链间标准差与链均值的标准误。"""
    chain_means = np.array([getattr(r, attr).mean() for r in results])
    n_chains = len(chain_means)
    sd = float(chain_means.std(ddof=1)) if n_chains > 1 else float("nan")
    se = sd / np.sqrt(n_chains) if n_chains > 1 else float("nan")
    return {"mean": float(chain_means.mean()), "sd": sd, "se": se}


# ---- 五、精确离散解（复核基准） ----
@dataclass
class ExactDiscrete:
    """primitive 作用量下谐振子环聚合物的精确离散可观测量（傅里叶对角化）。"""

    x2: float
    e_naive: float
    e_conf: float
    e_vir: float


def exact_discrete(n_beads: int, beta: float, omega: float = OMEGA_DEFAULT) -> ExactDiscrete:
    """由 lambda_k = 4 sin^2(pi k/N)/dtau + dtau w^2 解析求和得到精确离散结果。"""
    if n_beads < MIN_BEADS:
        raise ValueError(f"n_beads 必须 >= {MIN_BEADS}（N=1 时环聚合物退化，动能项恒 0）")
    if omega <= 0 or beta <= 0:
        raise ValueError("omega 与 beta 必须 > 0（omega=0 时 k=0 模 lambda=0，自由粒子无束缚态）")
    dtau = beta / n_beads
    d2, w2 = dtau * dtau, omega * omega
    bw2 = beta * omega * omega
    if (d2 < 1e-10 or bw2 < 1e-308
            or not all(np.isfinite(v) for v in (d2, w2, bw2))):
        raise ValueError("beta / omega 超出可靠范围：Δτ 过小（需 ≥1e-5，否则链塌缩后冻结、统计量出 inf/nan）、"
                         "下溢/上溢，或 βω² 过小使精确离散解不可表示")
    k = np.arange(n_beads)
    mode_coupling = 4.0 * np.sin(np.pi * k / n_beads) ** 2
    lam = mode_coupling / dtau + dtau * omega ** 2

    x2 = float(np.mean(1.0 / lam))
    dx2 = float(np.mean(mode_coupling / lam))
    t_naive = dx2 / (2.0 * dtau ** 2)
    v_mean = 0.5 * omega ** 2 * x2
    result = ExactDiscrete(
        x2=x2,
        e_naive=t_naive + v_mean,
        e_conf=1.0 / (2.0 * dtau) - t_naive + v_mean,
        e_vir=omega ** 2 * x2,
    )
    if not all(np.isfinite(v) for v in (result.x2, result.e_naive, result.e_conf, result.e_vir)):
        raise ValueError("beta / omega 超出可靠范围：精确离散解溢出，不可表示")
    return result


def exact_continuum(beta: float, omega: float = OMEGA_DEFAULT) -> float:
    """有限温度下的精确能量 E = (w/2) coth(beta w / 2)；beta w >> 1 时趋于 w/2。"""
    return float(0.5 * omega / np.tanh(0.5 * beta * omega))


# ---- 六、绘图 ----
def _save(fig: Figure, outdir: str, filename: str) -> str:
    try:
        os.makedirs(outdir, exist_ok=True)
    except OSError as e:
        raise OSError(f"无法创建输出目录 {outdir}：{e}") from e
    path = os.path.join(outdir, filename)
    fig.savefig(path, dpi=200, bbox_inches="tight")
    return path


def histogram_with_error(sample_arrays: Sequence[np.ndarray], value_range: Tuple[float, float],
                         n_bins: int, n_blocks: int) -> Tuple[np.ndarray, np.ndarray, np.ndarray]:
    """逐链切块、逐块归一化后合并全部链的块，给出密度与标准误。

    归一化用块内全部样本数（含 value_range 之外者），与全空间归一化的解析曲线同口径。
    误差可信的前提是块长 ≫ 自相关时间（调用方按 ≳20τ 自适应缩减块数）；
    块长不足时块均值仍相关，误差会被低估。
    """
    edges = np.linspace(value_range[0], value_range[1], n_bins + 1)
    centers = 0.5 * (edges[:-1] + edges[1:])
    widths = np.diff(edges)

    densities: List[np.ndarray] = []
    for samples in sample_arrays:
        for block in np.array_split(np.arange(len(samples)), n_blocks):
            values = samples[block].ravel()
            if values.size == 0:
                continue
            counts, _ = np.histogram(values, bins=edges)
            densities.append(counts / (len(values) * widths))

    stacked = np.array(densities)
    mean = stacked.mean(axis=0)
    # 仅一块时块间方差无定义，误差记 nan（不绘制误差棒）
    err = (stacked.std(axis=0, ddof=1) / np.sqrt(len(stacked)) if len(stacked) > 1
           else np.full_like(mean, np.nan))
    return centers, mean, err


def _hist_n_blocks(n: int, tau: float) -> int:
    """图 1 分块数：块长须 ≳20τ 才能保证块均值近独立；不足时缩到下限 2，由报告提示。"""
    return int(np.clip(n // max(50, 20 * tau), 2, HIST_N_BLOCKS))


@_pimc_font
def plot_position_distribution(results: Sequence[PIMCResult], outdir: str, *,
                               oo: bool = False) -> str:
    """图 1：位置分布 vs 精确有限温密度 rho(x)（带分块统计误差，合并全部链）。

    beta*omega >> 1 时 rho(x) 退化为 |psi_0|^2；直方图范围按有限温 sigma 的 ±4 倍自适应。
    """
    if any(r.samples is None for r in results):
        raise ValueError("需要 record_paths=True 才能绘制位置分布")

    fig, ax = _new_figure((7.5, 4.4), oo=oo)
    first = results[0]
    omega = first.omega
    th = float(np.tanh(first.beta * omega / 2.0))
    sigma = float(np.sqrt(1.0 / (2.0 * omega * th)))
    if not np.isfinite(sigma):
        raise ValueError("beta*omega 或 omega 过小，密度宽度 sigma 不可表示")
    hist_range = (-4.0 * sigma, 4.0 * sigma)
    tau = autocorrelation_time(first.e_vir)
    n_blocks = _hist_n_blocks(len(first.e_vir), tau)
    centers, mean, err = histogram_with_error(
        [r.samples for r in results], hist_range, HIST_BINS, n_blocks)
    ax.bar(centers, mean, width=(hist_range[1] - hist_range[0]) / HIST_BINS,
           yerr=err, error_kw=dict(elinewidth=0.8, capsize=1.5, ecolor="0.35"),
           alpha=0.65, color="tab:blue", label="PIMC histogram")

    grid = np.linspace(hist_range[0], hist_range[1], 400)
    ax.plot(grid, np.sqrt(omega * th / np.pi) * np.exp(-omega * th * grid ** 2), "r-", lw=2,
            label=r"exact finite-T $\rho(x)$")

    ax.set_xlim(*hist_range)
    ax.set_xlabel("x")
    ax.set_ylabel("probability density")
    ax.set_title(f"Position distribution  (N={first.n_beads}, "
                 rf"$\beta$={first.beta}, $\Delta\tau$={first.dtau:.3f})")
    ax.legend(fontsize=9)
    fig.tight_layout()
    return _save(fig, outdir, "fig1_position_distribution.png")


@_pimc_font
def plot_paths(result: PIMCResult, outdir: str, n_paths: int = 5, *,
               oo: bool = False) -> str:
    """图 2：典型闭合虚时路径（环聚合物位形）。

    在 |质心| <= 1σ（σ=sqrt(1/(beta*omega^2))）的位形里按采样轮次等间隔取 n_paths 条，
    避免取到偏离数 σ 的罕见位形或相邻轮次的近重复位形；
    候选不足 n_paths 条时改取 |质心| 最小的 n_paths 条。
    """
    if result.samples is None:
        raise ValueError("需要 record_paths=True 才能绘制路径")

    com = np.abs(result.samples.mean(axis=1))
    com_sd = np.sqrt(1.0 / (result.beta * result.omega ** 2))
    typical = np.flatnonzero(com <= com_sd)
    if len(typical) < n_paths:
        typical = np.argsort(com, kind="stable")[:n_paths]
    n_show = min(n_paths, len(typical))
    indices = typical[np.linspace(0, len(typical) - 1, n_show).astype(int)].tolist()

    fig, ax = _new_figure((7.5, 4.4), oo=oo)
    tau_index = np.arange(result.n_beads + 1)
    for order, idx in enumerate(indices, start=1):
        path = np.append(result.samples[idx], result.samples[idx, 0])
        ax.plot(tau_index, path, "o-", ms=4, alpha=0.75, label=f"path {order} (sample {idx})")

    ax.set_xlabel(rf"bead index  $j$  ($\tau_j=j\Delta\tau$, $\Delta\tau$={result.dtau:.3f})")
    ax.set_ylabel(r"$x_j$")
    ax.set_title("Typical closed imaginary-time paths (ring polymer)")
    ax.set_xticks(np.arange(0, result.n_beads + 1, 5))
    ax.legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              frameon=False)
    fig.tight_layout()
    return _save(fig, outdir, "fig2_imaginary_time_paths.png")


@_pimc_font
def plot_energy_estimators(result: PIMCResult, outdir: str,
                           exact: Optional[ExactDiscrete] = None, *,
                           oo: bool = False) -> str:
    """图 3：三种能量估计量的采样轨迹，取自第 1 条链，图例均值亦为该链均值。

    朴素估计量的期望恒为 1/(2 dtau)，默认参数下约为另两者的 4 倍，
    因此上下分栏绘制，避免把位力/热力学两条曲线压成一条线。
    """
    fig, (ax_naive, ax_main) = _new_figure(
        (9, 7.2), oo=oo, nrows=2, ncols=1, sharex=True,
        gridspec_kw={"height_ratios": [1.0, 1.5]})

    window = max(20, len(result.e_naive) // 50)
    # 上栏：朴素估计量
    ax_naive.plot(result.e_naive, color="tab:orange", lw=0.6, alpha=0.35)
    x_naive, smooth_naive = moving_average(result.e_naive, window)
    ax_naive.plot(x_naive, smooth_naive, color="tab:orange", lw=2,
                  label=f"naive  T+V: chain-1 mean={_fmt_legend(result.e_naive.mean())}")
    if exact is not None:
        ax_naive.axhline(exact.e_naive, color="0.35", ls=":", lw=1.2,
                         label=rf"exact $1/(2\Delta\tau)$={exact.e_naive:.3f}")
    ax_naive.set_ylabel("E")
    ax_naive.set_title("Energy estimators")
    ax_naive.legend(fontsize=8, loc="upper right")
    # 下栏：位力 + 热力学
    smooth_values = []
    for arr, lab, color in ((result.e_vir, r"virial  $\omega^2\langle x^2\rangle$", "tab:green"),
                            (result.e_conf, "thermodynamic", "tab:blue")):
        ax_main.plot(arr, color=color, lw=0.6, alpha=0.3)
        x_s, smooth = moving_average(arr, window)
        smooth_values.append(smooth)
        ax_main.plot(x_s, smooth, color=color, lw=2, label=f"{lab}: chain-1 mean={_fmt_legend(arr.mean())}")

    ax_main.axhline(0.5 * result.omega, color="k", ls="--", lw=1,
                    label=rf"$E_0=\hbar\omega/2$={_fmt_legend(0.5 * result.omega)}")
    if exact is not None:
        ax_main.axhline(exact.e_vir, color="0.35", ls=":", lw=1.2,
                        label=f"exact discrete={exact.e_vir:.4f}")

    sources = [s for s in smooth_values if s.size] or [result.e_vir, result.e_conf]
    lo = min(float(s.min()) for s in sources)
    hi = max(float(s.max()) for s in sources)
    reference = [0.5 * result.omega] + ([exact.e_vir] if exact is not None else [])
    lo, hi = min(lo, *reference), max(hi, *reference)
    margin = 0.35 * (hi - lo) + 0.01
    # 极端参数下估计量可能溢出为 inf/nan，此时交由 matplotlib 自动定标，避免整次运行崩溃
    if np.isfinite(lo) and np.isfinite(hi):
        ax_main.set_ylim(lo - margin, hi + margin)

    ax_main.set_xlabel("MC sample")
    ax_main.set_ylabel("E")
    ax_main.legend(fontsize=8, loc="upper right")
    fig.tight_layout()
    return _save(fig, outdir, "fig3_energy_estimators.png")


def scan_convergence(*, beta: float, delta: float, omega: float, shift_step: float,
                     n_chains: int = SCAN_N_CHAINS, bead_numbers: Sequence[int] = SCAN_NS,
                     n_thermal: int = SCAN_N_THERMAL, n_sample: int = SCAN_N_SAMPLE,
                     seed: int = SCAN_SEED,
                     stop_check: Optional[Callable[[], bool]] = None,
                     progress: Optional[Callable[[int, int, int], None]] = None,
                     round_progress: Optional[Callable[[int, int, int], None]] = None,
                     ) -> List[Dict[str, Any]]:
    """N 收敛扫描的采样部分：逐 N 跑链并汇总，不绘图，可在后台线程调用。
    表内 tau_int / N_eff 取自第 1 条链；N_eff<100（含 τ=nan）时 z 记 nan，单链/多链同口径。
    progress(已完成 N 数, 总 N 数, 当前 N)；
    round_progress(当前 N, 已采样轮数, 总轮数) 透传给每条链，用于 N 内部的进度反馈。"""
    records: List[Dict[str, Any]] = []
    for i, n_beads in enumerate(bead_numbers):
        if stop_check is not None and stop_check():
            raise StopRequested("已手动停止")
        results = run_chains(n_chains, n_beads, beta, delta, n_thermal, n_sample,
                             seed=seed, omega=omega, shift_step=shift_step,
                             record_paths=False, stop_check=stop_check,
                             progress=(None if round_progress is None else
                                       (lambda d, t: round_progress(n_beads, d, t))))
        exact = exact_discrete(n_beads, beta, omega)
        summary = summarize_chains(results, "e_vir")
        mean = summary["mean"]
        if n_chains > 1:
            err = summary["se"]
        else:
            err = blocking_platform_se(results[0].e_vir)
        tau = autocorrelation_time(results[0].e_vir)
        n_eff = effective_sample_size(n_sample, tau)
        z = (mean - exact.e_vir) / err if err > 0 else float("nan")
        if not (n_eff >= 100):  # 扫描表按 N_eff<100（含 tau=nan）记 nan，单链/多链同口径；估计量表采用 τ=nan 判据（见 _estimator_rows）
            z = float("nan")
        records.append({
            "N": n_beads, "dtau": beta / n_beads, "mean": mean, "err": err,
            "exact": exact.e_vir, "accept": float(np.mean([r.accept_local for r in results])),
            "z": z, "tau_int": tau, "n_eff": n_eff, "n_chains": n_chains,
        })
        if progress is not None:
            progress(i + 1, len(bead_numbers), n_beads)
    return records


@_pimc_font
def plot_convergence_records(records: Sequence[Dict[str, Any]], outdir: str, *,
                             beta: float, omega: float,
                             n_chains: Optional[int] = None, oo: bool = False) -> str:
    """图 4 的绘图部分：由 scan_convergence 的 records 出图。"""
    if n_chains is None:
        n_chains = records[0].get("n_chains", SCAN_N_CHAINS) if records else SCAN_N_CHAINS
    fig, ax = _new_figure((7.8, 4.6), oo=oo)
    ns = [r["N"] for r in records]
    ax.errorbar(ns, [r["mean"] for r in records], yerr=[r["err"] for r in records],
                fmt="o-", color="tab:purple", lw=1.6, ms=4, capsize=3,
                label=f"PIMC (n_chains={n_chains})")
    ax.plot(ns, [r["exact"] for r in records], "s--", color="tab:red", lw=1.2, ms=4,
            label="exact discrete (primitive action)")
    ax.axhline(0.5 * omega, color="k", ls="--", lw=1, label=rf"$E_0$={0.5 * omega:.3f}")

    ax.set_xscale("log")
    ax.set_xticks(ns)
    ax.set_xticklabels([str(n) for n in ns])
    ax.minorticks_off()
    ax.set_xlabel(rf"N  (number of beads, $\Delta\tau=\beta/N$, $\beta$={beta})")
    ax.set_ylabel(r"$E_{\rm vir}$")
    ax.set_title("Convergence in N")
    ax.legend(fontsize=9)
    fig.tight_layout()
    return _save(fig, outdir, "fig4_convergence_in_N.png")


def plot_convergence(outdir: str, *, beta: float, delta: float, omega: float,
                     shift_step: float, n_chains: int = SCAN_N_CHAINS,
                     bead_numbers: Sequence[int] = SCAN_NS,
                     n_thermal: int = SCAN_N_THERMAL,
                     n_sample: int = SCAN_N_SAMPLE,
                     seed: int = SCAN_SEED,
                     stop_check: Optional[Callable[[], bool]] = None,
                     progress: Optional[Callable[[int, int, int], None]] = None,
                     oo: bool = False,
                     ) -> Tuple[str, List[Dict[str, Any]]]:
    """图 4：能量随珠数 N 的离散化收敛，叠加精确离散解，并给出误差棒。

    误差棒来源：n_chains > 1 时为链间标准误；否则为该链的 分块平均平台 SE。
    表内 tau_int / N_eff 取自第 1 条链。
    """
    records = scan_convergence(beta=beta, delta=delta, omega=omega, shift_step=shift_step,
                               n_chains=n_chains, bead_numbers=bead_numbers,
                               n_thermal=n_thermal, n_sample=n_sample, seed=seed,
                               stop_check=stop_check, progress=progress)
    path = plot_convergence_records(records, outdir, beta=beta, omega=omega,
                                    n_chains=n_chains, oo=oo)
    return path, records


@_pimc_font
def plot_blocking_curve(series: Dict[str, np.ndarray], outdir: str, *,
                        oo: bool = False) -> str:
    """图 5：分块平均标准误随块大小的变化，用于判断是否进入平台。"""
    fig, ax = _new_figure((7.8, 4.6), oo=oo)
    colors = {"E_vir": "tab:green", "E_conf": "tab:blue", "E_naive": "tab:orange"}
    tick_sizes: Optional[np.ndarray] = None
    for name, y in series.items():
        block_sizes, se_values = blocking_se(y)
        tick_sizes = block_sizes
        ax.plot(block_sizes, se_values, "o-", ms=4, lw=1.6,
                color=colors.get(name, "tab:gray"), label=f"{name} blocking SE")
        nse = naive_se(y)
        ax.axhline(nse, color=colors.get(name, "tab:gray"), ls=":", lw=1,
                   label=f"{name} naive SE={nse:.4f}")
    ax.set_xscale("log", base=2)
    if tick_sizes is not None:
        ax.set_xticks(tick_sizes)
        ax.set_xticklabels([str(int(b)) for b in tick_sizes])
        ax.minorticks_off()
    ax.set_xlabel("block size b  (largest b leaves only a few blocks -> noisy estimate)")
    ax.set_ylabel("standard error")
    ax.set_title("Blocking analysis")
    ax.legend(fontsize=7, ncol=3, loc="upper center", bbox_to_anchor=(0.5, -0.16),
              frameon=False)
    fig.tight_layout()
    return _save(fig, outdir, "fig5_blocking_curve.png")


@_pimc_font
def plot_thermalization(results: Sequence[PIMCResult], outdir: str, *,
                        oo: bool = False, stream: Optional[TextIO] = None) -> str:
    """图 6：热化阶段 <x^2> 的链平均逐轮演化与 ±1SE（链间）带。

    单链逐轮噪声与信号同量级，目测无法判断热化；平均多链把噪声压低 sqrt(n_chains)
    倍，移动平均窗口至多 250 轮，带宽为各链窗口均值之间的标准误。
    """
    if any(r.thermal_x2 is None for r in results):
        raise ValueError("需要 record_thermal=True 才能绘制热化诊断")

    traces = np.array([r.thermal_x2 for r in results])
    mean_trace = traces.mean(axis=0)
    first = results[0]
    exact = exact_discrete(first.n_beads, first.beta, first.omega)
    fig, ax = _new_figure((7.5, 4.4), oo=oo)
    ax.plot(mean_trace, lw=0.8, color="tab:blue", alpha=0.7,
            label=rf"$\langle x^2\rangle$ per sweep ({len(results)}-chain mean)")
    window = min(250, max(20, len(mean_trace) // 6))
    if len(mean_trace) >= window:
        x_s, smooth = moving_average(mean_trace, window)
        if len(traces) > 1:
            smoothed = np.array([moving_average(t, window)[1] for t in traces])
            se = smoothed.std(axis=0, ddof=1) / np.sqrt(len(traces))
            ax.fill_between(x_s, smooth - se, smooth + se, color="navy", alpha=0.18,
                            label=r"$\pm1$SE (between-chain)")
        ax.plot(x_s, smooth, lw=2, color="navy", label=f"moving average (w={window})")
    else:
        print(f"[提示] 热化轮数 {len(mean_trace)} 小于移动平均窗口 {window}，"
              "图 6 仅绘原始链均值曲线，不含移动平均与 ±1SE 带；建议热化轮数 ≥20。",
              file=stream if stream is not None else sys.stdout)
    ax.axhline(exact.x2, color="tab:red", ls="--", lw=1.4,
               label=rf"exact discrete $\langle x^2\rangle$={exact.x2:.4f}")
    ax.set_xlabel("thermalization sweep")
    ax.set_ylabel(r"$\langle x^2\rangle$")
    ax.set_title("Thermalization diagnostic")
    ax.legend(fontsize=8)
    fig.tight_layout()
    return _save(fig, outdir, "fig6_thermalization.png")


# ---- 七、报告输出 ----
def _disp_width(text: str) -> int:
    """终端显示宽度（CJK 全角计 2 列）。"""
    return sum(2 if unicodedata.east_asian_width(c) in "WF" else 1 for c in text)


def pad(text: str, width: int, align: str = ">") -> str:
    """按终端显示宽度补齐（CJK 全角计 2 列），使中英混排表头与数据列对齐。"""
    gap = max(0, width - _disp_width(text))
    return text + " " * gap if align == "<" else " " * gap + text


def _fmt_z(z: float) -> str:
    """z 显示：|z|<1e4 用两位小数，否则用一位小数的科学计数，避免小 ω 下退化 SE 把表格撑爆；非有限值显示 nan。"""
    if not np.isfinite(z):
        return "nan"
    return f"{z:.2f}" if abs(z) < 1e4 else f"{z:.1e}"


def _fmt_num(v: float) -> str:
    """数值显示：绝对值不小于 1e-3 且小于 1e5 时用四位小数，其余用四位有效数字，小量不会显示成 0.0000。"""
    return f"{v:.4f}" if 1e-3 <= abs(v) < 1e5 else f"{v:.4g}"


def _fmt_legend(v: float) -> str:
    """图例均值显示：绝对值小于 1e5 用三位小数，其余用三位有效数字，避免极端量级把图例撑到数千像素。"""
    return f"{v:.3f}" if abs(v) < 1e5 else f"{v:.3g}"


def _estimator_rows(results: Sequence[PIMCResult], exact: ExactDiscrete) -> List[Tuple[str, ...]]:
    """组装估计量对照表：均值、朴素 SE、误差（单链 分块平均平台 SE / 多链链间SE）、
    tau_int、N_eff、逐样本sd、精确参考值；多链另插 z=(均值−精确值)/链间SE 列（单链无 t 判据，不列 z）。
    z 仅在链间SE=0 或第 1 链 τ=nan（零方差、采样轮数不足或数值退化）时记 nan：链间SE 的有效性取决于链数与链均值独立性，
    与第 1 链 N_eff 无关，故短采样但 τ 有限时同样给 z。扫描表口径不同（按 N_eff<100 记 nan，见 scan_convergence）。"""
    first = results[0]
    n_chains = len(results)
    rows: List[Tuple[str, ...]] = []
    for name, attr, exact_value in (("E_vir", "e_vir", exact.e_vir),
                                    ("E_conf", "e_conf", exact.e_conf),
                                    ("E_naive", "e_naive", exact.e_naive)):
        y = getattr(first, attr)
        tau = autocorrelation_time(y)
        n_eff = effective_sample_size(len(y), tau)
        if n_chains > 1:
            summary = summarize_chains(results, attr)
            mean, err = summary["mean"], summary["se"]
        else:
            mean = float(y.mean())
            err = blocking_platform_se(y)
        base = (name, _fmt_num(mean), _fmt_num(naive_se(y)), _fmt_num(err))
        sd = float(y.std(ddof=1)) if len(y) >= 2 else float("nan")
        tail = (f"{tau:.1f}", f"{n_eff:.0f}",
                _fmt_num(sd), _fmt_num(exact_value))
        if n_chains > 1:
            z = (mean - exact_value) / err if err > 0 else float("nan")
            if np.isnan(tau):  # τ=nan（零方差/采样轮数不足/数值退化）：链间SE 不可信，z 记 nan（τ 有限的短采样同样给 z）
                z = float("nan")
            rows.append(base + (_fmt_z(z),) + tail)
        else:
            rows.append(base + tail)
    return rows


def t_critical_975(df: int) -> float:
    """t 分布双侧 95% 临界值 t_{0.975,df}（df≤40 查表，避免引入 scipy 依赖；
    df>40 用 Cornish-Fisher 渐近展开，df=41 处与真值差 <1e-4）。"""
    table = (12.706, 4.303, 3.182, 2.776, 2.571, 2.447, 2.365, 2.306, 2.262, 2.228,
             2.201, 2.179, 2.160, 2.145, 2.131, 2.120, 2.110, 2.101, 2.093, 2.086,
             2.080, 2.074, 2.069, 2.064, 2.060, 2.056, 2.052, 2.048, 2.045, 2.042,
             2.040, 2.037, 2.035, 2.032, 2.030, 2.028, 2.026, 2.024, 2.023, 2.021)
    if df < 1:
        return float("nan")
    if df <= len(table):
        return table[df - 1]
    z = 1.959963985
    return z + (z ** 3 + z) / (4 * df) + (5 * z ** 5 + 16 * z ** 3 + 3 * z) / (96 * df ** 2)


def format_scan_table(records: Sequence[dict]) -> str:
    """N 收敛扫描表的唯一格式化入口（CLI 与 GUI 共用，避免口径漂移）。"""
    lines = [pad("N", 5) + pad("dtau", 9) + pad("PIMC", 10) + pad("误差", 10)
             + pad("精确值", 10) + pad("z", 8) + pad("接受率", 9)
             + pad("tau_int", 9) + pad("N_eff", 8)]
    for r in records:
        lines.append(f"{int(r['N']):>5}{_fmt_num(r['dtau']):>9}{_fmt_num(r['mean']):>10}"
                     f"{_fmt_num(r['err']):>10}{_fmt_num(r['exact']):>10}{_fmt_z(r['z']):>8}"
                     f"{r['accept']:>9.3f}{r['tau_int']:>9.1f}{r['n_eff']:>8.0f}")
    n_chains = records[0].get("n_chains", SCAN_N_CHAINS) if records else SCAN_N_CHAINS
    if n_chains > 1:
        lines.append("注：扫描表 tau_int / N_eff 取自第 1 条链；误差棒为链间SE。")
        df = n_chains - 1
        lines.append(f"注：z 的自由度 df={df}，t_0.975,{df}={t_critical_975(df):.2f}；"
                     "|z| 小于该临界值才称与精确离散解一致。")
        if any(not np.isfinite(r["z"]) for r in records):
            lines.append("注：N_eff<100（含 τ=nan）或链间SE=0 的点 z 记 nan（统计退化，不做 t 判别）。")
    else:
        lines.append("注：扫描表 tau_int / N_eff 取自第 1 条链；误差棒为该链 分块平均平台 SE"
                     "（单链无链间自由度，不做 t 判别）。")
        if any(not np.isfinite(r["z"]) for r in records):
            lines.append("注：N_eff<100（含 τ=nan）或 分块平均平台 SE=0 的点 z 记 nan（统计退化）。")
    return "\n".join(lines)


def print_report(results: Sequence[PIMCResult], exact: ExactDiscrete,
                 *, thermal: int, samples: int, stream: Optional[TextIO] = None) -> None:
    """打印运行参数、估计量对照表与诊断信息。stream 缺省为 sys.stdout。"""
    print = functools.partial(builtins.print, file=stream if stream is not None else sys.stdout)
    first = results[0]
    n_chains = len(results)
    print("=" * 78)
    print("PIMC 一维量子谐振子 —— 运行报告")
    print("=" * 78)
    print(f"N = {first.n_beads}   beta = {first.beta}   dtau = {_fmt_num(first.dtau)}   "
          f"omega = {first.omega}")
    print(f"delta = {first.delta}   shift_step = {first.shift_step}")
    print(f"热化轮数 = {thermal}   采样轮数 = {samples}   链数 = {n_chains}   "
          f"起始种子 = {first.seed}")
    print(f"单珠更新接受率  : {np.mean([r.accept_local for r in results]):.3f}")
    print(f"整体平移接受率  : {np.mean([r.accept_shift for r in results]):.3f}")

    print("-" * 78)
    err_label = "链间SE" if n_chains > 1 else "分块平均SE"
    # 全左对齐、列宽=max(表头,数值)显示宽+2：表头落在对应数值正上方
    header = ["估计量", "均值", "朴素SE", err_label]
    if n_chains > 1:
        header.append("z")
    header += ["tau_int", "N_eff", "逐样本sd", "精确值"]
    table = [header]
    table += [list(row) for row in _estimator_rows(results, exact)]
    widths = [max(_disp_width(cell) for cell in col) + 2 for col in zip(*table)]
    for cells in table:
        print("".join(pad(cell, w, "<") for cell, w in zip(cells, widths)).rstrip())
    print(f"连续极限 E=(omega/2)coth(beta*omega/2) = {_fmt_num(exact_continuum(first.beta, first.omega))}"
          f"   (基态能量 omega/2 = {_fmt_num(0.5 * first.omega)})")
    print("注：精确值列为精确离散解；逐样本sd 取自第 1 条链。")
    bs, se_values = blocking_se(first.e_vir)
    tau_vir = autocorrelation_time(first.e_vir)
    degenerate = bool(np.isnan(tau_vir))  # 零方差或样本不足：链冻结、采样轮数不足或数值退化，tau_int / N_eff 无定义
    if n_chains > 1:
        print("注：朴素SE / tau_int / N_eff 取自第 1 条链，均值与链间SE 由全部链合并得到；"
              "单链 tau_int 自身约 ±30% 涨落，N_eff 同量级不确定。")
        df = n_chains - 1
        print(f"注：链间SE 自由度 df={df}，t_0.975,{df}={t_critical_975(df):.2f}；"
              "|z| 小于该临界值才称与精确值一致（df>40 由渐近展开计算）。")
        if any(row[4] == "nan" for row in table[1:]):  # z 列（多链第 5 列）出现 nan
            print("注：链间SE=0 或第 1 链 τ=nan（零方差、采样轮数不足或数值退化）的估计量 z 记 nan，不做 t 判别。")
    elif se_values.size:
        if degenerate:
            print(f"注：单链误差取 分块平均末 {min(4, se_values.size)} 级最大值；"
                  "tau_int 无定义（见下方警告），交叉核对不适用。")
        else:
            nb = len(first.e_vir) // int(bs[-1])
            err_vir = blocking_platform_se(first.e_vir, se_values)
            cross = float(first.e_vir.std(ddof=1)) * np.sqrt(2.0 * tau_vir / len(first.e_vir))
            bias = 100.0 * (err_vir / cross - 1.0) if cross > 0 else float("nan")
            print(f"注：单链误差取 分块平均末 {min(4, se_values.size)} 级最大值，避免末级噪声低估；"
                  f"末级 b={int(bs[-1])}、块数={nb}，SE 自身相对噪声约 ±{100.0 / np.sqrt(2 * (nb - 1)):.0f}%；"
                  f"交叉核对 sd*sqrt(2*tau_int/n)={_fmt_num(cross)}（tau_int 自身约 ±30% 涨落），"
                  f"分块平均末 {min(4, se_values.size)} 级最大值较其偏 {bias:+.0f}%。"
                  "偏差符号不固定，小样本时可偏低。")

    print("-" * 78)
    x2_mean = float(np.mean([r.e_vir.mean() for r in results]) / first.omega ** 2)
    print(f"<x^2> 均值      : {_fmt_num(x2_mean)}   (精确离散 {exact.x2:.4g}, "
          f"连续极限 {exact_continuum(first.beta, first.omega) / first.omega ** 2:.5g})")
    print(f"恒等式 T+V      : 精确离散值 {exact.e_naive:.6f} = 1/(2 dtau) = "
          f"{1.0 / (2.0 * first.dtau):.6f}  (与 omega 无关)")

    x2_ratio = x2_mean / exact.x2 if exact.x2 > 0 else float("nan")
    if not (0.5 <= x2_ratio <= 2.0):
        print(f"[警告] 实测 <x^2>={x2_mean:.4g} 与精确离散值 {exact.x2:.4g} 之比 {x2_ratio:.3g} 超出 [0.5,2]："
              "采样未达到所需位形宽度，常见于 ω 或 β 极小、链冻结或采样轮数不足，结果与误差棒不可信。")

    if degenerate:
        if len(first.e_vir) < 2:
            cause = "采样轮数不足"
        elif first.accept_local < 0.05:
            cause = "链冻结"
        else:
            cause = "数值退化"
        msg = (f"[警告] 第 1 链 E_vir 逐样本方差为 0 或无定义（{cause}）：tau_int / N_eff 无定义，"
               "分块平均平台判据与图 1 块长判据不适用，单链误差棒不可信。")
        if n_chains > 1:
            msg += "本报告误差为链间SE；各链统计同样退化时链间SE 亦不可信。"
        print(msg)
    elif se_values.size < 4:
        msg = (f"[提示] 分块平均仅 {se_values.size} 级（判据需 ≥4 级，即 n≥64），平台判据不可用；"
               "单链误差棒可能显著低估。")
        if n_chains > 1:
            msg += "本报告误差为链间SE，本提示仅针对第 1 条链的 分块平均曲线。"
        else:
            msg += "建议增大采样量或使用 --chains。"
        print(msg)
    elif not blocking_plateau_reached(bs, se_values, len(first.e_vir)):
        msg = (f"[提示] 分块平均标准误在最后 {min(4, se_values.size)} 级仍超出块数噪声容差"
               f"（末级 b={int(bs[-1])}、块数={len(first.e_vir) // int(bs[-1])}），平台可能未到达；"
               f"单链取末 {min(4, se_values.size)} 级最大值仍可能低估渐近值。")
        if n_chains > 1:
            msg += "本报告误差为链间SE，本提示仅针对第 1 条链的 分块平均曲线。"
        else:
            msg += "建议增大采样量或使用 --chains。"
        print(msg)
    n_eff_vir = effective_sample_size(len(first.e_vir), tau_vir)
    if not degenerate and n_eff_vir < 100:
        msg = (f"[提示] 第 1 链 E_vir 有效样本量 N_eff≈{n_eff_vir:.0f} < 100，"
               "分块平均平台 SE 可能偏低 20%–70%")
        if len(first.e_vir) / tau_vir < 100:
            msg += "，且 n/tau_int < 100，tau_int 自身亦不可靠"
        if n_chains > 1:
            msg += "。本报告误差为链间SE，本提示仅针对第 1 条链的诊断量。"
        else:
            msg += "。建议增大采样量或使用 --chains。"
        print(msg)
    if not degenerate:
        n_blocks = _hist_n_blocks(len(first.e_vir), tau_vir)
        block_len = len(first.e_vir) // n_blocks
        tau_unreliable = len(first.e_vir) / tau_vir < 100
        if block_len < 20 * tau_vir:
            msg = (f"[提示] 图 1 直方图块长 {block_len} 未达判据 ≳20τ_int≈{20 * tau_vir:.0f}，"
                   "块均值可能仍相关，误差棒可能低估")
            if tau_unreliable:
                msg += "；且 n/tau_int < 100，τ 估计自身不可靠"
            print(msg + "。")
        elif tau_unreliable:
            print(f"[提示] 图 1 直方图块长 {block_len} 已达判据 ≳20τ_int≈{20 * tau_vir:.0f}，"
                  "但 n/tau_int < 100，τ 估计自身不可靠，块长判据无法确认，误差棒可能低估。")
    if n_chains > 1:
        for name, attr in (("E_vir", "e_vir"), ("E_conf", "e_conf"), ("E_naive", "e_naive")):
            summary = summarize_chains(results, attr)
            print(f"[多链] {name:<8} 链均值 = {_fmt_num(summary['mean'])}  "
                  f"链间 sd = {_fmt_num(summary['sd'])}  链均值 SE = {_fmt_num(summary['se'])}")
    print("=" * 78)


# ---- 八、正确性自检 ----
def self_test(verbose: bool = True) -> bool:
    """快速自检：解析恒等式 + 采样结果与精确离散解的一致性。"""
    ok = True

    def check(name: str, passed: bool, detail: str = "") -> None:
        nonlocal ok
        ok = ok and passed
        if verbose:
            print(f"[{'PASS' if passed else 'FAIL'}] {name}" + (f"  {detail}" if detail else ""))

    # 1) 恒等式 T + V = 1/(2 dtau)，且与 omega 无关
    for omega in (0.5, 1.0, 2.0):
        ex = exact_discrete(40, 10.0, omega)
        target = 1.0 / (2.0 * 10.0 / 40)
        check(f"T+V == 1/(2 dtau)  (omega={omega})",
              abs(ex.e_naive - target) < 1e-10, f"{ex.e_naive:.10f}")

    # 2) E_conf 与 E_vir 的期望值严格相等
    ex = exact_discrete(40, 10.0, 1.0)
    check("E_conf == E_vir (exact)", abs(ex.e_conf - ex.e_vir) < 1e-12,
          f"{ex.e_conf:.10f} vs {ex.e_vir:.10f}")

    # 3) 大 N 时精确离散解趋于有限温度连续极限
    ex_large = exact_discrete(400, 10.0, 1.0)
    continuum = exact_continuum(10.0, 1.0)
    check("exact discrete -> continuum", abs(ex_large.e_vir - continuum) < 1e-3,
          f"{ex_large.e_vir:.6f} vs {continuum:.6f}")

    # 4) 采样结果与精确离散解在统计误差内一致
    n_beads, beta = 8, 10.0
    results = run_chains(4, n_beads, beta, DELTA_DEFAULT, 600, 4000, seed=12345,
                         shift_step=SHIFT_STEP_DEFAULT, record_paths=False)
    summary = summarize_chains(results, "e_vir")
    exact = exact_discrete(n_beads, beta)
    deviation = abs(summary["mean"] - exact.e_vir)
    check("MC vs exact discrete (4 chains, N=8)",
          deviation < 4.0 * summary["se"],
          f"mean={summary['mean']:.4f} exact={exact.e_vir:.4f} se={summary['se']:.4f}")

    # 5) 接受率落在合理区间
    accept = float(np.mean([r.accept_local for r in results]))
    check("local acceptance in (0.2, 0.95)", 0.2 < accept < 0.95, f"{accept:.3f}")

    if verbose:
        print("自检结果：" + ("全部通过" if ok else "存在失败项"))
    return ok


# ---- 九、命令行入口 ----
def _display_outdir(path: str) -> str:
    """提示用相对路径显示（统一正斜杠）；实际读写仍用原值，保持与 cwd 无关的绝对默认。"""
    try:
        rel = os.path.relpath(path, os.getcwd())
    except ValueError:
        return path
    return rel.replace(os.sep, "/")


def _wizard_skip_detail(args: argparse.Namespace) -> str:
    """向导跳过时回显沿用的链数、诊断图、输出目录与 N 扫描。"""
    return (f"链数 {args.chains}、诊断图 {'开' if args.diag else '关'}、"
            f"输出目录 {_display_outdir(args.outdir)}、N 扫描 {'开' if not args.no_convergence else '关'}")


def _ask(label: str, default, cast, check, hint: str = "", range_text: str = "", display=None):
    """逐项提问：回车采用提示值；解析失败或越界则重问（越界时附允许范围）；输入流结束时抛 EOFError，由调用方整体退出向导。
    display 仅改变提示中显示的默认值文本，不影响实际返回值。"""
    shown = default if display is None else display
    tip = f"[{shown}]" + (f"（{hint}）" if hint else "")
    while True:
        raw = input(f"{label} {tip}：").strip()
        if not raw:
            return default
        try:
            value = cast(raw)
        except ValueError:
            print(f"  无法解析 {raw!r}，请重新输入。")
            continue
        if not check(value):
            scope = f"（{range_text}）" if range_text else ""
            print(f"  取值 {raw} 超出允许范围{scope}，请重新输入。")
            continue
        return value


def _ask_yes_no(label: str, default: bool, hint: str = "") -> bool:
    tip = f"[{'y' if default else 'n'}]" + (f"（{hint}）" if hint else "")
    while True:
        raw = input(f"{label} {tip}：").strip().lower()
        if not raw:
            return default
        if raw in ("y", "yes", "是"):
            return True
        if raw in ("n", "no", "否"):
            return False
        print("  请输入 y 或 n。")


def interactive_setup(args: argparse.Namespace,
                      chains_explicit: bool = False) -> argparse.Namespace:
    """交互式参数向导：提示值取命令行已给值，未给者用推荐展示口径，回车沿用；--interactive 强制进入。"""
    chains_prompt = args.chains if chains_explicit else CHAINS_REPORT
    all_report = (args.beta == BETA_DEFAULT and args.beads == N_DEFAULT
                  and args.delta == DELTA_DEFAULT and args.shift_step == SHIFT_STEP_DEFAULT
                  and args.thermal == N_THERMAL_DEFAULT and args.samples == N_SAMPLE_DEFAULT
                  and args.seed == SEED_DEFAULT and chains_prompt == CHAINS_REPORT)
    print("=" * 78)
    if all_report:
        print("PIMC 交互式参数设置：回车采用提示值，提示值即推荐展示口径")
    else:
        print("PIMC 交互式参数设置：回车采用提示值；提示值为命令行已给值，未给者为推荐展示口径")
    print("说明：Δτ = β/N 为派生量、omega 沿用 --omega（默认 1），均不提问；")
    print("      接受率由步长与 beta、N 决定，是实测输出量，运行后报告实测值并在偏离合理区间时给出步长建议。")
    print("=" * 78)
    args.beta = _ask("温度倒数 beta", args.beta, float, lambda v: 0 < v < float("inf"),
                     "beta*omega 远大于 1 时采样逼近基态", "有限正数")
    args.beads = _ask("珠数 N（时间切片数）", args.beads, int, lambda v: v >= MIN_BEADS,
                      f"时间片加密程度；须 ≥{MIN_BEADS}，N=1 时环聚合物退化、动能项恒 0",
                      f"≥{MIN_BEADS} 的整数")
    print(f"  → 派生虚时间步 Δτ = β/N = {args.beta / args.beads:.4f}（离散化粒度）")
    args.delta = _ask("试探位移 delta", args.delta, float, lambda v: 0 < v < float("inf"),
                      "单点更新步长，接受率宜落在 40%–60%", "有限正数")
    args.shift_step = _ask("整体平移步长", args.shift_step, float, lambda v: 0 < v < float("inf"),
                           "高斯标准差，只加速质心 k=0 模扩散；接受率宜落在 30%–80%", "有限正数")
    args.thermal = _ask("热化轮数", args.thermal, int, lambda v: v >= 0,
                        "每轮 N 次单珠更新 + 1 次整体平移；图 6 平滑需 ≥20", "≥0 的整数")
    args.samples = _ask("采样轮数", args.samples, int, lambda v: v >= MIN_SAMPLES,
                        f"每轮记录一次位形与三个估计量；下限 {MIN_SAMPLES} 为图 3 移动平均窗口所需；分块平均平台判据需 n≥64",
                        f"≥{MIN_SAMPLES} 的整数")
    args.chains = _ask("独立链数", chains_prompt,
                       int, lambda v: v >= 1, "大于 1 时给出链间标准误", "≥1 的整数")
    args.seed = _ask("起始随机种子", args.seed, int, lambda v: v >= 0,
                     "各链依次用 seed 到 seed+链数-1，固定种子可复现", "≥0 的整数")
    args.diag = _ask_yes_no("输出分块曲线与热化诊断图（--diag）", True)
    args.no_convergence = not _ask_yes_no(
        "运行 N 收敛扫描", not args.no_convergence,
        f"固定 {SCAN_N_CHAINS} 链 × {SCAN_N_SAMPLE} 轮、热化 {SCAN_N_THERMAL}、种子 {SCAN_SEED}；β、δ、平移步长、ω 沿用上面设定")
    outdir_default = getattr(args, "outdir", OUTDIR_DEFAULT)
    args.outdir = _ask("图片输出目录", outdir_default, str, lambda v: bool(v),
                       display=_display_outdir(outdir_default))
    args.no_show = not _ask_yes_no("运行结束后弹窗显示图片", not args.no_show)
    return args


def acceptance_advice(results: List[PIMCResult], stream: Optional[TextIO] = None) -> None:
    """接受率是输出量：偏离经验区间时给出步长调整方向；单珠接受率极低时警告链冻结。"""
    print = functools.partial(builtins.print, file=stream if stream is not None else sys.stdout)
    local = float(np.mean([r.accept_local for r in results]))
    shift = float(np.mean([r.accept_shift for r in results]))
    if local < 0.05:
        print(f"[警告] 单珠接受率 {local:.3f} < 0.05：链几乎冻结，结果可能严重偏离精确值且误差棒不可信；"
              "首选减小 delta（不改变物理设定）；增大 Δτ 也能解冻，但增大 beta 会改变温度、"
              "减小 beads 会增大离散化误差。")
    elif not 0.4 <= local <= 0.6:
        direction = "增大" if local > 0.6 else "减小"
        print(f"[建议] 单珠接受率 {local:.3f} 偏离 40%–60%："
              f"建议{direction}试探位移 delta 后重跑。")
    if not 0.3 <= shift <= 0.8:
        direction = "增大" if shift > 0.8 else "减小"
        print(f"[建议] 整体平移接受率 {shift:.3f} 偏离 30%–80%："
              f"建议{direction}整体平移步长后重跑。")


def build_parser() -> argparse.ArgumentParser:
    parser = argparse.ArgumentParser(
        description="PIMC 一维量子谐振子数值模拟",
        epilog=(f"N 收敛扫描仅固定链数、热化、采样与种子：{SCAN_N_CHAINS} 链 × {SCAN_N_SAMPLE} 轮"
                f"（热化 {SCAN_N_THERMAL}）、种子 {SCAN_SEED}，"
                "不受 --chains / --samples / --thermal / --seed 影响；β、δ、整体平移步长、ω 沿用主运行设定；"
                "扫描表 tau_int / N_eff 取自第 1 条链。"),
        formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--beads", type=int, default=N_DEFAULT, help=f"珠数 N（时间切片数，≥{MIN_BEADS}）")
    parser.add_argument("--beta", type=float, default=BETA_DEFAULT, help="温度倒数 beta")
    parser.add_argument("--omega", type=float, default=OMEGA_DEFAULT, help="角频率 omega")
    parser.add_argument("--delta", type=float, default=DELTA_DEFAULT,
                        help="单珠更新步长（试探位移半宽）")
    parser.add_argument("--shift-step", type=float, default=SHIFT_STEP_DEFAULT,
                        help="整体平移步长（高斯标准差）")
    parser.add_argument("--thermal", type=int, default=N_THERMAL_DEFAULT, help="热化轮数")
    parser.add_argument("--samples", type=int, default=N_SAMPLE_DEFAULT, help=f"采样轮数（≥{MIN_SAMPLES}）")
    parser.add_argument("--seed", type=int, default=SEED_DEFAULT, help="起始随机种子")
    parser.add_argument("--chains", type=int, default=argparse.SUPPRESS,
                        help="独立链条数，>1 时给出链间误差，默认 1")
    parser.add_argument("--outdir", default=argparse.SUPPRESS,
                        help="图片输出目录（默认 pimc_output，运行产物不入库）")
    parser.add_argument("--no-convergence", action="store_true", help="跳过 N 收敛扫描（更快）")
    parser.add_argument("--diag", action="store_true", help="额外输出分块曲线与热化诊断图")
    parser.add_argument("--selftest", action="store_true", help="只运行正确性自检后退出")
    parser.add_argument("--no-show", action="store_true", help="使用 Agg 后端，不弹窗")
    parser.add_argument("--interactive", action="store_true",
                        help="强制进入交互式参数向导（不带任何参数运行时默认进入；提示值取命令行已给值）")
    return parser


def main(argv: Optional[Sequence[str]] = None) -> int:
    # 统一 UTF-8 输出，避免 Windows GBK 控制台/重定向文件出现乱码或编码不一致
    for stream in (sys.stdout, sys.stderr):
        if hasattr(stream, "reconfigure"):
            stream.reconfigure(encoding="utf-8", errors="replace")
    argv_list = sys.argv[1:] if argv is None else list(argv)
    args = build_parser().parse_args(argv)
    chains_explicit = hasattr(args, "chains")
    if not chains_explicit:
        args.chains = 1
    if not hasattr(args, "outdir"):
        args.outdir = OUTDIR_DEFAULT
    want_wizard = (args.interactive or not argv_list) and not args.selftest
    used_wizard = want_wizard and sys.stdin is not None and sys.stdin.isatty()
    if want_wizard and not used_wizard:
        detail = _wizard_skip_detail(args)
        msg = f"[提示] stdin 非 TTY，跳过参数向导，沿用命令行/默认参数（{detail}）。"
        if not argv_list:
            msg += (f" 如需采用推荐展示口径（{CHAINS_REPORT} 链 × {N_SAMPLE_DEFAULT} 轮）："
                    f"python pimc_harmonic.py --no-show --diag "
                    f"--chains {CHAINS_REPORT} --outdir pimc_output")
        print(msg)
    if used_wizard:
        saved = argparse.Namespace(**vars(args))
        try:
            args = interactive_setup(args, chains_explicit)
        except KeyboardInterrupt:
            print("\n[中断] 已退出参数向导。")
            return 130
        except EOFError:
            args = saved
            detail = _wizard_skip_detail(args)
            print(f"[提示] 输入流结束（非交互），跳过参数向导，沿用命令行/默认参数（{detail}）。")
    _select_backend(args.no_show)

    if args.selftest:
        return 0 if self_test() else 1

    if args.beads < MIN_BEADS:
        raise SystemExit(f"--beads 必须 >= {MIN_BEADS}（N=1 时环聚合物退化，动能项恒 0）")
    if args.samples < MIN_SAMPLES:
        raise SystemExit(f"--samples 必须 >= {MIN_SAMPLES}：图 3 移动平均窗口所需；分块平均平台判据需 n≥64")
    if args.chains < 1:
        raise SystemExit("--chains 必须 >= 1")
    if args.thermal < 0:
        raise SystemExit("--thermal 必须 >= 0")
    if args.seed < 0:
        raise SystemExit("--seed 必须 >= 0")
    if not (0 < args.beta < float("inf")) or not (0 < args.omega < float("inf")):
        raise SystemExit("--beta 与 --omega 必须为有限正数")
    scan_on = not args.no_convergence
    n_max = max(args.beads, max(SCAN_NS)) if scan_on else args.beads
    dtau_min = args.beta / n_max
    d2, w2 = dtau_min * dtau_min, args.omega * args.omega
    bw2 = args.beta * args.omega * args.omega
    # Δτ<1e-5 时单珠试探位移 δ 对应的作用量变化 ~δ²/Δτ 极大，先把相邻珠子挤塌，随后单珠更新几乎全被拒，链的内部形状冻住，采样不可用
    # Δτ≲1e-80 时估计量方差（∝Δτ⁻⁴）溢出为 inf，≲1e-158 时进一步变为 nan。阈值取 Δτ²≥1e-10，即 Δτ≥1e-5。
    # 开启扫描时按最大 N（含 SCAN_NS）校验，避免主运行通过却在扫描最大 N 处崩；ω 不设下限。
    # βω² 阈值 1e-308 针对 σ=1/√(2ω·tanh(βω/2)) 的 1/x 溢出。
    if (d2 < 1e-10 or bw2 < 1e-308
            or not all(np.isfinite(v) for v in (d2, w2, bw2))):
        # 仅当扫描把 N 抬得比主运行更大、Δτ 确为约束、且主运行自身 Δτ 达标时，--no-convergence 才是有效逃生口
        scan_note = (f"；开启 N 扫描时按最大 N={max(SCAN_NS)} 计算，仅需主运行可加 --no-convergence"
                     if scan_on and d2 < 1e-10 and max(SCAN_NS) > args.beads
                     and args.beta / args.beads >= 1e-5 else "")
        raise SystemExit(f"--beta / --omega 超出可靠范围：Δτ 需 ≥1e-5{scan_note}。"
                         "Δτ 过小则链塌缩后冻结、统计量出 inf/nan；或下溢/上溢、"
                         "βω² 过小使密度宽度 σ=1/√(2ω·tanh(βω/2)) 不可表示。请调整 beta / omega / beads")
    if not (0 < args.delta < float("inf")) or not (0 < args.shift_step < float("inf")):
        raise SystemExit("--delta 与 --shift-step 必须为有限正数")
    if os.path.exists(args.outdir) and not os.path.isdir(args.outdir):
        raise SystemExit(f"--outdir 已存在但不是目录：{args.outdir}")

    # 入口守卫的 βω²≥1e-308 只保证 σ 可表示，但精确离散解 k=0 模 1/λ₀=N/(βω²) 需更大 βω²；
    # 采样前对各 N 预试算，把 βω² 落在 [1e-308, 5.6e-309·N) 内的溢出提前到采样之前干净退出，避免白跑采样与扫描。
    for n in sorted({args.beads} | (set(SCAN_NS) if scan_on else set())):
        try:
            with np.errstate(over="ignore", invalid="ignore"):
                exact_discrete(n, args.beta, args.omega)
        except ValueError as e:
            raise SystemExit(f"参数超出可靠范围（N={n}）：{e}")

    est = peak_bytes(args.chains, args.beads, args.thermal, args.samples, diag=args.diag)
    if est > (1 << 30):
        print(f"[警告] 位形与估计量序列峰值约需 {est / 2**30:.1f} GB 内存，"
              "可能换页卡顿甚至运行失败；将继续运行。")

    written: List[str] = []
    try:
        print("正在采样 ……")
        results = run_chains(args.chains, args.beads, args.beta, args.delta, args.thermal,
                             args.samples, seed=args.seed, omega=args.omega,
                             shift_step=args.shift_step, record_thermal=args.diag)
        exact = exact_discrete(args.beads, args.beta, args.omega)
        print_report(results, exact, thermal=args.thermal, samples=args.samples)
        acceptance_advice(results)

        first = results[0]
        if first.samples is not None:
            written.append(plot_position_distribution(results, args.outdir))
            written.append(plot_paths(first, args.outdir))
        written.append(plot_energy_estimators(first, args.outdir, exact))

        if not args.no_convergence:
            print("正在做 N 收敛扫描（较慢，可用 --no-convergence 跳过）……")
            path, records = plot_convergence(
                args.outdir, beta=args.beta, delta=args.delta, omega=args.omega,
                shift_step=args.shift_step)
            written.append(path)
            print(format_scan_table(records))

        if args.diag:
            written.append(plot_blocking_curve(
                {"E_vir": first.e_vir, "E_conf": first.e_conf, "E_naive": first.e_naive},
                args.outdir))
            if all(r.thermal_x2 is not None and r.thermal_x2.size for r in results):
                written.append(plot_thermalization(results, args.outdir))
            else:
                print("[提示] 热化轮数为 0，无热化数据，跳过图 6。")
    except KeyboardInterrupt:
        print("\n[中断] 收到 Ctrl+C，已停止。")
        if written:
            print("中断前已写出的文件：")
            for path in written:
                print(f"  {path}")
        else:
            print("中断前尚未写出任何文件。")
        return 130
    except MemoryError:
        raise SystemExit("内存不足：请减小 --beads 或 --samples")
    except OSError as e:
        raise SystemExit(str(e))

    print("已输出文件：")
    for path in written:
        print(f"  {path}")

    if not args.no_show:
        try:
            plt.show()
        except KeyboardInterrupt:
            print("[中断] 已关闭图形窗口。")
            return 130
    return 0


if __name__ == "__main__":
    sys.exit(main())