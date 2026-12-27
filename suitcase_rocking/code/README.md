# 拉杆行李箱为什么会摇倒：模型、判据与装箱（论文配套代码）

两轮拉杆箱被拖着走时，一只轮子被颠起后会左右摇摆，有时越摇越大直至翻倒。本仓库是论文的全部计算代码和数据：三维刚体模型、复现

> S. Facchini, K. Sekimoto, S. Courrech du Pont, *The rocking motion of a suitcase*, Proc. R. Soc. A **473**, 20170076 (2017). doi:[10.1098/rspa.2017.0076](https://doi.org/10.1098/rspa.2017.0076)

（下称"原文"），以及在此基础上的扩展：轮–地摩擦与腾空、一般质量分布、偏载、转弯、线性化起摇判据和装箱。模型推导见 [`模型推导.md`](模型推导.md)。

## 目录

| 路径 | 内容 |
|---|---|
| `suitcase/` | 模型包。`derive.py` 用 SymPy 推导运动方程并生成 `_generated.py`；`sim.py` 原文模型（纯滚动 + ρ 冲击律）；`newmodel.py` 扩展模型（库仑摩擦、粘滞 / 横滑 / 腾空、Painlevé 分类、转弯参考系、翻倒判定）；`impact_new.py`、`contact.py` 带摩擦的冲击律；`poincare.py` Poincaré 截面、周期轨道与延拓；`fast.py`、`nbint.py`、`nbseg.py`、`newmodel_nb.py` Numba 编译版积分器 |
| `scripts/` | 复现原文分岔图（`bif_fr.py`、`bif_from.py`、`plot_bif.py`），沿偏载 dm 延拓周期轨道（`asym.py`） |
| `studies/linear/` | 在直立处线性化的降阶模型，求稳定摇摆门槛 |
| `studies/packing/` | 起摇判据 e_θ > e_c(κ) 的门槛曲线（`ec_kappa.py`、`ec_grid.py`），各种装法的 e_θ、κ、倾覆角与摇摆扫描 |
| `studies/offload/` | 偏载：周期轨道自洽检查、结局图 |
| `studies/turning/`, `studies/turn_offload/` | 转弯：周期轨道、翻倒临界角；转弯与偏载叠加 |
| `studies/friction/` | 不打滑所需的摩擦系数 |
| `studies/packing_guide/` | 装箱指导：任意装法 → 模型参数（`massmodel.py`）、静态倾覆角与势垒解析式（`geom.py`）、完整模型动态修正表（`curves.py`、`dyn_table.py`）、装箱程序（`app/`，node） |
| `figures/` | 论文各图的出图脚本，输出到 `figures/out/`；`orig/` 是原文图 10、12a、13a、13b 的截图，用于逐点读数对比 |
| `results/` | 已算好的数据（pickle / json） |
| `tests/` | 单元测试与回归测试 |
| `run_all.sh` | 从零重算全部数据并出图 |

## 环境

用 [uv](https://docs.astral.sh/uv/) 管理，Python 3.13；装箱程序另需 Node.js。

```sh
uv sync                              # 建 .venv 并安装依赖
uv run pytest                        # 跑测试
uv run python figures/fig_core.py    # 用 results/ 里的数据直接出图
sh run_all.sh                        # 从零重算全部（耗时数小时）
```

出图用宋体和 Times New Roman，系统里没有时 matplotlib 会退回默认字体。

## 图与脚本

| 脚本 | 图 | 数据 |
|---|---|---|
| `figures/sch.py` | 示意图：几何 `n0_geom`、转角 `n1_angles`、接触 `n2_contact`、质量分布 `n3_mass`、转弯 `n4_turn` | — |
| `figures/fig_core.py` | 侧倾角时间历程 `ts`；分岔图读法 `read12`；对原文图 12a `cmp12`、图 13 `exp13`；偏航滞后 `lag`；判据 `ec`；流程 `flow` | `results/bif_*.pkl`、`ec_kappa_grid.pkl`；`lag` 现算 |
| `figures/fig_extend.py` | 三种装法 `pack3`、翻倒的坎 `hump`、偏载结局 `offload`、转弯 `turn`、提前翻倒 `early` | `offload_basin_dm0.05.pkl`、`turn_tip_threshold.pkl`、`guide_dyn_table.pkl` |
| `figures/fig_guide.py` | 装箱热力图 `guide1` | `heat_slices.json` |

## 无量纲约定

长度单位 l/2（半轮距），时间单位 √(l/2g)，所以代码里 l = 2、g = 1、V = Fr，其中 Fr = V√(2/(g l))（与原文相同）。
原文铝框默认取原文图 12、13 的几何：α = 0.92，N_L = 100/13，N_H = 37/13，N_h = 851/260。真实登机箱参数见 `suitcase/newmodel.py` 的 `REAL`。

## 许可

代码以 GPL-3.0-or-later 发布，见 `LICENSE`。版权所有 © 2026 柯叶子鑫、肖宏伟。
`figures/orig/` 中的截图取自原文，版权归原作者与出版方，仅用于对比。
