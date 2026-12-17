# 基于叶素动量理论的旋翼悬停性能计算

本项目实现了一个悬停 BEMT（Blade Element Momentum Theory）求解器，提供 PySide6 图形界面和命令行入口，并用 UIUC 螺旋桨数据库中的 APC 10×7E 几何与静态实验数据完成标定和验证。

求解器与绘图模块保持独立：界面只调用已有的 `src/bemt.py`、`src/experiments.py`、`src/plotting.py`，因此计算结果和图片内容与命令行版本一致。

## 使用 uv（推荐）

项目使用 uv 管理依赖与运行环境，配置文件为 `pyproject.toml`，锁文件为 `uv.lock`。

```bash
uv sync

# 启动 PySide6 图形界面
uv run python -m src.gui

# 批量运行：计算 + 出图 + 保存
uv run python run_all.py --no-show

# 单工况查询
uv run python solve_case.py --rpm 5011

# 单元测试
uv run python -m unittest discover -s tests -v
```

`uv sync` 会创建 `.venv`；后续用 `uv run` 执行即可。

## 不使用 uv 时

```bash
pip install -r requirements.txt
python -m src.gui
python run_all.py
python run_all.py --no-show
python run_all.py --no-plots
python solve_case.py --rpm 5011
python -m unittest discover -s tests -v
```

默认运行 `python run_all.py` 时，8 张图会在计算完成后以图窗形式打开；关闭全部图窗后脚本结束。
没有图形界面的环境使用 `--no-show`。

## PySide6 界面

```bash
uv run python -m src.gui
```

界面功能：

- 输入转速、总距增量、叶素数和求解方法，计算单工况；
- 显示推力、轴功率、扭矩、CT、CP、FM、诱导/型阻功率和迭代步数；
- 一键运行完整标定与批量实验；
- 生成/刷新全部图表；
- 在“图表”页浏览 `figures/` 中的 PNG；
- 打开图表目录。

界面中的图表是 `figures/` 里的 PNG 快照，不重新实现绘图逻辑。完整实验调用的函数与 `run_all.py` 相同，因此结果和出图不变。

## 目录结构

```text
BEMT求解器/
├─ pyproject.toml              # uv 项目配置
├─ uv.lock                     # uv 锁文件
├─ README.md
├─ requirements.txt
├─ run_all.py                  # 命令行一键运行入口
├─ solve_case.py               # 单工况命令行入口
├─ src/
│  ├─ bemt.py                  # BEMT 核心：网格、残差、固定点/牛顿法
│  ├─ calibrate.py             # 两个气动参数的标定
│  ├─ experiments.py           # 转速/桨距/网格/迭代/UIUC 验证实验
│  ├─ uiuc.py                  # 数据读取与误差指标
│  ├─ plotting.py              # 全部图表
│  └─ gui.py                   # PySide6 图形界面
├─ data/
│  ├─ apce_10x7_geom.csv       # UIUC 几何：r/R、c/R、beta
│  ├─ apce_10x7_static.csv     # UIUC 静态：RPM、CT、CP
│  └─ SOURCE.md                # 数据来源与字段说明
├─ tests/
│  └─ test_bemt.py             # 7 个单元测试
└─ docs/
   └─ 代码与图表说明.md         # 逐图说明 + 代码运行链路
```

## 输出

运行 `run_all.py` 或界面中的“一键运行全部实验”后生成：

- `results/`：CSV/JSON 数值结果；
- `figures/`：PNG 图，220 dpi。

主要结果文件：

| 文件 | 内容 |
| --- | --- |
| `results/rpm_sweep.csv` | 1500–6500 r/min 的 T、P、CT、CP、FM |
| `results/pitch_sweep.csv` | 定推力/定转速桨距扫描 |
| `results/grid_convergence.csv` | N=5…640 的网格误差与观测阶 |
| `results/iteration_history.csv` | 固定点/牛顿法的残差历史 |
| `results/iteration_summary.csv` | 迭代步数与残差评估次数 |
| `results/uiuc_validation.csv` | 16 个 UIUC 静态点的实测/预测/误差 |
| `results/blade_loading.csv` | 5011 r/min 的展向分布 |
| `results/summary.json` | 核心结果汇总 |
| `results/error_metrics.json` | 全点与留出集的误差指标 |

主要图：

- 推力—转速：`figures/fig02_thrust_vs_rpm.png`
- 功率—推力：`figures/fig03_power_vs_thrust.png`
- 悬停效率—桨距：`figures/fig04_fm_vs_pitch.png`
- 网格收敛：`figures/fig05_grid_convergence.png`
- 固定点/牛顿法收敛：`figures/fig06_iteration_convergence.png`
- UIUC 的 CT/CP 验证：`figures/fig07_uiuc_ct_cp.png`
- 误差分析：`figures/fig08_error_analysis.png`
- 展向载荷：`figures/fig09_blade_loading.png`

每张图的数据来源、对应函数和关键数字见 `docs/代码与图表说明.md`。

## 模型概要

- 桨叶从 `r/R = 0.15` 到 1.00 离散为 24 个叶素，默认采用向叶尖加密的网格；
- 每个叶素联立叶素推力与环形动量推力，得到关于入流角的非线性方程；
- 包含 Prandtl 叶尖损失，并在牛顿法中解析计算 `dF/dphi`；
- 翼型采用线性升力段 + 双曲正切软失速 + 二次阻力 + 分离阻力项的解析极曲线；
- 固定 `a=6.0`、`alpha0=-2.5°`、`Cd0=0.015`、`alpha_s=12°`、`k_s=1.5`，只标定 `Cl_max` 和 `k`；
- 标定点为 5011 r/min，其余 15 个静态点作为留出验证。

## 主要结果

| 项目 | 结果 |
| --- | --- |
| 设计工况（5011 r/min，原始几何） | 推力 3.809 N，轴功率 39.910 W，CT=0.1071，CP=0.0529，FM=0.5287 |
| 功率构成 | 诱导功率 58.5%，型阻功率 41.5% |
| 定推力 4 N 最优桨距（75% 半径） | 9.74°，6158 r/min，41.30 W，FM=0.5498 |
| 相对原始几何 | FM 提高约 4.0%，功率降低约 3.8% |
| 网格收敛（叶尖加密） | N=40 推力/功率误差 0.022%/0.021%，观测阶 2.06/2.15 |
| 迭代方法（N=24） | 牛顿法 5 步，松弛不动点 31 步 |
| UIUC 留出集（15 点） | CT 4.13%，CP 2.17%，FM 8.40%（MAPE） |

## 数据来源

- UIUC Propeller Database, Volume 1：
  <https://m-selig.ae.illinois.edu/props/volume-1/propDB-volume-1.html>
- APC 10×7E 几何：
  <https://m-selig.ae.illinois.edu/props/volume-1/data/apce_10x7_geom.txt>
- APC 10×7E 静态数据：
  <https://m-selig.ae.illinois.edu/props/volume-1/data/apce_10x7_static_pg0811.txt>

字段和引用见 `data/SOURCE.md`。本项目没有开展新的硬件实验。

## 环境

- Python 3.11+
- NumPy
- Matplotlib（绘图）
- PySide6（图形界面）

核心求解器不依赖 SciPy、GPU 或商业软件。

## 已知限制

- 采用简单 BEMT，忽略尾迹旋流、非均匀入流、叶片干扰和压缩性；
- 翼型系数为常系数，不随当地雷诺数变化；
- 只用一个工况标定两个参数，未做多工况不确定度分析；
- UIUC 静态实验与自由飞行悬停仍存在支架干扰、洞壁/地面效应等差异。
