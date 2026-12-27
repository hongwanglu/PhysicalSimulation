# 拉杆行李箱为什么会摇倒：模型与计算代码

两轮拉杆箱被拖着走时，一只轮子被颠起后会左右摇摆，有时越摇越大直至翻倒。本目录包含三维刚体模型、轮地接触与冲击模型、摩擦和转弯扩展、研究脚本、出图脚本以及单元测试。计算结果和推导笔记不随代码提交，需要按脚本重新生成。

## 目录

| 路径 | 内容 |
|---|---|
| `suitcase/` | 模型包。`derive.py` 用 SymPy 推导运动方程并生成 `_generated.py`。`sim.py` 是纯滚动模型。`newmodel.py` 是带摩擦、横滑、腾空、转弯参考系和翻倒判定的扩展模型。`impact_new.py`、`contact.py` 提供带摩擦的冲击与接触模型。`poincare.py` 提供 Poincaré 截面、周期轨道与延拓。`fast.py`、`nbint.py`、`nbseg.py`、`newmodel_nb.py` 提供 Numba 编译版积分器 |
| `scripts/` | 分岔图和偏载周期轨道研究脚本 |
| `studies/` | 线性化、装箱、偏载、转弯和摩擦研究脚本 |
| `figures/` | 论文各图的出图脚本。运行前需要先生成所需数据 |
| `tests/` | 单元测试与回归测试 |
| `run_all.sh` | 从零重算全部数据并出图 |

## 环境

用 [uv](https://docs.astral.sh/uv/) 管理，Python 3.14，界面使用 PySide6。装箱程序另需 Node.js。

```sh
uv sync
uv run pytest
uv run python -m suitcase.gui
```

图形界面用于快速运行单次结局判定。批量研究、出图和完整复算仍使用原有脚本与 `run_all.sh`。

出图脚本和研究脚本会将新生成的数据写入 `results/`。该目录是本地生成目录，不属于当前代码提交。

## 无量纲约定

长度单位为 l/2，时间单位为 √(l/2g)，代码中 l = 2、g = 1、V = Fr，其中 Fr = V√(2/(g l))。

## 许可

代码以 GPL-3.0-or-later 发布，见 `LICENSE`。
