# 拉杆行李箱摇摆与翻倒动力学

这是一个可复现的计算物理案例，研究两轮拉杆行李箱在拖行过程中的三维摇摆、轮地接触、冲击、摩擦、偏载、转弯、翻倒判据和装箱影响。当前提交只包含源代码、研究脚本、配置文件与测试，不包含计算结果、报告文字或模型推导笔记。

## 目录

- `code/suitcase/` 是模型包，包含纯滚动模型、扩展接触与冲击模型、Poincaré 截面和 Numba 积分器
- `code/studies/` 包含线性化、装箱、偏载、转弯和摩擦研究脚本
- `code/figures/` 包含出图脚本，运行时需要先生成对应数据
- `code/tests/` 提供单元测试和回归测试
- `code/scripts/` 提供分岔与周期轨道研究脚本

## 环境与运行

代码使用 Python 3.14、PySide6 和 uv 管理依赖。进入 `code/` 后运行

```sh
uv sync
uv run pytest
uv run python -m suitcase.gui
```

`suitcase.gui` 提供一个轻量的 PySide6 界面，可输入无量纲速度和初始扰动并运行结局判定。数值模型仍可直接通过 Python API 和研究脚本调用。

各研究脚本和 `run_all.sh` 会重新计算所需数据，完整流程可能需要数小时。生成的数据默认写入 `results/`，该目录被 `.gitignore` 忽略。

## 来源与许可

代码按 GPL-3.0-or-later 发布，详见 `code/LICENSE`。模型来源为

> S. Facchini, K. Sekimoto, S. Courrech du Pont, *The rocking motion of a suitcase*, Proc. R. Soc. A 473, 20170076 (2017). DOI: <https://doi.org/10.1098/rspa.2017.0076>
