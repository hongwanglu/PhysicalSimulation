# 拉杆行李箱摇摆与翻倒动力学

这是一个可复现的计算物理案例，研究两轮拉杆行李箱在拖行过程中的三维摇摆、轮地接触、冲击、摩擦、偏载、转弯、翻倒判据和装箱影响。模型复现 Facchini、Sekimoto 与 Courrech du Pont 在 2017 年发表的 rocking motion 模型，并提供扩展模型、数值结果、测试和推导笔记。

## 目录

- `code/` 是可运行的 Python 包、研究脚本、图脚本、结果数据和回归测试
- `notes/` 是模型推导、方程与代码对照、阶段结果和报告文字版

## 环境与运行

代码使用 Python 3.13 和 uv 管理依赖。进入 `code/` 后运行

```sh
uv sync
uv run pytest
uv run python figures/fig_core.py
```

`run_all.sh` 会从头重算全部数据，耗时可能达到数小时。默认图脚本优先使用 `results/` 中已保存的数据。

## 主要模块

- `code/suitcase/` 提供模型推导、纯滚动模型、扩展接触与冲击模型、Poincaré 截面和 Numba 积分器
- `code/studies/` 包含线性化、装箱、偏载、转弯和摩擦研究
- `code/figures/` 生成论文和报告中的图
- `code/tests/` 提供单元测试和回归测试

## 许可与来源

代码按 GPL-3.0-or-later 发布，详见 `code/LICENSE`。原文模型来源为

> S. Facchini, K. Sekimoto, S. Courrech du Pont, *The rocking motion of a suitcase*, Proc. R. Soc. A 473, 20170076 (2017). DOI: <https://doi.org/10.1098/rspa.2017.0076>

`code/figures/orig/` 中的原文截图只用于结果对照，版权归原作者和出版方。
