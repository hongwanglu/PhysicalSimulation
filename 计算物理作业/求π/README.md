# 求 π 的三种级数

题目见 [题目.jpg](题目.jpg)。

## 算法与文件

- `leibniz.py`：π ≈ 4 Σₖ₌₀ᴺ⁻¹ (−1)ᵏ/(2k+1)，利用交错级数计算，误差上界为 4/(2N+1)。
- `euler.py`：π ≈ √(6 Σₖ₌₁ᴺ 1/k²)。题图称作“乘积”，但显示的公式是平方倒数求和（Basel 级数），按公式实现。
- `ramanujan.py`：1/π = √8/9801 Σₖ₌₀∞ (4k)!(1103+26390k)/((k!)⁴396⁴ᵏ)。整数阶乘结合 60 位 Decimal 运算，避免直接浮点阶乘溢出。
- `main.py`：import 三个文件的函数，比较项数、误差与耗时，绘制收敛图。

三个函数文件都可以直接运行，例如 `python3 leibniz.py -n 100000`；完整比较运行 `python3 main.py`。

## 结果分析

Leibniz 和 Euler 的误差均随 N 缓慢下降，量级为 O(1/N)。Euler 结果从下方接近 π。Ramanujan 每增加一项可显著提高精度，4 项的误差小于 10⁻³⁰。比较 Decimal 与双精度算法时，应同时考虑数值精度和计时粒度，短时测量不代表一般性能结论。

`results/convergence.csv` 保存各项数对应的数值、误差和时间；[收敛图](results/convergence.png) 同时展示误差和耗时。π 的高精度参考值写在 `main.py` 中，避免用双精度 `math.pi` 作为高精度算法的精度上限。

自动检查：Leibniz 余项界、Euler 单调逼近及 Ramanujan 精度。
