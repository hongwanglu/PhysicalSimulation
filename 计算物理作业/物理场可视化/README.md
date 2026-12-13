# 基于 Matplotlib 的物理场可视化

题目见 [题目.jpg](题目.jpg)。运行 `python3 main.py`。

## 模型与图形

选择无量纲高斯势 φ = exp[−(x²+y²)/2] 作为平滑的示范场，对应 E = −∇φ = (xφ,yφ)。该场用于演示绘图方法，不宣称它是某个具体点电荷分布的真空解。

- `plot`：一维高斯势截面。
- `imshow`（image）和 `contour`：二维标量势场，正确设置 extent 和 origin。
- `streamplot` 与 `quiver`：二维矢量场，流线方向和箭头方向对应 −∇φ。
- `plot_surface`：三维坐标下展示二维势函数表面。
- 三维 `quiver`：三维高斯势 −∇φ 的空间矢量场。
- `FuncAnimation`：两端固定的驻波 u(x,t)=sin(πx)cos(πt)，生成 GIF。

通过 Figure、Axes、Colorbar、Legend 设置布局、标题、标签、颜色与坐标比例。全部绘图保存文件，可在无 GUI 的 Linux 中使用。

## 结果与检查

[四合一物理场图](results/physical_fields.png)、[三维矢量场](results/vector_field_3d.png)、[驻波动画](results/standing_wave.gif)。

对高斯势做有限差分梯度，与定义的矢量场比较，验证数值方向及大小，默认网格最大偏差小于 0.001。图形不是数值证明，保留检查结果便于复核。
