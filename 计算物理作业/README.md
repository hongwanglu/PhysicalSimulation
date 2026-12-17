# 计算物理作业：冯笑奕、钟文涛

根据提供的八张题目图片编写，按题目文字命名文件夹，不加序号。每份保留 `题目.jpg`，含可独立运行的源码、说明、结果图、数据和运行日志。

## 运行

建议 Python 3.10 或更新版本。依赖为 NumPy、SciPy、Matplotlib 和 Pillow，不依赖仓库主程序的 PySide6 图形界面。所有绘图使用 `Agg` 后端，服务器和无桌面 Linux 也可以运行，图像自动保存到各自的 `results/`。

```bash
cd 计算物理作业
python3 -m pip install -r requirements.txt
python3 run_all.py
```

Linux 下也可以使用可执行脚本：

```bash
chmod +x run_all.sh
./run_all.sh
```

`chmod` 只更改本目录脚本的执行位，不需要 `sudo`，一般也不需要密码。使用 `bash run_all.sh` 或 `python3 run_all.py` 时不要求脚本本身具有执行位。Git 以 `100755` 记录脚本执行权限；ZIP/Windows 复制不一定保留此权限。

也可以单独运行，例如：

```bash
python3 '带电圆环/main.py'
python3 '求π/leibniz.py' -n 100000
python3 '求π/euler.py' -n 100000
python3 '求π/ramanujan.py' -n 4
```

若系统禁止向系统 Python 安装依赖，可自行选择使用现有环境或用户环境；代码无需虚拟机。NumPy 数值库默认限制为一个计算线程，减少教学电脑上过度创建线程造成的内存问题；如有需要，可通过 `OPENBLAS_NUM_THREADS` 和 `OMP_NUM_THREADS` 覆盖。

## 作业与结果

| 文件夹 | 实现的内容 | 主要结果 |
| --- | --- | --- |
| [求π](求π/README.md) | 三个独立函数文件及 import 调用，精度/收敛/耗时比较 | [收敛图](求π/results/convergence.png) |
| [多项式拟合](多项式拟合/README.md) | 指定五次函数的精确/加噪数据，改变拟合次数 | [拟合图](多项式拟合/results/fits.png) |
| [物理场可视化](物理场可视化/README.md) | plot、image、streamplot、quiver、3D surface 及动画 | [物理场图](物理场可视化/results/physical_fields.png)、[动画](物理场可视化/results/standing_wave.gif) |
| [带电圆环](带电圆环/README.md) | 数值积分求空间电势/电场，轴线解析解和 SciPy 交叉校验 | [场分布](带电圆环/results/ring_field.png) |
| [万有引力轨道](万有引力轨道/README.md) | 三类能量、固定负能量改变角动量、坐标转换与对称性 | [轨道图](万有引力轨道/results/orbits.png) |
| [FFT](FFT/README.md) | 自编 FFT/IFFT、给定向量的递归过程、不同 N 比较 | [频谱与重建](FFT/results/square_wave_fft.png) |
| [热传导与弦振动](热传导与弦振动/README.md) | 显式差分、稳定/不稳定示例、解析解和网格收敛 | [稳定性图](热传导与弦振动/results/pde_stability.png) |
| [钉板随机模拟](钉板随机模拟/README.md) | 逐次左右碰撞、精确二项分布、正态近似 | [分布图](钉板随机模拟/results/galton_distributions.png) |

## 验证记录

`run_all.py` 逐个启动独立进程，记录退出码、数值检查、运行时间和依赖版本。每份输出 `results/run.log` 和 `results/checks.json`。全部作业与检查通过才返回退出码 0。

`run_report_windows.json` 是本次 Windows 实际执行的记录；只有在 Linux 中真实执行后才会生成 `run_report_linux.json`，两者不会混用。随机模拟固定种子 `20261213`；运行时间会随机器和负载变化。

数值验证包括级数误差界、已知多项式系数恢复、场与势梯度关系、圆环轴线解析式、轨道能量和角动量守恒、FFT 对照、偏微分方程解析解及网格收敛、钉板均值/方差与精确分布。对于给定模型和默认参数，这些检查比“程序没有报错”提供更具体的可靠性依据。

题目中的可选 C/Python 效率比较、录制麦克风音频未执行；必做项目已实现。没有录制音频，也没有把合成信号当成实录。

## 放入 PhysicalSimulation 仓库

将本目录整体放在仓库根目录，保留原仓库其他文件。它是一组独立实验，不需要修改原有 GUI 或已有作业。先在新分支提交，再按仓库的协作流程推送；如没有上游写入权限，需要推送到自己的 Fork 后提交 PR。
