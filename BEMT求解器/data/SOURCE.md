# 数据来源与字段说明

## 实验数据

- 数据库：UIUC Propeller Database, Volume 1
- 页面：https://m-selig.ae.illinois.edu/props/volume-1/propDB-volume-1.html
- 桨型：APC 10x7E（thin electric，直径 10 in，标称螺距 7 in，双叶）
- 静态数据文件：https://m-selig.ae.illinois.edu/props/volume-1/data/apce_10x7_static_pg0811.txt
- 下载日期：2026-06（项目制作时）
- 数据列：`RPM` 转速；`CT` 静态推力系数；`CP` 静态功率系数。
- 系数定义：`CT = T/(rho n^2 D^4)`，`CP = P/(rho n^3 D^5)`，其中 `n` 为每秒转数，`D` 为直径。

UIUC 的静态数据由应变式推力/扭矩传感器测量，修正了安装支架的气动阻力。原始数据共 16 个转速点，本项目全部保留。

## 几何数据

- 几何文件：https://m-selig.ae.illinois.edu/props/volume-1/data/apce_10x7_geom.txt
- 数据列：`r_R` 无量纲半径；`c_R` 弦长与半径之比；`beta_deg` 几何安装角（度）。
- 原始文件从 `r/R = 0.15` 到 `1.00`，共 18 个展向站。项目在相邻站之间采用线性插值。
- 表中 `beta_deg` 为相对旋转平面的几何桨距角，不是相对零升线的气动迎角。

## 引用

J. B. Brandt, R. W. Deters, G. K. Ananda, O. D. Dantsker, and M. S. Selig,
*UIUC Propeller Database, Vol. 1*, University of Illinois at Urbana-Champaign,
https://m-selig.ae.illinois.edu/props/propDB.html
