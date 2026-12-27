#!/bin/sh
# SPDX-License-Identifier: GPL-3.0-or-later
# Copyright (C) 2026 柯叶子鑫, 肖宏伟
# 从零重算 results/ 里的全部数据并重画论文的图。先 uv sync；装箱程序部分需要 node。
# 全部重算耗时较长（4 核约数小时）；只想重画图可直接跳到第 7 步，results/ 里已有算好的数据。
set -e
cd "$(dirname "$0")"
PY="uv run python"

# 0. 符号推导，生成 suitcase/_generated.py，并和原文式 (3.14)(3.16)(3.17) 逐项比对
$PY -m suitcase.derive

# 1. 复现原文图 12、13
$PY scripts/bif_fr.py 0.83 3.273076923 1 rho083_d1
$PY scripts/bif_fr.py 0.83 3.273076923 -1 rho083_d-1
$PY scripts/bif_from.py rho083_d1 95 rho 1.0 rho1_Nh327
$PY scripts/bif_from.py rho083_d-1 64 rho 1.0 rho1_Nh327low
$PY scripts/bif_fr.py 1.0 1.209615385 1 rho1_Nh121_d1 11.44 0.3
$PY scripts/bif_fr.py 1.0 1.209615385 -1 rho1_Nh121_d-1 11.44 0.3
$PY scripts/bif_from.py rho1_Nh121_d1 220 Nh 1.1384615 rho1_Nh114

# 2. 偏载：沿质量不对称 dm 延拓周期轨道，再算结局图
$PY scripts/asym.py 0 dm0
seq 0.005 0.005 0.085 | xargs -P 4 -I{} $PY scripts/asym.py {} dm{}
$PY studies/offload/check_orbits.py
for dm in 0 0.02 0.05; do $PY studies/offload/basin_new.py $dm dm$dm; done
$PY studies/offload/basin_new.py 0.05 dm0.05_muinf inf

# 3. 线性化判据 e_c(κ) 与各种装法
$PY studies/packing/ec_grid.py
$PY studies/packing/pack.py
$PY studies/packing/pack_map.py
$PY studies/packing/scan_rock.py

# 4. 转弯、转弯 + 偏载
$PY studies/turning/orbit.py
$PY studies/turning/tip_threshold.py
$PY studies/turn_offload/run.py

# 5. 摩擦
$PY studies/friction/mu_threshold.py

# 6. 装箱指导：动态修正表 → 装箱程序的数据表、热力图切面
$PY studies/packing_guide/curves.py
$PY studies/packing_guide/dyn_table.py
cp results/guide_dyn_table.json studies/packing_guide/app/dyn_table.json
node studies/packing_guide/app/heat_dump.js results/heat_slices.json

# 7. 出图 → figures/out/
$PY figures/sch.py
$PY figures/fig_core.py
$PY figures/fig_extend.py
$PY figures/fig_guide.py
