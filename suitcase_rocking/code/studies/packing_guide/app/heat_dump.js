// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 柯叶子鑫, 肖宏伟
// 导出热力图切面给 figures/fig_guide.py：node heat_dump.js out.json
const E = require('./pack_engine.js'); E.setTable(require('./dyn_table.json'));
const box = {W: 36, Hb: 55, T: 23, handleAbove: 45, alpha: 45, track: 32, shell: 2.5};
const F = E.heatField({box, items: [], isDefault: true}, 3, 10, 7);
const idx = (i, j, k) => (i * F.NY + j) * F.NN + k, L = box.handleAbove + box.Hb;
const KS = [0, Math.round((F.NN - 1) / 2), F.NN - 1];   // 三层：贴背板、中间、贴前盖
const out = {speeds: F.speeds, y: [...Array(F.NY)].map((_, j) => F.y0 + j), h: [...Array(F.NA)].map((_, i) => L - F.a0 - i),
  layers: KS.map(k => F.n0 + k),
  slices: F.thr.map(T => KS.map(k => [...Array(F.NA)].map((_, i) => [...Array(F.NY)].map((_, j) => T[idx(i, j, k)])))),
  range: [Math.min(...F.thr.flatMap(T => [...T].filter(v => !isNaN(v)))), Math.max(...F.thr.flatMap(T => [...T].filter(v => !isNaN(v))))]};
require('fs').writeFileSync(process.argv[2], JSON.stringify(out, (k, v) => (typeof v === 'number' && isNaN(v)) ? null : v));
console.log('range', out.range);
