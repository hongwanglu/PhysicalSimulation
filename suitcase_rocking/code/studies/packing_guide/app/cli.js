// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 柯叶子鑫, 肖宏伟
// 用法: node cli.js items.json [out.json]   → 最优/次优/随手装/最劣 摆法
const fs = require('fs'), E = require('./pack_engine.js');
E.setTable(JSON.parse(fs.readFileSync(__dirname + '/dyn_table.json')));
const input = JSON.parse(fs.readFileSync(process.argv[2]));
// 解析式核对（与 geom.py 对照）
for (const G of [[72.5, 0, 11.5], [55, 3, 3], [60, 6, 6]]) {
  const p = E.staticSide(G, 1, {alpha: Math.PI / 4, L: 100, track: 32}), q = E.staticSide(G, -1, {alpha: Math.PI / 4, L: 100, track: 32});
  console.log('核对 重心', G, 'η*', p.eta.toFixed(2), q.eta.toFixed(2), '势垒', p.barrier.toFixed(3), q.barrier.toFixed(3));
}
const t0 = Date.now();
const r = E.plan(input);
console.log('用时', (Date.now() - t0) / 1000, 's');
for (const k of ['best', 'second', 'casual', 'worst']) {
  const x = r[k]; if (!x) { console.log(k, '无'); continue; }
  const e = x.eval;
  console.log(`== ${k}: 门槛 ${e.thr.toFixed(1)}°（静态 ${e.eta.toFixed(1)}°）势垒 ${e.barrier.toFixed(2)} cm 重心 H=${e.H.toFixed(1)} e=${e.e.toFixed(1)} D=${e.D.toFixed(1)} s_y=${e.sy.toFixed(1)} | 各速度 ${e.speeds.map(s => s.thr.toFixed(0)).join('/')}`);
  for (const it of x.items) console.log(`   ${it.name}: ${E.describe(it, input.box)}  中心 ${it.center.map(v => v.toFixed(0))} 尺寸 ${it.dims}`);
}
console.log('随机装法门槛范围', r.randomRange.map(v => v.toFixed(1)));
if (process.argv[3]) fs.writeFileSync(process.argv[3], JSON.stringify(r));
