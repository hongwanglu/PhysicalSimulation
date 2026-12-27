// SPDX-License-Identifier: GPL-3.0-or-later
// Copyright (C) 2026 柯叶子鑫, 肖宏伟
// 装箱程序核心（浏览器与 node 共用，无 DOM）。
// 箱内坐标（cm）：a 沿箱轴从把手 O 量起（箱体占 [L-Hb, L]，L 处是箱底轮轴），y 沿轮轴，n 离背板（拉杆那面）。
// 打包视角（箱子背板朝下平放、打开）：n 小 = 最下层；a 大 = 轮子那头；y 为左右。
// 稳定性：静态倾覆角 η* 与势垒 Δz 由重心解析给出（studies/packing_guide/geom.py）；
// 默认登机箱另有完整模型的动态修正表（动态门槛/静态倾覆角），在 (D, e, s_y, H, Fr) 上多线性插值。
(function (root) {
  'use strict';
  const DEG = 180 / Math.PI;

  // ---------- 几何：静态倾覆角与势垒 ----------
  function sub(a, b) { return [a[0] - b[0], a[1] - b[1], a[2] - b[2]]; }
  function dot(a, b) { return a[0] * b[0] + a[1] * b[1] + a[2] * b[2]; }
  function cross(a, b) { return [a[1] * b[2] - a[2] * b[1], a[2] * b[0] - a[0] * b[2], a[0] * b[1] - a[1] * b[0]]; }
  function scale(a, s) { return [a[0] * s, a[1] * s, a[2] * s]; }
  function norm(a) { return Math.sqrt(dot(a, a)); }
  function staticSide(G, s, geo) {
    // G = [H, e, D]（重心，箱内坐标）；s = ±1 着地轮在 y 的哪一侧
    const al = geo.alpha, L = geo.L, half = geo.track / 2;
    const ax = [Math.sin(al), 0, -Math.cos(al)], ny = [0, 1, 0], nn = [Math.cos(al), 0, Math.sin(al)];
    let u = [L * Math.sin(al), s * half, -L * Math.cos(al)]; u = scale(u, 1 / norm(u));
    const r = [0, 1, 2].map(k => G[0] * ax[k] + G[2] * nn[k] + G[1] * ny[k]);
    const w = sub(r, scale(u, dot(r, u)));
    const z = [0, 0, 1]; let zp = sub(z, scale(u, dot(z, u))); const sg = norm(zp); zp = scale(zp, 1 / sg);
    let m = cross(u, z); m = scale(m, 1 / norm(m));
    const b = Math.atan2(Math.abs(dot(w, m)), dot(w, zp));
    const cu = cross(u, ny);
    const yz = ny[2] * Math.cos(b) + cu[2] * Math.sin(b) * (-s) + u[2] * dot(u, ny) * (1 - Math.cos(b));
    return {eta: Math.asin(Math.min(1, Math.abs(yz))) * DEG, barrier: norm(w) * sg * (1 - Math.cos(b))};
  }

  // ---------- 动态修正表 ----------
  let TABLE = null;
  function setTable(t) { TABLE = t; }
  function interp1(axis, x) {
    if (x <= axis[0]) return [0, 0];
    const n = axis.length;
    if (x >= axis[n - 1]) return [n - 2, 1];
    let i = 0; while (axis[i + 1] < x) i++;
    return [i, (x - axis[i]) / (axis[i + 1] - axis[i])];
  }
  function dynFactor(D, e, sy, H, Fr) {
    if (!TABLE) return 1;
    const A = TABLE.axes, keys = ['D', 'e', 'sy', 'H', 'Fr'], xs = [D, Math.abs(e), sy, H, Fr];
    const ij = keys.map((k, d) => interp1(A[k], xs[d]));
    let acc = 0;
    for (let c = 0; c < 32; c++) {
      let w = 1, v = TABLE.factor;
      for (let d = 0; d < 5; d++) {
        const bit = (c >> d) & 1, [i, t] = ij[d];
        w *= bit ? t : 1 - t; v = v[i + bit];
      }
      if (w) acc += w * v;
    }
    return Math.min(1, acc);
  }

  // ---------- 质量分布 ----------
  // 原始矩：[M, Σa, Σy, Σn, Σaa, Σyy, Σnn, Σay, Σan, Σyn]
  function blockMoments(m, c, d) {
    const [a, y, n] = c, [da, dy, dn] = d;
    return [m, m * a, m * y, m * n, m * (a * a + da * da / 12), m * (y * y + dy * dy / 12), m * (n * n + dn * dn / 12),
      m * a * y, m * a * n, m * y * n];
  }
  function addTo(S, T, k = 1) { for (let i = 0; i < 10; i++) S[i] += k * T[i]; return S; }
  function summarize(S) {
    const M = S[0], G = [S[1] / M, S[2] / M, S[3] / M];
    const C = [[S[4] / M - G[0] * G[0], S[7] / M - G[0] * G[1], S[8] / M - G[0] * G[2]],
      [0, S[5] / M - G[1] * G[1], S[9] / M - G[1] * G[2]], [0, 0, S[6] / M - G[2] * G[2]]];
    C[1][0] = C[0][1]; C[2][0] = C[0][2]; C[2][1] = C[1][2];
    return {M, H: G[0], e: G[1], D: G[2], sa: Math.sqrt(Math.max(0, C[0][0])), sy: Math.sqrt(Math.max(0, C[1][1])),
      sn: Math.sqrt(Math.max(0, C[2][2])), C};
  }
  function evaluate(S, geo, speedKmh, full = true) {
    const s = summarize(S), G = [s.H, s.e, s.D];
    const p = staticSide(G, 1, geo), q = staticSide(G, -1, geo);
    const eta = Math.min(p.eta, q.eta), barrier = Math.min(p.barrier, q.barrier);
    const Fr = speedKmh / 4.5;
    const f = geo.isDefault ? dynFactor(s.D, s.e, s.sy, s.H, Fr) : 1;
    const speeds = full ? [4.5, 6.75, 9, 11.25, 13.5].map(v => ({v, thr: eta * (geo.isDefault ? dynFactor(s.D, s.e, s.sy, s.H, v / 4.5) : 1)})) : null;
    return Object.assign(s, {eta, barrier, etaSides: [p.eta, q.eta], thr: eta * f, speeds});
  }

  // ---------- 格子与前缀和 ----------
  class Grid {
    constructor(box) {
      this.box = box;
      this.NA = Math.round(box.Hb); this.NY = Math.round(box.W); this.NN = Math.round(box.T);
      this.a0 = box.L - box.Hb; this.y0 = -box.W / 2;
      this.occ = new Uint8Array(this.NA * this.NY * this.NN);
      for (const r of box.reserved || []) this.mark(r, 1);
      this.build();
    }
    idx(i, j, k) { return (i * this.NY + j) * this.NN + k; }
    mark(r, v) {  // r = {i0,j0,k0,da,dy,dn}（格子）
      for (let i = r.i0; i < r.i0 + r.da; i++) for (let j = r.j0; j < r.j0 + r.dy; j++) for (let k = r.k0; k < r.k0 + r.dn; k++) this.occ[this.idx(i, j, k)] = v;
    }
    build() {
      this._F = null;
      const NA = this.NA, NY = this.NY, NN = this.NN, P = (NA + 1) * (NY + 1) * (NN + 1);
      this.P = Array.from({length: 11}, () => new Float64Array(P));  // 10 个自由格矩 + 占用计数
      const pi = (i, j, k) => (i * (NY + 1) + j) * (NN + 1) + k;
      this.pi = pi;
      const v = new Float64Array(11);
      for (let i = 1; i <= NA; i++) for (let j = 1; j <= NY; j++) for (let k = 1; k <= NN; k++) {
        const o = this.occ[this.idx(i - 1, j - 1, k - 1)];
        const a = this.a0 + i - 0.5, y = this.y0 + j - 0.5, n = k - 0.5;
        if (o) { v.fill(0); v[10] = 1; }
        else { v[0] = 1; v[1] = a; v[2] = y; v[3] = n; v[4] = a * a + 1 / 12; v[5] = y * y + 1 / 12; v[6] = n * n + 1 / 12; v[7] = a * y; v[8] = a * n; v[9] = y * n; v[10] = 0; }
        const c = pi(i, j, k), q = [pi(i - 1, j, k), pi(i, j - 1, k), pi(i, j, k - 1), pi(i - 1, j - 1, k), pi(i - 1, j, k - 1), pi(i, j - 1, k - 1), pi(i - 1, j - 1, k - 1)];
        for (let t = 0; t < 11; t++) {
          const A = this.P[t];
          A[c] = v[t] + A[q[0]] + A[q[1]] + A[q[2]] - A[q[3]] - A[q[4]] - A[q[5]] + A[q[6]];
        }
      }
    }
    boxSum(t, i0, j0, k0, da, dy, dn) {
      const A = this.P[t], pi = this.pi, i1 = i0 + da, j1 = j0 + dy, k1 = k0 + dn;
      return A[pi(i1, j1, k1)] - A[pi(i0, j1, k1)] - A[pi(i1, j0, k1)] - A[pi(i1, j1, k0)]
        + A[pi(i0, j0, k1)] + A[pi(i0, j1, k0)] + A[pi(i1, j0, k0)] - A[pi(i0, j0, k0)];
    }
    freeSums() { if (this._F) return this._F; const NA = this.NA, NY = this.NY, NN = this.NN; return (this._F = Array.from({length: 10}, (_, t) => this.boxSum(t, 0, 0, 0, NA, NY, NN))); }
  }

  function orientations(d) {
    const [x, y, z] = d.map(Math.round), out = [], seen = new Set();
    for (const p of [[x, y, z], [x, z, y], [y, x, z], [y, z, x], [z, x, y], [z, y, x]]) {
      const k = p.join(','); if (!seen.has(k)) { seen.add(k); out.push(p); }
    }
    return out;
  }

  // ---------- 一次评估：已放硬物 + 候选 + 软物填满剩余 ----------
  function scoreWith(grid, fixedS, softMass, cand, geo, speed) {
    // cand = {m, i0,j0,k0,da,dy,dn} 或 null
    const F = grid.freeSums();
    const S = fixedS.slice();
    let freeN = F[0], freeS = F;
    if (cand) {
      const B = Array.from({length: 10}, (_, t) => grid.boxSum(t, cand.i0, cand.j0, cand.k0, cand.da, cand.dy, cand.dn));
      freeS = F.map((v, t) => v - B[t]); freeN = freeS[0];
      const c = [grid.a0 + cand.i0 + cand.da / 2, grid.y0 + cand.j0 + cand.dy / 2, cand.k0 + cand.dn / 2];
      addTo(S, blockMoments(cand.m, c, [cand.da, cand.dy, cand.dn]));
    }
    if (softMass > 0 && freeN > 0) addTo(S, freeS, softMass / freeN);
    return evaluate(S, geo, speed, false);
  }

  function shellMoments(box) {
    // 空箱：壳板（均匀分布在 6 个面上，按面积）+ 两个轮座（箱底背面两角）+ 拉杆管（沿背板两侧）
    const S = new Array(10).fill(0), a0 = box.L - box.Hb, ac = a0 + box.Hb / 2, W = box.W, T = box.T, Hb = box.Hb;
    const mp = box.shell * 0.6, mw = box.shell * 0.25, mh = box.shell * 0.15;
    const faces = [[W * Hb, [ac, 0, 0], [Hb, W, 0]], [W * Hb, [ac, 0, T], [Hb, W, 0]], [T * Hb, [ac, W / 2, T / 2], [Hb, 0, T]],
      [T * Hb, [ac, -W / 2, T / 2], [Hb, 0, T]], [W * T, [a0, 0, T / 2], [0, W, T]], [W * T, [box.L, 0, T / 2], [0, W, T]]];
    const At = faces.reduce((s, f) => s + f[0], 0);
    for (const [A, c, d] of faces) addTo(S, blockMoments(mp * A / At, c, d));
    for (const sg of [1, -1]) addTo(S, blockMoments(mw / 2, [box.L - 3.5, sg * (W / 2 - 3.5), 3.5], [7, 7, 7]));
    for (const sg of [1, -1]) addTo(S, blockMoments(mh / 2, [ac, sg * 10, 1], [Hb, 2, 2]));
    return S;
  }
  function reservedCells(box) {
    // 轮座占掉箱底背面两角 7×7×7 cm
    const NA = Math.round(box.Hb), NY = Math.round(box.W);
    return [{i0: NA - 7, j0: 0, k0: 0, da: 7, dy: 7, dn: 7}, {i0: NA - 7, j0: NY - 7, k0: 0, da: 7, dy: 7, dn: 7}];
  }

  // ---------- 搜索 ----------
  function steps(n, step) {  // 0, step, 2·step, …，并补上贴远端的位置
    const out = []; for (let x = 0; x <= n; x += step) out.push(x);
    if (out[out.length - 1] !== n) out.push(n);
    return out;
  }
  function bestPlacement(grid, fixedS, softMass, item, geo, speed, sign, rng, step = 1) {
    let best = null, bestV = -Infinity;
    for (const [da, dy, dn] of orientations(item.dims)) {
      if (da > grid.NA || dy > grid.NY || dn > grid.NN) continue;
      const I = steps(grid.NA - da, step), J = steps(grid.NY - dy, step), K = steps(grid.NN - dn, step);
      for (const i0 of I) for (const j0 of J) for (const k0 of K) {
        if (grid.boxSum(10, i0, j0, k0, da, dy, dn) > 0) continue;
        const cand = {m: item.m, i0, j0, k0, da, dy, dn};
        const r = scoreWith(grid, fixedS, softMass, cand, geo, speed);
        const v = sign * r.thr + 1e-3 * sign * r.barrier + (rng ? 1e-6 * rng() : 0);
        if (v > bestV) { bestV = v; best = cand; }
      }
    }
    return best;
  }

  function setup(input) {
    const b = input.box;
    const L = b.handleAbove + b.Hb;
    const box = {W: b.W, Hb: b.Hb, T: b.T, L, shell: b.shell};
    box.reserved = reservedCells(box);
    const geo = {alpha: b.alpha * Math.PI / 180, L, track: b.track, isDefault: !!input.isDefault};
    const hard = input.items.filter(it => !it.soft).map((it, k) => Object.assign({id: k}, it));
    const softMass = input.items.filter(it => it.soft).reduce((s, it) => s + it.m, 0);
    return {box, geo, hard, softMass, shellS: shellMoments(box)};
  }

  function finalize(ctx, grid, placed, speed) {
    const S = ctx.shellS.slice();
    for (const p of placed) addTo(S, blockMoments(p.m, [grid.a0 + p.i0 + p.da / 2, grid.y0 + p.j0 + p.dy / 2, p.k0 + p.dn / 2], [p.da, p.dy, p.dn]));
    const F = grid.freeSums();
    if (ctx.softMass > 0) addTo(S, F, ctx.softMass / F[0]);
    const ev = evaluate(S, ctx.geo, speed);
    const items = placed.map(p => ({name: p.name, m: p.m, soft: false, center: [grid.a0 + p.i0 + p.da / 2, grid.y0 + p.j0 + p.dy / 2, p.k0 + p.dn / 2], dims: [p.da, p.dy, p.dn]}));
    return {items, eval: ev, softMass: ctx.softMass, raw: S, blocks: massBlocks(ctx, grid, placed)};
  }

  function massBlocks(ctx, grid, placed) {
    // 交给完整模型的质量块：空箱各部件、硬物、软物（按自由格的矩等效成一个块：给出总矩即可）
    return {shell: ctx.shellS, items: placed.map(p => [p.m, [grid.a0 + p.i0 + p.da / 2, grid.y0 + p.j0 + p.dy / 2, p.k0 + p.dn / 2], [p.da, p.dy, p.dn]]),
      soft: ctx.softMass > 0 ? grid.freeSums().map(v => v * ctx.softMass / grid.freeSums()[0]) : null};
  }

  function solve(input, sign, opt = {}) {
    // sign = +1 求最稳，−1 求最不稳
    const ctx = setup(input), speed = input.speed;
    const rng = mulberry(opt.seed || 1);
    const order = ctx.hard.slice().sort((x, y) => y.m - x.m);
    if (opt.shuffle) order.sort(() => rng() - 0.5);
    const grid = new Grid(ctx.box);
    const placed = [];
    const unplacedMass = () => order.filter(it => !placed.find(p => p.id === it.id)).reduce((s, it) => s + it.m, 0);
    const fixed = () => { const S = ctx.shellS.slice(); for (const p of placed) addTo(S, blockMoments(p.m, [grid.a0 + p.i0 + p.da / 2, grid.y0 + p.j0 + p.dy / 2, p.k0 + p.dn / 2], [p.da, p.dy, p.dn])); return S; };
    for (const it of order) {
      const rest = unplacedMass() - it.m;
      const c = bestPlacement(grid, fixed(), ctx.softMass + rest, it, ctx.geo, speed, sign, opt.jitter ? rng : null, opt.step || 1);
      if (!c) return {error: `放不下：${it.name}`};
      placed.push(Object.assign({id: it.id, name: it.name, dims: it.dims}, c)); grid.mark(c, 1); grid.build();
    }
    // 局部改进：逐件取出重放
    const R = opt.rounds ?? 4;
    for (let round = 0; round <= R; round++) {
      const st = round === R ? 1 : (opt.step || 1);      // 最后一轮用 1 cm 精修
      let changed = false;
      for (let k = 0; k < placed.length; k++) {
        const p = placed[k];
        grid.mark(p, 0); grid.build();
        const others = placed.filter((_, t) => t !== k);
        const S = ctx.shellS.slice(); for (const o of others) addTo(S, blockMoments(o.m, [grid.a0 + o.i0 + o.da / 2, grid.y0 + o.j0 + o.dy / 2, o.k0 + o.dn / 2], [o.da, o.dy, o.dn]));
        const c = bestPlacement(grid, S, ctx.softMass, p, ctx.geo, speed, sign, null, st);
        const moved = c.i0 !== p.i0 || c.j0 !== p.j0 || c.k0 !== p.k0 || c.da !== p.da || c.dy !== p.dy;
        placed[k] = Object.assign({id: p.id, name: p.name, dims: p.dims}, c); grid.mark(c, 1); grid.build();
        if (moved) changed = true;
      }
      if (!changed && round < R) round = R - 1;        // 粗搜已收敛，直接进精修
    }
    return finalize(ctx, grid, placed, speed);
  }

  function randomPack(input, seed) {
    const ctx = setup(input), rng = mulberry(seed), grid = new Grid(ctx.box), placed = [];
    for (const it of ctx.hard.slice().sort((x, y) => y.m - x.m)) {
      const os = orientations(it.dims);
      let ok = false;
      for (let tries = 0; tries < 4000 && !ok; tries++) {
        const [da, dy, dn] = os[Math.floor(rng() * os.length)];
        if (da > grid.NA || dy > grid.NY || dn > grid.NN) continue;
        const i0 = Math.floor(rng() * (grid.NA - da + 1)), j0 = Math.floor(rng() * (grid.NY - dy + 1)), k0 = Math.floor(rng() * (grid.NN - dn + 1));
        if (grid.boxSum(10, i0, j0, k0, da, dy, dn) > 0) continue;
        const c = {m: it.m, i0, j0, k0, da, dy, dn};
        placed.push(Object.assign({id: it.id, name: it.name, dims: it.dims}, c)); grid.mark(c, 1); grid.build(); ok = true;
      }
      if (!ok) return null;
    }
    return finalize(ctx, grid, placed, input.speed);
  }

  function mulberry(a) { return function () { a |= 0; a = a + 0x6D2B79F5 | 0; let t = Math.imul(a ^ a >>> 15, 1 | a); t = t + Math.imul(t ^ t >>> 7, 61 | t) ^ t; return ((t ^ t >>> 14) >>> 0) / 4294967296; }; }

  function distinct(A, B) {  // 两种摆法是否"真的不同"：有硬物中心相差超过 8 cm
    return A.items.some((it, k) => { const b = B.items.find(x => x.name === it.name); return !b || Math.hypot(...it.center.map((v, t) => v - b.center[t])) > 8; });
  }

  function plan(input, onProgress) {
    const better = (x, y) => x.eval.thr > y.eval.thr + 1e-9 || (Math.abs(x.eval.thr - y.eval.thr) <= 1e-9 && x.eval.barrier > y.eval.barrier);
    const runs = []; let firstErr = null;
    for (let s = 1; s <= 7; s++) {
      const r = solve(input, +1, s === 1 ? {step: 2, rounds: 3} : {seed: s, shuffle: true, jitter: true, step: 2, rounds: 2});
      onProgress && onProgress(s / 12);
      if (r.error) { if (s === 1) firstErr = r; continue; }   // 打乱顺序后放不下：跳过这一次
      runs.push(r);
    }
    if (!runs.length) return firstErr;
    runs.sort((x, y) => (better(x, y) ? -1 : better(y, x) ? 1 : 0));
    const best = runs[0];
    const second = runs.slice(1).find(r => distinct(r, best)) || null;
    let worst = null;
    for (let s = 1; s <= 2; s++) {
      const r = solve(input, -1, s === 1 ? {step: 2, rounds: 3} : {seed: 50 + s, shuffle: true, step: 2, rounds: 2});
      if (!r.error && (!worst || r.eval.thr < worst.eval.thr)) worst = r;
      onProgress && onProgress((7 + s) / 12);
    }
    const rnd = [];
    for (let s = 1; s <= 41; s++) { const r = randomPack(input, 1000 + s); if (r) rnd.push(r); }
    rnd.sort((x, y) => x.eval.thr - y.eval.thr);
    const casual = rnd[Math.floor(rnd.length / 2)];
    best.cost = sensitivity(input, best);
    if (second) second.cost = sensitivity(input, second);
    onProgress && onProgress(1);
    return {best, second, casual, worst, randomRange: rnd.length ? [rnd[0].eval.thr, rnd[rnd.length - 1].eval.thr] : null,
      randomAll: rnd.map(r => r.eval.thr)};
  }

  // 每件硬物的"放错代价"：其他物品不动，把它挪到最坏的位置，门槛降多少
  function sensitivity(input, res) {
    const ctx = setup(input), grid = new Grid(ctx.box), speed = input.speed;
    const placed = res.items.map(it => {
      const [da, dy, dn] = it.dims.map(Math.round);
      return {name: it.name, m: it.m, dims: it.dims, da, dy, dn,
        i0: Math.round(it.center[0] - grid.a0 - da / 2), j0: Math.round(it.center[1] - grid.y0 - dy / 2), k0: Math.round(it.center[2] - dn / 2)};
    });
    placed.forEach(p => grid.mark(p, 1)); grid.build();
    const base = res.eval.thr;
    return placed.map((p, k) => {
      grid.mark(p, 0); grid.build();
      const S = ctx.shellS.slice();
      placed.forEach((o, t) => { if (t !== k) addTo(S, blockMoments(o.m, [grid.a0 + o.i0 + o.da / 2, grid.y0 + o.j0 + o.dy / 2, o.k0 + o.dn / 2], [o.da, o.dy, o.dn])); });
      const c = bestPlacement(grid, S, ctx.softMass, p, ctx.geo, speed, -1, null, 2);
      const worst = c ? scoreWith(grid, S, ctx.softMass, c, ctx.geo, speed).thr : base;
      grid.mark(p, 1); grid.build();
      return Math.max(0, base - worst);
    });
  }

  function describe(it, box) {
    const a0 = box.handleAbove, Hb = box.Hb, [a, y, n] = it.center;
    const fa = (a - a0) / Hb, fn = n / box.T, fy = y / (box.W / 2);
    const layer = fn < 0.36 ? '最下层（贴背板）' : fn > 0.64 ? '最上层（贴前盖）' : '中层';
    const end = fa > 0.67 ? '轮子那头' : fa < 0.33 ? '拉杆那头' : '中段';
    const side = fy > 0.33 ? '靠右' : fy < -0.33 ? '靠左' : '居中';
    return `${layer}、${end}、${side}`;
  }


  // 整箱热力图：一件重物（边长 side 的方块，质量 m）中心放在每个 1 cm 格点时的稳定性；其余为空箱 + 软物塞满。
  // 返回 {a0,y0,n0, NA,NY,NN, speeds, thr: Float32Array[NS][NA*NY*NN]（NaN=放不下）, eta, barrier}
  function heatField(input, m, side, softMass) {
    const ctx = setup(input), grid = new Grid(ctx.box), sd = Math.round(side), h = sd / 2;
    const NA = grid.NA - sd + 1, NY = grid.NY - sd + 1, NN = grid.NN - sd + 1, N = NA * NY * NN;
    const speeds = [4.5, 6.75, 9, 11.25, 13.5];
    const thr = speeds.map(() => new Float32Array(N)), eta = new Float32Array(N), barrier = new Float32Array(N);
    const geo = Object.assign({}, ctx.geo, {isDefault: !!input.isDefault});
    let q = 0;
    for (let i = 0; i < NA; i++) for (let j = 0; j < NY; j++) for (let k = 0; k < NN; k++, q++) {
      if (grid.boxSum(10, i, j, k, sd, sd, sd) > 0) { eta[q] = barrier[q] = NaN; thr.forEach(t => { t[q] = NaN; }); continue; }
      const cand = {m, i0: i, j0: j, k0: k, da: sd, dy: sd, dn: sd};
      const F = grid.freeSums(), S = ctx.shellS.slice();
      const B = Array.from({length: 10}, (_, t) => grid.boxSum(t, i, j, k, sd, sd, sd)), freeS = F.map((v, t) => v - B[t]);
      addTo(S, blockMoments(m, [grid.a0 + i + h, grid.y0 + j + h, k + h], [sd, sd, sd]));
      if (softMass > 0) addTo(S, freeS, softMass / freeS[0]);
      const ev = evaluate(S, geo, 4.5, true);
      eta[q] = ev.eta; barrier[q] = ev.barrier; ev.speeds.forEach((sp, t) => { thr[t][q] = sp.thr; });
    }
    return {a0: grid.a0 + h, y0: grid.y0 + h, n0: h, NA, NY, NN, speeds, thr, eta, barrier};
  }

  // 给定一组硬物摆放（center/dims，cm），衣物塞满其余空间，评估稳定性；检查越界与重叠
  function evalLayout(input, placedItems) {
    const ctx = setup(input), grid = new Grid(ctx.box);
    const placed = placedItems.map(it => {
      const [da, dy, dn] = it.dims.map(Math.round);
      const p = {name: it.name, m: it.m, da, dy, dn, i0: Math.round(it.center[0] - grid.a0 - da / 2), j0: Math.round(it.center[1] - grid.y0 - dy / 2), k0: Math.round(it.center[2] - dn / 2)};
      if (p.i0 < 0 || p.j0 < 0 || p.k0 < 0 || p.i0 + da > grid.NA || p.j0 + dy > grid.NY || p.k0 + dn > grid.NN) throw new Error('越界：' + it.name);
      if (grid.boxSum(10, p.i0, p.j0, p.k0, da, dy, dn) > 0) throw new Error('重叠：' + it.name);
      grid.mark(p, 1); grid.build(); return p;
    });
    return finalize(ctx, grid, placed, input.speed);
  }

  const API = {evalLayout, heatField, sensitivity, staticSide, dynFactor, setTable, evaluate, solve, randomPack, plan, describe, shellMoments, blockMoments, summarize};
  if (typeof module !== 'undefined' && module.exports) module.exports = API; else root.PackEngine = API;
})(typeof self !== 'undefined' ? self : this);
