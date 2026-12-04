#!/usr/bin/env node
/* Runs the maths core of pieces/sheets/index.html outside the browser:
   the page's self-checks, the numbers its column shows at the named targets, and the size of its mesh.
   Usage: node pieces/sheets/check.js      (exit code 1 if any check fails) */
'use strict';
const fs = require('fs'), path = require('path');
const file = path.join(__dirname, 'index.html');
const html = fs.readFileSync(file, 'utf8');
const m = html.match(/<script id="core">([\s\S]*?)<\/script>/);
if (!m) { console.error('core script not found in ' + file); process.exit(2); }
(0, eval)(m[1]);
const S = globalThis.Sheets;

let fails = 0;
console.log('--- self-checks (the same list the page shows)');
for (const c of S.selfCheck()) {
  if (!c.ok) fails++;
  console.log((c.ok ? 'PASS ' : 'FAIL ') + c.name + (c.note ? '  [' + c.note + ']' : ''));
}

const f = v => (isFinite(v) ? (Math.abs(v) >= 1e5 || (v !== 0 && Math.abs(v) < 1e-4) ? v.toExponential(2) : v.toFixed(5)) : String(v));
console.log('\n--- the fibre list at the named targets (what the column prints)');
for (const t of S.TARGETS) {
  console.log(`${t.id}: (p, q) = (${f(t.p)}, ${f(t.q)})   Delta1 = ${f(S.D1(t.p, t.q))}   Delta2 = ${f(S.D2(t.p, t.q))}`);
  let su = 0, all = true;
  for (const o of S.fibre(t.p, t.q)) {
    if (o.kind === 'real') console.log(`    real      u = ${f(o.ur)}   s = ${f(o.sr)}   C = ${f(o.cr)}   |G - target| = ${o.res.toExponential(1)}`);
    else if (o.kind === 'complex') console.log(`    complex   u = ${f(o.ur)} + ${f(o.ui)} i   s = ${f(o.sr)} + ${f(o.si)} i`);
    else if (o.kind === 'inf') console.log('    at infinity (C = 0)');
    else console.log('    the contracted line C = 0 (every u)');
    if (o.kind === 'real' || o.kind === 'complex') su += o.ur; else all = false;
  }
  if (all) console.log(`    sum of the three u = ${su.toExponential(1)}`);
}

console.log('\n--- constants the page draws');
console.log(`window p [${S.P_MIN}, ${S.P_MAX}]  q [${S.Q_MIN}, ${S.Q_MAX}]  u [${S.U_MIN}, ${S.U_MAX}]  level step ${S.LEVEL}  colour atan(s/${S.S0})`);
console.log('double-curve stretches inside the window (u from, to, thread?):');
for (const r of S.dcurveRuns()) console.log(`    ${f(r.a)} .. ${f(r.b)}   ${r.thread ? 'thread' : 'crossing'}`);

console.log('\n--- the mesh at page size');
const t0 = Date.now(), sf = S.buildSurface(540, 300), lv = S.levelLines(700), fl = S.floorCurves(6000);
console.log(`surface: ${sf.nv} grid vertices, ${sf.nOk} kept, ${sf.nTri} triangles; level lines: ${lv.length / 6} segments; ` +
  `floor: ${fl.d1.length / 6} + ${fl.d2.length / 6} segments; built in ${Date.now() - t0} ms`);
if (!(sf.nTri > 100000)) { fails++; console.log('FAIL the mesh is unexpectedly small'); }

const refs = (html.match(/(?:src|href)\s*=\s*"[^"]*"/g) || []);
console.log(`\npage size ${fs.statSync(file).size} bytes; src/href attributes: ${refs.length ? refs.join(' ') : 'none'} ` +
  '(three.js comes through the import map from cdn.jsdelivr.net)');
console.log(fails ? `\n${fails} FAILED` : '\nALL PASS');
process.exit(fails ? 1 : 0);
