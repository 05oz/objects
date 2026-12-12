// SPDX-License-Identifier: Apache-2.0
// k37_page_check.mjs: runs the block of k37.html between "// MATH BEGIN" and "// MATH END" under node,
// with nothing else of the page, and prints what it computes as one line of JSON. The block carries
// only the six sets printed in section 2 of the note; src/k37_check.py compares this output with its
// own numbers.
//   node src/k37_page_check.mjs pieces/k37.html
import { readFileSync } from 'node:fs';

const html = readFileSync(process.argv[2], 'utf8');
const a = html.indexOf('// MATH BEGIN'), b = html.indexOf('// MATH END');
if (a < 0 || b < 0 || b < a) { console.log('FAIL: the math block was not found'); process.exit(1); }
const K37 = new Function(html.slice(a, b) + '\nreturn K37;')();
const t0 = Date.now();
const r = K37.recordView();
const c = await K37.census(null);
const out = {
  note_sets: K37.NOTE_SETS, classes: r.classes, order: r.order, colour_of_sum: r.colourOfSum, edges: r.edges,
  best: r.best, ways: r.ways, drawn: r.selection, left: r.left, cycles: r.cycles,
  census: {sidon: c.sidon, with0: c.with0, caps: c.caps, partitions: c.partitions, hist: c.hist, orbits: c.orbits,
           glyphs: c.glyphs.map(g => [g.s, g.w, g.n, g.m, g.o])},
  seconds: (Date.now() - t0) / 1000,
};
process.stdout.write(JSON.stringify(out) + '\n');
