#!/usr/bin/env node
/* The airfoil noise is the running example, and 21 of its 106 tests are sealed until week 9: node tools/check-split.js
   1. airfoil_noise_split.csv has every test of the data once, with 64, 21 and 21 tests, and noise.js agrees with it.
   2. Every page and notebook that divides or fits these data reads the file (or p of NOISE), and makes no division of its own. */
const fs = require('fs'), path = require('path'), ROOT = path.join(__dirname, '..'), rd = p => fs.readFileSync(path.join(ROOT, p), 'utf8'), bad = [];
const NOISE = require('../src/shared/noise.js'), PARTS = ['training', 'tuning', 'sealed'], rows = {}, FILE = 'airfoil_noise_split.csv';
rd('notebooks/data/airfoil_self_noise.dat').trim().split('\n').map(l => l.trim().split(/\s+/).map(Number)).forEach(r => { const k = r.slice(1, 5).join(); rows[k] = (rows[k] || 0) + 1; });
const list = rd('notebooks/data/' + FILE).trim().split('\n').slice(1).map(l => l.split(',')), part = Object.fromEntries(list.map(q => [q.slice(1, 5).map(Number).join(), q[6]]));
if (list.length !== 106 || Object.keys(part).length !== 106) bad.push(`${FILE}: not 106 different tests`);
for (const q of list) { const k = q.slice(1, 5).map(Number).join(); if (rows[k] !== +q[5]) bad.push(`${FILE}: test ${q[0]} has ${rows[k]} rows in the data, not ${q[5]}`); }
[64, 21, 21].forEach((n, i) => { const m = list.filter(q => q[6] === PARTS[i]).length; if (m !== n) bad.push(`${FILE}: ${m} tests are ${PARTS[i]}, not ${n}`); });
for (const t of NOISE.tests) if (PARTS[t.p] !== part[[t.a, t.c, t.U, t.d].join()]) bad.push(`noise.js: the test ${[t.a, t.c, t.U, t.d]} has another part. Run node tools/make-noise.js`);

// sources with the data that fit, train or divide. FREE names the ones that only look at the data, or that make the file's own division, with the reason
const FREE = { 'tools/notebooks/python-primer.py': 'only counts and averages', 'src/start/python-primer.html': 'only counts and averages' };
const walk = d => fs.readdirSync(path.join(ROOT, d), { withFileTypes: true }).flatMap(e => (e.isDirectory() ? walk(`${d}/${e.name}`) : [`${d}/${e.name}`]));
const FITS = /lstsq|\.fit\(|optim\.|Regressor|cho_factor|cholesky|train|sealed|held out/i; let n = 0;
for (const f of [...walk('src/sections'), ...walk('src/start'), ...walk('tools/notebooks')].filter(f => /\.(html|py)$/.test(f))) {
  const t = rd(f); if (!t.includes('airfoil_self_noise.dat') || !FITS.test(t) || FREE[f]) continue; n++;
  if (!t.includes(FILE)) bad.push(`${f}: fits or divides the airfoil noise without ${FILE}`);
}
for (const f of walk('src').filter(f => /\.js$/.test(f) && f !== 'src/shared/noise.js')) { const t = rd(f); if (/NOISE\.tests|NOISE\b.*\brows\.push/.test(t) && /ridge|lstsq|chol|solve\(/i.test(t)) { n++; if (!/\bt\.p [!=]==/.test(t)) bad.push(`${f}: fits the airfoil noise without a look at p, the part of a test`); } }
console.log(bad.length ? bad.join('\n') : `One division of the airfoil noise: 64, 21 and 21 tests, read by ${n} sources that fit it.`); process.exit(bad.length ? 1 : 0);
