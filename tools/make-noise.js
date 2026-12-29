#!/usr/bin/env node
/* Writes src/shared/noise.js from notebooks/data/airfoil_self_noise.dat: node tools/make-noise.js
   Rows with the same chord, speed, angle and displacement thickness are one test, and are stored together. No value is changed. */
const fs = require('fs'), path = require('path'), R = path.join(__dirname, '..'), rows = fs.readFileSync(path.join(R, 'notebooks/data/airfoil_self_noise.dat'), 'utf8').trim().split('\n').map(l => l.trim().split(/\s+/).map(Number)), tests = [];
// the part of each test, 0 training, 1 tuning, 2 sealed until week 9: from the file of tools/make-split.py
const PART = Object.fromEntries(fs.readFileSync(path.join(R, 'notebooks/data/airfoil_noise_split.csv'), 'utf8').trim().split('\n').slice(1).map(l => l.split(',')).map(q => [q.slice(1, 5).map(Number).join(), ['training', 'tuning', 'sealed'].indexOf(q[6])]));
rows.forEach(([f, a, c, U, d, L]) => { let t = tests.find(t => t.c === c && t.U === U && t.a === a && t.d === d); if (!t) tests.push(t = { c, U, a, d, f: [], L: [] }); t.f.push(f); t.L.push(L); });
fs.writeFileSync(path.join(R, 'src/shared/noise.js'), `/* Airfoil Self-Noise: T. F. Brooks, D. S. Pope and M. A. Marcolini, NASA RP-1218 (1989); UCI Machine Learning Repository, doi 10.24432/C5VW2C, CC BY 4.0.
   Written by tools/make-noise.js from the ${rows.length} rows of the table, grouped into ${tests.length} tests. c = chord in m, U = speed in m/s, a = angle of attack in degrees,
   d = displacement thickness on the suction side in m, f = frequencies in Hz, L = scaled sound pressure levels in dB,
   p = part of the test in airfoil_noise_split.csv: 0 training, 1 tuning, 2 sealed. No model may use or be scored with p = 2 before week 9. */
const NOISE = (() => {
  const tests = [\n${tests.map(t => '    ' + JSON.stringify([t.c, t.U, t.a, t.d, t.f, t.L, PART[[t.a, t.c, t.U, t.d].join()]]).replace(/([[,])0\./g, '$1.')).join(',\n')}\n  ].map(([c, U, a, d, f, L, p]) => ({ c, U, a, d, f, L, p }));
  const set = k => [...new Set(tests.map(t => t[k]))].sort((x, y) => x - y), chords = set('c'), speeds = set('U');
  // the angles that were tested for a chord and a speed; at(c, U, i) = the test with the angle number i, counted from 0, or the last one
  const angles = (c, U) => tests.filter(t => t.c === c && t.U === U).sort((x, y) => x.a - y.a), at = (c, U, i) => { const l = angles(c, U); return l[Math.min(i, l.length - 1)]; };
  const peak = t => { const i = t.L.indexOf(Math.max(...t.L)); return { f: t.f[i], L: t.L[i], St: t.f[i] * t.d / t.U }; };
  return { tests, chords, speeds, angles, at, peak, rows: tests.reduce((n, t) => n + t.f.length, 0) };
})();
if (typeof module !== 'undefined') module.exports = NOISE;
`); console.log(rows.length, 'rows,', tests.length, 'tests');
