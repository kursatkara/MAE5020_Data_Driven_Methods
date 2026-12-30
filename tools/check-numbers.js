#!/usr/bin/env node
/* Compares the numbers on the pages with independent calculations. Each section has its own file, tools/numbers/<slug>.js, a function
   of its libraries and of these helpers:
     v, P           the printed numbers and the practice problems
     near(a, b, tol, text)   fails if a and b differ by more than tol
     num(k)         a printed number as a value
     text(k)        the printed text of k, for numbers with commas and for formulas
     shown(k, x)    fails unless the printed number k is x rounded to its digits
     mid(f, a, b)   an integral by the midpoint rule
     answers(l)     the answers of the practice problems, [[part 1, part 2], ...], to 0.06% or, with a second argument, that fraction
     node tools/check-numbers.js [slug]
   The word start in place of a slug tests the bridges, and tables the generated tables in src/shared (tools/numbers/tables.js). */
const fs = require('fs'), path = require('path'), { sections, reviews, dirOf, load, ROOT } = require('./build.js'), { abs } = Math, bad = []; let n = 0;
for (const S of [...sections, ...reviews].filter(s => !process.argv[2] || s.slug === process.argv[2])) {
  const L = load(S), { v } = L, P = JSON.parse(fs.readFileSync(path.join(ROOT, dirOf(S), 'practice.json'), 'utf8')), asked = new Set();
  const near = (a, b, tol, t) => { n++; if (!(abs(a - b) <= tol)) bad.push(`${S.slug}: ${t}: ${a}, expected ${b}`); }, num = k => { if (!(k in v)) throw new Error('no number ' + k); asked.add(k); return parseFloat(v[k].replace('−', '-').replace(',', '')); };
  const text = k => { num(k); return v[k]; };
  const shown = (k, x) => { const d = ((v[k] || num(k)).split('.')[1] || '').length; near(num(k), x, 0.501 * 10 ** -d, k); };
  const mid = (f, a, b, N = 4000) => { let s = 0; const h = (b - a) / N; for (let i = 0; i < N; i++) s += f(a + (i + 0.5) * h); return s * h; };
  const answers = (l, tol = 6e-4) => { near(l.length, P.length, 0, 'problems with a check'); P.forEach((p, i) => p.parts.forEach((a, j) => near(a.ans, l[i][j], tol * abs(l[i][j]) + 1e-6, `problem ${i + 1}, part ${j + 1}`))); };
  require(`./numbers/${S.slug}.js`)({ ...L, P, near, num, text, shown, mid, answers });
  const asks = require('./numbers/questions.js')[S.slug]; if (asks) { const text = fs.readFileSync(path.join(__dirname, '../src/sections', S.slug, 'concepts.json'), 'utf8'); asks.forEach(([words, x, typed, tol]) => { near(text.includes(words), true, 0, `“${words}” is no longer in the questions`); near(+x, +typed, tol, `question “${words}”`); }); }
  if (process.argv[2]) { const rest = Object.keys(v).filter(k => !asked.has(k)); if (rest.length) console.log('without a check of their own:', rest.join(' ')); }
}
if (!process.argv[2] || process.argv[2] === 'start') {      // the basics
  const { FIG } = load(sections[0]);
  const near = (a, b, tol, s) => { n++; if (!(abs(a - b) <= tol)) bad.push(`start: ${s}: ${a}, expected ${b}`); };
  const mid = (f, a, b, N = 4000) => { let s = 0; const h = (b - a) / N; for (let i = 0; i < N; i++) s += f(a + (i + 0.5) * h); return s * h; };
  { const { v: w, spread } = require('../src/start/bridges.js')({ FIG }), asked = new Set(), has = k => { asked.add(k); return parseFloat(w[k].replace('−', '-')); }; require('./numbers/bridges.js')({ near, mid, spread, shown: (k, x) => near(has(k), x, 0.501 * 10 ** -(w[k].split('.')[1] || '').length, k) }); const rest = Object.keys(w).filter(k => !asked.has(k)); if (rest.length) bad.push('bridges: no calculation of ' + rest.join(' ')); }
}
if (!process.argv[2] || process.argv[2] === 'tables') { const seed = +(process.argv[3] || 1); require('./numbers/tables.js')({ seed, near: (a, b, tol, t) => { n++; if (!(abs(a - b) <= tol)) bad.push(`tables, seed ${seed}: ${t}: ${a}, expected ${b}`); } }); }
if (bad.length) { console.error(bad.join('\n')); process.exit(1); } console.log(`check-numbers: ${n} comparisons passed`);
