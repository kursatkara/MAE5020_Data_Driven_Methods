/* Every number quoted in this section, written as {{v:name}}. tools/numbers/data-as-a-matrix.js checks them by another route. */
module.exports = ({ FIG, NOISE }) => {
  const { f, first: { TEMP, spoiled, stats } } = FIG, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, { tests, rows, chords, speeds } = NOISE, all = k => tests.flatMap(t => (Array.isArray(t[k]) ? t[k] : t.f.map(() => t[k]))), lo = l => Math.min(...l), hi = l => Math.max(...l), n = tests.map(t => t.f.length);
  put('m', rows, 0); v.rows = '1,503'; put('tests', tests.length, 0); put('n.lo', lo(n), 0); put('n.hi', hi(n), 0); put('n.1', tests[0].f.length, 0); put('chords', chords.length, 0); put('speeds', speeds.length, 0); put('per', rows / tests.length, 1);
  put('f.lo', lo(all('f')), 0); v['f.hi'] = '20,000'; put('a.hi', hi(all('a')), 1); put('c.lo', 100 * lo(chords), 1); put('c.hi', 100 * hi(chords), 1); put('U.lo', lo(speeds), 1); put('U.hi', hi(speeds), 1); put('d.lo', 1000 * lo(all('d')), 1); put('d.hi', 1000 * hi(all('d')), 0); put('L.lo', lo(all('L')), 0); put('L.hi', hi(all('L')), 0);
  { const q = stats(all('L')); put('L.m', q.m, 1); const m = all('L').reduce((a, b) => a + b) / rows; put('L.s', Math.sqrt(all('L').reduce((a, x) => a + (x - m) ** 2, 0) / (rows - 1)), 1); }
  put('kB', rows * 6 * 8 / 1000, 0); put('snap.MB', 10000 * 200 * 8 / 1e6, 0);
  { const a = stats(TEMP), b = stats(spoiled(2, -999)); put('b.m0', a.m, 1); put('b.s0', a.s, 1); put('b.m', b.m, 1); put('b.s', b.s, 0); put('b.med', b.med, 1); }
  { const p = l => { const q = l.map(t => NOISE.peak(t).L); return hi(q) - lo(q); }; put('peak', hi(chords.map(c => p(speeds.map(U => NOISE.at(c, U, 0))))), 1); put('fifth', 50 * Math.log10(hi(speeds) / lo(speeds)), 1); }
  put('D.MB', rows ** 2 * 8 / 1e6, 0); put('D.ops', rows * (rows - 1) / 2 / 1e6, 2);
  { const R = tests.flatMap((t, i) => t.f.map(q => [i, Math.log(q), t.a, t.c, t.U, t.d])), s = [1, 2, 3, 4, 5].map(j => { const l = R.map(r => r[j]), m = l.reduce((a, b) => a + b) / rows; return Math.sqrt(l.reduce((a, x) => a + (x - m) ** 2, 0) / (rows - 1)); }); let same = 0;
    R.forEach((a, i) => { let best = Infinity, who = -1; R.forEach((b, k) => { if (k === i) return; let d = 0; for (let j = 0; j < 5; j++) d += ((a[j + 1] - b[j + 1]) / s[j]) ** 2; if (d < best) { best = d; who = b[0]; } }); if (who === a[0]) same++; }); put('nn', 100 * same / rows, 0); }
  put('p1.k', 2400 * 7 * 8 / 1000, 1); put('p2.m', (18 * 101.3 + 2 * -999) / 20, 2); put('p3.GB', 2e7 * 4 * 600 * 4 / 1e9, 0); put('p4.b', 100 * 20 / 106, 1); put('p5.GB', 1e5 ** 2 * 8 / 1e9, 0);
  // the fit of the report for a tripped boundary layer: thickness at zero angle, then its growth on the suction side. The viscosity is the one that fits best
  { const lg = Math.log10, d = (c, U, a, nu) => { const Re = U * c / nu, l = lg(Re), d0 = Re <= 3e5 ? 0.0601 * Re ** -0.114 : 10 ** (3.411 - 1.5397 * l + 0.1059 * l * l); return c * d0 * (a <= 5 ? 10 ** (0.0679 * a) : a <= 12.5 ? 0.381 * 10 ** (0.1516 * a) : 14.296 * 10 ** (0.0258 * a)); }; put('dfit', Math.ceil(1e4 * Math.max(...tests.map(t => Math.abs(d(t.c, t.U, t.a, 1.453e-5) / t.d - 1)))) / 100, 2); }
  return v;
};
