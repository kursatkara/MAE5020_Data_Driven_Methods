/* Figures of the first section. Uses fig.js (FIG) and noise.js (NOISE, the measured airfoil noise). */
(() => {
  const { f, range, line, area, text, dot, frame, rows, add } = FIG, { max, min, abs, log10, sqrt, floor } = Math, mid = { at: 'middle' };
  const T1 = NOISE.tests[0], T2 = NOISE.tests[1];

  /* ---------- the table ---------- */
  add('table', { w: 704, h: 352, label: 'The first rows of the airfoil noise table. Each row is one frequency band of one test, each column one quantity with its unit. The first five columns form the matrix X, the last column, the sound level, is the vector y. The rows of the first test share all values but the frequency and the level.', draw() {
    const cols = [['f', 'Hz', 0], ['α', '°', 1], ['c', 'm', 4], ['U', 'm/s', 1], ['δ*', 'm', 5], ['L', 'dB', 1]], x = [170, 232, 304, 376, 468, 588], R = [...range(0, 3, 1).map(i => [T1, i]), null, [T1, T1.f.length - 1], ...range(0, 1, 1).map(i => [T2, i]), null], y0 = 84, h = 27; let s = '';
    s += area([[100, 58], [480, 58], [480, y0 + h * 9 - 12], [100, y0 + h * 9 - 12]], 'soft', '', 0) + area([[526, 58], [602, 58], [602, y0 + h * 9 - 12], [526, y0 + h * 9 - 12]], 'soft', '', 0);
    cols.forEach(([n, u], j) => { s += text([x[j], 26], n, { at: 'end', c: j === 5 ? 'accent' : '' }) + text([x[j], 46], u, { at: 'end', cls: 'axlab' }); });
    R.forEach((r, i) => { const y = y0 + i * h; if (!r) { x.forEach(a => { s += text([a - 12, y], '⋮', { at: 'end' }); }); return; } const [t, k] = r; [t.f[k], t.a, t.c, t.U, t.d, t.L[k]].forEach((v, j) => { s += text([x[j], y], f(v, cols[j][2]), { at: 'end', cls: 'rowa', c: j === 5 ? 'accent' : j && t === T1 ? 'mach' : '' }); }); });
    s += line([84, y0 - 18], [84, y0 + 4 * h + 6], 'exp', 3) + text([76, y0 + 1.6 * h], 'test 1', { at: 'end', c: 'exp' }) + text([76, y0 + 2.4 * h], `${T1.f.length} rows`, { at: 'end', cls: 'axlab', c: 'exp' }) + line([84, y0 + 4 * h + 12], [84, y0 + 7 * h], 'comp', 3) + text([76, y0 + 6 * h], 'test 2', { at: 'end', c: 'comp' });
    s += text([290, 340], `X: ${NOISE.rows} rows, 5 columns`, mid) + text([564, 340], 'y', { at: 'middle', c: 'accent' }); return s + text([616, y0 + 3], 'one row:', { cls: 'axlab' }) + text([616, y0 + 21], 'one band', { cls: 'axlab' }) + text([616, y0 + 39], 'of one test', { cls: 'axlab' }); } });

  /* ---------- rows of one test are one curve ---------- */
  add('spectra', { w: 704, h: 300, label: 'Measured spectra of three tests of the table. Each test is a smooth curve of 13 to 16 points. Left out, a single point can be guessed from its neighbors in the same test.', draw() {
    const F = frame({ x0: 52, y0: 26, w: 470, h: 214, xmin: 2.44, xmax: 4.3, ymin: 108, ymax: 140, xt: [2.699, 3, 3.301, 3.699, 4], yt: [110, 120, 130, 140], fx: x => Math.round(10 ** x), xlab: 'frequency, Hz', ylab: 'scaled level, dB', dx: 34 }), l = [[0.0508, 31.7, 'exp', 0], [0.1524, 71.3, 'accent', 0], [0.3048, 39.6, 'comp', 2]]; let s = F.svg;
    l.forEach(([c, U, col, i], k) => { const t = NOISE.at(c, U, i), P = t.f.map((q, j) => [log10(q), t.L[j]]); s += F.curve(P, col, 2) + P.map(p => (p[1] >= 108 ? dot([F.X(p[0]), F.Y(p[1])], col, 3.6) : '')).join('') + dot([544, 58 + k * 62], col, 5) + text([556, 62 + k * 62], `c = ${f(100 * c, 1)} cm`, { c: col }) + text([556, 80 + k * 62], `${f(U, 1)} m/s, ${f(t.a, 1)}°, ${t.f.length} rows`, { cls: 'axlab' }); });
    return s; } });

  /* ---------- a few wrong entries ---------- */
  const TEMP = range(0, 39, 1).map(i => 293 + 0.8 * Math.sin(1.7 * i) + 0.5 * Math.cos(0.9 * i + 1)), WHERE = [11, 27, 5, 34, 19];
  const spoiled = (n, code) => TEMP.map((t, i) => (WHERE.slice(0, n).includes(i) ? code : t)), stats = l => { const m = l.reduce((a, b) => a + b, 0) / l.length, q = [...l].sort((a, b) => a - b); return { m, s: sqrt(l.reduce((a, b) => a + (b - m) ** 2, 0) / (l.length - 1)), med: (q[19] + q[20]) / 2 }; };
  add('bad', { w: 704, h: 320, label: 'Forty temperature readings near 293 kelvin. A few of them are replaced by a code for a missing value, and the mean and the standard deviation change strongly while the median stays.',
    specs: [{ k: 'n', label: 'Missing readings', unit: '', min: 0, max: 5, step: 1, v: 2, dec: 0 }, { k: 'code', label: 'Code in the file', unit: '', min: -999, max: 0, step: 999, v: -999, dec: 0 }],
    draw(S) {
      const l = spoiled(S.n, S.code), q = stats(l), F = frame({ x0: 62, y0: 26, w: 400, h: 240, xmin: 0, xmax: 41, ymin: -1050, ymax: 400, xt: [1, 10, 20, 30, 40], yt: [-900, -600, -300, 0, 300], fy: v => f(v, 0), xlab: 'number of the reading', ylab: 'value in the file, K', dx: 46 }); let s = F.svg;
      l.forEach((t, i) => { const b = WHERE.slice(0, S.n).includes(i); s += dot([F.X(i + 1), F.Y(t)], b ? 'comp' : 'exp', b ? 5 : 3.4); }); s += line([F.X(0), F.Y(q.m)], [F.X(41), F.Y(q.m)], 'accent', 2.4) + text([F.X(40.6), F.Y(q.m) + (q.m > 280 ? 20 : 18)], 'mean', { at: 'end', c: 'accent', halo: true });
      return s + rows(500, 90, 186, [['Mean', f(q.m, 1) + ' K', 'accent'], ['Median', f(q.med, 1) + ' K'], ['Standard deviation', f(q.s, 1) + ' K'], ['Mean without them', f(stats(TEMP).m, 1) + ' K', 'exp']], 34); } });

  FIG.first = { TEMP, spoiled, stats };
})();
