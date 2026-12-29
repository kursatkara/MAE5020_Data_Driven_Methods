/* Figures of the section on averages and noise. Uses fig.js (FIG), noise.js (NOISE, measured) and stand.js (STAND, synthetic). Thrust in N. */
(() => {
  const { f, range, line, area, text, dot, frame, rows, add } = FIG, { sqrt, max, min, log10, floor, round, abs } = Math, { mean, sd } = STAND, cache = {}, mid = { at: 'middle' };
  // 20 s of thrust about its true mean of 5.10 N, 1000 readings per second, standard deviation 0.30 N
  const rec = m => cache[m] || (cache[m] = STAND.record(2, 20000, 0.001, m).map(q => 0.3 * q)), five = STAND.T;

  /* ---------- five runs ---------- */
  add('record', { w: 704, h: 262, label: 'Five readings of the thrust of a motor at the same setting, scattered between 4.9 and 5.3 newton. The mean of 5.10 is a line. A wide band shows one standard deviation on each side, and a narrow one a standard error on each side.', draw() {
    const m = mean(five), s = sd(five), e = s / sqrt(5), P = frame({ x0: 64, y0: 16, w: 370, h: 196, xmin: 0.4, xmax: 5.6, ymin: 4.7, ymax: 5.5, xt: [1, 2, 3, 4, 5], yt: [4.8, 5, 5.2, 5.4], fy: v => f(v, 1), xlab: 'run', ylab: 'thrust, N', dx: 42 }), band = (d, c) => area([[P.X(0.4), P.Y(m - d)], [P.X(5.6), P.Y(m - d)], [P.X(5.6), P.Y(m + d)], [P.X(0.4), P.Y(m + d)]], c, '', 0);
    let o = P.svg + band(s, 'soft') + band(e, 'laminar') + line([P.X(0.4), P.Y(m)], [P.X(5.6), P.Y(m)], 'accent', 2.6); five.forEach((q, i) => { o += dot([P.X(i + 1), P.Y(q)], 'ink', 5); });
    return o + rows(470, 62, 214, [['Mean', f(m, 2) + ' N', 'accent'], ['Standard deviation', f(s, 2) + ' N'], ['Standard error', f(e, 2) + ' N', 'exp']], 44) + text([470, 196], 'wide band: one reading', { cls: 'axlab' }) + text([470, 214], 'blue band: the mean', { cls: 'axlab', c: 'exp' }); } });

  /* ---------- correlations of the noise table ---------- */
  const corr = () => { if (cache.corr) return cache.corr; const D = NOISE.tests.flatMap(t => t.f.map((q, i) => [q, t.a, t.c, t.U, t.d, t.L[i]])), k = range(0, 5, 1), m = k.map(j => mean(D.map(r => r[j]))), s = k.map(j => sd(D.map(r => r[j]))); return (cache.corr = k.map(i => k.map(j => D.reduce((a, r) => a + (r[i] - m[i]) * (r[j] - m[j]), 0) / (D.length - 1) / s[i] / s[j]))); };
  add('corr', { w: 704, h: 304, label: 'The correlation coefficients of all pairs of the six columns of the airfoil noise table, as a square of numbers. The largest are 0.75 between thickness and angle, and minus 0.50 between chord and angle.', draw() {
    const C = corr(), n = ['frequency', 'angle', 'chord', 'speed', 'thickness', 'level'], w = 78, h = 38, x0 = 150, y0 = 40; let s = '';
    C.forEach((r, i) => { s += text([x0 - 10, y0 + i * h + 25], n[i], { at: 'end' }) + text([x0 + i * w + w / 2, 30], n[i], { cls: 'axlab', at: 'middle' }); r.forEach((q, j) => { const x = x0 + j * w, y = y0 + i * h, strong = i !== j && abs(q) >= 0.45; if (i !== j) s += `<rect x="${x}" y="${y}" width="${w}" height="${h}" style="fill:var(--${q > 0 ? 'exp' : 'comp'})" fill-opacity="${(0.5 * abs(q)).toFixed(3)}"/>`; s += `<rect x="${x + (strong ? 1.5 : 0)}" y="${y + (strong ? 1.5 : 0)}" width="${w - (strong ? 3 : 0)}" height="${h - (strong ? 3 : 0)}" style="fill:none;stroke:var(--${strong ? (q > 0 ? 'exp' : 'comp') : 'line'})" stroke-width="${strong ? 2.6 : 1}"/>`; s += text([x + w / 2, y + 25], i === j ? '1' : f(q, 2), { at: 'middle', c: i === j ? 'mach' : '' }); }); });
    return s + text([x0, 294], 'blue: rise together', { cls: 'axlab', c: 'exp' }) + text([x0 + 150, 294], 'red: one rises, the other falls', { cls: 'axlab', c: 'comp' }) + text([x0 + 380, 294], 'darker: stronger', { cls: 'axlab' }); } });

  /* ---------- block means ---------- */
  const LEN = [1, 2, 5, 10, 20, 50, 100, 200, 500, 1000], logs = v => log10(v);
  add('blocks', { w: 704, h: 344, label: 'Left: the first two seconds of a fluctuating thrust, with the means of blocks as steps. Right: the standard error calculated from the block means against the length of the blocks, on logarithmic scales. It grows with the length and becomes level near the true value.',
    specs: [{ k: 'b', label: 'Length of a block, step', unit: '', min: 0, max: 9, step: 1, v: 0, dec: 0 }, { k: 'm', label: 'Memory of the signal', unit: 's', min: 0.05, max: 0.2, step: 0.05, v: 0.05, dec: 2 }],
    draw(S) {
      const x = rec(+(+S.m).toFixed(2)), b = LEN[round(S.b)], all = LEN.map(q => STAND.blocks(x, q)), se = 0.3 * STAND.sure(20000, 0.001, S.m), P = frame({ x0: 54, y0: 34, w: 300, h: 210, xmin: 0, xmax: 2, ymin: 4, ymax: 6.2, xt: [0, 0.5, 1, 1.5, 2], yt: [4, 4.5, 5, 5.5, 6], fy: v => f(v, 1), xlab: 'time, s', ylab: 'thrust, N', dx: 36 }), Q = frame({ x0: 440, y0: 34, w: 246, h: 210, xmin: -3.1, xmax: 0.1, ymin: -3, ymax: -1, xt: [-3, -2, -1, 0], yt: [-3, -2, -1], fx: v => ({ '-3': '0.001', '-2': '0.01', '-1': '0.1', 0: '1' })[v], fy: v => ({ '-3': '0.001', '-2': '0.01', '-1': '0.1' })[v], xlab: 'length of a block, s', ylab: 'standard error, N', dx: 50 });
      let s = text([54, 22], `Blocks of ${b === 1 ? 'one reading' : b + ' readings'}, ${f(b / 1000, 3)} s`, { cls: 'state' }) + P.svg + P.curve(range(0, 400, 1).map(i => [i * 0.005, 5.1 + x[min(1999, i * 5)]]), 'exp', 1.2); if (b >= 20) for (let i = 0; i < floor(2000 / b); i++) { const m = 5.1 + mean(x.slice(i * b, i * b + b)); s += line([P.X(i * b / 1000), P.Y(m)], [P.X((i + 1) * b / 1000), P.Y(m)], 'accent', 3.4); }
      s += Q.svg + line([Q.X(-3.1), Q.Y(logs(se))], [Q.X(0.1), Q.Y(logs(se))], 'comp', 2, '7 5') + Q.curve(all.map((q, i) => [logs(LEN[i] / 1000), logs(q)]), 'accent', 2.4); all.forEach((q, i) => { s += dot([Q.X(logs(LEN[i] / 1000)), Q.Y(logs(q))], 'accent', LEN[i] === b ? 7 : 3.6); }); s += text([Q.X(-3), Q.Y(logs(se)) - 8], 'true error', { c: 'comp', halo: true });
      return s + rows(54, 316, 300, [['Error from these blocks', `${f(STAND.blocks(x, b), 4)} N`, 'accent']]) + rows(440, 316, 246, [['True error', `${f(se, 4)} N`, 'comp']]); } });

  /* ---------- bootstrap ---------- */
  const boot = () => { if (cache.boot) return cache.boot; const r = STAND.runs, B = 20000, g = NUrandom(11), M = [], D = []; for (let k = 0; k < B; k++) { const l = r.map(() => r[floor(12 * g())]).sort((a, b) => a - b); M.push(mean(l)); D.push((l[5] + l[6]) / 2); } return (cache.boot = { M, D, mean: sd(M), median: sd(D) }); };
  function NUrandom(seed) { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }
  add('boot', { w: 704, h: 250, label: 'Histograms of the means and of the medians of 20000 samples drawn with replacement from twelve readings. The means form a smooth bell. The medians take only a few values and form an uneven shape.', draw() {
    const B = boot(), one = (x0, l, name, c, e) => { const w = 0.01, k = range(4.95, 5.27, w).map(a => [a, l.filter(q => q >= a - w / 2 && q < a + w / 2).length / l.length]), top = max(...k.map(q => q[1])) * 1.1, P = frame({ x0, y0: 34, w: 280, h: 160, xmin: 4.94, xmax: 5.28, ymin: 0, ymax: top, xt: [5, 5.1, 5.2], yt: [], fx: v => f(v, 1), xlab: name + ', N', ylab: '' }); let s = P.svg; k.forEach(([a, q]) => { if (q) s += area([[P.X(a - w / 2), P.Y(0)], [P.X(a + w / 2), P.Y(0)], [P.X(a + w / 2), P.Y(q)], [P.X(a - w / 2), P.Y(q)]], 'soft', c, 1.2); }); return s + text([x0, 22], `standard error ${f(e, 3)} N`, { cls: 'state' }); };
    return one(40, B.M, 'mean of a new sample', 'exp', B.mean) + one(390, B.D, 'median of a new sample', 'accent', B.median); } });

  FIG.averages = { corr, boot, rec };
})();
