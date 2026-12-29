/* Figures of the section on dimensionless groups. Uses fig.js (FIG), numerics.js (NU), sphere.js (SPHERE, synthetic tests), noise.js (NOISE, measured) and similar.js (SIM). */
(() => {
  const { f, range, line, text, dot, frame, rows, add } = FIG, { log10, max, min, sqrt } = Math, COL = ['exp', 'accent', 'comp', 'ink'], lg = log10;
  const name = s => `${s.g.name}, D = ${f(100 * s.D, 0)} cm`, sup = { '-5': '10⁻⁵', '-4': '10⁻⁴', '-3': '10⁻³', '-2': '0.01', '-1': '0.1', 0: '1', 1: '10', 2: '100', 3: '1000', 4: '10⁴', 5: '10⁵' };

  /* ---------- four spheres: raw values and groups ---------- */
  add('collapse', { w: 704, h: 320, label: 'Left: the drag force of four spheres in air and water against the speed, four separate curves. Right: the drag coefficient of the same tests against the Reynolds number, where all points lie on one curve.', draw() {
    const A = frame({ x0: 56, y0: 30, w: 270, h: 216, xmin: -1.5, xmax: 1.7, ymin: -5, ymax: 0.5, xt: [-1, 0, 1], yt: [-5, -4, -3, -2, -1, 0], fx: x => sup[x], fy: y => sup[y], xlab: 'speed U, m/s', ylab: 'drag F, N', dx: 40 }), B = frame({ x0: 420, y0: 30, w: 266, h: 216, xmin: 2.5, xmax: 5.4, ymin: -0.5, ymax: 0.1, xt: [3, 4, 5], yt: [-0.398, -0.301, -0.155, 0], fx: x => sup[x], fy: y => f(10 ** y, 1), xlab: 'Reynolds number Re', ylab: 'drag coefficient', dx: 34 });
    let s = text([56, 20], 'Five quantities with units', { cls: 'state' }) + A.svg + text([420, 20], 'Two groups', { cls: 'state' }) + B.svg + B.curve(range(2.5, 5.3, 0.05).map(x => [x, lg(SPHERE.cd(10 ** x))]), 'mach', 1.6);
    SPHERE.series.forEach((q, k) => { s += A.curve(q.pts.map(p => [lg(p.U), lg(p.F)]), COL[k], 1.4); q.pts.forEach(p => { s += dot([A.X(lg(p.U)), A.Y(lg(p.F))], COL[k], 3.6) + dot([B.X(lg(p.Re)), B.Y(lg(p.F / (0.5 * q.g.rho * p.U ** 2 * Math.PI * q.D ** 2 / 4)))], COL[k], 3.6); }); });
    SPHERE.series.forEach((q, k) => { const x = 40 + k * 168; s += dot([x, 306], COL[k], 4.4) + text([x + 10, 310], name(q), { cls: 'axlab', c: COL[k] }); }); return s; } });

  /* ---------- choose the exponents ---------- */
  // the scatter of log10(F / (rho U^b D^c)) about a cubic in log10(Re), over all four series
  const ALL = SPHERE.series.flatMap((q, k) => q.pts.map(p => ({ k, q, p, x: lg(p.Re) }))), fitOf = (b, c) => { const y = ALL.map(o => lg(o.p.F / (o.q.g.rho * o.p.U ** b * o.q.D ** c))), R = o => [1, o.x - 4, (o.x - 4) ** 2, (o.x - 4) ** 3], w = NU.lsq(ALL.map(R), y).x, e = y.map((v, i) => v - NU.dot(R(ALL[i]), w)); return { y, mean: y.reduce((a, v) => a + v, 0) / y.length, w, R, s: sqrt(NU.dot(e, e) / (y.length - 4)) }; };
  add('exponents', { w: 704, h: 370, label: 'The drag force of the four spheres divided by the density and by chosen powers of the speed and the diameter, against the Reynolds number. With the exponents two and two the four series fall on one curve.',
    specs: [{ k: 'b', label: 'Power of U', unit: '', min: 0, max: 3, step: 0.25, v: 1, dec: 2 }, { k: 'c', label: 'Power of D', unit: '', min: 0, max: 3, step: 0.25, v: 1, dec: 2 }],
    draw(S) {
      const q = fitOf(S.b, S.c), F = frame({ x0: 60, y0: 34, w: 400, h: 276, xmin: 2.5, xmax: 5.4, ymin: -2.6, ymax: 2.6, xt: [3, 4, 5], yt: [-2, -1, 0, 1, 2], fx: x => sup[x], fy: y => sup[y], xlab: 'Reynolds number Re', ylab: 'F/(ρUᵇDᶜ), divided by its mean', dx: 40 }); let s = text([60, 22], `F/(ρUᵇDᶜ) with b = ${f(S.b, 2)} and c = ${f(S.c, 2)}`, { cls: 'state' }) + F.svg;
      SPHERE.series.forEach((r, k) => { const l = ALL.map((o, i) => [o, q.y[i] - q.mean]).filter(z => z[0].k === k).map(([o, y]) => [o.x, y]); s += F.curve(l, COL[k], 1.4) + l.map(p => (Math.abs(p[1]) < 2.6 ? dot([F.X(p[0]), F.Y(p[1])], COL[k], 3.6) : '')).join('') + dot([492, 200 + k * 26], COL[k], 4.4) + text([504, 204 + k * 26], name(r), { cls: 'axlab', c: COL[k] }); });
      const unit = S.b === 2 && S.c === 2; return s + rows(484, 70, 204, [['Scatter about one curve', `${f(100 * (10 ** q.s - 1), 0)}%`, unit ? 'exp' : 'comp'], ['Unit of the result', unit ? 'none' : 'depends on b, c'], ['Random error in the data', '3%']], 34); } });

  /* ---------- the peaks of the noise spectra ---------- */
  add('peaks', { w: 704, h: 270, label: 'Frequency of the loudest band for airfoils of six chords at two speeds. Left in hertz, right as a Strouhal number with the displacement thickness. At the lower speed the Strouhal number is nearly the same for all chords, at the higher speed it is not.', draw() {
    const X = NOISE.chords.map(lg), A = frame({ x0: 60, y0: 30, w: 250, h: 184, xmin: -1.7, xmax: -0.4, ymin: 2.8, ymax: 4, xt: [X[0], X[2], X[5]], yt: [3, 3.301, 3.699], fx: x => f(100 * 10 ** x, 1), fy: y => Math.round(10 ** y), xlab: 'chord, cm', ylab: 'peak frequency, Hz', dx: 44 }), B = frame({ x0: 400, y0: 30, w: 250, h: 184, xmin: -1.7, xmax: -0.4, ymin: -2, ymax: -0.8, xt: [X[0], X[2], X[5]], yt: [-2, -1.699, -1.301, -1], fx: x => f(100 * 10 ** x, 1), fy: y => f(10 ** y, 2), xlab: 'chord, cm', ylab: 'peak Strouhal number', dx: 40 }); let s = A.svg + B.svg;
    [[NOISE.speeds[0], 'exp'], [NOISE.speeds[3], 'comp']].forEach(([U, c]) => { const l = NOISE.chords.map(q => NOISE.peak(NOISE.at(q, U, 0))); [[A, 'f'], [B, 'St']].forEach(([F, k]) => { const P = l.map((p, i) => [X[i], lg(p[k])]); s += F.curve(P, c, 1.8) + P.map(p => dot([F.X(p[0]), F.Y(p[1])], c, 4.4)).join(''); }); });
    return s + text([300, 50], '31.7 m/s', { at: 'end', c: 'exp' }) + text([300, 70], '71.3 m/s', { at: 'end', c: 'comp' }); } });

  FIG.groups = { fitOf, ALL };
})();
