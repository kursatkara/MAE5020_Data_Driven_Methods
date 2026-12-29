/* The bridges (averages, matrices): their numbers, calculated in another way than in src/start/bridges.js. */
module.exports = ({ near, shown, mid, spread }) => {
  const { PI, sqrt, exp, log, cos, sin, abs } = Math;
  // the Python primer: the noise table, by its four speeds
  { const by = {}; require('fs').readFileSync(require('path').join(__dirname, '../../notebooks/data/airfoil_self_noise.dat'), 'utf8').split(/\r?\n/).filter(l => l.trim()).forEach(l => { const w = l.trim().split('\t').map(Number), g = by[w[3]] = by[w[3]] || [0, 0]; g[0]++; g[1] += w[5]; }); const g = Object.values(by), n = k => g.reduce((a, x) => a + x[k], 0), s = u => [by[u[0]][0] + by[u[1]][0], by[u[0]][1] + by[u[1]][1]], hi = s(['55.5', '71.3']), lo = s(['31.7', '39.6']); shown('y.Re', 317 * 3048 / 15e4);shown('y.rows', n(0)); shown('y.cols', 6); shown('y.fast', hi[0]); shown('y.mf', hi[1] / hi[0]); shown('y.ms', lo[1] / lo[0]); }
  // averages
  { const u = [9.8, 10.4, 10.1, 9.7, 10.5]; let pairs = 0; for (const a of u) for (const b of u) pairs += (a - b) ** 2 / 2; shown('a.m', 50.5 / 5); shown('a.sum', pairs / 5); shown('a.var', pairs / 20); shown('a.sd', sqrt(pairs / 20)); }
  shown('a.bad', 10.1 + (99 - 10.5) / 5);
  { const n = 1000; let s = 0; for (let i = 0; i < n; i++) s += (10 + 2 * sqrt(2) * cos(2 * PI * i / n)) ** 2 / n; shown('a.sq', s); shown('a.sq%', s - 100); }
  shown('a.ind', sqrt(0.36 + 0.64)); shown('a.same', sqrt(0.36 + 0.64 + 2 * 0.48));
  shown('a.N', 60); shown('a.err', sqrt(2.25 * 10 / 600)); shown('a.naive', sqrt(2.25 / 6000)); shown('a.ratio', sqrt(6000 / 60)); shown('a.long', 10 * 2.25 / 0.01 / 60);
  const erf = x => { let s = x, t = x; for (let n = 1; n < 80; n++) { t *= -x * x / n; s += t / (2 * n + 1); } return 2 / sqrt(PI) * s; }, P = k => erf(k / sqrt(2)); [1, 2, 3].forEach(k => { shown('a.in' + k, 100 * P(k)); shown('a.out' + k, 1 / (1 - P(k))); });
  // the mean of the largest of N values: the integral of 1 - F^N above zero minus that of F^N below
  const F = x => (1 + (abs(x) < 5 ? erf(x / sqrt(2)) : Math.sign(x))) / 2, top = N => mid(x => 1 - F(x) ** N, 0, 8, 2000) - mid(x => F(x) ** N, -8, 0, 2000); shown('a.top100', top(100)); shown('a.top1000', top(1000));
  // the scatter of the computed means against the exact sum over all pairs of readings; 500 records know it to about 3%
  for (const [T, s] of spread) { const n = 10 * T, c = exp(-0.1); let v = n; for (let k = 1; k < n; k++) v += 2 * (n - k) * c ** k; near(s / sqrt(v / n / n), 1, 0.12, `scatter of the means for T = ${T}`); }
  // matrices: the singular values of [[2,1],[0,1]] as the largest and the smallest length of A x on the unit circle
  { let hi = 0, lo = 9; for (let i = 0; i < 100000; i++) { const t = PI * i / 1e5, l = Math.hypot(2 * cos(t) + sin(t), sin(t)); hi = Math.max(hi, l); lo = Math.min(lo, l); } shown('m.s1', hi); shown('m.s2', lo); shown('m.kappa', hi / lo); shown('m.sq', 4 + 1 + 1); shown('m.share', 100 * hi * hi / (4 + 1 + 1)); }
  { const A = [[1, 0], [1, 1], [1, 2]], b = [1, 2, 2]; let best = [1e9]; for (let i = 0; i <= 300; i++) for (let j = 0; j <= 100; j++) { const x = [i / 150, j / 100], e = A.reduce((s, r, k) => s + (r[0] * x[0] + r[1] * x[1] - b[k]) ** 2, 0); if (e < best[0]) best = [e, ...x]; } shown('m.x1', best[1]); shown('m.x2', best[2]); }
  shown('m.c', (3 + 1) / 1.41421356);
  { let best = 0, at = 0; for (let i = 0; i < 36000; i++) { const t = i / 100, x = 3 * cos(t * PI / 180) + 4 * sin(t * PI / 180); if (x > best) { best = x; at = t; } } shown('m.lag', at); near(best, 5, 1e-6, 'amplitude of 3 cos + 4 sin'); }
  // the damped oscillator, integrated in time (Runge–Kutta): its maxima give the period and the loss per cycle
  { const w = 2 * PI, f = ([x, y]) => [y, -0.1 * w * y - w * w * x], dt = 1e-4, peaks = []; let q = [1, 0], t = 0; const add = (a, b, h) => [a[0] + h * b[0], a[1] + h * b[1]]; while (peaks.length < 2) { const a = f(q), b = f(add(q, a, dt / 2)), c = f(add(q, b, dt / 2)), d = f(add(q, c, dt)), n = [0, 1].map(i => q[i] + dt / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i])); if (q[1] > 0 && n[1] <= 0) { const k = q[1] / (q[1] - n[1]); peaks.push([t + k * dt, q[0] + k * (n[0] - q[0])]); } q = n; t += dt; }
    const T = peaks[1][0] - peaks[0][0], r = peaks[1][1] / peaks[0][1], g = log(r) / T; shown('m.per', r); shown('m.loss', 100 * (1 - r)); shown('m.w', 2 * PI / T); shown('m.g', g); shown('m.half', T * log(0.5) / log(r)); shown('m.mu', r ** (0.1 / T)); shown('m.arg', 36 / T); }
  // the four cases: least squares by descent on the squared error, the others by search or in logarithms
  { const D = [[0, 5, 61], [10, 5, 39], [20, 5, 22], [10, -5, -81]]; let a = 0, b = 0; for (let i = 0; i < 40000; i++) { let ga = 0, gb = 0; for (const [p, d, q] of D) { const r = a * p + b * d - q; ga += r * p; gb += r * d; } a -= 1e-3 * ga; b -= 1e-3 * gb; } shown('f.Lp', a); shown('f.Ld', b); shown('f.tau', -1 / a);
    const L = [0.3, 0.4, 0.5], h = [91, 51, 33], g = L.map((l, i) => exp(log(h[i]) + 2 * log(l))); g.forEach((q, i) => shown('f.b' + (i + 1), q)); const m = g.reduce((x, y) => x + y) / 3; shown('f.bm', m); shown('f.b8', exp(log(m) - 2 * log(0.8))); const k = (h[2] - h[0]) / 0.2; shown('f.bl', (91 + 51 + 33) / 3 + k * (0.8 - 0.4));
    shown('f.th', 250 / 288.15); shown('f.de', 60 / 101.325); shown('f.W', exp(log(50) + 0.5 * log(250 / 288.15) - log(60 / 101.325))); shown('f.oc', 95 * 60 / 30); let n = 0; for (let t = 95; t <= 30 * 24 * 60; t += 95) n++; shown('f.or', n); shown('f.sig', 21 / 4); }
};
