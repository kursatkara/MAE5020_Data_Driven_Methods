/* Every number quoted in this section, written as {{v:name}}. tools/numbers/averages-and-noise.js checks them by another route. */
module.exports = ({ FIG, NOISE, STAND }) => {
  const { f, averages: { corr, boot, rec } } = FIG, { mean, sd, T, V, runs } = STAND, { sqrt } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, dot = (a, b) => { const p = mean(a), q = mean(b); return a.reduce((s, x, i) => s + (x - p) * (b[i] - q), 0); };
  put('m.T', mean(T), 1); put('m.sum', dot(T, T), 2); put('m.var', sd(T) ** 2, 3); put('m.sd', sd(T), 3); put('m.bad', mean([4.9, 5.3, 5.1, 5, 52]), 1); put('m.med', 5.1, 1); put('m.se', sd(T) / sqrt(5), 3); put('m.t', 2.776, 2); put('m.ci', 2.776 * sd(T) / sqrt(5), 2);
  { const c = dot(T, V), b = c / dot(V, V), e = T.map((t, i) => t - b * V[i]); put('c.sum', c, 2); put('c.cov', c / 4, 3); put('c.sV', sd(V), 3); put('c.r', c / sqrt(dot(T, T) * dot(V, V)), 2); put('c.slope', b, 1); put('c.left', sd(e), 3); put('c.left2', sd(e) * sqrt(4 / 3), 3); }
  { const C = corr(); put('t.ad', C[1][4], 2); put('t.ac', C[1][2], 2); put('t.cU', C[2][3], 2); put('t.fL', C[0][5], 2); v['t.rows'] = '1,503'; put('t.tests', NOISE.tests.length, 0); }
  put('n.CT', sqrt(1 + 0.09 + 1 + 0.64), 2); put('n.CT0', sqrt(0.09 + 1 + 0.64), 2);
  put('r.N', 200, 0); put('r.se', 0.3 / sqrt(200), 3); put('r.naive', 0.3 / sqrt(20000), 4); put('r.ratio', 10, 0);
  { const x = rec(0.05); put('b.1', STAND.blocks(x, 1), 4); put('b.500', STAND.blocks(x, 500), 3); }
  { const B = boot(); put('x.m', mean(runs), 3); put('x.med', 5.095, 3); put('x.s', sd(runs), 3); put('x.se', sd(runs) / sqrt(12), 3); put('x.bm', B.mean, 3); put('x.bmed', B.median, 3); put('x.exact', sd(runs) * sqrt(11 / 12) / sqrt(12), 3); }
  put('p1.s', sqrt(10 / 3), 2); put('p1.se', sqrt(10 / 12), 2); put('p2.c', 485 / 3, 1); put('p2.r', 485 / sqrt(5 * 47250), 3); put('p3.a', sqrt(6.75), 2); put('p3.b', sqrt(4.5), 2); put('p4.se', 0.8 / sqrt(120), 3); put('p4.T', 128, 0); put('p5.s', sqrt(3.2), 2); put('p5.se', sqrt(3.2 / 6), 2); put('p5.i', sqrt(32 / 6), 2);
  return v;
};
