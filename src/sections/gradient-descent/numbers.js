/* Every number quoted in this section, written as {{v:name}}. tools/numbers/gradient-descent.js checks them by another route. */
module.exports = ({ FIG, DOWN }) => {
  const { f, gd } = FIG, { sqrt, hypot, log, exp } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); };
  { const [A, B] = gd.three(); put('w.lo', B.J[60], 1); put('w.hi', A.J[60], 1); }
  { const z = gd.zig(), g = gd.BOWL.g(...gd.P0), go = h => gd.BOWL.J(3 - h * g[0], 2 - h * g[1]); put('e1.a', go(0.1), 2); put('e1.b', go(0.4), 2); put('e1.h', z[0].h, 3); put('e1.c', z[1].J, 2); put('e1.r', 100 * z[1].J / z[0].J, 0); put('e2.max', 1 / 3, 3); }
  { const n = gd.plainMom(); v['n.plain'] = String(n.na); v['n.mom'] = String(n.nb); put('e3.a', log(100) / log(101 / 99), 0); put('e3.b', log(100) / log(11 / 9), 0); }
  gd.valley().forEach((q, i) => { v['v.' + ['plain', 'mom', 'adam'][i]] = String(q.n).replace(/(\d)(\d{3})$/, '$1,$2'); });
  { const g = x => hypot(...DOWN.ONE.g(x, 0)); put('f.a', g(3), 2); put('f.b', g(8), 4); }
  { const d = gd.D(), s2 = d.rows.reduce((s, q) => { const r = d.p[0] * q[0] + d.p[1] * q[1] - q[2]; return s + 4 * r * r * (q[0] ** 2 + q[1] ** 2); }, 0) / d.n, q = gd.floorRuns(), end = l => l.slice(-18).reduce((s, x) => s + x[1], 0) / 18; put('d.min', d.J(d.p), 2); put('d.s2', s2, 1); put('fl.one', 0.1 * s2 / 4, 2); put('fl.some', 0.1 * s2 / 256, 4); put('fl.o', end(q.one), 2); put('fl.s', end(q.some), 4); }
  { let x = 2; for (let i = 0; i < 60; i++) x = 2 * log(1 + x); v['s.k'] = '200'; put('s.a', 1 / (0.1 * 200), 2); put('s.x', x, 1); put('s.d', 1 - exp(-x), 2); put('s.e', x / (1 + x), 2); }
  v['p3.k'] = '92,100'; put('p4.k', log(0.5) / log(0.9), 2); put('p6.a', 100 * (1 - 0.9 ** 40), 1); put('p6.b', 100 * (1 - 0.999 ** 40), 1);
  return v;
};
