/* Every number quoted in this section, written as {{v:name}}. tools/numbers/state-space-and-stability.js checks them by another route. */
module.exports = ({ FIG, MOTION, NU }) => {
  const { f, ss } = FIG, { log, exp, sqrt, PI, max } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, J = MOTION.JET, D = PI / 180;
  { const l = ss.PULL(), t = l.slice(0, 200).reduce((a, b) => (b.h > a.h ? b : a)); put('top.t', t.t, 0); put('top.h', Math.round(t.h / 10) * 10, 0); }
  { const x = NU.lsq(J.A, J.B.map(b => b * D)).x; put('st.u', x[0], 2); put('end.u', -x[0], 0); put('st.w', x[1], 2); put('st.th', x[3], 4); put('st.c', J.U * x[3] - x[1], 2); }
  const w = sqrt(4 - 0.04); put('piv.w', w, 2); put('piv.T', 2 * PI / w, 2); put('piv.h', log(2) / 0.2, 1); put('e.n', 2 * PI / w / 0.1, 0);
  { const E = exp(-0.2), F = 60 * (1 - E); put('r.E', E, 4); put('r.F', F, 2); put('r.1', F, 2); put('r.2', E * F + F, 2); }
  { const u = MOTION.eig(ss.UP.A).map(z => z[0]); put('up.1', u[0], 2); put('up.2', u[1], 2); put('up.d', log(2) / u[0], 2); }
  { let a = 0.3, b = 0.8; for (let i = 0; i < 40; i++) { const c = (a + b) / 2; if (ss.size(ss.closed(6.5, 1.3, c)) < 1) a = c; else b = c; } put('f.lim', a, 2); }
  put('g.4', ss.g1(4), 3); { const p = MOTION.eig(J.A)[0][1]; put('ph.T', 2 * PI / p, 0); put('ph.u', MOTION.gain(J.A, J.B, [1, 0, 0, 0], p) * D, 0); }
  put('l.28', MOTION.spread(2.8), 2); put('l.37', MOTION.spread(3.7, 200000), 2); put('l.4', log(2), 2);
  { const t = ss.TW().l.map(q => q.t); put('c.gain', t[3] - t[0], 0); put('c.l', 1.4, 1); put('c.100', log(100) / 1.4, 1); }
  return v;
};
