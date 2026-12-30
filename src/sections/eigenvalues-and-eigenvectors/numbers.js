/* Every number quoted in this section, written as {{v:name}}. tools/numbers/eigenvalues-and-eigenvectors.js checks them by another route. */
module.exports = ({ FIG, RULE }) => {
  const { f, ev } = FIG, { sqrt, hypot, acos, atan2, log, PI, abs, exp } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, R = PI / 180;
  { const r = sqrt(25 / 4 + 2), a = 2.5 + r, b = 2.5 - r, p = [2, a - 1], q = [2, b - 1], P = hypot(...p), Q = hypot(...q); put('e1.a', a, 3); put('e1.b', b, 3); put('e1.bb', -b, 3); put('e1.v1', a - 1, 3); put('e1.v2', b - 1, 3); put('e1.u1', 2 / P, 3); put('e1.u2', p[1] / P, 3); put('e1.w1', 2 / Q, 3); put('e1.w2', q[1] / Q, 3); put('e1.ang', acos(abs(4 + p[1] * q[1]) / P / Q) / R, 0); }
  { const x = [(2 * 2.5 ** 5 - 2) / 3, (2.5 ** 5 + 2) / 3]; put('e2.x', x[0], 2); put('e2.y', x[1], 2); put('e2.r', x[1] / x[0], 3); }
  { const e = RULE.eig(ev.SK), a = e.v.map(q => (atan2(q[1], q[0]) / R + 180) % 180); put('st.a', a[0], 1); put('st.b', a[1], 1); put('st.p', 100 * (e.l[0] / 90 - 1), 0); }
  { const { short: s, long: l } = ev.jet(), U = RULE.U; [['s', s], ['l', l]].forEach(([k, q]) => { put(`j.${k}g`, q.g, k === 's' ? 3 : 5); put(`j.${k}w`, q.w, k === 's' ? 3 : 4); put(`j.${k}T`, q.T, k === 's' ? 1 : 0); put(`j.${k}h`, q.half, k === 's' ? 1 : 0); put(`j.${k}u`, q.per[0], 1); put(`j.${k}a`, q.per[1] / U / R, 2); }); put('j.tr', RULE.JET.reduce((t, r, i) => t + r[i], 0), 3); }
  { const t = ev.RE * log(2), a = atan2(1, ev.RE); put('l.u', ev.lift(t)[0], 0); put('l.t', t, 1); put('l.a', a / R, 1); put('l.k', 1 / Math.tan(a / 2), 0); }
  put('p2.a', atan2(2, 1) / R, 2); put('p3.w', sqrt(24.91), 3); put('p3.T', 2 * PI / sqrt(24.91), 3); put('p3.h', log(2) / 0.3, 2); put('p4.s', 600 / 7, 1); put('p4.r', 2.7, 1); put('p5.a', atan2(1, 3) / R, 2); put('p5.s', sqrt(12), 2); put('p5.r', 1200 / 14, 1);
  return v;
};
