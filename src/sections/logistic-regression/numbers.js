/* Every number quoted in this section, written as {{v:name}}. tools/numbers/logistic-regression.js checks them by another route. */
module.exports = ({ FIG, LOGIT }) => {
  const { f, lr } = FIG, { exp, log } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, big = String;
  { const [a, b] = lr.straight(); put('l.31', a + 31 * b, 2); put('l.81', a + 81 * b, 2); }
  { const m = lr.fit(), p = T => m.p([T]); put('o.b', m.b, 2); put('o.w', m.w[0], 4); put('o.z53', m.z([53]), 2); put('o.p53', p(53), 2); put('o.z70', m.z([70]), 2); put('o.p70', p(70), 2); put('o.p75', p(75), 3); put('o.half', -m.b / m.w[0], 1); put('o.ten', exp(-10 * m.w[0]), 1); put('o.J', m.loss, 3); put('o.J0', -(7 * log(7 / 23) + 16 * log(16 / 23)) / 23, 3); v['o.steps'] = String(m.steps); put('o.p31', p(31), 4); put('o.lo31', lr.band(31)[0], 2);
    const l = [-log(p(53)), -log(p(70)), -log(1 - p(75))]; put('s.a', l[0], 2); put('s.b', l[1], 2); put('s.c', l[2], 2); put('s.J', (l[0] + l[1] + l[2]) / 3, 2); }
  { const g = lr.gear(); for (const [c, k] of [[g.half, ''], [g.low, 'l']]) { for (const n of ['TP', 'FN', 'FP', 'TN']) v['g.' + n + k] = big(c[n]); put('g.acc' + k, 100 * (c.TP + c.TN) / 4000, 1); put('g.rec' + k, 100 * c.TP / 120, 0); put('g.pre' + k, 100 * c.TP / (c.TP + c.FP), 0); put('g.fpr' + k, 100 * c.FP / 3880, 1); put('g.f1' + k, 2 * c.TP / (2 * c.TP + c.FP + c.FN), 2); } put('g.auc', g.roc.auc, 2); v['k.half'] = big(g.half.FP + 50 * g.half.FN); v['k.low'] = big(g.low.FP + 50 * g.low.FN); }
  put('b.p', 95 / 590, 2); { const e = [2, 1, 0].map(exp), s = e[0] + e[1] + e[2]; ['a', 'b', 'c'].forEach((k, i) => put('m.' + k, e[i] / s, 3)); put('m.J', -log(e[1] / s), 2); } put('c.bal', lr.calib().mean[1], 2);
  return v;
};
