/* Every number quoted in this section, written as {{v:name}}. tools/numbers/sequences-and-attention.js checks them by another route. */
module.exports = ({ FIG, FLEET, ATTEND }) => {
  const { f, seq } = FIG, v = {}, put = (k, x, d = 0) => { v[k] = f(x, d); }, R = FLEET.results, big = n => String(n).replace(/\B(?=(\d{3})+$)/g, '\u202f'), T = FLEET.engines.map(e => e.length);
  put('life.lo', Math.min(...T)); put('life.hi', Math.max(...T)); v['win.n'] = big(T.reduce((s, t) => s + t - 29, 0));
  [['r1', 0, 0], ['e1', 0, 1], ['r2', 2, 0], ['e2', 2, 1]].forEach(([k, i, j]) => put('lk.' + k, R.leak[i][j], 1));
  Object.keys(R.rms).forEach(k => put('r.' + k, seq.mean(R.rms[k]), 1)); put('tr.lo', Math.min(...R.rms.transformer), 1); put('tr.hi', Math.max(...R.rms.transformer), 1);
  ['gru', 'transformer', 'forest'].forEach(k => put('nr.' + k, seq.mean(R.near[k]), 1)); R.gap.gru.forEach((g, i) => { put(i ? 'gn.lo' : 'gp.lo', g[0], 1); put(i ? 'gn.hi' : 'gp.hi', g[1], 1); });
  v['ev.wa'] = big(R.event.weights.attention); v['ev.wg'] = big(R.event.weights.gru);
  { const r = ATTEND.match(ATTEND.last(FLEET.test[seq.ME], 30), { L: 30, sharp: 20 }); put('mt.lo', r.lo); put('mt.hi', r.hi); put('mt.p', r.y); put('mt.y', FLEET.left[seq.ME]); put('fl.in', 100 * ATTEND.rival({ L: 30, sharp: 20 }).inside); }
  put('gt.keep', 100 * (1 - 1 / (1 + Math.exp(10))) ** 97, 1);
  return v;
};
