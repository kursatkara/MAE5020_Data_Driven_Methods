/* Every number quoted in this section, written as {{v:name}}. tools/numbers/trees-and-clusters.js checks them by another route. */
module.exports = ({ FIG, TREES, GROUPS, LOGIT, CLASSIC }) => {
  const { f, tg } = FIG, { sqrt, log } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, O = LOGIT.ORINGS, mean = l => l.reduce((s, x) => s + x, 0) / l.length;
  { const b = tg.splits().find(q => q.t === 64.5); put('o.g0', tg.gini(O.map(q => q[1])), 3); put('o.g2', tg.gini(b.B), 3); put('o.g', b.G, 3); }
  { const loo = make => O.reduce((s, q, i) => { const l = O.filter((_, j) => j !== i); return s + (make(l.map(r => [r[0]]), l.map(r => r[1]))([q[0]]) - q[1]) ** 2; }, 0) / 23; put('l.one', loo((X, y) => TREES.grow(X, y, { depth: 1 }).at), 2); put('l.all', loo((X, y) => TREES.grow(X, y).at), 2); put('l.mean', loo((X, y) => () => mean(y)), 2); put('l.logit', loo((X, y) => LOGIT.fit(X, y).p), 2); }
  { const F = tg.full(), h = tg.four(); v['a.leaves'] = String(F.n); v['a.rows'] = String(tg.TR().length); put('a.tree', F.tu, 1); put('a.mean', tg.depths()[0].tu, 1); put('a.forest', h[4], 1); put('a.forest2', tg.score(tg.forest2().at, tg.TU()), 1); put('a.s', tg.score(tg.forestS().at, tg.TU(), tg.XS), 1); put('a.t', tg.score(tg.forestT().at, tg.TU(), tg.XT), 1); ['train', 'oob', 'row', 'group', 'tune'].forEach((k, i) => put('h.' + k, h[i], 1)); delete v['h.row']; }
  { const Y = tg.TU().map(r => r.y), S = w => { const E = w.list.slice(0, 100).map(t => tg.TU().map((r, i) => t.at(tg.X(r)) - Y[i])), n = E.length, m = Y.length, s2 = E.reduce((s, e) => s + e.reduce((q, x) => q + x * x, 0), 0) / n / m, all = Y.reduce((s, _, i) => s + E.reduce((q, e) => q + e[i], 0) ** 2, 0) / m; return [sqrt(s2), (all - n * s2) / (n * (n - 1)) / s2]; }, a = S(tg.forest()), b = S(tg.forest2()); put('t.s2', b[0], 1); put('t.r5', a[1], 1); put('t.r2', b[1], 1); }
  put('e3.a', 3 * sqrt(0.55), 2); put('e3.b', 3 * sqrt(0.505), 2); put('e3.c', 3 * sqrt(0.5), 2); put('e3.d', 3 * sqrt(0.307), 2);
  { const l = tg.away(); l.forEach((q, i) => { put('u.f' + (i + 1), q.wood, 1); put('u.c' + (i + 1), q.cubic, 1); put('u.l' + (i + 1), q.line, 1); }); v['u.n'] = String(l[3].n); put('u.off', -l[3].off, 1); }
  { const h = tg.high(); v['f.n'] = String(h.n); put('f.w', h.wood, 1); put('f.c', h.cubic, 1); put('f.l', h.line, 1); put('f.off', h.off, 1); }
  put('m.a', 100 * tg.matter().gain[1], 0); put('m.b', 100 * tg.noD().gain[1], 0); put('m.e', tg.noD().e, 1);
  { const b = tg.boosted(); put('b.e', b.l[b.l.length - 1][2], 1); put('b.s', b.s, 1); }
  { const c = tg.counts()[2], m = tg.BZ().length; put('k.lo', c.J, 2); put('k.hi', Math.max(...c.r.all) / m, 2); } put('q.none', GROUPS.silhouette(tg.odd()[0].l, tg.odd()[0].r.g), 2); put('q.box', mean(tg.boxes()), 2); put('q.fl', GROUPS.silhouette(GROUPS.scale(tg.FL()), tg.units()[1]), 2);
  { const { m } = tg.bear(), D = CLASSIC.days; v['be.n'] = String(D.length); m.forEach((q, i) => { v['be.n' + (i + 1)] = String(q.l.length); if (i) put('be.t' + (i + 1), D[q.l[0]], 1); put('be.v' + (i + 1), mean(q.l.map(j => CLASSIC.bearings[j][0])), 2); });
    const H = 500, Z = CLASSIC.bearings.slice(0, H).map(r => r[0]), a = mean(Z), s = sqrt(mean(Z.map(x => (x - a) ** 2))), w = CLASSIC.bearings.map(r => Math.abs(r[0] - a) / s), lim = Math.max(...w.slice(0, H)); let i = 0; while (!w.slice(i, i + 6).every(x => x > lim)) i++; put('be.al', D[i], 1); }
  put('x.half', 1.5 + log(0.7 / 0.3) / 3, 2);
  return v;
};
