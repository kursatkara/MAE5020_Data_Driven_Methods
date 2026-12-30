/* Every number quoted in this section, written as {{v:name}}. tools/numbers/kalman-filter.js checks them by another route. */
module.exports = ({ FIG, ATT, KAL }) => {
  const { f, kf } = FIG, { abs, atan, PI } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, H = ATT.hand, T = H.true(), A = H.acc(), s = (o, ...r) => KAL.score(H, kf.run(o), ...(r.length ? r : [kf.FROM]));
  { const d = kf.dead(); put('dead', d[d.length - 1] - T[T.length - 1], 0); put('acc.max', A.reduce((m, a, k) => Math.max(m, abs(a - T[k])), 0), 0); put('hz', 1 / ATT.dt, 0); }
  { const g = s(kf.GOOD); put('rms', g.rms, 1); put('good.size', g.size, 2); put('good.claim', g.claim, 2); put('good.in', 100 * g.share, 0); put('good.corr', g.corr, 1); }
  { const l = s(kf.LAB); put('lab.rms', l.rms, 1); put('lab.claim', l.claim, 2); put('lab.in', 100 * l.share, 0); put('lab.size', l.size, 0); put('rest', 0.08, 2); }
  { const k = KAL.scalar({ x: 100, P: 7, Q: 1, R: 2 }, [5, 5], [108, 111])[1]; put('c.K2', k.K, 3); put('c.x2', k.x, 2); put('c.P2', k.P, 2); }
  { const o = kf.run(kf.GOOD); put('b', o.b[o.b.length - 1], 2); put('nob', s(kf.NOB).rms, 1); }
  put('gap.y', s({ off: [60, 120] }, 60, 120).big, 1); put('gap.n', s({ off: [60, 120], offset: false }, 60, 120).big, 0); put('push', atan(1 / 9.81) * 180 / PI, 1);
  put('sm.gap', KAL.score(H, kf.run({ ...kf.GAP, back: true }), 60, 120, 'xs', 'ss').big, 1); put('sm', KAL.score(H, kf.run({ back: true }), kf.FROM, 1e9, 'xs', 'ss').rms, 1);
  v.rows = [0.08, 1, 4, 10, 30].map(r => { const q = s({ r }); return `<tr><th scope="row">${f(r, r < 1 ? 2 : 0)}°</th><td>${f(q.rms, 2)}°</td><td>${f(q.claim, 2)}°</td><td>${f(100 * q.share, 0)}%</td><td>${f(q.size, q.size < 1 ? 2 : 1)}</td></tr>`; }).join('\n    ');
  return v;
};
