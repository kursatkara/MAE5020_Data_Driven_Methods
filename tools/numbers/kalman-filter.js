/* Checks of the section on the Kalman filter. The angle of the sensor comes from one large least squares problem (tools/attitude-again.js), the examples from
   weighted means and precisions, the long run from many steps, and the claims on the noise from plain statistics. */
const again = require('../attitude-again.js');
module.exports = ({ ATT, KAL, FIG, near, num, text, shown, answers }) => {
  const { sqrt, abs, atan2, PI, max } = Math, h = ATT.dt, H = ATT.hand, T = H.true(), A = H.acc(), g = H.rate(), n = T.length, sm = l => l.reduce((a, b) => a + b, 0), mean = l => sm(l) / l.length;
  const stat = (o, x = o.x, s = o.s, from = 8, to = 1e9) => { const k = [...T.keys()].filter(i => (i + 1) * h >= from && (i + 1) * h <= to); const e = k.map(i => x[i] - T[i]), z = k.filter(i => o.used[i]).map(i => o.d[i] / sqrt(o.S[i])); return { rms: sqrt(mean(e.map(v => v * v))), big: e.reduce((m, v) => max(m, abs(v)), 0), claim: mean(k.map(i => s[i])), share: 100 * mean(k.map((i, j) => (abs(e[j]) <= 2 * s[i] ? 1 : 0))), size: sqrt(mean(z.map(v => v * v))), corr: mean(z.slice(1).map((v, i) => v * z[i])) / mean(z.map(v => v * v)) }; };
  // one sensor alone
  { let x = T[0]; for (let k = 1; k < n; k++) x += h * g[k]; shown('dead', x - T[n - 1]); shown('acc.max', T.reduce((m, t, k) => max(m, abs(A[k] - t)), 0)); shown('hz', 1 / h); near((x - T[n - 1]) / (n * h), 0.51, 0.005, 'the offset from the cameras'); near(sqrt(mean(Array.from(T, (t, k) => (A[k] - t) ** 2).filter((_, k) => (k + 1) * h >= 8))), 3.9, 0.05, 'the accelerometer alone'); }
  // the filter
  const good = again(H, h), a = stat(good); shown('rms', a.rms); shown('good.size', a.size); shown('good.claim', a.claim); shown('good.in', a.share); shown('good.corr', a.corr); shown('b', good.b[n - 1]); shown('sm', stat(good, good.xs, good.ss).rms);
  { const q = stat(again(H, h, { r: 0.08, q: 0.006 })); shown('lab.rms', q.rms); shown('lab.claim', q.claim); shown('lab.in', q.share); shown('lab.size', q.size); }
  shown('nob', stat(again(H, h, { offset: false })).rms); { const q = again(H, h, { off: [60, 120] }), w = again(H, h, { off: [60, 120], offset: false }); shown('gap.y', stat(q, q.x, q.s, 60, 120).big); shown('gap.n', stat(w, w.x, w.s, 60, 120).big); shown('sm.gap', stat(q, q.xs, q.ss, 60, 120).big); }
  shown('push', atan2(1, 9.81) * 180 / PI);
  // the table: read the printed rows
  { const rows = [...text('rows').matchAll(/<tr>(.*?)<\/tr>/g)].map(m => [...m[1].matchAll(/<t[hd][^>]*>([\d.]+)/g)].map(q => q[1])); near(rows.length, 5, 0, 'rows of the table'); rows.forEach(l => { const q = stat(again(H, h, { r: +l[0] })); [q.rms, q.claim, q.share, q.size].forEach((x, i) => near(+l[i + 1], x, 0.501 * 10 ** -((l[i + 1].split('.')[1] || '').length), `table, noise ${l[0]}, column ${i + 2}`)); }); }
  // the noise at rest: the scatter of the accelerometer before the motion begins, and the growth of the gyro's error
  { const k = Math.floor(6 / h), z = Array.from(A.slice(0, k)), m = mean(z); near(sqrt(mean(z.map(v => (v - m) ** 2))), num('rest'), 0.02, 'the scatter at rest'); const w = Array.from(g.slice(0, k)), mw = mean(w); near(sqrt(mean(w.map(v => (v - mw) ** 2)) * h), 0.006, 0.002, 'the gyro at rest after 1 s'); }
  // examples: a weighted mean, precisions
  const two = (m, P, y, R) => { const p = 1 / P + 1 / R; return [(m / P + y / R) / p, 1 / p]; };
  { const [x, P] = two(1000, 9, 1006, 16); near(x, 1002.16, 1e-9, 'example 1'); near(P, 5.76, 1e-9, 'its variance'); let s = [100, 7]; [108, 111].forEach((y, i) => { s = two(s[0] + 5, s[1] + 1, y, 2); if (!i) { near(s[0], 107.4, 1e-9, 'example 2'); near(s[1], 1.6, 1e-9, 'its variance'); } }); shown('c.x2', s[0]); shown('c.P2', s[1]); shown('c.K2', s[1] / 2); let P9 = s[1]; for (let i = 0; i < 60; i++) P9 = 1 / (1 / (P9 + 1) + 1 / 2); near(P9, 1, 1e-9, 'the long run'); near(P9 / 2, 0.5, 1e-9, 'its gain'); }
  { const q = [5, -3, 4, -6, 2, -4, 5, -3].map(v => v * v); near(sm(q), 140, 0, 'example 5'); near(mean(q) / 4, 4.4, 0.03, 'its ratio'); }
  { // example 4 as least squares: old angle a, old offset b, new angle x: a^2/4 + b^2 + (x - a + b)^2 + (4 - x)^2/6, by going down
    let a = 0, b = 0, x = 0; for (let i = 0; i < 20000; i++) { a -= 0.1 * (a / 4 - (x - a + b)); b -= 0.1 * (b + (x - a + b)); x -= 0.1 * ((x - a + b) - (4 - x) / 6); } near(x, 2, 1e-6, 'example 4, angle'); near(b, -1 / 3, 1e-6, 'example 4, offset'); }
  // what the live figure says at the places of "Try this"
  const live = (R, Q, o = {}) => stat(again(H, h, { r: +(10 ** R).toFixed(4), q: +(10 ** Q).toFixed(5), ...o })), t1 = live(-1, -1.3), t2 = live(1.5, -1.3), t5 = live(1.3, -0.5); near(t1.rms > 2 && t1.rms < 2.5 ? 1 : 0, 1, 0, 'try 1'); near(t1.claim, 0.03, 0.003, 'try 1, claim'); near(t2.claim, 1.5, 0.05, 'try 2'); near(t2.rms, 0.29, 0.01, 'try 2, error'); near(t5.rms, 0.27, 0.005, 'try 5'); near(t5.claim > 1 ? 1 : 0, 1, 0, 'try 5, claim');
  near(live(0.6, -0.3, { offset: false }).rms, 1, 0.05, 'try 3'); near(live(0.6, -1.3, { off: [50, 110] }).big, 2.1, 0.05, 'try 4'); near(live(0.6, -1.3, { off: [50, 110], offset: false }).big, 37, 0.5, 'try 4 without the offset');
  const r = sqrt(3.6), K = 1 / 3; answers([[0.1, 0.9 * 62 + 0.1 * 70, r], [3, K, K * (1 - K) ** 3], [36 * (1 - 0.25), 1 / 36, 36 * (4 - 0.25)], [4, -0.5, 1 / (1 + 1 / 3)], [90 / 5 / 4, 18 - 2, 2 / 18], [0.5 * 0.02 * 3600, sqrt(1 + 36 + 1296), sqrt(100 - 37) / 1800]], 2e-3);
};
