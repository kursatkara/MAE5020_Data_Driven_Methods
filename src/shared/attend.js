/* Attention by hand, and attention over a fleet of worn engines. The second half uses fleet.js (FLEET).
     ATTEND.soft(z)                               softmax
     ATTEND.ask(q, K, v)                          one query, keys in rows, one number as the value of each: { score, a, y }, scores = q'k / sqrt(d)
     ATTEND.match(q, { L, sharp, n, cap, skip })  q = the last L values of an engine. Compares them with every window of the first n engines that ran until failure:
                                                  weights ~ exp(-sharp * mean square distance), value = flights left after the window, counted up to cap. Gives
                                                  { y, lo, hi, bins, best, count }: the weighted mean, the 10% and 90% points, the weights in bins of 5 flights, the best
                                                  windows, and 1 / (sum of the squared weights), the number of windows that count. skip = an engine to leave out
     ATTEND.rival(o)                              root mean square error on all 100 test engines at their last flight, with the share between lo and hi. o.from = 'out' or 'in': on the 100
                                                  engines of the fleet, with as many flights left as the test engines, and their own record left out or not
     ATTEND.fade(a, n)                            weights of the last n inputs in h <- a h + (1 - a) x */
if (typeof module !== 'undefined' && module.exports) globalThis.FLEET = require('./fleet.js');
const ATTEND = (() => {
  const { exp, min, max, sqrt, floor } = Math, kept = {}, once = (k, f) => { if (!(k in kept)) { const l = Object.keys(kept); if (l.length > 80) l.slice(0, 40).forEach(q => delete kept[q]); kept[k] = f(); } return kept[k]; };
  const soft = z => { const m = max(...z), e = z.map(v => exp(v - m)), s = e.reduce((a, b) => a + b, 0); return e.map(v => v / s); };
  const ask = (q, K, v) => { const score = K.map(k => k.reduce((s, x, i) => s + x * q[i], 0) / sqrt(q.length)), a = soft(score); return { score, a, y: a.reduce((s, w, i) => s + w * v[i], 0) }; };
  function match(q, { L = q.length, sharp = 20, n = 100, cap = 125, skip = -1 } = {}) {
    const who = [], end = [], val = [], d = []; let low = Infinity;
    for (let e = 0; e < n; e++) { if (e === skip) continue; const w = FLEET.engines[e]; for (let t = L - 1; t < w.length; t++) { let s = 0; for (let i = 0, j = t - L + 1; i < L; i++, j++) { const x = w[j] - q[i]; s += x * x; } s /= L; who.push(e); end.push(t); val.push(min(cap, w.length - 1 - t)); d.push(s); if (s < low) low = s; } }
    let sum = 0, y = 0; const a = d.map(v => { const w = exp(-sharp * (v - low)); sum += w; return w; }), bins = new Float64Array(floor(cap / 5) + 1), at = new Float64Array(cap + 1); a.forEach((w, i) => { y += w * val[i]; at[val[i]] += w; bins[floor(val[i] / 5)] += w / sum; });
    const point = p => { let s = 0; for (let k = 0; k <= cap; k++) { s += at[k] / sum; if (s >= p) return k; } return cap; };
    const top = new Map(); a.forEach((w, i) => { const z = top.get(who[i]); if (z === undefined || w > a[z]) top.set(who[i], i); });      // the best window of each engine, then the best five of these
    const best = [...top.values()].sort((i, j) => a[j] - a[i]).slice(0, 5).map(i => ({ engine: who[i], end: end[i], left: FLEET.engines[who[i]].length - 1 - end[i], a: a[i] / sum }));
    return { y: y / sum, lo: point(0.1), hi: point(0.9), bins, best, m: a.length, count: sum * sum / a.reduce((q, w) => q + w * w, 0) };
  }
  const last = (w, L) => w.subarray(w.length - L);
  // the distances stay in memory for the last choice of L, so a new sharpness is quick
  let far = { key: '' }; const START = FLEET.engines.reduce((l, w) => [...l, l[l.length - 1] + w.length], [0]);
  function distances(from, L) {
    const key = from + L; if (far.key === key) return far; const m = START[100] - 100 * (L - 1), val = new Uint16Array(m), rows = [], truth = []; let i = 0; FLEET.engines.forEach(w => { for (let t = L - 1; t < w.length; t++) val[i++] = w.length - 1 - t; });
    FLEET.left.forEach((left, e) => { const old = from === 'fleet', w = old ? FLEET.engines[e] : FLEET.test[e], end = old ? max(30, w.length - left) : w.length, q = w.subarray(end - L, end), d = new Float32Array(m); let i = 0; FLEET.engines.forEach(k => { for (let t = 0; t + L <= k.length; t++) { let s = 0; for (let j = 0; j < L; j++) { const x = k[t + j] - q[j]; s += x * x; } d[i++] = s / L; } }); rows.push(d); truth.push(old ? w.length - end : left); });
    return (far = { key, val, rows, truth }); }
  const rival = ({ L = 30, sharp = 20, n = 100, cap = 125, from = 'test' } = {}) => once([from, L, sharp, n, cap].join(), () => {
    const { val, rows, truth } = distances(from === 'test' ? 'test' : 'fleet', L), first = e => START[e] - e * (L - 1), m = first(n), at = new Float64Array(cap + 1); let s = 0, c = 0;
    rows.forEach((d, e) => { const a = from === 'out' && e < n ? first(e) : m, b = from === 'out' && e < n ? first(e + 1) : m; let low = Infinity, sum = 0, y = 0, u = 0, lo = -1, hi = -1; at.fill(0); for (let i = 0; i < m; i++) { if (i === a) i = b; if (i < m && d[i] < low) low = d[i]; }
      for (let i = 0; i < m; i++) { if (i === a) i = b; if (i >= m) break; const z = sharp * (d[i] - low); if (z > 30) continue; at[min(cap, val[i])] += exp(-z); } for (let k = 0; k <= cap; k++) { sum += at[k]; y += k * at[k]; } for (let k = 0; k <= cap; k++) { u += at[k] / sum; if (lo < 0 && u >= 0.1) lo = k; if (hi < 0 && u >= 0.9) { hi = k; break; } }
      const t = min(cap, truth[e]); s += (y / sum - t) ** 2; if (t >= lo && t <= hi) c++; }); return { rms: sqrt(s / 100), inside: c / 100 }; });
  const fade = (a, n) => Array.from({ length: n }, (_, k) => (1 - a) * a ** k);
  return { soft, ask, match, last, rival, fade };
})();
if (typeof module !== 'undefined') module.exports = ATTEND;
