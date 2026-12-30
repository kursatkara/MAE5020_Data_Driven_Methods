/* Groups without labels: k-means and a mixture of normal distributions. Used by the section on trees and clusters and by its playground.
     GROUPS.near(X, C)                    for each row the index of the nearest center
     GROUPS.cost(X, C, g)                 the sum of the squared distances to the own center
     GROUPS.run(X, C, steps)              k-means from the centers C: [{ C, g, J }, ...], one entry for each "assign" with the centers used; ends when no row changes its group.
                                          A center without rows stays where it is
     GROUPS.start(X, k, rand, plus)       k different rows as first centers, with plus = true far from each other (k-means++)
     GROUPS.best(X, k, { tries, seed })   the lowest of several starts: { C, g, J, all: [J of every start] }
     GROUPS.silhouette(X, g)              mean of (b - a) / max(a, b); a = mean distance to the own group, b = to the nearest other group
     GROUPS.scale(X)                      each column minus its mean, divided by its scatter
     GROUPS.mix(X, k, { C, steps })       mixture of normal distributions (full covariances) by expectation and maximization from k-means groups: { w, m, S, r, L, at(x) }; r = shares of each row */
if (typeof module !== 'undefined' && module.exports) globalThis.NU = require('./numerics.js');
const GROUPS = (() => {
  const { floor, sqrt, max, min, log, exp, PI } = Math, d2 = (a, b) => { let s = 0; for (let j = 0; j < a.length; j++) s += (a[j] - b[j]) ** 2; return s; };
  const near = (X, C) => X.map(x => { let b = 0, e = Infinity; C.forEach((c, k) => { const d = d2(x, c); if (d < e) { e = d; b = k; } }); return b; }), cost = (X, C, g) => X.reduce((s, x, i) => s + d2(x, C[g[i]]), 0);
  const means = (X, g, C) => C.map((c, k) => { let n = 0; const s = c.map(() => 0); X.forEach((x, i) => { if (g[i] === k) { n++; x.forEach((v, j) => { s[j] += v; }); } }); return n ? s.map(v => v / n) : c.slice(); });
  function run(X, C, steps = 200) { const out = []; let g = near(X, C); out.push({ C, g, J: cost(X, C, g) }); for (let n = 0; n < steps; n++) { const D = means(X, g, C), h = near(X, D), same = h.every((v, i) => v === g[i]); C = D; g = h; out.push({ C, g, J: cost(X, C, g) }); if (same) break; } return out; }
  function start(X, k, rand, plus = true) { const l = [floor(rand() * X.length)]; while (l.length < k) { const D = X.map((x, i) => (l.includes(i) ? 0 : plus ? min(...l.map(c => d2(x, X[c]))) : 1)), T = D.reduce((s, v) => s + v, 0); if (!(T > 0)) break; let u = rand() * T, i = 0; while (i < D.length - 1 && (u -= D[i]) > 0) i++; if (l.includes(i)) i = D.findIndex((v, j) => v > 0 && !l.includes(j)); l.push(i); } return l.map(i => X[i].slice()); }
  function best(X, k, { tries = 10, seed = 1, plus = true } = {}) { const rand = NU.random(seed); let b = null; const all = []; for (let t = 0; t < tries; t++) { const r = run(X, start(X, k, rand, plus)), e = r[r.length - 1]; all.push(e.J); if (!b || e.J < b.J) b = e; } return { ...b, all }; }
  function silhouette(X, g) { const K = max(...g) + 1, n = new Array(K).fill(0); g.forEach(k => n[k]++); let s = 0; X.forEach((x, i) => { if (n[g[i]] < 2) return; const D = new Array(K).fill(0); X.forEach((q, j) => { D[g[j]] += sqrt(d2(x, q)); }); const a = D[g[i]] / (n[g[i]] - 1), b = min(...D.map((v, k) => (k === g[i] || !n[k] ? Infinity : v / n[k]))); s += (b - a) / max(a, b); }); return s / X.length; }
  const scale = X => { const n = X.length, m = X[0].map((_, j) => X.reduce((s, x) => s + x[j], 0) / n), d = m.map((v, j) => sqrt(X.reduce((s, x) => s + (x[j] - v) ** 2, 0) / n)); return X.map(x => x.map((v, j) => (v - m[j]) / d[j])); };
  function mix(X, k, { C, steps = 200, seed = 1 } = {}) {
    const n = X.length, p = X[0].length; let r = near(X, C || best(X, k, { seed }).C).map(g => Array.from({ length: k }, (_, j) => +(j === g))), w, m, S, L = -Infinity;
    const dens = x => m.map((c, q) => { const A = NU.chol(S[q]), y = x.map((v, j) => v - c[j]); let s = 0, l = 0; const z = []; for (let i = 0; i < p; i++) { let t = y[i]; for (let j = 0; j < i; j++) t -= A[i][j] * z[j]; z.push(t / A[i][i]); s += z[i] ** 2; l += log(A[i][i]); } return log(w[q]) - s / 2 - l - p / 2 * log(2 * PI); });
    const shares = x => { const l = dens(x), t = max(...l), e = l.map(v => exp(v - t)), s = e.reduce((a, b) => a + b, 0); return { r: e.map(v => v / s), L: t + log(s) }; };
    let it = 0; for (; it < steps; it++) { const N = Array.from({ length: k }, (_, q) => r.reduce((s, v) => s + v[q], 0)); w = N.map(v => v / n); m = N.map((v, q) => X[0].map((_, j) => X.reduce((s, x, i) => s + r[i][q] * x[j], 0) / v)); S = N.map((v, q) => X[0].map((_, a) => X[0].map((_, b) => X.reduce((s, x, i) => s + r[i][q] * (x[a] - m[q][a]) * (x[b] - m[q][b]), 0) / v + (a === b ? 1e-6 : 0)))); const o = X.map(shares), T = o.reduce((s, v) => s + v.L, 0) / n; r = o.map(v => v.r); if (T - L < 1e-9) { L = T; break; } L = T; }
    return { w, m, S, r, L, steps: it, at: x => shares(x).r };
  }
  return { near, cost, means, run, start, best, silhouette, scale, mix };
})();
if (typeof module !== 'undefined') module.exports = GROUPS;
