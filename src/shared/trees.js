/* Decision trees, forests and boosting for numbers. A yes-or-no target is the number 1 or 0; then a leaf holds the share of yes, and the split is the one of the Gini
   impurity, because 2 p (1 - p) is twice the variance of ones and zeros. Used by the section on trees and clusters.
     TREES.grow(X, y, { depth, leaf, tries, rand, w })   one tree: X rows, y numbers, depth = questions in a row, leaf = smallest number of rows in a leaf, tries = columns
                                      looked at in each node (all without it); rand mixes their order, w = how often each row counts
                                      { at(x), leaves, depth, root, gain } ; a node is { v, n, sse, j, t, a, b }: x[j] <= t leads to a, else to b; gain = fall of the sum of
                                      squares for each column
     TREES.forest(X, y, { trees, tries, leaf, depth, seed })   trees grown on samples drawn with repetition: { list, at(x, m), oob, gain }; m = only the first m trees,
                                      oob = for each row the mean of the trees that have not seen it
     TREES.boost(X, y, { trees, rate, depth, leaf })     small trees one after another, each for what is left: { at(x, m) }
     TREES.rms(f, X, y)               root mean square of f(x) - y */
if (typeof module !== 'undefined' && module.exports) globalThis.NU = require('./numerics.js');
const TREES = (() => {
  const { floor, sqrt, max } = Math;
  const orders = X => X[0].map((_, j) => X.map((_, i) => i).sort((a, b) => X[a][j] - X[b][j] || a - b));
  function grow(X, y, { depth = Infinity, leaf = 1, tries, rand, w, order } = {}) {
    const p = X[0].length, W = w || X.map(() => 1), O = (order || orders(X)).map(l => Int32Array.from(l.filter(i => W[i]))), left = new Uint8Array(X.length), spare = new Int32Array(O[0].length), gain = new Array(p).fill(0); let leaves = 0, deep = 0;
    const cols = () => { const l = Array.from({ length: p }, (_, j) => j); if (!rand) return l; for (let i = 0; i < p; i++) { const k = i + floor(rand() * (p - i)); [l[i], l[k]] = [l[k], l[i]]; } return l; };
    function node(a, b, d) {
      let n = 0, s = 0, q = 0; for (let k = a; k < b; k++) { const i = O[0][k]; n += W[i]; s += W[i] * y[i]; q += W[i] * y[i] * y[i]; }
      const N = { v: s / n, n, sse: max(0, q - s * s / n) }; deep = max(deep, d); if (d >= depth || n < 2 * leaf || N.sse < 1e-12 * (1 + q)) { leaves++; return N; }
      // the best question: the largest fall of the sum of squares, s1^2/n1 + s2^2/n2 - s^2/n. Columns after the first `tries` are looked at only if none of these can divide the rows
      let best = 1e-12 * (1 + q), J = -1, T = 0, m = 0; const l = cols(); for (const j of l) { if (m++ >= (tries || p) && J >= 0) break; const o = O[j]; let n1 = 0, s1 = 0; for (let k = a; k < b - 1; k++) { const i = o[k]; n1 += W[i]; s1 += W[i] * y[i]; const u = X[i][j], v = X[o[k + 1]][j]; if (v - u <= 1e-9 * (1 + (u < 0 ? -u : u)) || n1 < leaf || n - n1 < leaf) continue; const g = s1 * s1 / n1 + (s - s1) ** 2 / (n - n1) - s * s / n; if (g > best * (1 + 1e-9)) { best = g; J = j; T = (u + v) / 2; } } }
      if (J < 0) { leaves++; return N; }
      let c = 0; for (let k = a; k < b; k++) { const i = O[0][k]; left[i] = X[i][J] <= T ? 1 : 0; c += left[i]; } for (const o of O) { let u = a, v = 0; for (let k = a; k < b; k++) { const i = o[k]; if (left[i]) o[u++] = i; else spare[v++] = i; } for (let k = 0; k < v; k++) o[u + k] = spare[k]; }
      gain[J] += best; N.j = J; N.t = T; N.a = node(a, a + c, d + 1); N.b = node(a + c, b, d + 1); return N;
    }
    const root = node(0, O[0].length, 0), at = x => { let N = root; while (N.j !== undefined) N = x[N.j] <= N.t ? N.a : N.b; return N.v; }; return { root, at, leaves, depth: deep, gain };
  }
  function forest(X, y, { trees = 100, tries, leaf = 1, depth, seed = 1, sample = true } = {}) {
    const rand = NU.random(seed), n = X.length, order = orders(X), sum = new Float64Array(n), cnt = new Int32Array(n), list = [], gain = X[0].map(() => 0);
    for (let b = 0; b < trees; b++) { const w = new Int32Array(n); if (sample) for (let i = 0; i < n; i++) w[floor(rand() * n)]++; else w.fill(1); const T = grow(X, y, { depth, leaf, tries, rand, w, order }); list.push(T); T.gain.forEach((g, j) => { gain[j] += g; }); for (let i = 0; i < n; i++) if (!w[i]) { sum[i] += T.at(X[i]); cnt[i]++; } }
    return { list, at: (x, m = trees) => { let s = 0; for (let b = 0; b < m; b++) s += list[b].at(x); return s / m; }, oob: Array.from(sum, (s, i) => (cnt[i] ? s / cnt[i] : NaN)), gain: (t => gain.map(g => g / t))(gain.reduce((s, g) => s + g, 0)) };
  }
  function boost(X, y, { trees = 100, rate = 0.1, depth = 3, leaf = 1 } = {}) {
    const mean = y.reduce((s, v) => s + v, 0) / y.length, order = orders(X), r = y.map(v => v - mean), list = []; for (let b = 0; b < trees; b++) { const T = grow(X, r, { depth, leaf, order }); list.push(T); X.forEach((x, i) => { r[i] -= rate * T.at(x); }); }
    return { mean, list, at: (x, m = trees) => { let s = mean; for (let b = 0; b < m; b++) s += rate * list[b].at(x); return s; } };
  }
  const rms = (f, X, y) => sqrt(X.reduce((s, x, i) => s + (f(x) - y[i]) ** 2, 0) / X.length);
  return { grow, forest, boost, rms };
})();
if (typeof module !== 'undefined') module.exports = TREES;
