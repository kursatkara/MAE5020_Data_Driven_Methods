/* The size of a signal on its way through a deep network at the start of training. Used by the section on PyTorch and its playground.
     SIGNAL.run({ n, depth, gain, act, seed, m, skip })   a random network with n units in each layer, weights with the variance gain^2 / n and no bias, for m random
                                             inputs with the size 1: { a, g, h } = root mean square of the values after each layer, of the gradient of the output
                                             with respect to them (relative to the last one), and the values of the last layer. skip > 0: every layer
                                             adds skip times its result to its input (a residual network)
     SIGNAL.theory({ gain, act, depth })     the same sizes for very wide layers: { a, g }
     SIGNAL.ACT                              tanh, ReLU and none, each with its derivative and the gain that keeps the size */
if (typeof module !== 'undefined' && module.exports) globalThis.NU = require('./numerics.js');
const SIGNAL = (() => {
  const { tanh, sqrt, exp, PI } = Math, ACT = { tanh: { f: tanh, d: z => 1 - tanh(z) ** 2, keep: 1 }, ReLU: { f: z => (z > 0 ? z : 0), d: z => +(z > 0), keep: sqrt(2) }, none: { f: z => z, d: () => 1, keep: 1 } }, rms = l => sqrt(l.reduce((s, v) => s + v * v, 0) / l.length);
  function run({ n = 64, depth = 10, gain = 1, act = 'tanh', seed = 1, m = 8, skip = 0 }) {
    const N = NU.normal(seed), { f, d } = ACT[act], W = Array.from({ length: depth }, () => Float64Array.from({ length: n * n }, () => N() * gain / sqrt(n))), A = Array.from({ length: depth + 1 }, () => []), G = Array.from({ length: depth + 1 }, () => []);
    for (let s = 0; s < m; s++) { let a = Float64Array.from({ length: n }, N); const D = []; A[0].push(...a);
      for (let l = 0; l < depth; l++) { const z = new Float64Array(n); for (let i = 0; i < n; i++) { let t = 0; for (let j = 0; j < n; j++) t += W[l][i * n + j] * a[j]; z[i] = t; } D.push(z.map(d)); a = skip ? z.map((v, i) => a[i] + skip * f(v)) : z.map(f); A[l + 1].push(...a); }
      let g = Float64Array.from({ length: n }, N); G[depth].push(...g); for (let l = depth - 1; l >= 0; l--) { const b = skip ? Float64Array.from(g) : new Float64Array(n); for (let i = 0; i < n; i++) { const t = (skip || 1) * g[i] * D[l][i]; for (let j = 0; j < n; j++) b[j] += t * W[l][i * n + j]; } g = b; G[l].push(...g); } }
    const last = rms(G[depth]); return { a: A.map(rms), g: G.map(l => rms(l) / last), h: A[depth] };
  }
  // the mean of u(z) for a normal z with the standard deviation s
  const mean = (u, s) => { let t = 0; const h = 0.01; for (let x = -8; x <= 8 + 1e-9; x += h) t += u(s * x) * exp(-x * x / 2) * h; return t / sqrt(2 * PI); };
  function theory({ gain, act, depth }) { const { f, d } = ACT[act], a = [1], k = []; for (let l = 0; l < depth; l++) { const s = gain * a[l]; k.push(gain * sqrt(mean(z => d(z) ** 2, s))); a.push(sqrt(mean(z => f(z) ** 2, s))); } const g = [1]; for (let l = depth - 1; l >= 0; l--) g.unshift(g[0] * k[l]); return { a, g }; }
  return { run, theory, ACT };
})();
if (typeof module !== 'undefined') module.exports = SIGNAL;
