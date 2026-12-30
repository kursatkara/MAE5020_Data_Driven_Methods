/* A noisy parabola and networks that learn it, as in the class notebooks of 2025 and 2026. Used by the section on PyTorch.
     TRAIN.data(seed, noise)        24 points of y = x^2 + noise on [-1.2, 1.2], divided at random: { X, Y } 12 training points, { U, V } 12 test points
     TRAIN.run(D, { h, decay, n, rate, init, every })   one hidden layer of h tanh units, Adam on all training points, loss = mean squared error + decay * sum of
                                    the squared weights: { log: [[step, training error, test error], ...], keep: [the weights at these steps], m }, errors = RMS
     TRAIN.at(m, p, x)              the network with the weights p at x
     TRAIN.best(log)                the index of the smallest test error */
if (typeof module !== 'undefined' && module.exports) { globalThis.NU = require('./numerics.js'); globalThis.MLP = require('./mlp.js'); }
const TRAIN = (() => {
  const { sqrt, floor } = Math;
  function data(seed = 5, noise = 0.15) {
    const g = NU.normal(seed); let z = seed * 7919 + 13; const u = () => (z = (z * 48271) % 2147483647) / 2147483647, x = Array.from({ length: 24 }, (_, i) => -1.2 + 2.4 * i / 23), y = x.map(v => v * v + noise * g()), o = x.map((_, i) => i);
    for (let i = 23; i > 0; i--) { const j = floor(u() * (i + 1)); [o[i], o[j]] = [o[j], o[i]]; }
    const a = o.slice(0, 12).sort((p, q) => p - q), b = o.slice(12).sort((p, q) => p - q), of = (l, v) => l.map(i => [v[i]]); return { X: of(a, x), Y: of(a, y), U: of(b, x), V: of(b, y) };
  }
  function run(D, { h, decay = 0, n = 4000, rate = 0.02, init = 3, every = 50 }) {
    const m = MLP.make([1, h, 1], init), N = m.p.length, a = new Float64Array(N), b = new Float64Array(N), B = D.X.length, log = [], keep = []; m.p = Float64Array.from(m.p);
    for (let k = 0; k <= n; k++) {
      if (k % every === 0) { log.push([k, sqrt(MLP.loss(m, D.X, D.Y)), sqrt(MLP.loss(m, D.U, D.V))]); keep.push(Array.from(m.p)); } if (k === n) break;
      const g = new Float64Array(N); D.X.forEach((x, i) => { const L = MLP.layers(m, x), q = MLP.back(m, x, [2 * (L[2][0] - D.Y[i][0]) / B], L).g; for (let j = 0; j < N; j++) g[j] += q[j]; });
      for (let j = 0; j < N; j++) { g[j] += 2 * decay * m.p[j]; a[j] = 0.9 * a[j] + 0.1 * g[j]; b[j] = 0.999 * b[j] + 0.001 * g[j] * g[j]; m.p[j] -= rate * (a[j] / (1 - 0.9 ** (k + 1))) / (sqrt(b[j] / (1 - 0.999 ** (k + 1))) + 1e-8); }
    } return { log, keep, m };
  }
  const at = (m, p, x) => MLP.run({ n: m.n, p }, [x])[0], best = log => log.reduce((b, r, i) => (r[2] < log[b][2] ? i : b), 0);
  return { data, run, at, best };
})();
if (typeof module !== 'undefined') module.exports = TRAIN;
