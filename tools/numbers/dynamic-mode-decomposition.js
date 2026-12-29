/* Checks of the section on DMD: the linear map from normal equations in the exact two-dimensional space of the first harmonic, sums of
   exponentials for the wake, and closed forms for the small examples. */
module.exports = ({ NU, WAKE, near, num, shown, answers, FIG }) => {
  const { sqrt, PI, log, atan, acos } = Math, St = WAKE.St;
  { const A = NU.mul([[1, 0], [1, 2]], [[1, -1], [0, 1]]); near(A[0][0], 1, 0, 'A = X2 X1^-1'); near(A[0][1], -1, 0, 'A'); near(A[1][0], 1, 0, 'A'); near(A[1][1], 1, 0, 'A'); } shown('e1.r', sqrt(2)); shown('e1.g', log(2) / 0.2); shown('e1.f', 1.25); shown('e1.a', 45);
  // the noise-free wake: harmonics of the shedding frequency, no growth
  [1, 2, 3].forEach(k => { near(num('f' + k), k * St, 3e-4, 'frequency ' + k); near(num('g' + k), 0, 2e-3, 'growth ' + k); }); near(num('two.f'), St, 1e-4, 'rank two'); near(num('two.g'), 0, 2e-3, 'rank two'); shown('al', 1 / 5 - St); shown('St', St); shown('T', 1 / St); shown('ny', 0.5 / St);
  // the error of the forecast is close to what the harmonics that were left out carry
  { const e = WAKE.H.map(h => NU.dot(h, h)), t = e.reduce((a, b) => a + b, 0), left = k => 100 * sqrt(e.slice(2 * k).reduce((a, b) => a + b, 0) / t); near(num('err2'), left(1), 5, 'error of rank two'); near(num('err6'), left(3), 2.5, 'error of rank six'); }
  near(num('nf.g'), 0, 0.02, 'whole field with noise'); { const s2 = WAKE.rms ** 2; near(num('n8.t'), 0, 0.02, 'total least squares'); near(num('n8.d'), -0.045, 0.02, 'eight probes'); near(s2, 0.0372, 1e-3, 'mean square'); }
  FIG.dmd.noisy().two.forEach(q => { near(q[1], 1 / (1 + q[0]), 0.03, 'bias'); near(q[2], 1, 0.02, 'total least squares on the circle'); });
  // standing waves: in the exact two-dimensional space of the two patterns DMD is least squares for the pairs (cos, sin) of successive times
  { const D = 4 * PI / 128, x = Array.from({ length: 65 }, (_, i) => -5 + i / 6.4), p = x.map(q => 1 / Math.cosh(q + 3)), q = x.map(z => 2 * Math.tanh(z) / Math.cosh(z)), c = Array.from({ length: 129 }, (_, k) => [Math.cos(2.3 * k * D), Math.sin(2.8 * k * D)]), S = (k, a, b) => c.slice(0, 128).reduce((s, z, i) => s + c[i + k][a] * z[b], 0), P = [[S(0, 0, 0), S(0, 0, 1)], [S(0, 1, 0), S(0, 1, 1)]], Q = [[S(1, 0, 0), S(1, 0, 1)], [S(1, 1, 0), S(1, 1, 1)]], d = P[0][0] * P[1][1] - P[0][1] * P[1][0], A = NU.mul(Q, [[P[1][1] / d, -P[0][1] / d], [-P[1][0] / d, P[0][0] / d]]), T = A[0][0] + A[1][1], E = A[0][0] * A[1][1] - A[0][1] * A[1][0], r = sqrt(T * T / 4 - E);
    shown('sw.dt', D); shown('sw.g1', log(T / 2 - r) / D); shown('sw.g2', log(T / 2 + r) / D); shown('sw.f1', 2.3); shown('sw.f2', 2.8); near(num('sw.e') > 50, true, 0, 'two decaying patterns miss most of the data'); near(NU.dot(p, q) ** 2 < 0.5 * NU.dot(p, p) * NU.dot(q, q), true, 0, 'two different patterns'); }
  shown('b.10', 100 / 11); shown('b.g', -2 * log(1.1));
  shown('p1.r', sqrt(0.9425)); shown('p1.g', 25 * log(0.9425)); shown('p1.f', atan(0.2 / 0.95) / 2 / PI * 50); shown('p1.a', atan(0.2 / 0.95) * 180 / PI); shown('p2.r', sqrt(5)); shown('p2.a', atan(0.5) * 180 / PI); shown('p2.g', log(5) / 2); shown('p2.f', atan(0.5) / 2 / PI); shown('p4.t', 53.1301); shown('p4.f', 14.758); shown('p6.k', 20 / 21); shown('p6.g', -10 * log(1.05));
  answers([[-1.481, 1.651], [2.236, 26.565], [20, 240], [1.2, 14.758], [-1, 2], [-0.4879]], 1e-3);
};
