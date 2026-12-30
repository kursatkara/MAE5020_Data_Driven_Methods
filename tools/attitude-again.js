/* The angle of the motion sensor calculated again, for check-numbers and check-playgrounds. Not as a filter but as one large least squares problem over all times at once: how far each step
   may miss the model and each angle the accelerometer, weighted with the variances. The normal equations have 2 x 2 blocks beside the diagonal. After the elimination up to step k
   the last block holds what the readings up to k say (the filter), after the way back all blocks hold what the whole record says (the smoother).
     again(run, dt, { r, q, w, offset, gate, off, p0 }) -> { x, b, s, xs, ss, d, S, used } */
module.exports = (run, h, { r = 4, q = 0.05, w = 0.0005, offset = true, gate = 0, off = null, p0 = [2, 1] } = {}) => {
  const g = run.rate(), y = run.acc(), n = g.length, inv = ([[a, b], [c, d]]) => { const D = a * d - b * c; return [[d / D, -b / D], [-c / D, a / D]]; }, mul = (A, B) => A.map(r => B[0].map((_, j) => r.reduce((s, v, k) => s + v * B[k][j], 0))), add = (A, B, m = 1) => A.map((r, i) => r.map((v, j) => v + m * B[i][j])), T = A => A[0].map((_, j) => A.map(r => r[j]));
  const o = { x: [], b: [], s: [], xs: [], ss: [], d: [], S: [], used: [] }, tight = 1e-14, E = [[1, offset ? -h : 0], [0, 1]], W = [[1 / (q * q * h), 0], [0, offset ? 1 / (w * w * h) : 1 / tight]];      // without an offset the second state is held at zero
  let M = [[1 / p0[0] ** 2, 0], [0, offset ? 1 / p0[1] ** 2 : 1 / tight]], c = [[y[0] * M[0][0]], [0]]; const keep = [];
  for (let k = 0; k < n; k++) {
    const u = [[h * g[k]], [0]], EW = mul(T(E), W), P = inv(M), z = mul(P, c), xf = add(mul(E, z), u), Pf = add(mul(mul(E, P), T(E)), inv(W)), S = Pf[0][0] + r * r, d = y[k] - xf[0][0], t = (k + 1) * h, use = !(off && t >= off[0] && t < off[1]) && !(gate && Math.abs(d) > gate * Math.sqrt(S));
    // the old state takes a part in (x - E old - u)' W (x - E old - u)
    const A = add(M, mul(EW, E)), a = add(c, mul(EW, u), -1), Ai = inv(A), up = mul(mul(T(EW), Ai), EW); keep.push({ Ai, a, EW, u });
    M = add(W, up, -1); c = add(mul(W, u), mul(mul(T(EW), Ai), a)); if (use) { M = add(M, [[1 / (r * r), 0], [0, 0]]); c = add(c, [[y[k] / (r * r)], [0]]); }
    const Q = inv(M), e = mul(Q, c); o.x.push(e[0][0]); o.b.push(e[1][0]); o.s.push(Math.sqrt(Q[0][0])); o.d.push(d); o.S.push(S); o.used.push(use);
  }
  let e = [[o.x[n - 1]], [o.b[n - 1]]], Q = inv(M); for (let k = n - 1; k >= 0; k--) { o.xs[k] = e[0][0]; o.ss[k] = Math.sqrt(Q[0][0]); const { Ai, a, EW } = keep[k], J = mul(Ai, EW); e = add(mul(Ai, a), mul(J, e)); Q = add(Ai, mul(mul(J, Q), T(J))); }
  return o;
};
