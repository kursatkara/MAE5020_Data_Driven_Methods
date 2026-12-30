/* The Kalman filter. Used by the section on it and by its playground. Needs numerics.js only for draws, attitude.js for angle().
     KAL.steady(q, r)                  one number that stays as it is except for random steps (variance q), read with the variance r: { before, after, gain } in the long run
     KAL.scalar({ x, P, Q, R }, u, y)  one number: for each step k the forecast x + u[k], the variance P + Q and the update with y[k] (null: no reading). A list of { xf, Pf, K, x, P, d }
     KAL.angle(run, o)                 angle and offset of the gyro (b) from run.rate and run.acc, with the state (angle, b), x' = [[1, -dt], [0, 1]] x + (dt rate, 0):
          r = standard deviation of the accelerometer angle in degrees, q = growth of the error of the angle by the gyro in degrees after one second (random walk), w = the same for the offset in degrees per second after one second,
          offset = false: the offset stays 0, gate = 0 or the number of standard deviations beyond which a reading is not used, off = [from, to] in s without accelerometer, p0 = [standard deviations at the start], back = true for the way back too
        gives { t, x, b, s (standard deviation of x), sb, d (innovation), S (its variance), used, xs, ss (smoothed) } as arrays
     KAL.score(run, k, from)           { rms, share inside two standard deviations, claim = mean standard deviation, size = RMS of the innovations over their expected size, corr = correlation of an innovation with the next one } from the time from on
     KAL.dead(run, offset, from)       the gyro alone, from the true angle at the start, with a fixed offset taken off */
const KAL = (() => {
  const { sqrt, abs, max, min, floor } = Math;
  const steady = (q, r) => { const p = (q + sqrt(q * q + 4 * q * r)) / 2; return { before: p, after: p * r / (p + r), gain: p / (p + r) }; };
  const scalar = ({ x, P, Q, R }, u, y) => y.map((v, k) => { const xf = x + (u[k] || 0), Pf = P + Q, S = Pf + R, K = v === null ? 0 : Pf / S, d = v === null ? null : v - xf; x = xf + (d || 0) * K; P = (1 - K) * Pf; return { xf, Pf, K, x, P, d }; });
  function angle(run, { r = 4, q = 0.05, w = 0.0005, offset = true, gate = 0, off = null, p0 = [2, 1], back = false } = {}) {
    const rate = run.rate(), acc = run.acc(), n = rate.length, h = ATT.dt, A = () => new Float64Array(n), o = { t: A(), x: A(), b: A(), s: A(), sb: A(), d: A(), S: A(), used: new Uint8Array(n) }, R = r * r, qa = q * q * h, qb = offset ? w * w * h : 0, F = back && { a: A(), b: A(), c: A(), x: A(), y: A(), p: A(), m: A(), v: A() };
    let x = acc[0], b = 0, a = p0[0] ** 2, c = 0, v = offset ? p0[1] ** 2 : 0;      // P = [[a, c], [c, v]]
    for (let k = 0; k < n; k++) {
      x += h * (rate[k] - b); a = a - 2 * h * c + h * h * v + qa; c = c - h * v; v += qb; const t = (k + 1) * h; if (F) { F.x[k] = x; F.y[k] = b; F.a[k] = a; F.b[k] = c; F.c[k] = v; }
      const S = a + R, d = acc[k] - x, use = !(off && t >= off[0] && t < off[1]) && !(gate && abs(d) > gate * sqrt(S)); o.d[k] = d; o.S[k] = S; o.used[k] = use ? 1 : 0;
      if (use) { const K = a / S, L = c / S; x += K * d; b += L * d; v -= L * c; c -= K * c; a -= K * a; }
      o.t[k] = t; o.x[k] = x; o.b[k] = b; o.s[k] = sqrt(a); o.sb[k] = sqrt(v); if (F) { F.p[k] = a; F.m[k] = c; F.v[k] = v; }
    }
    if (F) { // the way back, Rauch, Tung and Striebel: x + J (xs of the next step - its forecast), J = P E' (forecast covariance)^-1
      o.xs = A(); o.bs = A(); o.ss = A(); let xs = x, bs = b, pa = a, pc = c, pv = v; const e = n - 1; o.xs[e] = xs; o.bs[e] = bs; o.ss[e] = sqrt(pa);
      for (let k = n - 2; k >= 0; k--) { const P = [F.p[k], F.m[k], F.v[k]], j = k + 1, D = max(F.a[j] * F.c[j] - F.b[j] ** 2, 1e-300), M = offset ? [F.c[j] / D, -F.b[j] / D, F.a[j] / D] : [1 / F.a[j], 0, 0], E = [P[0] - h * P[1], P[1], P[1] - h * P[2], P[2]], J = [E[0] * M[0] + E[1] * M[1], E[0] * M[1] + E[1] * M[2], E[2] * M[0] + E[3] * M[1], E[2] * M[1] + E[3] * M[2]];
        const dx = xs - F.x[j], db = bs - F.y[j], da = pa - F.a[j], dc = pc - F.b[j], dv = pv - F.c[j]; xs = o.x[k] + J[0] * dx + J[1] * db; bs = o.b[k] + J[2] * dx + J[3] * db;
        const T = [J[0] * da + J[1] * dc, J[0] * dc + J[1] * dv, J[2] * da + J[3] * dc, J[2] * dc + J[3] * dv]; pa = P[0] + T[0] * J[0] + T[1] * J[1]; pc = P[1] + T[0] * J[2] + T[1] * J[3]; pv = P[2] + T[2] * J[2] + T[3] * J[3]; o.xs[k] = xs; o.bs[k] = bs; o.ss[k] = sqrt(max(pa, 0)); }
    }
    return o;
  }
  function score(run, o, from = 0, to = 1e9, key = 'x', sd = 's') { const T = run.true(); let n = 0, e = 0, i = 0, c = 0, m = 0, z = 0, zz = 0, last = null, u = 0, big = 0; for (let k = 0; k < T.length; k++) { if (o.t[k] < from || o.t[k] > to) continue; const q = o[key][k] - T[k]; n++; e += q * q; big = max(big, abs(q)); if (abs(q) <= 2 * o[sd][k]) i++; c += o[sd][k]; if (o.used[k]) { const s = o.d[k] / sqrt(o.S[k]); m++; z += s * s; if (last !== null) { zz += s * last; u++; } last = s; } else last = null; } return { rms: sqrt(e / n), share: i / n, claim: c / n, size: sqrt(z / m), corr: zz / u / (z / m), big }; }
  function dead(run, offset = 0, from = 0) { const g = run.rate(), T = run.true(), h = ATT.dt, k0 = floor(from / h), l = []; let x = T[k0]; for (let k = k0; k < g.length; k++) { if (k > k0) x += h * (g[k] - offset); l.push(x); } return l; }
  return { steady, scalar, angle, score, dead };
})();
if (typeof module !== 'undefined') { if (typeof ATT === 'undefined') globalThis.ATT = require('./attitude.js'); module.exports = KAL; }
