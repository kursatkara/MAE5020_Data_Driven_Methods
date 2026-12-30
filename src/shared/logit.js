/* Logistic regression and measures of error. Used by the section on logistic regression and its playground.
     LOGIT.ORINGS                    [joint temperature in deg F, 1 = thermal distress of an O-ring] of the 23 shuttle flights before Challenger with recovered boosters
     LOGIT.sigma(z)
     LOGIT.fit(X, y, { alpha })      Newton's method for the mean cross-entropy plus alpha/2 |w|^2 without the intercept. X without a column of ones.
                                     { w, b, loss, steps, cov, p(x), z(x) }; cov = covariance of (b, w) from the curvature, for alpha = 0
     LOGIT.loss(p, y)                mean cross-entropy
     LOGIT.count(p, y, t)            { TP, FN, FP, TN } for alarms at p >= t
     LOGIT.roc(p, y)                 { pts: [[false alarm rate, hit rate, threshold], ...], auc }
     LOGIT.gear(seed, n, share)      made-up hours of a gearbox: { X: [[vibration, temperature], ...], y }. Both classes are normal with the same scatter,
                                     so the logistic model is right for them. LOGIT.truth(share) = its exact { w, b } */
if (typeof module !== 'undefined' && module.exports) globalThis.NU = require('./numerics.js');
const LOGIT = (() => {
  const { exp, log, sqrt, max, min, abs } = Math, sigma = z => (z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))), soft = z => max(z, 0) + log(1 + exp(-abs(z)));
  const ORINGS = [[53, 1], [57, 1], [58, 1], [63, 1], [66, 0], [67, 0], [67, 0], [67, 0], [68, 0], [69, 0], [70, 1], [70, 0], [70, 1], [70, 0], [72, 0], [73, 0], [75, 0], [75, 1], [76, 0], [76, 0], [78, 0], [79, 0], [81, 0]];
  const solve = (A, b) => { const n = b.length, M = A.map((r, i) => [...r, b[i]]); for (let i = 0; i < n; i++) { let k = i; for (let j = i + 1; j < n; j++) if (abs(M[j][i]) > abs(M[k][i])) k = j; [M[i], M[k]] = [M[k], M[i]]; for (let j = 0; j < n; j++) if (j !== i) { const q = M[j][i] / M[i][i]; for (let c = i; c <= n; c++) M[j][c] -= q * M[i][c]; } } return M.map((r, i) => r[n] / r[i]); };
  const loss = (p, y) => -p.reduce((s, v, i) => s + (y[i] ? log(v) : log(1 - v)), 0) / p.length;
  function fit(X, y, { alpha = 0, steps = 50 } = {}) {
    const m = X.length, d = X[0].length, mu = X[0].map((_, j) => X.reduce((s, x) => s + x[j], 0) / m), sd = X[0].map((_, j) => sqrt(X.reduce((s, x) => s + (x[j] - mu[j]) ** 2, 0) / m)), Z = X.map(x => [1, ...x.map((v, j) => (v - mu[j]) / sd[j])]), pen = [0, ...sd.map(s => alpha / s ** 2)]; let q = new Array(d + 1).fill(0), n = 0, H;
    const zz = (c, z) => z.reduce((s, v, j) => s + v * c[j], 0), cost = c => Z.reduce((s, z, i) => { const t = zz(c, z); return s + soft(t) - y[i] * t; }, 0) / m + c.reduce((s, v, j) => s + pen[j] * v * v / 2, 0);
    for (; n < steps; n++) { const g = q.map((v, j) => pen[j] * v); H = q.map((_, j) => q.map((_, k) => (j === k ? pen[j] : 0))); Z.forEach((z, i) => { const p = sigma(zz(q, z)); for (let j = 0; j <= d; j++) { g[j] += (p - y[i]) * z[j] / m; for (let k = 0; k <= d; k++) H[j][k] += p * (1 - p) * z[j] * z[k] / m; } }); if (max(...g.map(abs)) < 1e-12) break; const s = solve(H, g); let h = 1; const e = cost(q); while (h > 1e-6 && cost(q.map((v, j) => v - h * s[j])) > e + 1e-14) h /= 2; q = q.map((v, j) => v - h * s[j]); if (max(...s.map(abs)) * h < 1e-13) { n++; break; } }
    const w = q.slice(1).map((v, j) => v / sd[j]), b = q[0] - w.reduce((s, v, j) => s + v * mu[j], 0), z = x => b + w.reduce((s, v, j) => s + v * x[j], 0), p = x => sigma(z(x));
    // covariance: inverse of the curvature of the sum, in the units of x
    const I = q.map((_, j) => solve(H, q.map((_, k) => +(j === k)))), T = q.map((_, j) => q.map((_, k) => (j === 0 ? (k === 0 ? 1 : -mu[k - 1] / sd[k - 1]) : (j === k ? 1 / sd[k - 1] : 0)))), cov = q.map((_, a) => q.map((_, c) => { let s = 0; for (let j = 0; j <= d; j++) for (let k = 0; k <= d; k++) s += T[a][j] * I[j][k] * T[c][k]; return s / m; }));
    return { w, b, z, p, steps: n, cov, loss: X.reduce((s, x, i) => { const t = z(x); return s + soft(t) - y[i] * t; }, 0) / m };
  }
  const count = (p, y, t) => { const c = { TP: 0, FN: 0, FP: 0, TN: 0 }; p.forEach((v, i) => c[v >= t ? (y[i] ? 'TP' : 'FP') : (y[i] ? 'FN' : 'TN')]++); return c; };
  function roc(p, y) { const o = p.map((v, i) => [v, y[i]]).sort((a, b) => b[0] - a[0]), P = y.reduce((s, v) => s + v, 0), N = y.length - P, pts = [[0, 0, Infinity]]; let t = 0, f = 0, auc = 0; for (let i = 0; i < o.length;) { const v = o[i][0], t0 = t, f0 = f; for (; i < o.length && o[i][0] === v; i++) o[i][1] ? t++ : f++; auc += (f - f0) * (t + t0) / 2; pts.push([f / N, t / P, v]); } return { pts, auc: auc / P / N }; }
  // a gearbox: vibration and oil temperature, both as deviations from normal running in units of its scatter; a fault moves the mean to (1.8, 1.4); correlation 0.3
  const MU = [1.8, 1.4], R = 0.3, truth = share => { const w = [(MU[0] - R * MU[1]) / (1 - R * R), (MU[1] - R * MU[0]) / (1 - R * R)]; return { w, b: log(share / (1 - share)) - (w[0] * MU[0] + w[1] * MU[1]) / 2 }; };
  function gear(seed, n, share) { const N = NU.normal(seed), k = Math.round(n * share), X = [], y = []; for (let i = 0; i < n; i++) { const c = i < k ? 1 : 0, a = N(), b = R * a + sqrt(1 - R * R) * N(); X.push([a + c * MU[0], b + c * MU[1]]); y.push(c); } return { X, y }; }
  return { ORINGS, sigma, fit, loss, count, roc, gear, truth, MU, R };
})();
if (typeof module !== 'undefined') module.exports = LOGIT;
