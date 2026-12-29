/* Three ways to test models of the airfoil noise: leave out one row, one whole test (one spectrum), or all tests of one chord. Used by the numbers
   and a figure of the section on least squares. Inputs: log f, angle, chord, speed, log thickness, each scaled to mean 0 and variance 1.
   Only the 85 tests that are not sealed (p of noise.js) are used: the other 21 wait for week 9.
   Each model is fitted again for every group that is left out. For the polynomials the normal equations of the group are subtracted from those of all rows. */
const FAIR = (NOISE => {
  const { log10, sqrt, abs } = Math, rows = [], open = NOISE.tests.filter(t => t.p !== 2);
  open.forEach((t, k) => t.f.forEach((f, i) => rows.push({ x: [log10(f), t.a, t.c, t.U, log10(t.d)], y: t.L[i], test: k, chord: t.c })));
  const n = rows.length; for (let j = 0; j < 5; j++) { const m = rows.reduce((s, r) => s + r.x[j], 0) / n, d = sqrt(rows.reduce((s, r) => s + (r.x[j] - m) ** 2, 0) / n); rows.forEach(r => { r.x[j] = (r.x[j] - m) / d; }); }
  const terms = { mean: () => [1], line: x => [1, ...x], square: x => [1, ...x, ...x.flatMap((a, i) => x.slice(i).map(b => a * b))] };
  function solve(M, b) {              // Cholesky
    const p = b.length, L = M.map(r => r.slice()); for (let i = 0; i < p; i++) for (let j = 0; j <= i; j++) { let s = L[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k]; L[i][j] = i === j ? sqrt(s) : s / L[j][j]; }
    const z = b.slice(); for (let i = 0; i < p; i++) { for (let k = 0; k < i; k++) z[i] -= L[i][k] * z[k]; z[i] /= L[i][i]; } for (let i = p - 1; i >= 0; i--) { for (let k = i + 1; k < p; k++) z[i] -= L[k][i] * z[k]; z[i] /= L[i][i]; } return z;
  }
  const groups = key => { const m = new Map(); rows.forEach((r, i) => { const k = key === 'row' ? i : r[key]; if (!m.has(k)) m.set(k, []); m.get(k).push(i); }); return [...m.values()]; };
  const sums = (A, l) => { const p = A[0].length, M = Array.from({ length: p }, () => Array(p).fill(0)), b = Array(p).fill(0); for (const i of l) for (let j = 0; j < p; j++) { b[j] += A[i][j] * rows[i].y; for (let k = 0; k <= j; k++) M[j][k] += A[i][j] * A[i][k]; } return { M, b }; };
  function polynomial(kind, key) {
    const A = rows.map(r => terms[kind](r.x)), all = sums(A, rows.map((_, i) => i)); let ss = 0; const at = (c, i) => c.reduce((s, q, j) => s + q * A[i][j], 0);
    if (!key) { const c = solve(all.M, all.b); return sqrt(rows.reduce((s, r, i) => s + (r.y - at(c, i)) ** 2, 0) / n); }
    for (const g of groups(key)) { const o = sums(A, g), c = solve(all.M.map((r, j) => r.map((q, k) => q - o.M[j][k])), all.b.map((q, j) => q - o.b[j])); for (const i of g) ss += (rows[i].y - at(c, i)) ** 2; } return sqrt(ss / n);
  }
  function nearest(key) {
    let ss = 0; if (!key) return 0; const id = Array(n); groups(key).forEach((g, k) => g.forEach(i => { id[i] = k; }));
    for (let i = 0; i < n; i++) { let best = Infinity, y = 0, m = 0; const a = rows[i].x; for (let j = 0; j < n; j++) { if (id[j] === id[i]) continue; const b = rows[j].x; let d = 0; for (let k = 0; k < 5; k++) d += (a[k] - b[k]) ** 2; if (d < best - 1e-9) { best = d; y = rows[j].y; m = 1; } else if (d < best + 1e-9) { y += rows[j].y; m++; } } ss += (rows[i].y - y / m) ** 2; } return sqrt(ss / n);
  }
  const cases = ['', 'row', 'test', 'chord'], table = () => ({ mean: cases.map(k => polynomial('mean', k)), line: cases.map(k => polynomial('line', k)), square: cases.map(k => polynomial('square', k)), nearest: cases.map(nearest) });

  /* Training, tuning and sealed parts, and a polynomial of all five inputs up to a degree with a ridge penalty on every coefficient but the constant.
     kind 'test': the open test k (from 0) goes to the part k mod 5: 0, 1, 2 training, 3 tuning, 4 sealed for this section. The 21 tests of week 9 are not touched. kind 'row': the same with single rows.
     All means and scales come from the training rows. */
  const raw = []; open.forEach((t, k) => t.f.forEach((f, i) => raw.push([log10(f), t.a, t.c, t.U, log10(t.d)])));
  const powers = d => { const o = []; const go = (from, l) => { if (l.length) o.push(l); if (l.length < d) for (let j = from; j < 5; j++) go(j, [...l, j]); }; go(0, []); return o; }, memo = {};
  function tune(kind, d) {
    const key = kind + d; if (memo[key]) return memo[key]; const part = rows.map((r, i) => [0, 0, 0, 1, 2][(kind === 'test' ? r.test : i) % 5]), T = part.flatMap((q, i) => (q ? [] : [i])), scale = M => { const p = M[0].length; for (let j = 0; j < p; j++) { const m = T.reduce((s, i) => s + M[i][j], 0) / T.length, e = sqrt(T.reduce((s, i) => s + (M[i][j] - m) ** 2, 0) / T.length); M.forEach(r => { r[j] = (r[j] - m) / e; }); } return M; };
    const Z = scale(raw.map(r => r.slice())), W = powers(d), A = scale(Z.map(z => W.map(l => l.reduce((s, j) => s * z[j], 1)))), y0 = T.reduce((s, i) => s + rows[i].y, 0) / T.length, S = sums(A, T), one = T.reduce((s, i) => { A[i].forEach((q, j) => { s[j] += q; }); return s; }, Array(W.length).fill(0)), b = S.b.map((q, j) => q - y0 * one[j]);
    const at = lam => { const c = solve(S.M.map((r, j) => r.map((q, k) => (j === k ? q + lam : q))), b), ss = [0, 0, 0], m = [0, 0, 0], by = new Map(); rows.forEach((r, i) => { const e = (r.y - y0 - A[i].reduce((s, q, j) => s + q * c[j], 0)) ** 2, q = part[i]; ss[q] += e; m[q]++; if (q === 2) { const g = by.get(r.test) || [0, 0]; g[0] += e; g[1]++; by.set(r.test, g); } });
      const mse = ss[2] / m[2], K = by.size, dev = sqrt([...by.values()].reduce((s, [e, k]) => s + (e - mse * k) ** 2, 0) * K / (K - 1)) / m[2]; return { train: sqrt(ss[0] / m[0]), tuning: sqrt(ss[1] / m[1]), sealed: sqrt(mse), se: dev / 2 / sqrt(mse), size: sqrt(c.reduce((s, q) => s + q * q, 0)) }; };
    const count = q => new Set(rows.filter((_, i) => part[i] === q).map(r => r.test)).size, m = [0, 1, 2].map(q => part.filter(p => p === q).length), base = sqrt(rows.reduce((s, r, i) => s + (part[i] === 2 ? (r.y - y0) ** 2 : 0), 0) / m[2]);
    return (memo[key] = { at, rows: m, tests: [0, 1, 2].map(count), p: W.length + 1, base });
  }
  return { rows, terms, groups, table, tune };
})(typeof NOISE === 'undefined' ? require('./noise.js') : NOISE);
if (typeof module !== 'undefined') module.exports = FAIR;
