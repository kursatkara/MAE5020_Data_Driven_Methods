/* Going downhill, for the section on gradient descent and its playground. A surface is { name, J(x, y), g(x, y) = [dJ/dx, dJ/dy], H(x, y), box = [x0, x1, y0, y1], low = [[x, y], ...] }.
     DOWN.bowl(a, b)       J = a x^2 + b y^2, second derivatives 2 a and 2 b
     DOWN.WELLS            two minima, from the class notebooks of 2024 to 2026; DOWN.ONE = the surface with one minimum from there, flat far away
     DOWN.VALLEY           a narrow curved valley (Rosenbrock, with 10 in place of 100, divided by 100)
     DOWN.run(S, start, { eta, beta, method, steps, noise, seed })     method plain, momentum or adam: { path, J, far } = the points, the values, and whether it left for good.
                           momentum: v = beta v - eta g, p = p + v. adam: Kingma and Ba, beta for the mean, 0.999 for the squares. noise = the scatter added to each part of the gradient
     DOWN.best(S, p)       the step size that goes lowest along the gradient, by golden section
     DOWN.data(NOISE)      a real mean of many terms: the scaled level of the airfoil noise from two scaled inputs, training rows only: { rows, J, g(p, list), H, p } */
const DOWN = (() => {
  const { exp, sqrt, hypot, abs, max, min, log, cos, PI, log10 } = Math;
  const bowl = (a, b, box = [-4, 4, -3, 3]) => ({ name: 'bowl', J: (x, y) => a * x * x + b * y * y, g: (x, y) => [2 * a * x, 2 * b * y], H: () => [[2 * a, 0], [0, 2 * b]], box, low: [[0, 0]] });
  // c - sum of A exp(-(p (x - x0)^2 + q (y - y0)^2))
  const wells = (c, L, box, low, name) => { const e = (l, x, y) => l[0] * exp(-(l[1] * (x - l[3]) ** 2 + l[2] * (y - l[4]) ** 2)); return { name, box, low, J: (x, y) => L.reduce((s, l) => s - e(l, x, y), c), g: (x, y) => L.reduce((s, l) => { const q = e(l, x, y); return [s[0] + 2 * l[1] * (x - l[3]) * q, s[1] + 2 * l[2] * (y - l[4]) * q]; }, [0, 0]),
    H: (x, y) => L.reduce((s, l) => { const q = e(l, x, y), u = 2 * l[1] * (x - l[3]), v = 2 * l[2] * (y - l[4]); return [[s[0][0] + (2 * l[1] - u * u) * q, s[0][1] - u * v * q], [s[1][0] - u * v * q, s[1][1] + (2 * l[2] - v * v) * q]]; }, [[0, 0], [0, 0]]) }; };
  const WELLS = wells(2, [[1.6, 0.15, 0.05, -3, -3], [1, 0.3, 0.1, 3, 3]], [-6, 6, -6, 6], [[-3, -3], [3, 3]], 'wells'), ONE = wells(1.5, [[1, 0.09, 0.03, 0, 0]], [-6, 6, -6, 6], [[0, 0]], 'one');
  const VALLEY = { name: 'valley', box: [-2, 2, -1, 3], low: [[1, 1]], J: (x, y) => ((1 - x) ** 2 + 10 * (y - x * x) ** 2) / 100, g: (x, y) => [(-2 * (1 - x) - 40 * x * (y - x * x)) / 100, 20 * (y - x * x) / 100], H: (x, y) => [[(2 - 40 * (y - 3 * x * x)) / 100, -40 * x / 100], [-40 * x / 100, 0.2]] };
  const random = seed => { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; }, normal = seed => { const r = random(seed); return () => sqrt(-2 * log(1 - r())) * cos(2 * PI * r()); };
  // one step after the other: g(k, p) = the gradient of step k
  function walk(p, g, { eta, beta = 0.9, method = 'plain', steps }) {
    p = p.slice(); const path = [p.slice()], n = p.length, v = Array(n).fill(0), s = Array(n).fill(0), at = typeof eta === 'function' ? eta : () => eta; let far = false;
    for (let k = 0; k < steps; k++) { const q = g(k, p), h = at(k);
      for (let i = 0; i < n; i++) { if (method === 'adam') { v[i] = beta * v[i] + (1 - beta) * q[i]; s[i] = 0.999 * s[i] + 0.001 * q[i] * q[i]; p[i] -= h * v[i] / (1 - beta ** (k + 1)) / (sqrt(s[i] / (1 - 0.999 ** (k + 1))) + 1e-8); } else { v[i] = (method === 'momentum' ? beta : 0) * v[i] - h * q[i]; p[i] += v[i]; } }
      if (!(hypot(...p) < 1e6)) { far = true; break; } path.push(p.slice()); }
    return { path, far };
  }
  function run(S, start, o) { const z = normal(o.seed || 1), e = o.noise || 0, r = walk(start, (k, p) => S.g(...p).map(q => q + (e ? e * z() : 0)), o); return { ...r, J: r.path.map(p => S.J(...p)) }; }
  function best(S, p) { const g = S.g(...p), f = h => S.J(p[0] - h * g[0], p[1] - h * g[1]); let b = 1e-3; while (f(2 * b) < f(b) && b < 1e3) b *= 2; let a = 0, c = 2 * b; const r = (sqrt(5) - 1) / 2; for (let i = 0; i < 80; i++) { const m = c - r * (c - a), n = a + r * (c - a); if (f(m) < f(n)) c = n; else a = m; } return (a + c) / 2; }
  let kept = null; function data(NOISE) {
    if (kept) return kept; const raw = []; NOISE.tests.forEach(t => { if (t.p === 0) t.f.forEach((f, i) => raw.push([log10(f), log10(t.d), t.L[i]])); }); const n = raw.length, z = [0, 1, 2].map(j => { const m = raw.reduce((s, r) => s + r[j], 0) / n, d = sqrt(raw.reduce((s, r) => s + (r[j] - m) ** 2, 0) / n); return { m, d }; }), rows = raw.map(r => r.map((q, j) => (q - z[j].m) / z[j].d));
    const mean = h => rows.reduce((s, r) => s + h(r), 0) / n, r = mean(q => q[0] * q[1]), a = mean(q => q[0] * q[2]), b = mean(q => q[1] * q[2]), D = 1 - r * r, p = [(a - r * b) / D, (b - r * a) / D];
    const g = (w, l) => { let u = 0, v = 0; const add = q => { const e = 2 * (w[0] * q[0] + w[1] * q[1] - q[2]); u += e * q[0]; v += e * q[1]; }; if (l) l.forEach(i => add(rows[i])); else rows.forEach(add); const m = l ? l.length : n; return [u / m, v / m]; };
    // epochs of mini-batches: the rows are shuffled before each pass
    const train = (w, { batch, epochs, seed = 1, ...o }) => { const u = random(seed), per = Math.ceil(n / batch); let order = null; const r = walk(w, (k, p) => { const j = k % per; if (batch >= n) return g(p); if (!j) { order = rows.map((_, i) => i); for (let i = n - 1; i > 0; i--) { const q = Math.floor(u() * (i + 1)); [order[i], order[q]] = [order[q], order[i]]; } } return g(p, order.slice(j * batch, (j + 1) * batch)); }, { steps: per * epochs, ...o }); return { ...r, per }; };
    return (kept = { rows, n, r, z, p, g, train, J: w => mean(q => (w[0] * q[0] + w[1] * q[1] - q[2]) ** 2), over: w => { const x = w[0] - p[0], y = w[1] - p[1]; return x * x + y * y + 2 * r * x * y; }, H: [[2, 2 * r], [2 * r, 2]] });
  }
  /* contour lines of J in the box B, as lists of points; rings = NU.rings, which closes the areas along the border. The pieces along the border are left out */
  function lines(S, levels, rings, { box = S.box, nx = 61 } = {}) { const [x0, x1, y0, y1] = box, ny = max(3, Math.round((nx - 1) * (y1 - y0) / (x1 - x0)) + 1), g = new Float64Array(nx * ny); for (let j = 0; j < ny; j++) for (let i = 0; i < nx; i++) g[j * nx + i] = -S.J(x0 + (x1 - x0) * i / (nx - 1), y0 + (y1 - y0) * j / (ny - 1)); const e = 0.02, edge = q => q[0] < e || q[1] < e || q[0] > nx - 1 - e || q[1] > ny - 1 - e;
    return levels.flatMap(l => rings(g, nx, ny, -l).flatMap(r => { const c = [...r, r[0]], o = []; let run = []; c.forEach((q, i) => { if (i && edge(q) && edge(c[i - 1])) { if (run.length > 1) o.push(run); run = []; } run.push(q); }); if (run.length > 1) o.push(run); return o.map(k => k.map(([i, j]) => [x0 + (x1 - x0) * max(0, min(nx - 1, i)) / (nx - 1), y0 + (y1 - y0) * max(0, min(ny - 1, j)) / (ny - 1)])); })); }
  return { lines, bowl, WELLS, ONE, VALLEY, walk, run, best, data, random, normal };
})();
if (typeof module !== 'undefined') module.exports = DOWN;
