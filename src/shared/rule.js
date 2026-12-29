/* Matrices with two rows, for the section on eigenvalues and its playground, and the longitudinal motion of a Boeing 747.
     RULE.eig([[a, b], [c, d]])   { tr, det, disc, real, one, l, v }: disc = (tr / 2)^2 - det. real: l = the two eigenvalues, the one of larger size first, and v = their directions of length 1
                            that point to the right (up, if vertical); one = true when all eigenvectors lie on a single line. Not real: l = [g, w] for g +- iw, v = []
     RULE.by(A, x)          A x
     RULE.JET               the matrix for u, w in m/s, q in rad/s and theta in rad: Mach 0.8 at 40 000 ft, U = 235.9 m/s, rounded */
const RULE = (() => {
  const { sqrt, hypot, abs } = Math, by = (A, x) => A.map(r => r.reduce((s, a, j) => s + a * x[j], 0));
  const unit = ([x, y]) => { const r = hypot(x, y), k = x < -1e-12 * r || (abs(x) <= 1e-12 * r && y < 0) ? -1 : 1; return [k * x / r, k * y / r]; };
  function eig([[a, b], [c, d]]) {
    const tr = a + d, det = a * d - b * c, size = hypot(a, b, c, d) || 1; let disc = ((a - d) / 2) ** 2 + b * c; if (abs(disc) < 1e-14 * size * size) disc = 0;
    if (disc < 0) return { tr, det, disc, real: false, one: false, l: [tr / 2, sqrt(-disc)], v: [] };
    const r = sqrt(disc), p = tr / 2 + r, q = tr / 2 - r, l = abs(p) >= abs(q) - 1e-12 * size ? [p, q] : [q, p], round = hypot(a - d, b, c) < 1e-7 * size;
    const of = (m, i) => { if (round) return i ? [0, 1] : [1, 0]; const one = [b, m - a], two = [m - d, c]; return unit(hypot(...one) >= hypot(...two) ? one : two); };
    return { tr, det, disc, real: true, one: r < 1e-7 * size && !round, l, v: l.map(of) };
  }
  const JET = [[-0.00687, 0.01395, 0, -9.81], [-0.0906, -0.315, 235.9, 0], [0.00039, -0.00337, -0.4285, 0], [0, 0, 1, 0]];
  return { eig, by, JET, U: 235.9 };
})();
if (typeof module !== 'undefined') module.exports = RULE;
