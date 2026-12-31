/* Every number quoted in this section, written as {{v:name}}. tools/numbers/training-in-pytorch.js checks them by another route. */
module.exports = ({ FIG, NU }) => {
  const { f, tr } = FIG, { sqrt } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); };
  { const a = tr.slip(false, 2), b = tr.slip(true, 2); put('e1.w', a[1][2], 2); put('e1.b', a[1][3], 2); put('e1.y', 3 * a[1][2] + a[1][3], 1); put('e1.J', a[1][1], 2); put('e2.w', a[2][2], 3); put('e2.J', a[2][1], 2); put('e2.wo', b[2][2], 3); put('e2.Jo', b[2][1], 2); }
  { const n = tr.nets(), e = n[2].log[80]; put('c.h50a', e[1], 2); put('c.h50b', e[2], 2); }
  { const D = tr.D(), R = D.X.map(x => [1, x[0], x[0] ** 2]), A = [0, 1, 2].map(i => [0, 1, 2].map(j => R.reduce((s, r) => s + r[i] * r[j], 0))), c = NU.cholSolve(NU.chol(A), [0, 1, 2].map(i => R.reduce((s, r, k) => s + r[i] * D.Y[k][0], 0))), e = (X, Y) => sqrt(X.reduce((s, x, i) => s + (c[0] + c[1] * x[0] + c[2] * x[0] ** 2 - Y[i][0]) ** 2, 0) / 12); put('c.qa', e(D.X, D.Y), 2); put('c.qb', e(D.U, D.V), 2); }
  put('g.def', 1 / sqrt(3), 3); put('g.ten', 3 ** -5, 4); put('g.sim', tr.ten()[0].a[10], 4);
  put('d.best', Math.min(...tr.prices().map(p => p[2])), 2);
  // median test error of 30 draws of the noise after 4000 steps: 5 units, 50 units, 50 units with the price 1e-4. The check calculates them (about 10 s)
  v['m.5'] = '0.21'; v['m.50'] = '0.27'; v['m.50p'] = '0.18';
  // the program with six faults, and the same program without them, 500 epochs, seed 0, error on the tuning tests (run in PyTorch 2.16; the notebook repeats it)
  v['f.bad'] = '110'; v['f.good'] = '2.2';
  return v;
};
