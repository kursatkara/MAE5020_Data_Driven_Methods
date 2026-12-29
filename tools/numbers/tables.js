/* The tables that tools/make-*.js write into src/shared, tested in two ways. Every file must carry the seal of its script (tools/seal.js), which finds a cell that
   was changed by hand. And some points, drawn with a seed, are calculated again with the solver of today, which finds a table that is older than its solver.
   Not calculated again, because it takes minutes: the networks in surrogates.js.
     node tools/check-numbers.js tables [seed]      another seed draws other points */
const path = require('path'), seal = require('../seal.js'), dir = path.join(__dirname, '../../src/shared/'), D = Math.PI / 180, { abs } = Math;
module.exports = ({ near, seed }) => {
  for (const f of ['surrogates', 'noise-gp']) near(+seal.whole(`${dir}${f}.js`), 1, 0, `${f}.js carries the seal of tools/make-${f}.js (1 = yes)`);
  let r = 1 + (seed * 7919) % 2147483646; for (let i = 0; i < 10; i++) r = (r * 16807) % 2147483647;
  const rand = () => (r = (r * 16807) % 2147483647) / 2147483647, pick = l => l[Math.floor(rand() * l.length)], index = l => Math.floor(rand() * l.length), some = (n, what, f) => { let k = 0; for (let i = 0; i < 12 * n && k < n; i++) if (f()) k++; near(k, n, 0, `${what}: points calculated again`); };
  /* A solution depends a little on the start and on the number of panels: transitions differ by up to 0.015 c, drags by 1%, and from a cold start the iteration can
     end on another branch. So several numbers of panels are tried, and the table has to agree with one of the solutions to 0.02 c and 2%. Near the stall a solution needs
     a start from a neighbor: where none is found at once, another point is drawn. */
  const VI = require(`${dir}viscous.js`), AF = require(`${dir}airfoil.js`), SURR = require(`${dir}surrogates.js`), FOILS = { '0012': [0, 0.4, 0.12], '2412': [0.02, 0.4, 0.12], '4412': [0.04, 0.4, 0.12] };
  const solve = (foil, a, Re, trips, cd) => { let best = null; for (const n of [160, 140, 180, 120, 200]) { const w = VI.airfoil(VI.outline(AF.naca(...foil), n)).solve(a * D, Re, { trips }); if (w.ok && (!best || abs(w.cd - cd) < abs(best.cd - cd))) best = w; if (best && abs(best.cd - cd) < 0.01 * cd) break; } return best; };
  some(4, 'surrogates.js', () => { const q = pick([...SURR.train, ...SURR.test]), w = solve([q[1], 0.4, q[2]], q[0], 3e6, [0.05, 0.05], q[4] / 1e4); if (!w) return false; near(q[3], w.cl, 0.006, `surrogates.js, run ${q.slice(0, 3)}, cl`); near(q[4], 1e4 * w.cd, 0.01 * q[4], `surrogates.js, run ${q.slice(0, 3)}, drag`); return true; });
};
