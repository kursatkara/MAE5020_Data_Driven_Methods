/* Drag of a smooth sphere at low speed. P. P. Brown and D. F. Lawler, J. Environ. Eng. 129 (2003) 222: a fit to 480 measured values, for Reynolds numbers below 2e5.
   The tests below are SYNTHETIC: this curve with random errors of 3% (fixed start). */
const SPHERE = (() => {
  const cd = R => 24 / R * (1 + 0.15 * R ** 0.681) + 0.407 / (1 + 8710 / R);
  const AIR = { name: 'air', rho: 1.2, mu: 1.8e-5 }, WATER = { name: 'water', rho: 998, mu: 1.0e-3 };
  let a = 5; const rnd = () => { a = (a + 0x6D2B79F5) | 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }, gauss = () => Math.sqrt(-2 * Math.log(1 - rnd())) * Math.cos(2 * Math.PI * rnd());
  const force = (g, D, U) => cd(g.rho * U * D / g.mu) * 0.5 * g.rho * U * U * Math.PI * D * D / 4;
  const series = [[AIR, 0.01, 1, 20], [AIR, 0.04, 1, 30], [AIR, 0.1, 1, 25], [WATER, 0.01, 0.05, 2]].map(([g, D, lo, hi]) => ({ g, D, pts: Array.from({ length: 9 }, (_, i) => { const U = lo * (hi / lo) ** (i / 8); return { U, F: force(g, D, U) * (1 + 0.03 * gauss()), Re: g.rho * U * D / g.mu }; }) }));
  return { cd, force, AIR, WATER, series };
})();
if (typeof module !== 'undefined') module.exports = SPHERE;
