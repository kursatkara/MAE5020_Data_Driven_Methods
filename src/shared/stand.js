/* Synthetic readings of a small thrust stand, for the section on averages and its playground. Thrust in N, time in s. No measurement.
     T, V              five runs at the same setting: thrust and voltage of the battery
     runs              twelve runs of another motor, for the bootstrap
     record(seed, n, dt, memory)   n values with mean 0, variance 1 and the correlation exp(-t/memory) between values t apart
     sure(n, dt, memory)           the standard deviation of the mean of such a record, exact for every length
     blocks(x, b)      the standard error of the mean of x from the means of blocks of b values each
     mean(l), sd(l)    sd divides by n - 1 */
const STAND = (() => {
  const { sqrt, exp, log, cos, PI, floor } = Math;
  const normal = seed => { let a = (seed * 2654435761) >>> 0; const u = () => { a = (a + 0x6D2B79F5) >>> 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; return () => sqrt(-2 * log(1 - u())) * cos(2 * PI * u()); };
  const mean = l => l.reduce((a, b) => a + b, 0) / l.length, sd = l => { const m = mean(l); return sqrt(l.reduce((a, b) => a + (b - m) ** 2, 0) / (l.length - 1)); };
  const record = (seed, n, dt, memory) => { const g = normal(seed), c = exp(-dt / memory), d = sqrt(1 - c * c), o = [g()]; for (let i = 1; i < n; i++) o.push(c * o[i - 1] + d * g()); return o; };
  const sure = (n, dt, memory) => { const c = exp(-dt / memory); return sqrt(((1 + c) / (1 - c) - 2 * c * (1 - c ** n) / (n * (1 - c) ** 2)) / n); };
  const blocks = (x, b) => { const k = floor(x.length / b), l = []; for (let i = 0; i < k; i++) { let s = 0; for (let j = 0; j < b; j++) s += x[i * b + j]; l.push(s / b); } return sd(l) / sqrt(k); };
  return { T: [4.9, 5.3, 5.1, 5.0, 5.2], V: [11.8, 12.4, 12.1, 12.0, 12.2], runs: [5.02, 5.17, 4.95, 5.11, 5.24, 5.08, 4.89, 5.13, 5.06, 5.19, 5.01, 5.41], normal, mean, sd, record, sure, blocks };
})();
if (typeof module !== 'undefined') module.exports = STAND;
