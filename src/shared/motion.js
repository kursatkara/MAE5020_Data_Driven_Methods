/* Motion with a state and an input, dx/dt = A x + B u, and two systems without a long forecast. Used by the section on state space and by the playground of the double pendulum. Needs numerics.js.
     MOTION.expm(A)                  e^A by scaling and squaring
     MOTION.hold(A, B, dt)           exact step for an input that is constant during dt: { E, F }, x_{k+1} = E x_k + F u_k
     MOTION.run({ E, F }, x0, u, n)  n steps with the input u(k, x): a list of n + 1 states
     MOTION.eig(A)                   eigenvalues [real part, imaginary part], the largest real part first
     MOTION.gain(A, B, C, w)         |C (i w - A)^-1 B|, the size of the output for an input of the size 1 and the angular frequency w
     MOTION.JET                      A and B of a Boeing 747 (see rule.js), input: elevator in rad, trailing edge down positive
     MOTION.logistic(r, x, n)        x -> r x (1 - x), a list of n + 1 values; MOTION.spread(r)  its Lyapunov exponent per step
     MOTION.P2                       double pendulum with two rods of 0.4 m and equal masses, s = (angle 1, angle 2, rate 1, rate 2): f(s), step(s, dt), run(s, dt, n), energy(s) per mass, tips(s) */
if (typeof module !== 'undefined' && module.exports) { globalThis.NU = require('./numerics.js'); globalThis.RULE = require('./rule.js'); }
const MOTION = (() => {
  const { abs, max, ceil, log2, log, cos, sin, hypot } = Math, I = n => Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => +(i === j)));
  function expm(A) { const n = A.length, size = max(...A.map(r => r.reduce((s, v) => s + abs(v), 0))), q = max(0, ceil(log2(size || 1)) + 4), B = A.map(r => r.map(v => v / 2 ** q)); let S = I(n), T = I(n); for (let k = 1; k < 16; k++) { T = NU.mul(T, B).map(r => r.map(v => v / k)); S = S.map((r, i) => r.map((v, j) => v + T[i][j])); } for (let k = 0; k < q; k++) S = NU.mul(S, S); return S; }
  const hold = (A, B, dt) => { const n = A.length, M = [...A.map((r, i) => [...r, B[i]]), new Array(n + 1).fill(0)], X = expm(M.map(r => r.map(v => v * dt))); return { E: X.slice(0, n).map(r => r.slice(0, n)), F: X.slice(0, n).map(r => r[n]) }; };
  const run = ({ E, F }, x, u, n) => { const l = [x]; for (let k = 0; k < n; k++) { const w = u(k, x); x = NU.mv(E, x).map((v, i) => v + F[i] * w); l.push(x); } return l; };
  const eig = A => { const l = NU.eig(A); return l.map(z => z.l.slice()).sort((a, b) => b[0] - a[0] || b[1] - a[1]); };
  const gain = (A, B, C, w) => { const n = A.length, M = [...A.map((r, i) => [...r.map(v => -v), ...I(n)[i].map(v => -v * w)]), ...A.map((r, i) => [...I(n)[i].map(v => v * w), ...r.map(v => -v)])], x = NU.lsq(M, [...B, ...B.map(() => 0)]).x, d = (a, b) => a.reduce((s, v, i) => s + v * b[i], 0); return hypot(d(C, x.slice(0, n)), d(C, x.slice(n))); };
  const logistic = (r, x, n) => { const l = [x]; for (let i = 0; i < n; i++) l.push(x = r * x * (1 - x)); return l; };
  const spread = (r, n = 4000) => { let x = 0.5123, s = 0; for (let i = 0; i < 1000; i++) x = r * x * (1 - x); for (let i = 0; i < n; i++) { s += log(abs(r * (1 - 2 * x)) + 1e-300); x = r * x * (1 - x); if (x <= 0 || x >= 1) x = 0.3; } return s / n; };
  const L = 0.4, G = 9.81, P2 = { L, G,
    f: ([a, b, p, q]) => { const c = cos(a - b), s = sin(a - b), r = -q * q * s - 2 * G / L * sin(a), t = p * p * s - G / L * sin(b), d = 2 - c * c; return [p, q, (r - c * t) / d, (2 * t - c * r) / d]; },
    step(s, h) { const add = (k, m) => s.map((v, i) => v + m * k[i]), a = P2.f(s), b = P2.f(add(a, h / 2)), c = P2.f(add(b, h / 2)), d = P2.f(add(c, h)); return s.map((v, i) => v + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i])); },
    run(s, h, n, every = 1) { const l = [s]; for (let i = 1; i <= n; i++) { s = P2.step(s, h); if (i % every === 0) l.push(s); } return l; },
    energy: ([a, b, p, q]) => L * L * (p * p + q * q / 2 + p * q * cos(a - b)) - G * L * (2 * cos(a) + cos(b)),
    tips: ([a, b]) => [[L * sin(a), -L * cos(a)], [L * (sin(a) + sin(b)), -L * (cos(a) + cos(b))]] };
  return { expm, hold, run, eig, gain, logistic, spread, P2, JET: { A: RULE.JET, B: [0, -5.47, -1.16, 0], U: RULE.U } };
})();
if (typeof module !== 'undefined') module.exports = MOTION;
