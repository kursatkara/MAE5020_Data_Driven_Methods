(function () {
  const { BLUE, RED, ORANGE, GRAY, K, range, fx, num, whole, terms, rows, OLD, tx, n } = Play.kit, { max, min, round, floor, ceil, hypot, PI, sin, cos, log10, abs } = Math, P = MOTION.P2, END = 20, FAR = 0.1;
  /* ---------- two pendulums that start nearly alike ---------- */
  const TWO = 'Double pendulum', ONE = 'Simple pendulum', START = 'the start', STEP = 'the time step', RAD = PI / 180, kept = {}, once = (k, make) => { if (kept[k]) return kept[k]; const l = Object.keys(kept); if (l.length > 40) l.slice(0, 20).forEach(q => delete kept[q]); return (kept[k] = make()); };
  // a simple pendulum with one rod of 0.8 m, by the same method
  const S1 = { f: ([a, p]) => [p, -P.G / 0.8 * sin(a)], step(s, h) { const add = (k, m) => s.map((v, i) => v + m * k[i]), a = S1.f(s), b = S1.f(add(a, h / 2)), c = S1.f(add(b, h / 2)), d = S1.f(add(c, h)); return s.map((v, i) => v + h / 6 * (a[i] + 2 * b[i] + 2 * c[i] + d[i])); }, energy: ([a, p]) => 0.32 * p * p - 0.8 * P.G * cos(a), tips: ([a]) => [[0.4 * sin(a), -0.4 * cos(a)], [0.8 * sin(a), -0.8 * cos(a)]] };
  const KEEP = 0.02;      // a state is kept every 0.02 s
  const run = (kind, a, h, m) => once([kind, a, h, m].join(), () => { const Q = kind === TWO ? P : S1, k = round(KEEP / h) * m, d = h / m; let s = kind === TWO ? [a * RAD, a * RAD, 0, 0] : [a * RAD, 0]; const l = [s]; for (let i = 0; i < END / KEEP; i++) { for (let j = 0; j < k; j++) s = Q.step(s, d); l.push(s); } const e = Q.energy(l[0]), big = kind === TWO ? 3 * P.G * 0.4 : 0.8 * P.G; return { s: l, tip: l.map(q => Q.tips(q)), drift: max(...l.map(q => abs(Q.energy(q) - e))) / big }; });
  const solve = v => once(['v', v.kind, v.a, v.e, v.w, v.h].join(), () => { const h = v.h / 1000, A = run(v.kind, v.a, h, 1), B = v.w === START ? run(v.kind, v.a + 10 ** v.e, h, 1) : run(v.kind, v.a, h, 2), d = A.tip.map((p, i) => hypot(p[1][0] - B.tip[i][1][0], p[1][1] - B.tip[i][1][1])), i = d.findIndex(x => x > FAR); return { A, B, d, part: i < 0 ? null : i * KEEP }; });
  const BASE = { kind: TWO, a: 90, e: -2, w: START, h: 2, t: END };
  Play.add({
    id: 'two-pendulums', name: 'Two pendulums', theory: { solve, run },
    params: [{ name: 'kind', label: 'Kind', v: TWO, of: [TWO, ONE] }, num('a', 'Start angle, degrees', 90, 5, 175, 5), { name: 'w', label: 'They differ in', v: START, of: [START, STEP] }, whole(num('e', 'Difference 10 to the power of, degrees', -2, -8, 0, 1)), { ...num('h', 'Time step, ms', 2, 1, 10, 1), of: undefined }, num('t', 'Time, s', 12, 0, END, 0.02)],
    play: {
      about: 'Two pendulums are let go from rest and start nearly alike. Change the start angle and the difference, and watch when they part.', still: true, glide: ['t'],
      carry: v => ({ ...v, e: round(v.e), h: [1, 2, 4, 5, 10].reduce((b, q) => (abs(q - v.h) < abs(b - v.h) ? q : b), 1) }),
      runs: [{ name: 'Let them go', path: v => [{ set: { t: 0 }, s: 0 }, { set: { t: END }, s: 20 }] }],
      steps: [
        { name: 'A hundred times better', ask: 'The starts differ by a hundredth of a degree, and after 9.5 s the pendulums are 10 cm apart. We make the difference a hundred times smaller. When do they part?', pick: ['A hundred times later', 'About a second later', 'Never'], right: 1, wrong: { 0: 'This would be so if the distance grew in proportion to the time. Here it grows by a factor in each second.', 2: 'Every difference grows, however small it is.' }, from: BASE, set: { ...BASE, e: -4 }, vs: true, then: 'After 10.8 s. Each second multiplies the distance, so a better start only moves the curve down a little on the logarithmic axis. A millionth of the first difference buys 8 s.' },
        { name: 'Small swings', ask: 'We let them go from 20 degrees in place of 90, with the same difference. Do they part within 20 s?', pick: ['Yes, a little later', 'No'], right: 1, wrong: { 0: 'The equations are the same. But near rest they are nearly linear, and there the distance hardly grows.' }, from: BASE, set: { ...BASE, a: 20 }, vs: true, then: 'No. The same system has a calm region and a wild one. Chaos is a property of the motion, not only of the equations.' },
        { name: 'One rod', ask: 'A simple pendulum from 90 degrees, with the same difference. What does the distance do?', pick: ['It grows by a factor in each second', 'It grows slowly, in proportion to the time'], right: 1, wrong: { 0: 'The simple pendulum is not linear either, but it has only two variables, and its energy is constant. That leaves no room for chaos.' }, from: BASE, set: { ...BASE, kind: ONE }, vs: true, then: 'Slowly. A larger swing takes a little longer, so the two get out of step by the same amount in each period.' },
        { name: 'The same start', ask: 'Now both start from exactly the same angle, but the second one is calculated with half the time step. Do they stay together?', pick: ['Yes, it is the same motion', 'No'], right: 1, wrong: { 0: 'Each step makes a tiny error, and it grows like a difference in the start.' }, from: { ...BASE, e: -8 }, set: { ...BASE, w: STEP }, vs: true, then: 'No, they part after about 18 s. So nobody knows the true path after 20 s, not even with this program. The energy is still correct to a millionth, so it is no proof of a correct path.' }
      ],
      lesson: [
        { say: 'Two double pendulums hang from the same point. The orange one starts at 90 degrees, the blue one a hundredth of a degree higher.', set: { ...BASE, t: 0 } },
        { say: 'For nine seconds nobody sees a difference. The curve at the lower right, with its logarithmic axis, shows that it grows all the time.', from: { ...BASE, t: 0 }, set: { ...BASE, t: 8 } },
        { say: 'Then they part, and from now on they have nothing to do with each other.', from: { ...BASE, t: 8 }, set: BASE }
      ],
      challenge: {
        ask: 'The starts differ by a hundredth of a degree. Find a start angle of at least 70 degrees from which the pendulums stay within 10 cm of each other for the whole 20 s.', given: ['kind', 'e', 'w', 'h'], from: BASE,
        goals: v => { const q = solve(v); return [{ say: 'Start angle at least 70 degrees', is: `${fx(v.a, 0)} degrees`, ok: v.a >= 70 }, { say: 'Not 10 cm apart within 20 s', is: q.part === null ? 'stay together' : `part after ${fx(q.part, 1)} s`, ok: q.part === null }]; },
        hint: 'Go down from 90 degrees in steps of five. The change comes suddenly.', solution: [{ a: 75 }],
        then: 'From 75 degrees on downward the motion is calm, from 80 degrees on the pendulums part. The limit lies in between. A wing in flutter or a wake can cross such a limit too, when one number changes by a few percent.'
      }
    },
    limits: [{ when: (v, f) => f.out.drift > 1e-3, say: 'The energy changes by more than 0.1%. The time step is too long for this motion.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), i = max(0, min(q.d.length - 1, round(v.t / KEEP))), C = [400, 430], s = 400, at = p => [C[0] + p[0] * s, C[1] - p[1] * s], N = q.d.length - 1;
      f.text(110, 44, 'The two pendulums and the last second of their paths', { at: 0, size: 26 }); f.line([[C[0] - 330, C[1]], [C[0] + 330, C[1]]], { c: GRAY, w: 1.5, dash: 'dash' });
      [[q.B, BLUE], [q.A, ORANGE]].forEach(([z, c]) => { const l = z.tip.slice(max(0, i - 50), i + 1).map(p => at(p[1])); if (l.length > 1) f.line(l, { c, w: 2 }); const [a, b] = z.tip[i].map(at); f.line([C, a, b], { c, w: 6 }); f.dot(a, { c, w: 26 }); f.dot(b, { c, w: 30 }); }); f.dot(C, { c: K, w: 14 });
      // the lower mass over time
      const A = f.axes({ x: 900, y: 90, w: 640, h: 200, xr: [0, END], yr: [-0.8, 0.8], xt: [0, 5, 10, 15, 20], yt: [-0.8, 0, 0.8], dx: 0, dy: 1, xl: '', yl: '' }); f.text(900, 44, 'Lower mass, distance to the right in m, over the time in s', { at: 0, size: 26 }); const path = z => z.tip.slice(0, i + 1).map((p, j) => A(j * KEEP, p[1][0])); if (i) { f.line(path(q.B), { c: BLUE, w: 3 }); f.line(path(q.A), { c: ORANGE, w: 3 }); }
      // their distance on a logarithmic axis
      const lo = -12, L = x => max(lo, log10(max(x, 1e-300))), B = f.axes({ x: 900, y: 400, w: 640, h: 270, xr: [0, END], yr: [lo, 1], xt: [0, 5, 10, 15, 20], yt: [], dx: 0, dy: 0, xl: '', yl: '', grid: true }); f.text(900, 354, 'Distance of the lower masses over the time in s', { at: 0, size: 26 });
      [[0, '1 m'], [-3, '1 mm'], [-6, '1 µm'], [-9, '1 nm']].forEach(([y, t]) => f.line([B(0, y), B(END, y)], { c: GRAY, w: 1 }).text(888, B(0, y)[1] - 14, t, { at: 1, size: 20 })); f.line([B(0, -1), B(END, -1)], { c: RED, w: 2, dash: 'dash' }); const curve = (z, m) => z.d.slice(0, m + 1).map((x, j) => [j, x]).filter(p => p[0] % 2 === 0 && p[1] > 10 ** lo).map(p => B(p[0] * KEEP, L(p[1])));
      if (g) f.line(curve(g, N), OLD); { const l = curve(q, i); if (l.length > 1) f.line(l, { c: K, w: 3 }); }
      const len = x => (x >= 0.1 ? `${fx(x, 2)} m` : x >= 1e-3 ? `${fx(1000 * x, 1)} mm` : x >= 1e-6 ? `${fx(1e6 * x, 1)} µm` : x >= 1e-9 ? `${fx(1e9 * x, 1)} nm` : 'below 1 nm'), list = (z, j) => [['Distance now', len(z.d[j])], ['10 cm apart', z.part === null ? 'not within 20 s' : `after ${fx(z.part, 1)} s`, RED], ['Error of the energy', z.A.drift < 1e-7 ? 'below 0.00001%' : `${fx(100 * z.A.drift, 5)}%`]]; rows(f, 900, 740, list(q, i), v, G && list(g, min(N, round(G.t / KEEP))));
      f.out = { part: q.part, d: q.d[i], drift: q.A.drift };
      f.tip = (x, y) => { if (x < 900 || x > 1540 || y < 390 || y > 680) return null; const j = max(0, min(i, round((x - 900) / 640 * N))), a = q.d[j]; return a > 10 ** lo ? { title: `After ${fx(j * KEEP, 1)} s`, tex: tx`d=${n(a * 1000, a > 1e-3 ? 1 : 6)}\ \mathrm{mm}`, say: j && q.d[0] > 0 ? `This is ${a / q.d[0] < 1000 ? fx(a / q.d[0], 1) : `about ${fx(a / q.d[0], 0)}`} times the distance at the start.` : 'The distance of the two lower masses.', at: B(j * KEEP, L(a)) } : null; };
      f.save('paths', 'Both paths', ['t_s', 'x1_m', 'y1_m', 'x2_m', 'y2_m', 'distance_m'], () => q.d.map((d, j) => [j * KEEP, ...q.A.tip[j][1], ...q.B.tip[j][1], d]), 'Lower mass of the first and of the second pendulum. The origin is the point from which they hang, y points up');
      terms(f, v.kind === TWO ? 'Two rods of 0.4 m without mass, two equal masses, no friction, both rods start at the same angle at rest. Runge-Kutta method of fourth order.' : 'One rod of 0.8 m without mass, no friction, starts at rest. Runge-Kutta method of fourth order.');
      return q.part === null ? `The pendulums stay within 10 cm of each other for ${END} s.` : `The pendulums are 10 cm apart after ${fx(q.part, 1)} s.`;
    }
  });
})();
