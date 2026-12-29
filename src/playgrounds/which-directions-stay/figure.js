(function () {
  const { K, BLUE, RED, ORANGE, GRAY, range, fx, num, whole, terms, rows, OLD, tx, n } = Play.kit, { sin, cos, atan2, hypot, abs, max, min, round, PI } = Math, R = PI / 180;
  /* ---------- a matrix with two rows, and the directions that it keeps ---------- */
  const M = v => [[v.a, v.b], [v.c, v.d]], wrap180 = a => ((a + 540) % 360 + 360) % 360 - 180, deg = p => atan2(p[1], p[0]) / R;
  const solve = v => { const A = M(v), E = RULE.eig(A), x = [cos(v.t * R), sin(v.t * R)], path = [x]; let y = RULE.by(A, x), u = y, size = hypot(...y); for (let i = 1; i <= v.k; i++) { const s = hypot(...u); if (s < 1e-9) break; u = u.map(q => q / s); path.push(u); u = RULE.by(A, u); }
    const turn = size < 1e-9 ? null : wrap180(deg(y) - v.t); return { A, E, x, y, path, size, turn, stays: size > 1e-9 && min(abs(turn), 180 - abs(turn)) < 0.6 }; };
  const two = (p, d = 2) => `(${fx(p[0], d)}, ${fx(p[1], d)})`, vals = E => (E.real ? `${fx(E.l[0], 2)} and ${fx(E.l[1], 2)}` : `${fx(E.l[0], 2)} ± ${fx(E.l[1], 2)} i`), dirs = E => (!E.real ? 'none' : E.one ? `only ${fx(deg(E.v[0]), 1)}°` : E.v.map(p => `${fx(deg(p), 1)}°`).join(' and '));
  const gap = E => { if (!E.real || E.one) return null; const c = abs(E.v[0][0] * E.v[1][0] + E.v[0][1] * E.v[1][1]); return Math.acos(min(1, c)) / R; };
  const BASE = { a: 2, b: 1, c: 0.5, d: 1.5, t: 100, k: 1 };
  Play.add({
    id: 'which-directions-stay', name: 'Which directions stay', theory: { solve },
    params: [num('a', 'a, first row left', 2, -2.5, 2.5, 0.05), num('b', 'b, first row right', 1, -2.5, 2.5, 0.05), num('c', 'c, second row left', 0.5, -2.5, 2.5, 0.05), num('d', 'd, second row right', 1.5, -2.5, 2.5, 0.05), num('t', 'Direction of x, degrees', 100, 0, 360, 0.5), whole(num('k', 'Uses of the matrix', 1, 1, 8, 1))],
    play: {
      about: 'A matrix turns most vectors. Drag the blue point around the circle and find the directions that are only stretched. Then change the matrix.', still: true, glide: ['a', 'b', 'c', 'd', 't'],
      runs: [{ name: 'Turn x once around', path: v => [{ set: { t: 0 }, s: 0 }, { set: { t: 360 }, s: 8 }, { set: { t: v.t }, s: 1 }] }],
      steps: [
        { name: 'A special direction', ask: 'We turn x to 26.5°, along (2, 1). Multiply by hand: the matrix has the rows (2, 1) and (0.5, 1.5). What does it do to x?', pick: ['It turns x and makes it longer', 'It makes x 2.5 times as long and does not turn it', 'It leaves x as it is'], right: 1, wrong: { 0: 'This is true for most directions. But 2·2 + 1·1 = 5 and 0.5·2 + 1.5·1 = 2.5, which is again along (2, 1).', 2: 'The direction stays, but look at the length: (2, 1) becomes (5, 2.5).' }, from: BASE, set: { ...BASE, t: 26.5 }, vs: true, then: 'Both arrows lie on the dashed line. This is an eigenvector, and 2.5 is its eigenvalue.' },
        { name: 'A symmetric matrix', ask: 'Now both numbers beside the diagonal become 0.75. The matrix is symmetric. What is new about the two directions?', pick: ['They are at a right angle', 'They fall together', 'There are none left'], right: 0, wrong: { 1: 'This happens only when both eigenvalues become equal, and for a symmetric matrix not even then.', 2: 'A symmetric matrix always has enough of them, with real eigenvalues.' }, from: BASE, set: { ...BASE, b: 0.75, c: 0.75 }, vs: true, then: 'A right angle, and the dashed lines are the axes of the ellipse. This is true for every symmetric matrix.' },
        { name: 'A turn', ask: 'The rows become (0, −1) and (1, 0). This matrix turns every vector by 90°. How many directions stay?', pick: ['Two', 'One', 'None'], right: 2, wrong: { 0: 'Drag x around. Is there any place where the two arrows lie on one line?', 1: 'In space the axis of the turn would stay. In the plane there is no such axis.' }, from: BASE, set: { ...BASE, a: 0, b: -1, c: 1, d: 0 }, vs: true, then: 'None. The equation then has the solutions i and −i. Complex eigenvalues mean that something turns or oscillates.' },
        { name: 'A shear', ask: 'The rows become (1, 1) and (0, 1), so everything moves sideways, the more the higher it is. How many directions stay?', pick: ['Two', 'One', 'None'], right: 1, wrong: { 0: 'The equation has the solution 1 twice, but look for the second direction.', 2: 'Look at a vector without height, (1, 0).' }, from: { ...BASE, a: 0, b: -1, c: 1, d: 0 }, set: { ...BASE, a: 1, b: 1, c: 0, d: 1 }, vs: true, then: 'Only the horizontal one. Such a matrix is called defective: its eigenvectors cannot describe every vector.' },
        { name: 'Six times in a row', ask: 'Back to the first matrix. We use it six times, one after the other. Where does the vector point in the end?', pick: ['Along the direction with 2.5', 'Along the direction with 1', 'This depends on the start'], right: 0, wrong: { 1: 'Its part stays as it is, while the other one is multiplied by 2.5 each time.', 2: 'Try other starts. Only a start exactly on the second line never leaves it.' }, from: BASE, set: { ...BASE, k: 6 }, vs: true, then: 'After six uses it is close to the first line. This is how a computer finds the largest eigenvalue of a very large matrix.' }
      ],
      lesson: [
        { say: 'The blue vector x has the length 1. The orange one is Ax. The gray circle becomes the ellipse.', set: BASE },
        { say: 'Most vectors are turned. Here x is on a dashed line, and Ax lies on the same line.', from: BASE, set: { ...BASE, t: 26.5 }, vs: true },
        { say: 'The second line. Here nothing changes at all, because its eigenvalue is 1.', from: { ...BASE, t: 26.5 }, set: { ...BASE, t: 135 }, vs: true },
        { say: 'Used several times, the matrix brings almost every vector to the line with the largest eigenvalue. The orange points show the directions after each use.', from: BASE, set: { ...BASE, k: 6 }, vs: true }
      ],
      challenge: {
        ask: 'Find the matrix that makes the direction (2, 1), at 26.6°, twice as long, and that makes the direction at a right angle to it half as long and reverses it. It must be symmetric.', given: ['k'], from: { a: 1, b: 0, c: 0, d: 1, t: 100 },
        goals: v => { const E = RULE.eig(M(v)), g = E.real ? deg(E.v[0]) : null; return [{ say: 'Symmetric', is: `b = ${fx(v.b, 2)}, c = ${fx(v.c, 2)}`, ok: abs(v.b - v.c) < 1e-9 }, { say: 'First eigenvalue 2', is: E.real ? fx(E.l[0], 2) : 'not real', ok: E.real && abs(E.l[0] - 2) < 0.03 }, { say: 'Second eigenvalue −0.5', is: E.real ? fx(E.l[1], 2) : 'not real', ok: E.real && abs(E.l[1] + 0.5) < 0.03 }, { say: 'First direction at 26.6°', is: g === null ? 'none' : `${fx(g, 1)}°`, ok: E.real && !E.one && abs(g - 26.565) < 1 }]; },
        hint: 'The trace is 2 − 0.5 = 1.5. And A(2, 1) = (4, 2) gives two more equations, 2a + b = 4 and 2b + d = 2.', solution: [{ a: 1.5 }, { b: 1, c: 1 }, { d: 0 }],
        then: 'You have built a matrix from its eigenvalues and eigenvectors, A = QΛQᵀ. No entry of it is 2 or −0.5.'
      }
    },
    limits: [{ when: (v, f) => f.out.size < 1e-9, say: 'This matrix sends x to zero. Its eigenvalue is 0, and the direction of Ax has no meaning.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), c = [450, 440], s = 72, m = 5, P = p => [c[0] + s * p[0], c[1] - s * p[1]], ring = range(121, i => [cos(i * PI / 60), sin(i * PI / 60)]), E = q.E;
      f.axes({ x: c[0] - m * s, y: c[1] - m * s, w: 2 * m * s, h: 2 * m * s, xr: [-m, m], yr: [-m, m], xt: [-4, -2, 0, 2, 4], yt: [-4, -2, 0, 2, 4], dx: 0, dy: 0, xl: '', yl: '', grid: true });
      f.text(120, 50, 'x and Ax', { at: 0, size: 28 }).text(810, 50, 'circle of length 1 and its image', { at: 1, size: 24, c: GRAY });
      const through = (p, o) => { const k = m / max(abs(p[0]), abs(p[1])); f.line([P([-k * p[0], -k * p[1]]), P([k * p[0], k * p[1]])], { w: 3, dash: 'dash', ...o }); };
      if (g) f.line(ring.map(p => P(RULE.by(g.A, p))), OLD); if (E.real) E.v.slice(0, E.one ? 1 : 2).forEach((p, i) => through(p, { c: i ? K : RED }));
      f.line(ring.map(P), { c: GRAY, w: 2 }).line(ring.map(p => P(RULE.by(q.A, p))), { c: GRAY, w: 4 }); f.arrow(P([0, 0]), P(q.y), { c: ORANGE, w: 7 }).arrow(P([0, 0]), P(q.x), { c: BLUE, w: 7 });
      if (v.k > 1) q.path.slice(1).forEach(p => f.dot(P(p), { c: ORANGE, w: 9 })); const H = P(q.x); f.line([H, [H[0] + 0.1, H[1]]], { c: BLUE, w: 22 });
      f.handles = [{ name: 'x', x: H[0], y: H[1], to: (x, y) => ({ t: round((atan2(c[1] - y, x - c[0]) / R + 360) % 360 * 2) / 2 }) }];
      const X = 920; f.text(X, 50, 'A', { at: 0, size: 28 }); f.line([[X + 66, 74], [X + 52, 74], [X + 52, 176], [X + 66, 176]], { c: K, w: 3 }).line([[X + 296, 74], [X + 310, 74], [X + 310, 176], [X + 296, 176]], { c: K, w: 3 }); [[v.a, 0, 0], [v.b, 1, 0], [v.c, 0, 1], [v.d, 1, 1]].forEach(([z, i, j]) => f.text(X + 160 + 120 * i, 110 + 50 * j, fx(z, 2), { at: 1, size: 30 }));
      const F = z => { const a = gap(z.E); return [['Trace a + d', fx(z.E.tr, 2)], ['Determinant ad − bc', fx(z.E.det, 2)], ['Eigenvalues', vals(z.E), RED], ['Directions that stay', dirs(z.E), RED], ['Angle between them', a === null ? 'none' : `${fx(a, 1)}°`], ['x', two(z.x), BLUE], ['Ax', two(z.y), ORANGE], ['Ax is turned by', z.turn === null ? 'no direction' : `${fx(z.turn, 1)}°`, z.stays ? RED : K], ['and as long as', fx(z.size, 2)]]; }; rows(f, X, 250, F(q), v, G && F(g));
      const end = q.path[q.path.length - 1]; if (v.k > 1) f.text(X, 622, `After ${v.k} uses: direction ${fx((deg(end) + 360) % 360, 1)}° (orange points)`, { at: 0, size: 26, c: ORANGE });
      // the turn of every direction: zero (or 180) where a direction stays
      const B = f.axes({ x: 1000, y: 690, w: 520, h: 140, xr: [0, 360], yr: [-180, 180], xt: [0, 90, 180, 270, 360], yt: [-180, 0, 180], dx: 0, dy: 0, xl: '', yl: '', grid: true }), T = range(361, i => { const p = [cos(i * R), sin(i * R)], w = RULE.by(q.A, p); return hypot(...w) < 1e-9 ? null : wrap180(deg(w) - i); }); f.text(1030, 660, 'Turn of Ax for every direction of x, degrees', { at: 0, size: 24 });
      let run = []; T.forEach((a, i) => { const last = run.length ? run[run.length - 1][1] : null; if (a === null || (last !== null && abs(a - last) > 180)) { f.line(run.map(p => B(...p)), { c: ORANGE, w: 4 }); run = []; } if (a !== null) run.push([i, a]); }); f.line(run.map(p => B(...p)), { c: ORANGE, w: 4 }); if (q.turn !== null) f.dot(B(v.t, q.turn), { c: BLUE, w: 10 });
      f.out = { l: E.l, real: E.real, turn: q.turn, size: q.size, end: deg(end) };
      f.tip = (x, y) => { const p = [(x - c[0]) / s, (c[1] - y) / s]; if (max(abs(p[0]), abs(p[1])) < m) { const w = RULE.by(q.A, p); return { title: 'Any vector', tex: tx`\mathbf{A}\begin{pmatrix}${n(p[0], 2)}\\ ${n(p[1], 2)}\end{pmatrix}=\begin{pmatrix}${n(w[0], 2)}\\ ${n(w[1], 2)}\end{pmatrix}`, say: hypot(...p) > 0.2 && hypot(...w) > 1e-6 ? `Turned by ${fx(wrap180(deg(w) - deg(p)), 0)}° and multiplied in length by ${fx(hypot(...w) / hypot(...p), 2)}.` : 'Close to the center.', at: [x, y] }; }
        if (x > 900 && y > 225 && y < 420) return { title: 'Eigenvalues', tex: tx`\lambda=\frac{${n(E.tr, 2)}}{2}\pm\sqrt{${n(E.disc, 3)}}`, say: E.real ? 'Half of the trace, plus and minus the root of (a − d)²/4 + bc.' : 'The number under the root is negative, so the eigenvalues are complex and no direction stays.' }; return null; };
      f.save('directions', 'The turn of every direction', ['direction_of_x_deg', 'turn_deg', 'length_of_Ax'], () => range(361, i => { const z = solve({ ...v, t: i, k: 1 }); return [i, z.turn === null ? NaN : z.turn, z.size]; }), 'x has the length 1. A direction stays where the turn is 0 or 180 degrees');
      terms(f, 'a real matrix with two rows and two columns, x of length 1. Nothing is left out.');
      return !E.real ? `No direction stays. Eigenvalues ${vals(E)}.` : q.stays ? `x is an eigenvector: it is only multiplied by ${fx(abs(q.turn) > 90 ? -q.size : q.size, 2)}.` : `x is turned by ${q.turn === null ? 'an undefined angle' : `${fx(q.turn, 1)}°`}. The directions that stay: ${dirs(E)}.`;
    }
  });
})();
