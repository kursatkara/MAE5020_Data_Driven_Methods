(function () {
  const { BLUE, RED, ORANGE, GRAY, K, range, fx, num, whole, terms, rows, OLD, tx, n } = Play.kit, { abs, max, min, round, log10, sqrt, exp, log, PI } = Math;
  /* ---------- the threshold of an alarm: two bell curves of a reading, healthy N(0, 1) and faulty N(d, 1), 10 000 hours ---------- */
  const phi = x => exp(-x * x / 2) / sqrt(2 * PI), HOURS = 10000;
  // the normal distribution function: 1 - Q(x), Q from its integral over [0, pi/2]
  const above = x => { let s = 0; const m = 200, h = PI / 2 / m; if (x < 0) return 1 - above(-x); if (x === 0) return 0.5; for (let i = 0; i < m; i++) { const t = (i + 0.5) * h; s += exp(-x * x / 2 / Math.sin(t) ** 2); } return s * h / PI; };
  const solve = v => { const s = v.s / 100, F = HOURS * s, H = HOURS - F, rec = above(v.t - v.d), fpr = above(v.t), TP = F * rec, FP = H * fpr, FN = F - TP, TN = H - FP, z = log(s / (1 - s)) + v.d * v.t - v.d * v.d / 2, cost = FP + v.c * FN, best = v.d > 0 ? (log((1 - s) / s / v.c) + v.d * v.d / 2) / v.d : 0, at = t => H * above(t) + v.c * F * above(-(t - v.d)); return { F, H, rec, fpr, TP, FP, FN, TN, pre: TP / (TP + FP), acc: (TP + TN) / HOURS, p: 1 / (1 + exp(-z)), cost, best, low: at(best), quiet: v.c * F, always: H, auc: above(-v.d / sqrt(2)) }; };
  const BASE = { t: 1.5, d: 2, s: 3, c: 50 }, pc = (x, d = 0) => `${fx(100 * x, d)}%`, cut = x => String(round(x)).replace(/\B(?=(\d{3})+$)/g, ' ');
  Play.add({
    id: 'where-to-draw-the-line', name: 'Where to draw the line', theory: { solve, above },
    params: [num('t', 'Threshold of the reading', 1.5, -2, 6, 0.01), num('d', 'Distance between healthy and faulty', 2, 0.5, 4, 0.05), num('s', 'Hours with a fault, %', 3, 0.1, 50, 0.1), num('c', 'Cost of a miss, in false alarms', 50, 1, 500, 1)],
    play: {
      about: 'A sensor watches a machine for 10 000 hours. Its reading is higher when there is a fault, but the two groups overlap. Drag the threshold and see what the alarm finds, what it misses, and what it costs.', still: true, glide: ['t'],
      runs: [{ name: 'Move the threshold', path: v => [{ set: { t: 5 }, s: 0 }, { set: { t: -1 }, s: 7 }, { set: { t: v.t }, s: 1.5 }] }],
      steps: [
        { name: 'A silent alarm', ask: 'Faults are rare, 3% of the hours. We raise the threshold from 1.5 to 5, so that the alarm hardly ever rings. What does the accuracy do?', pick: ['It rises', 'It falls'], right: 0, wrong: { 1: 'Nearly all hours are healthy, and in these the silence is right.' }, from: BASE, set: { ...BASE, t: 5 }, vs: true, then: 'It rises to 97%, and no fault is found. The accuracy counts mostly the healthy hours.' },
        { name: 'Find more', ask: 'We lower the threshold from 2 to 1. More faults are found. What happens to the share of alarms that are true?', pick: ['It rises too', 'It falls'], right: 1, wrong: { 0: 'The lower threshold also reaches many more healthy hours, and there are far more of them.' }, from: { ...BASE, t: 2 }, set: { ...BASE, t: 1 }, vs: true, then: 'It falls. Recall and precision pull in opposite directions. Only a better sensor improves both.' },
        { name: 'Rarer faults', ask: 'The same sensor and threshold on a better machine: faults in 0.3% of the hours, not in 3%. What changes?', pick: ['The recall', 'The precision', 'Both'], right: 1, wrong: { 0: 'The recall looks only at the hours with a fault. How many there are does not matter.', 2: 'One of them, yes. But the recall is a share of the faults alone, and the red hill has not moved.' }, from: BASE, set: { ...BASE, s: 0.3 }, vs: true, then: 'Only the precision, and it falls almost ten times. The ROC curve on the right does not move at all, so it hides this.' },
        { name: 'The price of a miss', ask: 'A missed fault costs as much as 50 false alarms. Then we learn that it is 500. Where should the threshold go?', pick: ['Lower', 'Higher', 'It stays'], right: 0, wrong: { 1: 'A higher threshold misses more, and this has just become more expensive.', 2: 'The counts stay for a given threshold, but the best one follows from the costs.' }, from: BASE, set: { ...BASE, c: 500 }, vs: true, then: 'Lower. The best threshold is the dashed blue line. It has moved to the left, and our threshold stands too high now.' }
      ],
      lesson: [
        { say: 'Two hills: the gray one shows the readings of healthy hours, the red one those with a fault. Here a fault raises the reading by 2 on average. The red hill is drawn larger than it is.', set: BASE },
        { say: 'Everything to the right of the threshold rings. The red part to the left of it is missed, and the gray part to the right is a false alarm.', set: BASE },
        { say: 'A lower threshold misses less, but it rings more often for nothing.', from: BASE, set: { ...BASE, t: 0.8 }, vs: true },
        { say: 'On the right you see all thresholds at once. Our threshold is one point on this curve.', set: BASE }
      ],
      challenge: {
        ask: 'A crew accepts at most 200 false alarms in 10 000 hours and must find at least 80% of the faults. 3% of the hours have a fault. First try the threshold alone. Then say how good the sensor has to be, but a distance above 3 is too expensive.', given: ['s', 'c'], from: { t: 1.5, d: 2, s: 3, c: 50 },
        goals: v => { const q = solve(v); return [{ say: 'At most 200 false alarms', is: cut(q.FP), ok: round(q.FP) <= 200 }, { say: 'At least 80% of the faults found', is: pc(q.rec, 1), ok: q.rec >= 0.8 }, { say: 'Distance at most 3', is: fx(v.d, 2), ok: v.d <= 3 }]; },
        hint: '200 of 9700 healthy hours are 2%. Which threshold leaves 2% of the gray hill on its right? Then move the red hill.', solution: [{ t: 2.05 }, { d: 2.9 }],
        then: 'The false alarms fix the threshold, a little above 2. Then the red hill must stand far enough to the right, at least about 2.9. With the old sensor no threshold can do it. A better sensor is worth more than a better threshold.'
      }
    },
    limits: [{ when: (v, f) => f.out.TP < 1, say: 'Less than one fault is found in 10 000 hours. The precision then says nothing.' }, { when: v => HOURS * v.s / 100 < 30, say: 'With so few faults a real test would need far more hours to measure the recall.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), x0 = 90, w = 850, y0 = 90, h = 330, lo = -4, hi = 8, X = x => x0 + (x - lo) / (hi - lo) * w, Y = y => y0 + h - y / 0.44 * h, bell = m => range(121, i => { const x = lo + (hi - lo) * i / 120; return [X(x), Y(phi(x - m))]; });
      const part = (m, a, b) => { const l = range(61, i => { const x = a + (b - a) * i / 60; return [X(x), Y(phi(x - m))]; }); return [[X(a), Y(0)], ...l, [X(b), Y(0)]]; }, t = max(lo, min(hi, v.t));
      f.text(x0, 50, 'Readings of the sensor. Each hill has the area 1', { at: 0, size: 26 }); f.box(part(0, t, hi), { c: 'soft', area: true }); f.line([[x0, Y(0)], [x0 + w, Y(0)]], { c: GRAY, w: 2 }); range(7, i => -4 + 2 * i).forEach(x => f.text(X(x), Y(0) + 30, fx(x, 0), { size: 22 }));
      if (g && (G.d !== v.d || G.t !== v.t)) { if (G.d !== v.d) f.line(bell(G.d), OLD); if (G.t !== v.t) f.line([[X(G.t), y0], [X(G.t), Y(0)]], OLD); }
      f.line(bell(0), { c: GRAY, w: 4 }).line(bell(v.d), { c: RED, w: 4 }); f.line([[X(t), y0 - 6], [X(t), Y(0)]], { c: ORANGE, w: 5 }); if (q.best > lo && q.best < hi) f.line([[X(q.best), y0 + 30], [X(q.best), Y(0)]], { c: BLUE, w: 3, dash: 'dash' });
      f.text(X(0) - 60, Y(0.41), 'healthy', { at: 1, size: 24, c: GRAY }).text(X(v.d) + 60, Y(0.41), 'fault', { at: 0, size: 24, c: RED }); f.text(x0 + w, Y(0) + 66, 'orange: your threshold. Blue: the cheapest one', { at: 1, size: 22 });
      f.handles = [{ name: 't', x: X(t), y: y0 + h * 0.55, to: x => ({ t: max(-2, min(6, round((lo + (x - x0) / w * (hi - lo)) * 100) / 100)) }) }];
      // the four counts, areas in proportion
      const cx = x0, cy = 560, cell = (i, j, name, k, c) => { const x = cx + i * 425, y = cy + j * 120; f.box([[x, y], [x + 410, y], [x + 410, y + 105], [x, y + 105]], { c, w: 3, dash: '' }).text(x + 20, y + 40, name, { at: 0, size: 24 }).text(x + 390, y + 76, cut(k), { at: 1, size: 40, c }); };
      cell(0, 0, 'Faults found', q.TP, BLUE); cell(1, 0, 'Faults missed', q.FN, RED); cell(0, 1, 'False alarms', q.FP, RED); cell(1, 1, 'Healthy and quiet', q.TN, BLUE); f.text(cx, cy - 20, 'Counts in 10 000 hours', { at: 0, size: 26 });
      // all thresholds
      const A = f.axes({ x: 1060, y: 90, w: 430, h: 330, xr: [0, 1], yr: [0, 1], xt: [0, 0.5, 1], yt: [0, 0.5, 1], dx: 1, dy: 1, xl: '', yl: '', grid: true }), ts = range(141, i => 9 - 14 * i / 140), roc = u => ts.map(x => A(above(x), above(x - u.d))), pr = u => ts.map(x => solve({ ...u, t: x })).filter(z => z.TP > 0.5).map(z => A(z.rec, z.pre));
      f.text(1084, 50, 'All thresholds at once', { at: 0, size: 26 }).text(1275, 482, 'false alarm rate, or recall', { size: 22 }); if (g) { f.line(roc(G), OLD); f.line(pr(G), OLD); } f.line(roc(v), { c: K, w: 4 }).line(pr(v), { c: BLUE, w: 4, dash: 'dash' }).dot(A(q.fpr, q.rec), { c: ORANGE, w: 14 }).dot(A(q.rec, q.pre), { c: ORANGE, w: 14 }); f.text(1500, 512, 'black: recall (ROC). Blue: precision against recall', { at: 1, size: 22 });
      const list = (z, u) => [['Accuracy', pc(z.acc, 1)], ['Recall: faults found', pc(z.rec, 1), BLUE], ['Precision: true alarms', z.TP + z.FP < 0.5 ? 'no alarms' : pc(z.pre, 1), BLUE], ['p at the threshold', fx(z.p, 3), ORANGE], ['Cost, in false alarms', cut(z.cost), RED], ['Lowest possible cost', cut(z.low)], ['Area under the ROC curve', fx(z.auc, 3)]]; rows(f, 1000, 570, list(q, v), v, G && list(g, G));
      f.out = { TP: q.TP, FP: q.FP, cost: q.cost, low: q.low };
      f.tip = (x, y) => { if (x > x0 && x < x0 + w && y > 80 && y < 440) { const r = lo + (x - x0) / w * (hi - lo), z = solve({ ...v, t: r }); return { title: `A reading of ${fx(r, 2)}`, tex: tx`p(\text{fault})=${n(z.p, 3)}`, say: 'From the heights of the two hills and the share of hours with a fault.', at: [x, y] }; } if (x > 990 && y > 700 && y < 740) return { title: 'Cost', tex: tx`${n(q.FP, 0)}+${n(v.c, 0)}\cdot${n(q.FN, 1)}=${n(q.cost, 0)}`, say: 'False alarms plus missed faults times their price.' }; if (x > 990 && y > 740 && y < 780) return { title: 'The best threshold', tex: tx`p=\frac{1}{1+${n(v.c, 0)}}=${n(1 / (1 + v.c), 4)}`, say: `This probability belongs to a reading of ${fx(q.best, 2)}.` }; return null; };
      f.save('thresholds', 'All thresholds', ['threshold', 'found', 'missed', 'false_alarms', 'quiet', 'cost'], () => range(81, i => { const r = -2 + 0.1 * i, z = solve({ ...v, t: r }); return [r, z.TP, z.FN, z.FP, z.TN, z.cost]; }), 'Mean counts in 10 000 hours');
      terms(f, 'one reading per hour, normal distributions with the same scatter, independent hours. The counts are averages over many such tests.');
      return `${cut(q.TP)} of ${cut(q.F)} faults found, ${cut(q.FP)} false alarms, accuracy ${pc(q.acc, 1)}, cost ${cut(q.cost)}.`;
    }
  });
})();
