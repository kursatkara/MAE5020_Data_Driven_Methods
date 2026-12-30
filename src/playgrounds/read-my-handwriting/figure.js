(function () {
  const { BLUE, ORANGE, GRAY, K, fx, num, whole, terms, rows, tx, n } = Play.kit, { max, min, round, floor, abs } = Math, S = 28;
  /* ---------- three trained networks read a digit ---------- */
  const OWN = 'own', DIGIT = [OWN, ...Array.from({ length: 10 }, (_, d) => String(d))], NETS = ['plain', 'conv', 'top'], NAME = ['Plain', 'Filters, dense end', 'Filters, largest value'];
  const kept = {}, once = (k, make) => { if (kept[k]) return kept[k]; const l = Object.keys(kept); if (l.length > 60) l.slice(0, 30).forEach(q => delete kept[q]); return (kept[k] = make()); };
  const picture = v => { const X = v.digit === OWN ? CONV.ink(v.ink || '') : CONV.digit(2 * +v.digit + (v.second ? 1 : 0)), Y = CONV.move(X, v.dx, v.dy, v.turn); return v.fit ? CONV.fit(Y) : Y; };
  const solve = v => once([v.digit, v.digit === OWN ? v.ink : v.second, v.dx, v.dy, v.turn, v.fit].join(), () => { const X = picture(v), r = NETS.map(k => CONV.run(k, X)); return { X, r, empty: Math.max(...X) < 0.2 }; });
  const path = (...l) => l.map(s => s.map(q => CONV.point(...q)).join('')).join('-'), FOUR = path([[4, 3], [3.5, 5], [3.5, 7], [5, 7.5], [7, 7.5], [9, 7.5]], [[8, 3], [7.8, 5], [7.5, 7.5], [7.3, 10], [7, 13]]);
  const BASE = { digit: '3', second: false, net: NAME[1], dx: 0, dy: 0, turn: 0, fit: false, ink: '' }, MOVED = { ...BASE, dx: 5 }, SMALL = { ...BASE, digit: OWN, ink: FOUR };
  // pixels as filled outlines, one line for each of five tones; the ways between them are walked twice and leave no trace
  function pixels(f, X, w, x0, y0, s, top) {
    for (let t = 1; t <= 5; t++) { const l = []; for (let j = 0; j < w; j++) for (let i = 0; i < w;) { const c = max(0, min(5, round(X[j * w + i] / top * 5))); let e = i + 1; while (e < w && max(0, min(5, round(X[j * w + e] / top * 5))) === c) e++; if (c === t) { const a = x0 + i * s, b = x0 + e * s + 0.4, u = y0 + j * s, d = u + s + 0.4; l.push([a, u], [b, u], [b, d], [a, d], [a, u]); if (l.length > 5) l.push(l[0]); } i = e; } if (l.length) f.line(l, { c: `color-mix(in srgb,var(--ink) ${20 * t}%,var(--bg))`, w: 0.1, area: true }); }
    f.line([[x0, y0], [x0 + w * s, y0], [x0 + w * s, y0 + w * s], [x0, y0 + w * s], [x0, y0]], { c: GRAY, w: 2 });
  }
  const known = v => (v.digit === OWN ? null : +v.digit), one = q => `${q.best}, ${fx(100 * min(q.p[q.best], 0.9994), 100 * q.p[q.best] > 98.5 ? 1 : 0)}%`;
  Play.add({
    id: 'read-my-handwriting', name: 'Read my handwriting', theory: { solve, picture },
    params: [{ name: 'digit', label: 'Digit', v: '3', of: DIGIT }, { name: 'second', label: 'Another writer', v: false }, { name: 'net', label: 'Show the network', v: NAME[1], of: NAME }, whole(num('dx', 'Move to the right, pixels', 0, -12, 12, 1)), whole(num('dy', 'Move down, pixels', 0, -12, 12, 1)), whole(num('turn', 'Turn clockwise, degrees', 0, -180, 180, 5)), { name: 'fit', label: 'Cut out and center first', v: false }, { name: 'ink', label: 'Drawing', v: '', hidden: true, drawn: true }],
    play: {
      about: 'Write a digit into the large square, with a pen, a finger or the mouse. Or take one from the test set, and move and turn it. Three networks try to read it.', still: true, glide: ['dx', 'dy', 'turn'],
      runs: [{ name: 'Start a new drawing', path: () => [{ set: { digit: OWN, ink: '', dx: 0, dy: 0, turn: 0 }, s: 0 }] }, { name: 'Move across', path: v => [{ set: { dx: -12 }, s: 0 }, { set: { dx: 12 }, s: 8 }, { set: { dx: v.dx }, s: 1.5 }] }],
      steps: [
        { name: 'Five pixels', ask: 'The network with filters and a dense end reads this three, with 87%. We move it to the right by five pixels. What does the network say then?', pick: ['Still 3, less surely', 'Another digit, very surely'], right: 1, wrong: { 0: 'The filters find the same edges. But each place has its own weights in the dense layer behind them.' }, from: BASE, set: MOVED, vs: true, then: 'It reads 2, with almost 100%. A move of five pixels makes a wrong answer that is surer than the right one before.' },
        { name: 'Forget the place', ask: 'The third network has filters too, but of each map it keeps only the largest value. What does it read at the new place?', pick: ['3', 'It is lost too'], right: 0, wrong: { 1: 'A move changes where the largest value sits. Does it change the value?' }, from: MOVED, set: { ...MOVED, net: NAME[2] }, then: 'It still reads 3, with 90%. It has fewer weights than both others.' },
        { name: 'Center it first', ask: 'All training images were cut out, scaled and centered. We now do the same with the moved three. Who reads it?', pick: ['Only the third network', 'All three'], right: 1, wrong: { 0: 'What is left of the move after the digit is centered?' }, from: MOVED, set: { ...MOVED, fit: true }, vs: true, then: 'All three. The same preparation for training and use is often worth more than a better network.' },
        { name: 'Upside down', ask: 'This is a 6. We turn it by 180 degrees. What do the networks read?', pick: ['6', '9', 'They are not sure'], right: 1, wrong: { 0: 'A turned filter is another filter. Nothing in the network knows about turns.', 2: 'Look at the turned digit yourself.' }, from: { ...BASE, digit: '6' }, set: { ...BASE, digit: '6', turn: 180 }, vs: true, then: 'All three read 9, and so would you. For some tasks a turn must change the answer. Then never put turned images into the training.' },
        { name: '99% sure', ask: 'This five comes from the test set. The plain network has its answer with a probability of 99%. Is it right?', pick: ['Yes, almost certainly', 'No'], right: 1, wrong: { 0: 'Look at its bars. Which digit has the 99%?' }, from: { ...BASE, digit: '3', net: NAME[0] }, set: { ...BASE, digit: '5', net: NAME[0] }, then: 'It reads 6. The probability says how sure the network is, not how often it is right. Look at the page on calibration in the section on logistic regression.' }
      ],
      lesson: [
        { say: 'This three comes from the test set. No network has seen it in training. The small squares show what the eight filters of the first layer find in it: edges in different directions.', set: BASE },
        { say: 'Move the digit. The maps of the filters move with it, pixel by pixel.', from: BASE, set: MOVED },
        { say: 'But the answer changes. The dense layer at the end has a separate weight for each place. The network that keeps only the largest value of each map does not care about the place.', from: MOVED, set: { ...MOVED, net: NAME[2] } },
        { say: 'Now write a digit yourself. If it is small or not in the center, cut it out and center it first, as was done with all the training images.', from: SMALL, set: { ...SMALL, fit: true } }
      ],
      challenge: {
        ask: 'Move this four by at most two pixels, so that the plain network and the one with the dense end both read it wrong, while the third one still reads it right.', given: ['digit', 'second', 'turn', 'fit'], from: { ...BASE, digit: '4', second: true },
        goals: v => { const q = solve(v), d = v.digit === OWN ? -1 : +v.digit, s = abs(v.dx) + abs(v.dy); return [{ say: 'The plain network is wrong', is: `reads ${q.r[0].best}`, ok: q.r[0].best !== d }, { say: 'The one with the dense end is wrong', is: `reads ${q.r[1].best}`, ok: q.r[1].best !== d }, { say: 'The third one is right', is: `reads ${q.r[2].best}`, ok: q.r[2].best === d }, { say: 'Moved by at most two pixels, right and down together', is: String(s), ok: s <= 2 }]; },
        hint: 'A digit is 20 pixels high and less wide. In which direction has the training seen the smallest differences of place?', solution: [{ dx: 0, dy: -2 }],
        then: 'Two pixels up are enough. Most digits fill the full height of 20 pixels, so their upper and lower ends are always at the same place, and the dense layers rely on it.'
      }
    },
    limits: [{ when: (v, f) => f.out.outside, say: 'Part of the digit has left the image.' }, { when: (v, f) => f.out.empty, say: 'The sheet is empty. The networks still give an answer, because they have no way to say “nothing”.' }],
    make(f, v) {
      const q = solve(v), k = max(0, NAME.indexOf(v.net)), r = q.r[k], X0 = 60, Y0 = 90, s = 15, own = v.digit === OWN, d = known(v), G = v.ref, g = G && solve(G);
      f.text(X0, 44, own ? 'Write here' : v.fit ? 'What the networks get: 28 × 28 pixels, cut out and centered' : 'What the networks get: 28 × 28 pixels', { at: 0, size: 26 }); pixels(f, q.X, S, X0, Y0, s, 1); f.colorKey(X0 + 170, Y0 + S * s + 48, [0, 20, 40, 60, 80, 100].map(p => (p ? `color-mix(in srgb,var(--ink) ${p}%,var(--bg))` : 'bg')), [[0.5, '0'], [3, '0.5'], [5.5, '1']], { w: 240, h: 16, title: 'pixel' });
      // the first layer
      const M = r.maps[0]; f.text(X0, 630, M ? 'What the eight filters of the first layer find' : 'The plain network has no filters. The values of its 32 hidden units:', { at: 0, size: 26 });
      if (M) { const top = max(0.3, ...M.map(Z => Z.reduce((a, b) => max(a, b), 0))); M.forEach((Z, i) => pixels(f, Z, S, X0 + 126 * i, 660, 4.1, top)); }
      else { const L = CONV.net('plain')[0], h = Array.from({ length: 32 }, (_, u) => { let a = L.b[u]; for (let i = 0; i < S * S; i++) a += L.W[u * S * S + i] * q.X[i]; return max(0, a); }), top = max(1, ...h); f.line([[X0, 780], [X0 + 32 * 30, 780]], { c: GRAY, w: 2 }); h.forEach((a, u) => { if (a > 0) f.line([[X0 + 30 * u + 15, 780], [X0 + 30 * u + 15, 780 - 110 * a / top]], { c: BLUE, w: 18 }); }); }
      // the ten probabilities
      const bx = 600, by = 90, dh = 42; f.text(bx, 44, 'Probability of each digit', { at: 0, size: 26 }); r.p.forEach((p, i) => { const y = by + 14 + dh * i; f.text(bx, y, String(i), { at: 0.5, size: 26, c: i === d ? BLUE : K }); if (g) f.line([[bx + 28, y + 13], [bx + 28 + 300 * max(0.004, g.r[k].p[i]), y + 13]], { c: GRAY, w: 6 }); f.line([[bx + 28, y], [bx + 28 + 300 * max(0.004, p), y]], { c: i === r.best ? ORANGE : GRAY, w: 20 }); if (p > 0.01) f.text(bx + 40 + 300 * p, y, `${fx(100 * min(p, 0.9994), 100 * p > 98.5 ? 1 : 0)}%`, { at: 0, size: 24 }); });
      const list = z => [...NAME.map((t, i) => [t, one(z.r[i]), i === k ? ORANGE : K]), ['Right answer', d == null ? 'you know it' : String(d), BLUE], ['Weights', CONV.weights(NETS[k]).toLocaleString('en-US')]]; rows(f, 1080, 110, list(q), v, G && list(g));
      // the sheet
      if (own) { const put = t => ({ ink: t }), at = (x, y) => [(x - X0) / s - 0.5, (y - Y0) / s - 0.5], room = t => t.length < 1500; f.pad = { x: X0, y: Y0, w: S * s, h: S * s, down: (x, y, w) => (room(w.ink) ? { ...(w.dx || w.dy || w.turn ? { dx: 0, dy: 0, turn: 0 } : {}), ...put(w.ink + (w.ink ? '-' : '') + CONV.point(...at(x, y))) } : {}), move: (x, y, w) => { const l = CONV.strokes(w.ink), z = l.length ? l[l.length - 1] : null, p = at(x, y); if (!z || !room(w.ink)) return null; const e = z[z.length - 1]; return Math.hypot(e[0] - p[0], e[1] - p[1]) < 1 ? null : put(w.ink + CONV.point(...p)); } }; }
      const lost = !v.fit && (v.dx || v.dy || v.turn) && (() => { const A = own ? CONV.ink(v.ink || '') : CONV.digit(2 * +v.digit + (v.second ? 1 : 0)), m = Z => Z.reduce((a, b) => a + b, 0); return m(q.X) < 0.95 * m(A); })();
      f.out = { best: q.r.map(z => z.best), p: q.r.map(z => z.p[z.best]), outside: !!lost, empty: q.empty, d };
      f.tip = (x, y) => { const i = floor((y - by + 7) / dh); if (x < bx - 20 || x > bx + 400 || i < 0 || i > 9 || y > by + 420) return null; const z = r.z[i], w = Math.log(r.z.reduce((a, b) => a + Math.exp(b - 20), 0)) + 20; return { title: `The digit ${i}`, tex: tx`p_${n(i, 0)}=\exp(${n(z, 1)}-${n(w, 1)})=${n(r.p[i], 3)}`, say: 'The first number is the output of the network for this digit. The second one makes all ten probabilities add up to one.', at: [bx + 28 + 300 * r.p[i], by + 14 + dh * i] }; };
      f.save('pixels', 'The pixels', ['row', 'column', 'value'], () => Array.from(q.X, (a, i) => [floor(i / S), i % S, +a.toFixed(4)]), 'The picture that the networks get, rows from above');
      terms(f, 'networks trained on 55 000 digits of MNIST (Y. LeCun and C. Cortes, CC BY-SA 3.0), weights rounded to 8 bits.');
      const a = f.out.best; if (q.empty) return 'Write a digit into the square.'; return `${d == null ? '' : `The digit is ${d}. `}The plain network reads ${a[0]}, the one with filters and a dense end ${a[1]}, and the one that keeps the largest values ${a[2]}.`;
    }
  });
})();
