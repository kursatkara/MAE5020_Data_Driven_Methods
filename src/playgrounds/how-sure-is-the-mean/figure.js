(function () {
  const { K, BLUE, RED, ORANGE, GRAY, range, fx, num, terms, rows, tx, n } = Play.kit, { sqrt, max, min, abs, round, floor, exp } = Math;
  /* ---------- one hundred repeated experiments and their error bars ---------- */
  /* Synthetic thrust (stand.js): true mean 5.10 N, standard deviation 0.30 N, correlation exp(-t/memory). Every experiment has its own record. The bar is
     two standard errors to each side, with every reading counted, or with the known memory. */
  const MU = 5.1, SD = 0.3, ALL = 'Every reading', EFF = 'Independent readings', cache = {};
  const solve = v => { const N = max(2, round(v.T * v.fs)), dt = 1 / v.fs, key = [N, v.fs, v.mem].join('|'); let R = cache[key];
    if (!R) { R = range(100, i => { const x = STAND.record(1000 + i, N, dt, v.mem), m = STAND.mean(x); return { m: MU + SD * m, s: SD * STAND.sd(x) }; }); if (Object.keys(cache).length > 60) Object.keys(cache).slice(0, 30).forEach(k => delete cache[k]); cache[key] = R; }
    const se = SD * STAND.sure(N, dt, v.mem), eff = (SD / se) ** 2, bar = q => (v.bar === ALL ? q.s / sqrt(N) : se), hit = R.filter(q => abs(q.m - MU) <= 2 * bar(q)).length;
    return { N, dt, R, se, eff, bar, hit, naive: SD / sqrt(N), seen: STAND.sd(R.map(q => q.m)) }; };
  const BASE = { T: 10, fs: 20, mem: 0.5, bar: ALL };
  Play.add({
    id: 'how-sure-is-the-mean', name: 'How sure is the mean', theory: { solve },
    params: [num('T', 'Length of the record, s', 10, 2, 60, 1), num('fs', 'Readings per second', 20, 1, 100, 1), num('mem', 'Memory of the signal, s', 0.5, 0.05, 2, 0.05), { name: 'bar', label: 'Error bar counts', v: ALL, of: [ALL, EFF] }],
    play: {
      about: 'Repeat the same measurement one hundred times and see how many error bars hold the true mean. Change the length of the record, the sensor and the memory of the signal.', still: true, glide: ['T'],
      runs: [{ name: 'Record longer', path: v => [{ set: { T: 2 }, s: 0 }, { set: { T: 60 }, s: 6 }, { set: { T: v.T }, s: 1 }] }],
      steps: [
        { name: 'Count every reading', ask: 'Each bar is two standard errors to each side, so about 95 of 100 should hold the true mean. Here the error is s divided by the root of all 200 readings. How many bars hold the true mean?', pick: ['About 95', 'About 70', 'About a third'], right: 2, wrong: { 0: 'This would be right if the 200 readings were independent. But the signal remembers for half a second.', 1: 'The guess goes in the right direction, but the bars are more than four times too short.' }, from: { ...BASE, bar: EFF }, set: BASE, vs: true, then: 'Only 33 of 100. The 200 readings hold the information of about 10 independent ones.' },
        { name: 'A faster sensor', ask: 'We read 100 times per second instead of 20, for the same 10 s. How does the true error of the mean change?', pick: ['It is halved or better', 'It hardly changes'], right: 1, wrong: { 0: 'The formula for independent readings says so. But the new readings lie between the old ones and repeat them.' }, from: { ...BASE, bar: EFF }, set: { ...BASE, bar: EFF, fs: 100 }, vs: true, then: 'It stays at 0.092 N. Only the wrong bar gets shorter: with every reading counted, 16 of 100 bars would hold the true mean.' },
        { name: 'A longer record', ask: 'Back to 20 readings per second. We record for 40 s instead of 10 s. What happens to the true error?', pick: ['It is halved', 'It falls to a quarter', 'It stays'], right: 0, wrong: { 1: 'The number of independent readings is four times as large. The error goes with its root.', 2: 'This was the answer for a faster sensor. Now there is new information.' }, from: { ...BASE, bar: EFF }, set: { ...BASE, bar: EFF, T: 40 }, vs: true, then: 'It is halved, from 0.093 to 0.047 N. Four times the time for half the error.' },
        { name: 'A short memory', ask: 'The memory falls from 0.5 s to 0.05 s, for example with a stiffer stand. All readings of 10 s at 20 per second are counted. Are the bars honest now?', pick: ['Yes, completely', 'Nearly'], right: 1, wrong: { 0: 'The readings are as far apart as the memory is long. A part of the correlation is still left.' }, from: BASE, set: { ...BASE, mem: 0.05 }, vs: true, then: 'Nearly: 81 of 100. Readings that are one memory apart still have a correlation of 0.37. From three memories on one can treat them as independent.' }
      ],
      lesson: [
        { say: 'Each vertical bar is one complete experiment of 10 s. The line across is the true mean, which nobody knows in a real test.', set: { ...BASE, bar: EFF } },
        { say: 'If the bars count only independent readings, about 95 of 100 hold the true mean. This is what an error bar promises.', set: { ...BASE, bar: EFF } },
        { say: 'If every reading is counted, the means are the same, but the bars are too short. Red bars miss the true mean.', from: { ...BASE, bar: EFF }, set: BASE, vs: true },
        { say: 'A longer record brings the means closer together.', from: { ...BASE, bar: EFF }, set: { ...BASE, bar: EFF, T: 40 }, vs: true }
      ],
      challenge: {
        ask: 'The motor may run for at most 40 s, and the memory card holds 400 readings. Bring the true error to 0.05 N or less, with error bars of which at least 90 of 100 hold the true mean.', given: ['mem'], from: { T: 10, fs: 50, bar: ALL },
        goals: v => { const q = solve(v); return [{ say: 'At most 40 s', is: `${fx(v.T, 0)} s`, ok: v.T <= 40 }, { say: 'At most 400 readings', is: `${q.N}`, ok: q.N <= 400 }, { say: 'True error at most 0.05 N', is: `${fx(q.se, 3)} N`, ok: q.se <= 0.05 }, { say: 'At least 90 bars hold the true mean', is: `${q.hit}`, ok: q.hit >= 90 }]; },
        hint: 'First use the time that you have. Then spread the 400 readings over it.', solution: [{ T: 40 }, { fs: 10 }, { bar: EFF }],
        then: 'The time decides the error. Ten readings per second are enough, because the signal remembers for half a second. And the bar must count what is independent, about 40 readings and not 400.'
      }
    },
    limits: [{ when: v => v.T < 10 * v.mem, say: 'The record is shorter than ten memories. In a real test one could not find the memory from such a record.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), x0 = 120, w = 900, lim = [4.4, 5.8], Y = y => 740 - (max(lim[0], min(lim[1], y)) - lim[0]) / (lim[1] - lim[0]) * 640, X = i => x0 + (i + 0.5) * w / 100;
      f.axes({ x: x0, y: 100, w, h: 640, xr: [0, 100], yr: lim, xt: [], yt: [4.4, 4.6, 4.8, 5, 5.2, 5.4, 5.6, 5.8], dx: 0, dy: 1, xl: '', yl: '', grid: true }); f.text(x0, 60, 'Mean thrust of each experiment, N', { at: 0, size: 26 }).text(x0 + w, 786, '100 repeated experiments', { at: 1, size: 24 });
      if (g) g.R.forEach((e, i) => f.dot([X(i), Y(e.m)], { c: GRAY, w: 5 }));
      q.R.forEach((e, i) => { const b = 2 * q.bar(e), ok = abs(e.m - MU) <= b, c = ok ? BLUE : RED; f.line([[X(i), Y(e.m - b)], [X(i), Y(e.m + b)]], { c, w: 4 }).dot([X(i), Y(e.m)], { c, w: 6 }); });
      f.line([[x0, Y(MU)], [x0 + w, Y(MU)]], { c: K, w: 3 }).text(x0 + 8, Y(MU) + (Y(4.4) - Y(5.1)) * 0.93, 'black line: true mean 5.10 N', { at: 0, size: 22 });
      // a piece of the first record
      const M = min(q.N, round(5 * v.fs) + 1), r = STAND.record(1000, M, q.dt, v.mem), A = [1100, 440], P = (t, z) => [A[0] + t / 5 * A[1], 250 - 45 * max(-2.6, min(2.6, z))]; f.text(A[0], 60, 'Five seconds of one record', { at: 0, size: 26 }); f.line([P(0, 0), P(5, 0)], { c: GRAY, w: 2 }); f.line(r.map((z, i) => P(i * q.dt, z)), { c: ORANGE, w: 2 }); if (M < 160) r.forEach((z, i) => f.dot(P(i * q.dt, z), { c: ORANGE, w: 6 }));
      const list = (s, u) => [['Bars that hold the true mean', `${s.hit} of 100`, s.hit >= 90 ? BLUE : RED], ['Readings in a record', `${s.N}`], ['Independent readings', fx(s.eff, s.eff < 20 ? 1 : 0)], ['True error of the mean', `${fx(s.se, 3)} N`, ORANGE], ['Scatter of these 100 means', `${fx(s.seen, 3)} N`], ['s / √N with every reading', `${fx(s.naive, 3)} N`]]; rows(f, 1090, 470, list(q, v), v, G && list(g, G));
      f.out = { hit: q.hit, se: q.se, N: q.N };
      f.tip = (x, y) => { if (x > x0 && x < x0 + w && y > 100 && y < 740) { const i = max(0, min(99, floor((x - x0) / w * 100))), e = q.R[i]; return { title: `Experiment ${i + 1}`, tex: tx`\bar{x}\pm2s_{\bar{x}}=${n(e.m, 3)}\pm${n(2 * q.bar(e), 3)}\ \text{N}`, say: v.bar === ALL ? 'The bar uses the scatter in this record, divided by the root of all readings.' : 'The bar uses the known scatter and memory. In a real test both come from the data, for example from block means.', at: [X(i), Y(e.m)] }; } if (x > 1080 && y > 440 && y < 760) return { title: 'Independent readings', tex: tx`N_{\text{eff}}\approx\frac{T_r}{2\mathcal{T}}=\frac{${n(v.T, 0)}}{2\cdot${n(v.mem, 2)}}=${n(v.T / 2 / v.mem, 1)}`, say: 'The table has the exact value for this signal. The short formula holds for long records that are read often.' }; return null; };
      f.save('experiments', 'The 100 experiments', ['experiment', 'mean_N', 'half_bar_N', 'holds_true_mean'], () => q.R.map((e, i) => [i + 1, e.m, 2 * q.bar(e), +(abs(e.m - MU) <= 2 * q.bar(e))]), 'half_bar = two standard errors');
      terms(f, 'synthetic signal with a normal distribution, standard deviation 0.30 N and an exponential autocorrelation. No drift and no bias.');
      return `${q.hit} of 100 error bars hold the true mean. The true error is ${fx(q.se, 3)} N.`;
    }
  });
})();
