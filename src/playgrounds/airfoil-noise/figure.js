(function () {
  const { K, BLUE, RED, ORANGE, GRAY, range, fx, num, whole, terms, rows, tx, n } = Play.kit, { log10, min, max, round, abs } = Math;
  /* ---------- the table of airfoil noise ---------- */
  /* Measured data (noise.js), nothing is computed but the Strouhal number f d / U and the peak of each spectrum. A test is a group of rows with one chord, speed and angle. */
  const CH = NOISE.chords.map(c => fx(100 * c, 1) + ' cm'), US = NOISE.speeds.map(U => fx(U, 1) + ' m/s'), X = ['Frequency f, Hz', 'Strouhal number f δ*/U'], WITH = ['Other speeds', 'Other chords', 'Other angles', 'Nothing'];
  const pick = v => NOISE.at(NOISE.chords[CH.indexOf(v.c)], NOISE.speeds[US.indexOf(v.U)], round(v.i) - 1);
  // The same setting of the airfoil has another corrected angle for each chord. At the highest speed all settings were measured, so the place in that list names the setting.
  // Two speeds are compared at the same angle, two chords at the same setting. Where a test is missing, it is left out and counted
  const setting = t => NOISE.angles(t.c, NOISE.speeds[3]).findIndex(q => q.a === t.a), same = (t, c, U) => NOISE.angles(c, U).find(q => setting(q) === setting(t));
  const wanted = v => { const t = pick(v); return v.w === WITH[0] ? NOISE.speeds.filter(U => U !== t.U).map(U => same(t, t.c, U)) : v.w === WITH[1] ? NOISE.chords.filter(c => c !== t.c).map(c => same(t, c, t.U)) : v.w === WITH[2] ? NOISE.angles(t.c, t.U).filter(q => q !== t) : []; };
  const others = v => wanted(v).filter(q => q), missing = v => wanted(v).filter(q => !q).length;
  const spread = (l, k) => { const p = l.map(t => NOISE.peak(t)[k]); return max(...p) / min(...p); };
  const BASE = { c: CH[3], U: US[3], i: 1, w: WITH[0], x: X[0] };
  Play.add({
    id: 'airfoil-noise', name: 'Airfoil noise', theory: { pick, others, spread, missing },
    params: [{ name: 'c', label: 'Chord', v: BASE.c, of: CH }, { name: 'U', label: 'Speed', v: BASE.U, of: US }, whole(num('i', 'Angle of attack, number in the list of this chord', 1, 1, 6, 1)), { name: 'w', label: 'Compare with', v: BASE.w, of: WITH }, { name: 'x', label: 'Horizontal axis', v: X[0], of: X }],
    play: {
      about: 'Choose one test of the table. Its rows stand on the left, and the points on the right are the same rows.', still: true, glide: [], carry: v => ({ ...v, i: round(v.i) }),
      runs: [{ name: 'Go through the angles', path: () => range(6, k => ({ set: { i: k + 1 }, s: k ? 1.2 : 0 })) }],
      steps: [
        { name: 'Rows that belong together', ask: 'The table has 1,503 rows. How many separate wind-tunnel tests are they?', pick: ['1,503', '106', '6'], right: 1, wrong: { 0: 'One test gives a whole spectrum, so it fills many rows: one for each frequency band.', 2: 'There are six chord lengths. Each was tested at several speeds and angles.' }, from: BASE, set: { ...BASE, w: WITH[3] }, then: '106 tests with 8 to 19 rows each. The rows of one test share chord, speed, angle and thickness, and only the frequency and the level change.' },
        { name: 'A larger airfoil', ask: 'Compare the chords at one speed. Where does the spectrum of a larger airfoil have its peak?', pick: ['At a lower frequency', 'At the same frequency', 'At a higher frequency'], right: 0, wrong: { 1: 'The size of the eddies near the trailing edge grows with the airfoil, so the time scale cannot stay the same.', 2: 'A larger eddy takes longer to pass the edge at the same speed. A higher frequency would need smaller ones.' }, from: { ...BASE, U: US[0], w: WITH[3] }, set: { ...BASE, U: US[0], w: WITH[1] }, then: 'At a lower frequency: 5000 Hz for the chord of 2.5 cm and 800 Hz for 30.5 cm. Larger airfoils have thicker boundary layers with larger eddies, and these take longer to pass.' },
        { name: 'A better axis', ask: 'The peaks of the six chords lie a factor of 6 apart in frequency. How far apart are they on an axis with the Strouhal number?', pick: ['Again a factor of 6', 'Less than a factor of 1.3', 'More than a factor of 10'], right: 1, wrong: { 0: 'The thickness changes from chord to chord, so this axis shifts every spectrum by a different amount.', 2: 'The new axis would then make things worse. The thickness and the peak frequency change in opposite directions.' }, from: { ...BASE, U: US[0], w: WITH[1] }, set: { ...BASE, U: US[0], w: WITH[1], x: X[1] }, then: 'About a factor of 1.2. The group of frequency, thickness and speed takes out most of the effect of the size.' },
        { name: 'The highest speed', ask: 'Now the same at 71.3 m/s. Does the Strouhal number bring all six peaks together as well as before?', pick: ['Yes, a group always works', 'No, less well'], right: 1, wrong: { 0: 'A group removes the effect of the units. Other groups, such as the Reynolds number, can still change the answer.' }, from: { ...BASE, U: US[0], w: WITH[1], x: X[1] }, set: { ...BASE, U: US[3], w: WITH[1], x: X[1] }, then: 'No. They are a factor of 2.7 apart, no better than the frequencies themselves with 2.5. The Strouhal number of the peak grows with the chord, from 0.02 to 0.06. So the Reynolds number matters here too.' }
      ],
      lesson: [
        { say: 'On the left are rows of the table as they are stored. The marked row is the loudest one.', set: { ...BASE, w: WITH[3] } },
        { say: 'On the right the same rows are points. Together they are one spectrum, measured in one test.', set: { ...BASE, w: WITH[3] } },
        { say: 'Gray: the other speeds at the same chord and the same angle. The level hardly changes with the speed. The name of the column says why: it is a scaled level.', set: BASE },
        { say: 'Now the other chords. Their peaks move to lower frequencies as the chord grows.', set: { ...BASE, w: WITH[1], U: US[0] } },
        { say: 'With the Strouhal number on the axis, the peaks come close together.', set: { ...BASE, w: WITH[1], U: US[0], x: X[1] } },
        { say: 'Change the angle of attack. The angles differ from chord to chord because each one is corrected for the open jet of the tunnel. For large chords the highest angles are missing.', set: { ...BASE, i: 4, w: WITH[2] } }
      ]
    },
    limits: [{ when: v => missing(v) > 0, say: v => `${v.w === WITH[0] ? `This chord was not tested at ${fx(pick(v).a, 1)}° for` : 'This setting of the airfoil was not tested for'} ${missing(v)} of the ${wanted(v).length} other ${v.w === WITH[0] ? 'speeds' : 'chords'}. Only the tests that exist are shown.` }, { when: v => round(v.i) > NOISE.angles(pick(v).c, pick(v).U).length, say: v => `This chord was tested at only ${NOISE.angles(pick(v).c, pick(v).U).length} angles at this speed. The largest one is shown.` }],
    make(f, v) {
      const t = pick(v), O = others(v), st = v.x === X[1], val = (q, k) => log10(st ? q.f[k] * q.d / q.U : q.f[k]), p = NOISE.peak(t), all = [t, ...O], [x0, x1] = st ? [-2.2, 1.1] : [2.2, 4.4];
      // rows of the table
      const cols = [[190, 'f, Hz', 0], [310, 'α, °', 1], [440, 'c, m', 4], [560, 'U, m/s', 1], [690, 'δ*, mm', 2], [810, 'L, dB', 1]]; f.text(60, 50, `The ${t.f.length} rows of this test`, { at: 0, size: 28 }); cols.forEach(([x, s]) => f.text(x, 104, s, { at: 1, size: 24, c: s[0] === 'L' ? ORANGE : 'muted' })); f.line([[60, 126], [820, 126]], { c: GRAY, w: 2 });
      const h = min(38, 690 / t.f.length); t.f.forEach((q, k) => { const y = 150 + k * h, best = t.L[k] === p.L; if (best) f.line([[60, y - h / 2 + 2], [820, y - h / 2 + 2], [820, y + h / 2 + 2], [60, y + h / 2 + 2]], { c: 'soft', w: 0.1, area: true }); [q, t.a, t.c, t.U, 1000 * t.d, t.L[k]].forEach((z, j) => f.text(cols[j][0], y, fx(z, cols[j][2]), { at: 1, size: 24, c: j === 5 ? ORANGE : j ? GRAY : K })); });
      // the spectra
      const Q = f.axes({ x: 960, y: 90, w: 590, h: 430, xr: [x0, x1], yr: [100, 142], xt: [], yt: [100, 110, 120, 130, 140], dx: 0, dy: 0, xl: '', yl: '', grid: true, base: 100 }); (st ? [[-2, '0.01'], [-1, '0.1'], [0, '1'], [1, '10']] : [[2.301, '200'], [2.699, '500'], [3, '1000'], [3.477, '3000'], [4, '10000']]).forEach(([x, s]) => { const q = Q(x, 100); f.line([q, [q[0], q[1] + 9]], { w: 3 }).text(q[0], q[1] + 28, s, { size: 22 }); });
      f.text(960, 50, 'Scaled level L, dB', { at: 0, size: 26 }).text(1550, 590, st ? 'Strouhal number f δ*/U' : 'frequency f, Hz', { at: 1, size: 24 });
      O.forEach(q => { f.line(q.f.map((z, k) => Q(val(q, k), q.L[k])), { c: GRAY, w: 2.5 }); const k = q.L.indexOf(NOISE.peak(q).L); f.arc(Q(val(q, k), q.L[k]), 7, 0, 6.2832, { c: GRAY, w: 3 }); });
      f.line(t.f.map((z, k) => Q(val(t, k), t.L[k])), { c: ORANGE, w: 4 }); t.f.forEach((z, k) => f.dot(Q(val(t, k), t.L[k]), { c: ORANGE, w: t.L[k] === p.L ? 15 : 9 }));
      const many = O.length > 0, name = { [WITH[0]]: 'speeds', [WITH[1]]: 'chords', [WITH[2]]: 'angles' }[v.w], list = [['Peak at', `${fx(p.f, 0)} Hz`, ORANGE], ['Strouhal number of the peak', fx(p.St, 3), ORANGE], ['Level of the peak', `${fx(p.L, 1)} dB`, ORANGE]]; if (many) list.push([`Peak frequencies of all ${name}`, `factor ${fx(spread(all, 'f'), 1)}`], ['Their Strouhal numbers', `factor ${fx(spread(all, 'St'), 1)}`]);
      rows(f, 1000, 660, list, v);
      f.tip = (x, y) => { if (x > 950 && x < 1560 && y > 80 && y < 530) { const k = t.f.map((z, k) => [abs(Q(val(t, k), t.L[k])[0] - x), k]).sort((a, b) => a[0] - b[0])[0][1]; return { title: 'One row of the table', tex: tx`\mathrm{St}=\frac{f\,\delta^*}{U}=\frac{${n(t.f[k], 0)}\cdot${n(t.d, 5)}}{${n(t.U, 1)}}=${n(t.f[k] * t.d / t.U, 3)}`, say: `Level ${fx(t.L[k], 1)} dB in the band around ${fx(t.f[k], 0)} Hz.`, at: Q(val(t, k), t.L[k]) }; } if (x > 50 && x < 830 && y > 120 && y < 850) return { title: 'Rows and columns', tex: tx`x_i=\left(f_i,\ \alpha,\ c,\ U,\ \delta^*\right),\qquad y_i=L_i`, say: 'Five columns describe the test and the band. The last one is what a model has to predict.', at: [440, 104] }; return null; };
      f.save('spectrum', 'Rows of this test', ['f_Hz', 'alpha_deg', 'chord_m', 'speed_m_s', 'delta_m', 'level_dB', 'strouhal'], () => t.f.map((z, k) => [z, t.a, t.c, t.U, t.d, t.L[k], z * t.d / t.U]), 'Measured data: Brooks, Pope and Marcolini 1989, CC BY 4.0');
      terms(f, 'none, measured data. NACA 0012, Brooks, Pope and Marcolini 1989 (UCI repository, CC BY 4.0). δ*: displacement thickness on the suction side.');
      return `Chord ${v.c}, ${v.U}, ${fx(t.a, 1)}°: ${t.f.length} rows form one spectrum with its peak at ${fx(p.f, 0)} Hz.`;
    }
  });
})();
