(function () {
  const { K, BLUE, RED, ORANGE, GRAY, range, fx, num, terms, rows, tx, n, sci, OLD } = Play.kit, { log10, min, max, abs } = Math;
  /* ---------- similarity of a model test ---------- */
  /* Reynolds and Mach number of a wing model and of the wing in flight (similar.js): ideal gas, Sutherland's law. */
  const solve = v => { const F = SIM.flight(v.air), m = SIM.state(F.c * v.s / 100, v.M, v.p * 1e5, v.T); return { F, m, r: m.Re / F.Re, dM: m.M - F.M }; };
  const BASE = { air: 'Airliner in cruise', s: 3, M: 0.3, p: 1, T: 300 }, big = x => { const e = Math.floor(log10(x)); return `${fx(x / 10 ** e, 2)} × 10${String(e).replace(/\d/g, d => '⁰¹²³⁴⁵⁶⁷⁸⁹'[d])}`; }, near = q => abs(q.r - 1) <= 0.05, kPa = x => (x < 1e3 ? `${fx(x, 0)} Pa` : `${fx(x / 1e3, 1)} kPa`);
  Play.add({
    id: 'match-the-model', name: 'Match the model', theory: { solve },
    params: [{ name: 'air', label: 'Aircraft in flight', v: BASE.air, of: Object.keys(SIM.FLIGHT) }, num('s', 'Size of the model, % of the aircraft', 3, 1, 100, 0.5), num('M', 'Mach number in the tunnel', 0.3, 0.04, 0.9, 0.005), num('p', 'Pressure in the tunnel, bar', 1, 0.2, 12, 0.1), num('T', 'Temperature in the tunnel, K', 300, 100, 330, 1)],
    play: {
      about: 'Choose the size of a wing model and the air in the tunnel. The model shows the flow of the real wing only if both groups agree.', still: true, glide: ['s', 'M', 'p', 'T'],
      runs: [{ name: 'Raise the pressure', path: v => [{ set: { p: 1 }, s: 0 }, { set: { p: 12 }, s: 5 }, { set: { p: v.p }, s: 1 }] }, { name: 'Cool the gas', path: v => [{ set: { T: 300 }, s: 0 }, { set: { T: 110 }, s: 5 }, { set: { T: v.T }, s: 1 }] }],
      steps: [
        { name: 'Raise the speed', ask: 'The model is 3% of the airliner. We raise the Mach number in the tunnel from 0.3 to the 0.8 of the flight, at 1 bar and 300 K. Does the Reynolds number now agree too?', pick: ['Yes', 'No, it is much too small'], right: 1, wrong: { 0: 'The speed is now close to that of the flight, but the chord is 33 times smaller.' }, from: BASE, set: { ...BASE, M: 0.8 }, vs: true, then: 'No. It reaches only 9% of the flight value. The speed is used up by the Mach number, and the model is small.' },
        { name: 'More pressure', ask: 'We keep the Mach number at 0.8 and raise the pressure from 1 to 11.6 bar. What grows with the Reynolds number?', pick: ['Nothing else', 'The load on the model'], right: 1, wrong: { 0: 'The density grows with the pressure, and more than the Reynolds number depends on the density.' }, from: { ...BASE, M: 0.8 }, set: { ...BASE, M: 0.8, p: 11.6 }, vs: true, then: 'The load. The Reynolds number agrees, but the dynamic pressure is now 520 kPa, about 51 times that of the flight. A thin model bends or breaks.' },
        { name: 'Cold gas', ask: 'Now we cool the gas from 300 to 110 K at 1 bar. The Mach number stays 0.8. What happens to the Reynolds number?', pick: ['It falls, because the speed falls', 'It grows by a factor of 4'], right: 1, wrong: { 0: 'The speed does fall, with the speed of sound. But the gas becomes denser and less viscous, and that is stronger.' }, from: { ...BASE, M: 0.8 }, set: { ...BASE, M: 0.8, T: 110 }, vs: true, then: 'It grows by a factor of 4.0, and the dynamic pressure stays the same: at a fixed Mach number it depends only on the pressure. This is why cryogenic tunnels exist.' },
        { name: 'A slow aircraft', ask: 'A light airplane flies at Mach 0.16. A model of 26% is tested at Mach 0.6 and 1 bar. The Reynolds number agrees with the flight. Is this a good test?', pick: ['Yes, the Reynolds number is what counts', 'No, the model feels compressibility'], right: 1, wrong: { 0: 'It counts, but at Mach 0.6 the air over the wing is compressed, and the aircraft in flight does not see this.' }, from: { ...BASE, air: 'Light airplane', s: 26, M: 0.16 }, set: { ...BASE, air: 'Light airplane', s: 26, M: 0.6 }, vs: true, then: 'No. The Reynolds number was matched by spoiling the Mach number. Below a Mach number of about 0.3 the exact value matters little, but 0.6 is far above that.' }
      ],
      lesson: [
        { say: 'The black ring is the wing in flight, and the orange point the model in the tunnel. Both axes are dimensionless groups.', set: BASE },
        { say: 'A larger Mach number in the tunnel moves the point up. The Reynolds number grows as well, because the speed grows.', from: BASE, set: { ...BASE, M: 0.8 }, vs: true },
        { say: 'A larger model moves it to the right, but the tunnel has to be much larger too.', from: { ...BASE, M: 0.8 }, set: { ...BASE, M: 0.8, s: 20 }, vs: true },
        { say: 'More pressure also moves it to the right. Watch the dynamic pressure, which loads the model.', from: { ...BASE, M: 0.8 }, set: { ...BASE, M: 0.8, p: 6 }, vs: true },
        { say: 'Cold gas moves it to the right at no cost in load.', from: { ...BASE, M: 0.8 }, set: { ...BASE, M: 0.8, T: 110 }, vs: true }
      ],
      challenge: {
        ask: 'Test a 3% model of the airliner. Match the Reynolds number within 5% and the Mach number within 0.01, with a dynamic pressure of at most 150 kPa.', given: ['air', 's'], from: { M: 0.3, p: 1, T: 300 },
        goals: v => { const q = solve(v); return [{ say: 'Reynolds number within 5%', is: `${fx(100 * q.r, 0)}%`, ok: near(q) }, { say: 'Mach number within 0.01', is: fx(q.m.M, 3), ok: abs(q.dM) <= 0.0101 }, { say: 'Dynamic pressure at most 150 kPa', is: kPa(q.m.q), ok: q.m.q <= 150e3 }]; },
        hint: 'Match the Mach number first. Then compare what pressure and temperature do to the dynamic pressure.', solution: [{ M: 0.8 }, { T: 110 }, { p: 2.9 }],
        then: 'At a fixed Mach number the dynamic pressure is 0.7 p M², so it depends on the pressure alone. Cooling raises the Reynolds number without any load, and only the rest is left to the pressure.'
      }
    },
    limits: [{ when: v => v.p > 0.4 * 1.013 * Math.exp(700 * (1 / 77.36 - 1 / v.T)), say: 'The gas is close to condensing at this pressure. Near the wing it is still colder than in the stream. Cryogenic tunnels use nitrogen, whose properties are close to those used here.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), { F, m } = q, A = f.axes({ x: 130, y: 90, w: 780, h: 640, xr: [4, 8.5], yr: [0, 1], xt: [], yt: [0, 0.2, 0.4, 0.6, 0.8, 1], dx: 0, dy: 1, xl: '', yl: '', grid: true }), at = s => A(max(4, min(8.5, log10(s.Re))), s.M);
      range(5, i => 4 + i).forEach(e => { const p = A(e, 0); f.line([p, [p[0], p[1] + 9]], { w: 3 }).text(p[0], p[1] + 28, `10${'⁴⁵⁶⁷⁸'[e - 4]}`, { size: 24 }); }); f.text(130, 46, 'Mach number M', { at: 0, size: 28 }).text(910, 800, 'Reynolds number Re of the chord', { at: 1, size: 26 });
      const path = range(41, i => SIM.state(F.c * 10 ** (-2 + i / 20), v.M, v.p * 1e5, v.T)); f.line(path.filter(s => log10(s.Re) >= 4 && log10(s.Re) <= 8.5).map(at), { c: BLUE, w: 3, dash: 'dash' }); f.text(A(4.1, 0)[0], at(m)[1] - 22, 'this gas and speed, models of 1 to 100%', { at: 0, size: 20, c: BLUE });
      if (g) f.dot(at(g.m), { c: GRAY, w: 14 }); const R = at(F); f.arc(R, 17, 0, 6.2832, { c: K, w: 5 }); f.text(R[0], R[1] - 40, 'flight', { size: 24 }); f.dot(at(m), { c: ORANGE, w: 18 }); f.text(at(m)[0], at(m)[1] + 38, 'model', { size: 24, c: ORANGE });
      // both wings, drawn to scale, and the dynamic pressures
      const wing = (y, c, col, s) => { const L = 540 * c / F.c, x0 = 1000; const half = x => 0.6 * L * (0.2969 * Math.sqrt(x) - 0.126 * x - 0.3516 * x ** 2 + 0.2843 * x ** 3 - 0.1036 * x ** 4), at = i => (1 - Math.cos(Math.PI * i / 32)) / 2; f.line([...range(33, i => [x0 + L * at(i), y - half(at(i))]), ...range(33, i => [x0 + L * at(32 - i), y + half(at(32 - i))])], { c: col, w: 0.1, area: true }); f.text(x0, y - 58, s, { at: 0, size: 24, c: col }); };
      f.text(1000, 46, 'Chords, to scale', { at: 0, size: 26 }); wing(160, F.c, K, `flight: ${fx(F.c, 1)} m`); wing(300, m.c, ORANGE, `model: ${m.c < 1 ? fx(100 * m.c, 1) + ' cm' : fx(m.c, 2) + ' m'}`);
      const list = s => [['Reynolds number, model', big(s.m.Re), ORANGE], ['Reynolds number, flight', big(s.F.Re)], ['Model over flight', `${fx(100 * s.r, s.r < 0.1 ? 1 : 0)}%`, near(s) ? BLUE : RED], ['Mach number, model', fx(s.m.M, 3), ORANGE], ['Mach number, flight', fx(s.F.M, 3)], ['Speed in the tunnel', `${fx(s.m.U, 0)} m/s`], ['Speed in flight', `${fx(s.F.U, 0)} m/s`], ['Dynamic pressure, model', kPa(s.m.q), ORANGE], ['Dynamic pressure, flight', kPa(s.F.q)]]; rows(f, 1060, 440, list(q), v, g && list(g));
      f.out = { Re: m.Re, M: m.M, q: m.q };
      f.tip = (x, y) => { if (x > 120 && x < 930 && y > 80 && y < 740) return { title: 'Reynolds number of the model', tex: tx`\mathrm{Re}=\frac{\rho Uc}{\mu}=\frac{${n(m.rho, 2)}\cdot${n(m.U, 0)}\cdot${n(m.c, 3)}}{${sci(m.mu)}}=${sci(m.Re)}`, say: `Density from the ideal gas law at ${fx(v.p, 1)} bar and ${fx(v.T, 0)} K, viscosity from Sutherland’s law.`, at: at(m) }; if (x > 1050 && x < 1530 && y > 690 && y < 800) return { title: 'Dynamic pressure', tex: tx`q=\tfrac12\rho U^2=\tfrac{\gamma}{2}\,p\,M^2=0.7\cdot${n(v.p * 100, 0)}\cdot${n(m.M, 3)}^2=${n(m.q / 1e3, 1)}\ \text{kPa}`, say: 'At a given Mach number the load on the model depends only on the pressure.', at: [1300, 720] }; return null; };
      f.save('groups', 'Model and flight', ['model', 'chord_m', 'speed_m_s', 'density_kg_m3', 'viscosity_Pa_s', 'reynolds', 'mach', 'dynamic_pressure_Pa'], () => [m, F].map((s, i) => [i ? 0 : 1, s.c, s.U, s.rho, s.mu, s.Re, s.M, s.q]), 'model = 1 for the model and 0 for the flight');
      terms(f, `ideal gas with γ = 1.4, Sutherland’s law. Pressure and temperature are static values. Flight in the standard atmosphere at ${fx(F.h / 1000, 1)} km.`);
      return `The model has ${fx(100 * q.r, q.r < 0.1 ? 1 : 0)}% of the Reynolds number of the flight, at Mach ${fx(m.M, 2)} instead of ${fx(F.M, 2)}.`;
    }
  });
})();
