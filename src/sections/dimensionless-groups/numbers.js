/* Every number quoted in this section, written as {{v:name}}. tools/numbers/dimensionless-groups.js checks them by another route. */
module.exports = ({ FIG, NOISE, SPHERE, SIM }) => {
  const { f, groups: { fitOf } } = FIG, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, KT = 1852 / 3600, pct = (b, c) => 100 * (10 ** fitOf(b, c).s - 1);
  { const U = 120 * KT, q = 0.5 * 1.225 * U * U; put('kt.U', U, 2); put('kt.q', q, 0); put('kt.w', 0.5 * 1.225 * 120 * 120, 0); put('kt.r', 1 / KT ** 2, 1); }
  put('s.11', pct(1, 1), 0); put('s.22', pct(2, 2), 0); put('s.32', pct(2, 1), 0);
  { const nu = 1.5e-5, R = 50 * 1.6 / nu; put('t.Re', R / 1e6, 2); put('t.U', 250, 0); put('t.M', 250 / 340, 2); put('t.M0', 50 / 340, 2); put('t.w', 250 / 15, 1); }
  { const F = SIM.flight('Airliner in cruise'), a = SIM.state(0.03 * F.c, 0.8, 1e5, 300), b = SIM.state(0.03 * F.c, 0.8, 1e5, 110); put('c.Re', F.Re / 1e6, 0); put('c.1', 100 * a.Re / F.Re, 0); put('c.2', 100 * b.Re / F.Re, 0); put('c.k', b.Re / a.Re, 1); put('c.q', a.q / 1000, 0); }
  { const sp = (U, k) => { const p = NOISE.chords.map(c => NOISE.peak(NOISE.at(c, U, 0))[k]); return Math.max(...p) / Math.min(...p); }, [a, , , b] = NOISE.speeds; put('n.f1', sp(a, 'f'), 1); put('n.s1', sp(a, 'St'), 1); put('n.f2', sp(b, 'f'), 1); put('n.s2', sp(b, 'St'), 1);
    const Re = NOISE.tests.map(t => t.U * t.c / 1.5e-5); put('n.R1', Math.min(...Re) / 1000, 0); put('n.R2', Math.max(...Re) / 1e6, 1); put('n.M1', NOISE.speeds[0] / 340, 2); put('n.M2', NOISE.speeds[3] / 340, 2); }
  put('p2.Re', 1.225 * 30 * 0.25 / 1.8e-5 / 1e5, 2); put('p2.C', 1.1 / (0.5 * 1.225 * 900 * 0.05), 3); put('p3.U', 12 * 4 * 1.0 / 15, 1); put('p3.F', (1000 * 3.2 ** 2 * 1) / (1.2 * 12 ** 2 * 16), 2); put('p4.f', 0.2 * 15 / 0.05, 0); put('p4.g', 0.2 * 15 / 0.1, 0); put('p5.J', 20 / (100 * 0.3), 3); put('p5.T', 0.1 * 1.2 * 1e4 * 0.3 ** 4, 2);
  put('t.qw', 0.5 * 998 * (250 / 15) ** 2 / 1000, 0); put('t.qf', 0.5 * 1.225 * 2500 / 1000, 1);
  return v;
};
