/* Every number quoted in this section, written as {{v:name}}. tools/numbers/convolutional-networks.js checks them by another route. */
module.exports = ({ FIG, PICS, CONV }) => {
  const { f, cnn } = FIG, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, R = PICS.results, mean = l => l.reduce((a, b) => a + b, 0) / l.length, big = n => String(n).replace(/\B(?=(\d{3})+$)/g, '\u202f'), pc = (k, x) => put(k, 100 * x, 100 * x < 9.95 ? 1 : 0);
  { const a = CONV.learn(3, 0), b = CONV.learn(3, 0.05), c = CONV.learn(5, 0.05); const w = [0, 4, 0, 0, 0, 0, 0, -4, 0, 0, 0, 0, -4, 0, 4, 0, 0, 0]; v['l.digits'] = String(Math.floor(-Math.log10(Math.max(...w.map((x, i) => Math.abs(x - a.W[i]))) / 4))); pc('l.c5', b.central); pc('l.35', b.error); pc('l.55', c.error); put('l.w', b.size, 2); }
  v.rows = [['plain', 'plain: 32 units, all pixels'], ['conv', 'two layers of filters, then dense'], ['top', 'three layers, largest value of each map']].map(([k, t]) => { const l = R.main[k].test.map(x => 1e4 * x); return `<tr><th scope="row">${t}</th><td>${big(CONV.weights(k))}</td><td>${f(mean(l), 0)} (${f(Math.min(...l), 0)} to ${f(Math.max(...l), 0)})</td></tr>`; }).join('\n    ');
  // a wide plain network, 256 units, with the training of tools/make-digits.py: tools/make-wide.py, three seeds, wrong answers of 10 000
  const WIDE = { all: [218, 197, 213], 3000: [822, 790, 815] }; v.rows += `\n    <tr><th scope="row">plain and wide: 256 units</th><td>${big(785 * 256 + 257 * 10)}</td><td>${f(mean(WIDE.all), 0)} (${Math.min(...WIDE.all)} to ${Math.max(...WIDE.all)}, three trainings)</td></tr>`; put('wide', mean(WIDE.all) / mean(R.main.conv.test) / 1e4, 1); put('wide.3', mean(WIDE[3000]) / 100, 1);
  put('ratio', mean(R.main.plain.test) / mean(R.main.conv.test), 1); v['kk.c'] = '99';
  { const g = R.few.plain[4]; pc('few.goal', g); v['few.p'] = big(R.few.n[4]); const l = R.few.conv, i = l.findIndex(x => x < g), t = (Math.log(l[i - 1]) - Math.log(g)) / (Math.log(l[i - 1]) - Math.log(l[i])), n = Math.exp(Math.log(R.few.n[i - 1]) + t * Math.log(R.few.n[i] / R.few.n[i - 1])); v['few.c'] = big(100 * Math.round(n / 100)); }
  pc('mv.c4', R.main.conv.dx[4]); pc('mv.t4', R.main.top.dx[4]); pc('mv.d4', R.main.top.dy[4]); pc('au.c4', R.aug.conv.dx[4]); pc('au.p0', R.aug.plain.dx[0]);
  { const q = cnn.strange()[0]; v['no.d'] = String(q.d); put('no.p', 100 * q.p, 0); }
  { const p = R.pass; pc('re.n5', p.new[0]); pc('re.f5', p.frozen[0]); pc('re.n200', p.new[4]); pc('re.f200', p.frozen[4]); pc('re.t200', p.tuned[4]); }
  return v;
};
