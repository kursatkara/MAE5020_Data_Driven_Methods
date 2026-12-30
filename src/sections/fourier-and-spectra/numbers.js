/* Every number quoted in this section, written as {{v:name}}. tools/numbers/fourier-and-spectra.js checks them by another route. */
module.exports = ({ FIG, SPEC, VIB }) => {
  const { f, fs } = FIG, { sqrt, log2, PI, sin } = Math, v = {}, put = (k, x, d) => { v[k] = f(x, d); }, P = VIB.parts, N = VIB.fs, k = SPEC.peak(fs.E5(), 200, 260);
  put('fft', N / log2(N), 0); put('o', P.outer, 1); put('in', P.inner, 1); put('ro', P.roller, 1); put('cg', P.cage, 1); put('sh', P.shaft, 1);
  put('e2.T', 2 / (P.outer - 7 * P.shaft), 2); put('line', k, 0); put('clock', k * 20000 / N, 0); put('slip', 100 * (1 - k / P.outer), 1);
  { const top = w => { const n = 256, a = SPEC.amp(Float64Array.from({ length: n }, (_, i) => sin(2 * PI * 60.5 * i / n + PI / 4)), w); return 100 * (1 - Math.max(...a)); }; put('scallop', top('Hann'), 0); put('scallop0', top('none'), 0); }
  put('n1', sqrt(PI / fs.quiet().short.length), 2); put('n2', sqrt(PI / fs.quiet().n), 2);
  v.al = String(VIB.alarm.line + 1); v['al.r'] = String(VIB.alarm.size + 1); put('al.d', VIB.alarm.line / 144, 1);
  { const K = fs.WK()[1].K; v['w.k'] = String(K); put('w.s', 100 / sqrt(K), 0); } put('e6', 100 / sqrt(12), 0);
  if (VIB.alarm.line !== VIB.alarm.size) throw new Error('the text says that both alarms come at the same record');
  return v;
};
