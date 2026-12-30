/* Spectra of sampled signals. Used by the sections on spectra and on state space and by the playground of the bearing.
     SPEC.fft(x, y)                  X_k = sum of (x_n + i y_n) e^{-i 2 pi k n / N} for any length N: { re, im }
     SPEC.window(name, N)            'none' or 'Hann', a list of N weights
     SPEC.amp(x, name)               amplitudes 2 |X_k| / sum of the weights for k = 0 ... N / 2, without the mean. Line k has the frequency k / T
     SPEC.psd(x, fs, { M, over, name })     Welch: blocks of M samples with the overlap over: { f, S, K }, density in units^2 / Hz, one-sided
     SPEC.band(x, fs, lo, hi)        only the frequencies from lo to hi
     SPEC.envelope(x, fs, lo, hi)    size of the oscillation in this band at each time
     SPEC.alias(f, fs)               the frequency between 0 and fs / 2 that gives the same samples
     SPEC.peak(a, lo, hi)            index of the largest value of a from lo to hi */
const SPEC = (() => {
  const { cos, sin, PI, hypot, min, max, floor, round, abs } = Math;
  function pow2(re, im) { const n = re.length; for (let i = 1, j = 0; i < n; i++) { let b = n >> 1; for (; j & b; b >>= 1) j ^= b; j ^= b; if (i < j) { let t = re[i]; re[i] = re[j]; re[j] = t; t = im[i]; im[i] = im[j]; im[j] = t; } }
    for (let L = 2; L <= n; L <<= 1) { const h = L >> 1, C = new Float64Array(h), S = new Float64Array(h); for (let k = 0; k < h; k++) { C[k] = cos(2 * PI * k / L); S[k] = -sin(2 * PI * k / L); }
      for (let i = 0; i < n; i += L) for (let k = 0; k < h; k++) { const a = i + k, b = a + h, x = re[b] * C[k] - im[b] * S[k], y = re[b] * S[k] + im[b] * C[k]; re[b] = re[a] - x; im[b] = im[a] - y; re[a] += x; im[a] += y; } } return { re, im }; }
  // Bluestein: a transform of any length as a convolution of a length 2^m
  const plans = {}; function plan(N) { if (plans[N]) return plans[N]; let m = 1; while (m < 2 * N) m <<= 1; const c = new Float64Array(N), s = new Float64Array(N), br = new Float64Array(m), bi = new Float64Array(m);
    for (let k = 0; k < N; k++) { const a = PI * ((k * k) % (2 * N)) / N; c[k] = cos(a); s[k] = sin(a); br[k] = c[k]; bi[k] = s[k]; if (k) { br[m - k] = c[k]; bi[m - k] = s[k]; } } return (plans[N] = { m, c, s, B: pow2(br, bi) }); }
  function fft(x, y = null) { const N = x.length; if (!(N & (N - 1))) return pow2(Float64Array.from(x), y ? Float64Array.from(y) : new Float64Array(N));
    const { m, c, s, B } = plan(N), a = new Float64Array(m), b = new Float64Array(m); for (let k = 0; k < N; k++) { const q = y ? y[k] : 0; a[k] = x[k] * c[k] + q * s[k]; b[k] = q * c[k] - x[k] * s[k]; } pow2(a, b);
    for (let i = 0; i < m; i++) { const r = a[i] * B.re[i] - b[i] * B.im[i], q = a[i] * B.im[i] + b[i] * B.re[i]; a[i] = r; b[i] = -q; } pow2(a, b); const re = new Float64Array(N), im = new Float64Array(N); for (let k = 0; k < N; k++) { const r = a[k] / m, q = -b[k] / m; re[k] = r * c[k] + q * s[k]; im[k] = q * c[k] - r * s[k]; } return { re, im }; }
  const window = (name, N) => Float64Array.from({ length: N }, (_, n) => (name === 'Hann' ? 0.5 - 0.5 * cos(2 * PI * n / N) : 1)), mean = x => { let s = 0; for (const v of x) s += v; return s / x.length; };
  function amp(x, name = 'Hann') { const N = x.length, w = window(name, N), m = mean(x), X = fft(w.map((v, i) => v * (x[i] - m))), s = mean(w) * N; return Float64Array.from({ length: floor(N / 2) + 1 }, (_, k) => (k && 2 * k !== N ? 2 : 1) * hypot(X.re[k], X.im[k]) / s); }
  function psd(x, fs, { M = x.length, over = 0.5, name = 'Hann' } = {}) { const w = window(name, M), hop = max(1, round(M * (1 - over))), W = w.reduce((s, v) => s + v * v, 0), S = new Float64Array(floor(M / 2) + 1), m = mean(x); let K = 0;
    for (let a = 0; a + M <= x.length; a += hop, K++) { const X = fft(w.map((v, i) => v * (x[a + i] - m))); for (let k = 0; k < S.length; k++) S[k] += (k && 2 * k !== M ? 2 : 1) * (X.re[k] ** 2 + X.im[k] ** 2) / (fs * W); } return { f: Array.from(S, (_, k) => k * fs / M), S: S.map(v => v / K), K }; }
  function filter(x, fs, lo, hi, whole) { const N = x.length, m = mean(x), X = fft(Float64Array.from(x, v => v - m)); for (let k = 0; k < N; k++) { const f = (2 * k <= N ? k : k - N) * fs / N, g = whole ? +(abs(f) >= lo && abs(f) <= hi) : f >= lo && f <= hi ? 2 : 0; X.re[k] *= g; X.im[k] *= -g; } const z = fft(X.re, X.im); return { re: z.re.map(v => v / N), im: z.im.map(v => -v / N) }; }
  const band = (x, fs, lo, hi) => filter(x, fs, lo, hi, true).re, envelope = (x, fs, lo, hi) => { const z = filter(x, fs, lo, hi, false); return z.re.map((v, i) => hypot(v, z.im[i])); };
  const alias = (f, fs) => abs(f - fs * round(f / fs)), peak = (a, lo, hi) => { let b = lo; for (let k = lo; k <= min(hi, a.length - 1); k++) if (a[k] > a[b]) b = k; return b; };
  return { fft, window, amp, psd, band, envelope, alias, peak, mean };
})();
if (typeof module !== 'undefined') module.exports = SPEC;
