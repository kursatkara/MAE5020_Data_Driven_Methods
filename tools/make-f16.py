"""Writes src/shared/f16.js and notebooks/data/f16-vibration.npz from the ground vibration test of an F-16 (J. P. Noel and M. Schoukens, 4TU.ResearchData, doi:10.4121/12954911, CC BY-SA 4.0).

    python tools/make-f16.py FOLDER

FOLDER is BenchmarkData of F16GVT_Files.zip. Used are the seven files F16Data_FullMSine_Level*.csv: the shaker repeats a sum of waves from 2 to 15 Hz nine times, 8192 readings at 400 Hz each.
Here the first period is left out, because the wing still starts to move in it, and the other eight are averaged. Both files keep the license CC BY-SA 4.0.
"""
import glob, os, sys
import numpy as np
folder = sys.argv[1]; root = os.path.join(os.path.dirname(os.path.abspath(__file__)), '..'); N, FS = 8192, 400
P = []
for level in range(1, 8):
    d = np.genfromtxt(glob.glob(os.path.join(folder, f'F16Data_FullMSine_Level{level}*.csv'))[0], delimiter=',', names=True); assert len(d) == 9 * N
    P.append(np.stack([d[c].reshape(9, N) for c in ('Force', 'Acceleration1', 'Acceleration2', 'Acceleration3')]))
P = np.array(P); M = P[:, :, 1:].mean(2)                         # level, channel, reading
print('RMS force, N:', np.round(np.sqrt((P[:, 0, 1:]**2).mean((1, 2))), 1))
X = np.fft.rfft(M) * 2 / N; f = np.arange(N // 2 + 1) * FS / N; a, b = 41, 307
H = X[:, 2, a:b + 1] / X[:, 0, a:b + 1]                          # wing beside the mount, per newton
ends = [min(N // 2, 5 * (i + 1) + 1) for i in range(246)]
tip = np.array([[np.abs(X[l, 3, max(1, 5 * i + 1):e]).max() for i, e in enumerate(ends)] for l in range(7)])
beyond = f > 15.3; rms = lambda A: np.sqrt((np.abs(A)**2).sum(-1) / 2)
AL = ''.join(chr(c) for c in range(35, 127) if chr(c) not in "\\'`<&$"); K = len(AL); h = K * K // 2
def enc(v, s): v = np.round(np.asarray(v) / s).astype(int) + h; assert v.min() >= 0 and v.max() < K * K; return ''.join(AL[q // K] + AL[q % K] for q in v)
q = lambda l: '[' + ', '.join(repr(s) for s in l) + ']'
open(os.path.join(root, 'src/shared/f16.js'), 'w').write(f"""/* Ground vibration test of an F-16: a shaker pushes under the right wing, sensors measure the answer. Used by the section on spectra. Needs nothing.
   Data: J. P. Noel and M. Schoukens, F-16 Aircraft Benchmark Based on Ground Vibration Test Data, 4TU.ResearchData, doi:10.4121/12954911, license CC BY-SA 4.0. This file keeps that license.
   Changed: means of eight periods of the seven tests with a sum of waves from 2 to 15 Hz, rounded, spectra of them. Written by tools/make-f16.py.
     F16.force            RMS force of the seven tests in N
     F16.f(i)             frequency in Hz of the line i of F16.H, from 2.00 to 14.99 Hz, 400 / 8192 Hz apart
     F16.H(l)             response function of the test l = 0 ... 6: [[real, imaginary], ...] in m/s² per N, acceleration of the wing beside the mount of the payload, divided by the force
     F16.tip(l)           [frequency, amplitude in m/s²] of the payload at the wing tip, the largest of each group of five lines, 0 to 60 Hz
     F16.inside, F16.beyond     RMS acceleration of the payload in m/s² below and above 15.3 Hz
     F16.record(l)        {{ force, tip }} of the first 2 s of a period, every second reading, for l = 0 and 6 */
const F16 = (() => {{
  const A = {AL!r}, K = A.length, H = K * K >> 1, read = (s, d) => Array.from({{ length: s.length / 2 }}, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) * d), kept = {{}}, once = (k, g) => kept[k] || (kept[k] = g());
  const re = {q(enc(H[l].real, 1e-4) for l in range(7))},
    im = {q(enc(H[l].imag, 1e-4) for l in range(7))},
    tips = {q(enc(1000 * np.log10(tip[l]), 1.5) for l in range(7))},
    part = {{ 0: [{enc(M[0, 0, :800:2], 0.05)!r}, {enc(M[0, 3, :800:2], 0.001)!r}], 6: [{enc(M[6, 0, :800:2], 0.1)!r}, {enc(M[6, 3, :800:2], 0.002)!r}] }}, unit = {{ 0: [0.05, 0.001], 6: [0.1, 0.002] }};
  return {{ force: {[round(float(v), 1) for v in np.sqrt((P[:, 0, 1:]**2).mean((1, 2)))]}, f: i => (41 + i) * 400 / 8192,
    H: l => once('H' + l, () => {{ const a = read(re[l], 1e-4), b = read(im[l], 1e-4); return a.map((v, i) => [v, b[i]]); }}),
    tip: l => once('t' + l, () => read(tips[l], 1.5).map((v, i) => [(5 * i + 3) * 400 / 8192, 10 ** (v / 1000)])),
    inside: {[round(float(v), 3) for v in rms(X[:, 3, (f > 1) & ~beyond])]}, beyond: {[round(float(v), 4) for v in rms(X[:, 3, beyond])]},
    record: l => once('r' + l, () => ({{ force: read(part[l][0], unit[l][0]), tip: read(part[l][1], unit[l][1]) }})) }};
}})();
if (typeof module !== 'undefined') module.exports = F16;
""")
one = lambda A, s: np.round(A / s).astype(np.int16)
np.savez_compressed(os.path.join(root, 'notebooks/data/f16-vibration.npz'), fs=FS, force=one(M[:, 0], 0.02), wing=one(M[:, 2], 0.0005), payload=one(M[:, 3], 0.0005), force_unit=0.02, acceleration_unit=0.0005,
                    credit='J. P. Noel and M. Schoukens, F-16 Aircraft Benchmark Based on Ground Vibration Test Data, doi:10.4121/12954911, CC BY-SA 4.0. Changed: mean of eight periods, rounded. This file: CC BY-SA 4.0.')
