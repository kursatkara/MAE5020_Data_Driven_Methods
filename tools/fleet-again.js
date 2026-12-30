/* Attention over the fleet of turbofan engines a second time, for the checks of the section on sequences and its playground. It starts from the 14 sensors in notebooks/data/turbofan-fd001.npz:
   the wear is the first principal component, found by powers of the correlation matrix, and the weights come from dot products, -D L = 2 q k - k k + a number.
     { train, test, left }   rows of the file        fleet, now   readings of each engine, scaled        c   weights of the sensors        F, N   wear of the old engines and of the others
     look(q, b, { n, skip, keep })   q = the last readings of the wear, b = sharpness: { y, lo, hi, m, count }, bins of five flights in w */
const fs = require('fs'), path = require('path'), zlib = require('zlib');
function npz(file) {      // the arrays of float32 and int16 of an npz file
  const b = fs.readFileSync(file), out = {}; let e = b.length - 22; while (b.readUInt32LE(e) !== 0x06054b50) e--; let p = b.readUInt32LE(e + 16);
  for (let n = b.readUInt16LE(e + 10); n--;) { const size = b.readUInt32LE(p + 20), nl = b.readUInt16LE(p + 28), at = b.readUInt32LE(p + 42), name = b.toString('latin1', p + 46, p + 46 + nl).replace('.npy', ''), from = at + 30 + b.readUInt16LE(at + 26) + b.readUInt16LE(at + 28), z = zlib.inflateRawSync(b.subarray(from, from + size)), h = z.toString('latin1', 10, 10 + z.readUInt16LE(8)), d = z.subarray(10 + z.readUInt16LE(8)), t = /'descr': '(.*?)'/.exec(h)[1];
    if (t === '<f4' || t === '<i2') { const w = t === '<f4' ? 4 : 2; out[name] = { turned: /'fortran_order': True/.test(h), shape: /\((.*?)\)/.exec(h)[1].split(',').filter(s => s.trim()).map(Number), v: Array.from({ length: d.length / w }, (_, i) => (w === 4 ? d.readFloatLE(4 * i) : d.readInt16LE(2 * i))) }; } p += 46 + nl + b.readUInt16LE(p + 30) + b.readUInt16LE(p + 32); }
  return out;
}
const { sqrt, exp, min, max } = Math, sm = l => l.reduce((a, b) => a + b, 0), mean = l => sm(l) / l.length, CAP = 125, W = 16;
const D = npz(path.join(__dirname, '../notebooks/data/turbofan-fd001.npz')), rows = T => Array.from({ length: T.shape[0] }, (_, i) => (T.turned ? Array.from({ length: W }, (_, k) => T.v[k * T.shape[0] + i]) : T.v.slice(W * i, W * i + W))), train = rows(D.train), test = rows(D.test), left = D.left.v;
const K = [...Array(14).keys()], mu = K.map(k => mean(train.map(r => r[2 + k]))), sd = K.map(k => sqrt(mean(train.map(r => (r[2 + k] - mu[k]) ** 2)))), split = T => { const o = []; T.forEach(r => { (o[r[0] - 1] = o[r[0] - 1] || []).push(K.map(k => (r[2 + k] - mu[k]) / sd[k])); }); return o; }, fleet = split(train), now = split(test);
let c = Array(14).fill(1); { const C = K.map(a => K.map(b => mean(fleet.flat().map(r => r[a] * r[b])))); for (let i = 0; i < 300; i++) { const z = C.map(r => sm(r.map((v, k) => v * c[k]))), n = sqrt(sm(z.map(v => v * v))); c = z.map(v => v / n); } }      // all weights of the wear start positive, so T50, which rises, keeps this sign
const wear = E => E.map(e => e.map(r => sm(r.map((v, k) => v * c[k])))), F = wear(fleet), N = wear(now), kept = {};
const old = L => (kept[L] = kept[L] || F.flatMap((e, g) => e.slice(L - 1).map((_, t) => { const k = e.slice(t, t + L); return { g, k, y: min(CAP, e.length - L - t), kk: sm(k.map(v => v * v)) }; })));
function look(q, b, { n = 100, skip = -1 } = {}) {
  const L = q.length, l = old(L).filter(o => o.g < n && o.g !== skip), s = l.map(o => { let z = 0; for (let i = 0; i < L; i++) z += q[i] * o.k[i]; return b * (2 * z - o.kk) / L; }), top = s.reduce((a, v) => max(a, v), -1e9), a = s.map(v => exp(v - top)), S = sm(a), at = Array(CAP + 1).fill(0); a.forEach((v, i) => { at[l[i].y] += v / S; });
  const point = p => { let u = 0, k = -1; while (u < p) u += at[++k]; return k; }; return { y: sm(at.map((v, k) => v * k)), lo: point(0.1), hi: point(0.9), m: l.length, count: 1 / sm(a.map(v => (v / S) ** 2)), w: Array.from({ length: 26 }, (_, i) => sm(at.slice(5 * i, 5 * i + 5))) };
}
module.exports = { train, test, left, fleet, now, c, F, N, look };
