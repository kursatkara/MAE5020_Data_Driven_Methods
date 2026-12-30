/* Filters and small convolutional networks. Uses numerics.js (NU); the second half also pictures.js (PICS: digits and trained networks) and wake.js (WAKE).
   An image is a Float64Array with its rows one after the other, y down. Like PyTorch, a layer does not turn its filter around.
     CONV.filter(X, w, h, K, k, { pad, stride })   one channel, K = k x k weights in rows; gives { X, w, h }
     CONV.size(n, k, pad, stride)                  how many places the filter has along an axis
     CONV.sees([[k, stride], ...])                 receptive field along an axis after these layers
     CONV.net(name), CONV.run(name, X)             a trained network of PICS; run gives { z, p, best, maps } with maps = the results of each layer of filters
     CONV.digit(i), CONV.move(X, dx, dy, deg), CONV.fit(X), CONV.ink(text)    images of 28 x 28: from the test set, moved and turned, cut out and centered as in
                                                   the training data, and drawn by hand: two letters for each point, "-" between two strokes
     CONV.photo()                                  the photograph of the shock waves, PICS.shock.w x PICS.shock.h, 0 = black
     CONV.wake(t), CONV.curl(q), CONV.learn(k, s)  the cylinder wake, its vorticity by central differences, and the filter that least squares finds for it */
if (typeof module !== 'undefined' && module.exports) { globalThis.NU = require('./numerics.js'); globalThis.PICS = require('./pictures.js'); globalThis.WAKE = require('./wake.js'); }
const CONV = (() => {
  const { min, max, abs, floor, round, exp, sqrt, cos, sin, PI, hypot } = Math, S = 28;
  const size = (n, k, pad = 0, stride = 1) => floor((n + 2 * pad - k) / stride) + 1;
  const sees = l => l.reduce(([r, j], [k, s]) => [r + (k - 1) * j, j * s], [1, 1])[0];
  function filter(X, w, h, K, k, { pad = 0, stride = 1 } = {}) {
    const W = size(w, k, pad, stride), H = size(h, k, pad, stride), o = new Float64Array(W * H);
    for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) { let s = 0; for (let v = 0; v < k; v++) { const y = j * stride + v - pad; if (y < 0 || y >= h) continue; for (let u = 0; u < k; u++) { const x = i * stride + u - pad; if (x >= 0 && x < w) s += K[v * k + u] * X[y * w + x]; } } o[j * W + i] = s; }
    return { X: o, w: W, h: H };
  }

  /* ---------- trained networks ---------- */
  const bytes = s => (typeof atob === 'function' ? Uint8Array.from(atob(s), c => c.charCodeAt(0)) : new Uint8Array(Buffer.from(s, 'base64'))), kept = {}, once = (k, f) => kept[k] || (kept[k] = f());
  const net = name => once('net ' + name, () => PICS.nets[name].map(l => ({ ...l, W: Float64Array.from(new Int8Array(bytes(l.w).buffer), v => v * l.scale) })));
  function layer(X, n, w, h, L) {      // n channels in, L.out channels out, same size, then the ReLU
    const k = L.k, p = (k - 1) / 2, o = Array.from({ length: L.out }, () => new Float64Array(w * h));
    o.forEach((Z, c) => { Z.fill(L.b[c]); for (let a = 0; a < n; a++) { const from = X[a]; for (let v = 0; v < k; v++) for (let u = 0; u < k; u++) { const q = L.W[((c * n + a) * k + v) * k + u], dy = v - p, dx = u - p; for (let y = max(0, -dy); y < min(h, h - dy); y++) for (let x = max(0, -dx), e = min(w, w - dx); x < e; x++) Z[y * w + x] += q * from[(y + dy) * w + x + dx]; } } for (let i = 0; i < Z.length; i++) if (Z[i] < 0) Z[i] = 0; });
    return o;
  }
  const pool = (X, w, h) => X.map(Z => { const W = w >> 1, H = h >> 1, o = new Float64Array(W * H); for (let j = 0; j < H; j++) for (let i = 0; i < W; i++) o[j * W + i] = max(Z[2 * j * w + 2 * i], Z[2 * j * w + 2 * i + 1], Z[(2 * j + 1) * w + 2 * i], Z[(2 * j + 1) * w + 2 * i + 1]); return o; });
  const soft = z => { const m = max(...z), e = z.map(v => exp(v - m)), s = e.reduce((a, b) => a + b, 0); return e.map(v => v / s); };
  function run(name, img) {
    let X = [img], w = S, h = S; const maps = []; const last = net(name).length - 1;
    net(name).forEach((L, i) => {
      if (L.k) { X = layer(X, X.length, w, h, L); maps.push(X); if (L.pool) { X = pool(X, w, h); w >>= 1; h >>= 1; } if (L.top) X = [Float64Array.from(X, Z => Z.reduce((a, b) => max(a, b), 0))]; return; }
      const x = X.length > 1 ? (() => { const o = new Float64Array(X.length * w * h); X.forEach((Z, c) => o.set(Z, c * w * h)); return o; })() : X[0], n = x.length;
      X = [Float64Array.from({ length: L.out }, (_, r) => { let s = L.b[r]; for (let j = 0; j < n; j++) s += L.W[r * n + j] * x[j]; return i < last ? max(0, s) : s; })];
    });
    const z = Array.from(X[0]), p = soft(z); return { z, p, best: p.indexOf(max(...p)), maps };
  }
  const weights = name => net(name).reduce((s, l) => s + l.W.length + l.b.length, 0);

  /* ---------- images of 28 x 28 ---------- */
  const digit = i => once('digit ' + i, () => Float64Array.from(bytes(PICS.digits[i].x), v => v / 255));
  const photo = () => once('photo', () => Float64Array.from(bytes(PICS.shock.x), v => v / 255));
  const look = (X, x, y) => { const i = floor(x), j = floor(y), a = x - i, b = y - j, g = (i, j) => (i < 0 || j < 0 || i >= S || j >= S ? 0 : X[j * S + i]); return (1 - a) * (1 - b) * g(i, j) + a * (1 - b) * g(i + 1, j) + (1 - a) * b * g(i, j + 1) + a * b * g(i + 1, j + 1); };      // between the pixels
  const warp = (X, from) => { const o = new Float64Array(S * S); for (let j = 0; j < S; j++) for (let i = 0; i < S; i++) o[j * S + i] = look(X, ...from(i, j)); return o; }, C = (S - 1) / 2;
  function move(X, dx, dy, deg = 0) { if (!dx && !dy && !deg) return X; const c = cos(deg * PI / 180), s = sin(deg * PI / 180); return warp(X, (i, j) => { const x = i - C - dx, y = j - C - dy; return [C + c * x + s * y, C - s * x + c * y]; }); }      // deg > 0 turns clockwise
  // the way MNIST was made: the digit fills a box of 20 x 20, and its center of mass is the center of the image
  function fit(X) {
    let a = S, b = -1, c = S, d = -1; for (let j = 0; j < S; j++) for (let i = 0; i < S; i++) if (X[j * S + i] > 0.2) { a = min(a, i); b = max(b, i); c = min(c, j); d = max(d, j); } if (b < 0) return X;
    const k = max(b - a + 1, d - c + 1) / 20, mx = (a + b) / 2, my = (c + d) / 2, mean = (x, y) => { if (k <= 1.3) return look(X, x, y); let s = 0; for (let q = 0; q < 9; q++) s += look(X, x + (q % 3 - 1) * k / 3, y + (floor(q / 3) - 1) * k / 3); return s / 9; }, o = new Float64Array(S * S); for (let j = 0; j < S; j++) for (let i = 0; i < S; i++) o[j * S + i] = mean(mx + k * (i - C), my + k * (j - C));
    let m = 0, sx = 0, sy = 0; o.forEach((v, q) => { m += v; sx += v * (q % S); sy += v * floor(q / S); }); return move(o, round(C - sx / m), round(C - sy / m));
  }
  // a drawing: points on half pixels, 0 to 55, two letters each
  const ABC = 'ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123', point = (x, y) => ABC[max(0, min(55, round(2 * x)))] + ABC[max(0, min(55, round(2 * y)))];
  const strokes = t => t.split('-').map(s => (s.match(/../g) || []).map(q => [ABC.indexOf(q[0]) / 2, ABC.indexOf(q[1]) / 2])).filter(l => l.length);
  function ink(t, r = 1.25) {
    const o = new Float64Array(S * S); strokes(t).forEach(l => l.forEach((q, n) => { const p = l[max(0, n - 1)], ux = q[0] - p[0], uy = q[1] - p[1], L = ux * ux + uy * uy; for (let j = max(0, floor(min(p[1], q[1]) - 3)); j < min(S, max(p[1], q[1]) + 4); j++) for (let i = max(0, floor(min(p[0], q[0]) - 3)); i < min(S, max(p[0], q[0]) + 4); i++) { const s = L ? max(0, min(1, ((i - p[0]) * ux + (j - p[1]) * uy) / L)) : 0, d = hypot(i - p[0] - s * ux, j - p[1] - s * uy); o[j * S + i] = max(o[j * S + i], max(0, min(1, r + 0.5 - d))); } })); return o;
  }

  /* ---------- a filter from data: the vorticity of a wake ---------- */
  const NX = 81, NY = 33, H = 0.125, wake = t => { const q = Float64Array.from(WAKE.mean), a = WAKE.at(t); for (let i = 0; i < q.length; i++) q[i] += a[i]; return q; };      // u and v in turn, rows from y = -2 up
  const curl = q => { const o = new Float64Array(NX * NY).fill(NaN); for (let j = 1; j < NY - 1; j++) for (let i = 1; i < NX - 1; i++) { const g = (i, j, c) => q[2 * (j * NX + i) + c]; o[j * NX + i] = (g(i + 1, j, 1) - g(i - 1, j, 1) - g(i, j + 1, 0) + g(i, j - 1, 0)) / (2 * H); } return o; };
  const spoil = (q, s, N) => q.map(v => v + s * N()), T = 1 / 0.16751, TRAIN = Array.from({ length: 8 }, (_, i) => i * T / 8), TEST = Array.from({ length: 4 }, (_, i) => (i + 0.5) * T / 4 + 0.3);
  const patch = (q, i, j, r) => { const o = new Float64Array(2 * (2 * r + 1) ** 2); let n = 0; for (let c = 0; c < 2; c++) for (let y = j - r; y <= j + r; y++) for (let x = i - r; x <= i + r; x++) o[n++] = q[2 * (y * NX + x) + c]; return o; };      // all u, then all v, rows from below
  const use = (W, q, r) => { const o = new Float64Array(NX * NY).fill(NaN); for (let j = r; j < NY - r; j++) for (let i = r; i < NX - r; i++) o[j * NX + i] = NU.dot(W, patch(q, i, j, r)); return o; };
  // the filter is fitted for 1 <= x < 5 and tested for 5 <= x < 9 at other times; the readings have the noise s, the wanted vorticity has none
  const learn = (k, s) => once(`learn ${k} ${s}`, () => {
    const r = (k - 1) / 2, n = 2 * k * k, N = NU.normal(5), A = Array.from({ length: n }, () => new Float64Array(n)), b = new Float64Array(n); let m = 0;
    TRAIN.forEach(t => { const q = wake(t), w = curl(q), d = s ? spoil(q, s, N) : q; for (let j = 3; j < NY - 3; j++) for (let i = 16; i < 48; i++) { const p = patch(d, i, j, r), y = w[j * NX + i]; m++; for (let a = 0; a < n; a++) { const v = p[a], R = A[a]; b[a] += v * y; for (let c = 0; c <= a; c++) R[c] += v * p[c]; } } });
    let tr = 0; for (let a = 0; a < n; a++) { tr += A[a][a]; for (let c = a + 1; c < n; c++) A[a][c] = A[c][a]; } for (let a = 0; a < n; a++) A[a][a] += 1e-12 * tr;
    const W = NU.cholSolve(NU.chol(A), b); let e = 0, f = 0, z = 0; TEST.forEach(t => { const q = wake(t), w = curl(q), d = s ? spoil(q, s, N) : q, c = curl(d); for (let j = 3; j < NY - 3; j++) for (let i = 48; i < 78; i++) { const y = w[j * NX + i]; z += y * y; e += (NU.dot(W, patch(d, i, j, r)) - y) ** 2; f += (c[j * NX + i] - y) ** 2; } });
    return { W, k, n, m, error: sqrt(e / z), central: sqrt(f / z), size: sqrt(z / 4 / 30 / (NY - 6)) };
  });
  return { S, size, sees, filter, net, run, soft, weights, digit, photo, move, fit, ink, strokes, point, ABC, wake, curl, spoil, learn, use, NX, NY, H, T };
})();
if (typeof module !== 'undefined') module.exports = CONV;
