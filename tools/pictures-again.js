/* The three networks that read digits, calculated again for check-numbers and check-playgrounds. Not from the image forward with loops over the filters, but each value of a map by itself:
   its patch is cut out of the padded image and multiplied with the weights, which are read here from the text in pictures.js.
     run(name, X) -> { z, p, best }     X: 784 values
     moved(X, dx, dy, deg)              the image moved and turned: each pixel gives its value to the places around its new one, or for turns is read back at the old place
     sketch(points)                     a line drawn with a round pen, by its distance from many points along it */
const PICS = require('../src/shared/pictures.js'), take = (s, scale) => { const b = Buffer.from(s, 'base64'); return Array.from({ length: b.length }, (_, i) => b.readInt8(i) * scale); };
function run(name, X) {
  let maps = [Array.from({ length: 28 }, (_, r) => Array.from(X.slice(28 * r, 28 * r + 28)))], flat = null; const L = PICS.nets[name];
  L.forEach((l, q) => {
    const w = take(l.w, l.scale);
    if (l.k) {
      const k = l.k, p = (k - 1) / 2, n = maps[0].length, Cin = maps.length, wide = maps.map(M => Array.from({ length: n + 2 * p }, (_, r) => Array.from({ length: n + 2 * p }, (_, c) => (M[r - p] || [])[c - p] || 0)));
      maps = l.b.map((b, o) => { const K = w.slice(o * Cin * k * k, (o + 1) * Cin * k * k); return Array.from({ length: n }, (_, r) => Array.from({ length: n }, (_, c) => { const patch = wide.flatMap(M => M.slice(r, r + k).flatMap(z => z.slice(c, c + k))); return Math.max(0, patch.reduce((s, v, i) => s + v * K[i], b)); })); });
      if (l.pool) maps = maps.map(M => M.filter((_, r) => r % 2 === 0).map((_, r) => M[0].filter((_, c) => c % 2 === 0).map((_, c) => Math.max(...[0, 1].flatMap(i => [0, 1].map(j => M[2 * r + i][2 * c + j]))))));
      if (l.top) flat = maps.map(M => Math.max(...M.flat()));
      return;
    }
    const x = flat || maps.flat(2); flat = l.b.map((b, u) => w.slice(u * x.length, (u + 1) * x.length).reduce((s, v, i) => s + v * x[i], b)); if (q < L.length - 1) flat = flat.map(v => Math.max(0, v));
  });
  const all = flat.map(z => 1 / flat.reduce((s, y) => s + Math.exp(y - z), 0)); return { z: flat, p: all, best: all.indexOf(Math.max(...all)) };
}
function moved(X, dx, dy, deg = 0) {
  const o = new Array(784).fill(0), a = deg * Math.PI / 180; if (!deg) { X.forEach((v, i) => { const r = Math.floor(i / 28) + dy, c = i % 28 + dx; if (r >= 0 && c >= 0 && r < 28 && c < 28) o[28 * r + c] = v; }); return o; }
  const tent = d => Math.max(0, 1 - Math.abs(d)); for (let i = 0; i < 784; i++) { const c = i % 28 - 13.5 - dx, r = Math.floor(i / 28) - 13.5 - dy, x = 13.5 + Math.hypot(c, r) * Math.cos(Math.atan2(r, c) - a), y = 13.5 + Math.hypot(c, r) * Math.sin(Math.atan2(r, c) - a); X.forEach((v, q) => { if (v) o[i] += v * tent(q % 28 - x) * tent(Math.floor(q / 28) - y); }); } return o;
}
const sketch = lines => Array.from({ length: 784 }, (_, i) => { const x = i % 28, y = Math.floor(i / 28); let d = 99; for (const l of lines) for (let q = 0; q < l.length; q++) { const [a, b] = [l[Math.max(0, q - 1)], l[q]]; for (let s = 0; s <= 200; s++) d = Math.min(d, Math.hypot(a[0] + (b[0] - a[0]) * s / 200 - x, a[1] + (b[1] - a[1]) * s / 200 - y)); } return Math.max(0, Math.min(1, 1.75 - d)); });
module.exports = { run, moved, sketch, digit: i => Array.from(Buffer.from(PICS.digits[i].x, 'base64'), v => v / 255), label: i => PICS.digits[i].d };
