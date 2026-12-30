/* Playgrounds: the figure engine. A playground is a figure of 1600 x 900 units (y down) made anew from its values each time one
   changes; shared/playground.js puts it on the page as SVG. The engine and the first six playgrounds come from Slide Writer
   (github.com/kursatkara/slide-writer, js/aero.js and js/play.js), by the same author; the gas dynamics here is that of
   core.js and quasi1d.js with gamma = 1.4, so tools/check-tables.js covers it.

   A figure is a list of marks:
     { pts, c, w, dash, fill, area }   a line through points; area = only its inside, in a flat color; c = a token of style.css or a CSS color
     { arrow: [from, to], c, w }       { x, y, text, size, c }

   Play.add({ id, params, play, make }) registers a playground. params: num(name, label, value, lo, hi, step, [slider lo, hi, step]),
   { name, label, v, of: [...] } for a choice, { name, label, v: true } for a switch, hidden: true for what has no control.
   make(f, v) draws on the Fig f with the values v and returns a sentence about the result. It throws an Error with
   theory = true where the theory has no answer. play:
     about    one sentence on what can be done
     steps    questions: { name, ask, pick, right, wrong, from, set, then, vs }; pick = the guesses, right = the number of the right one,
              wrong = { number: words }, the reply to each other guess: when it would be right, or which idea leads to it. The words of then follow it,
              from = the values it begins with, set = the values that show the answer, vs = true to keep the first values as case A
     draw     curves that the reader draws before seeing them: { name, ask, set, x, y, up, curve, given, look, then }; set = the values of the case, so that the
              figure shows the same curve afterward, x and y = [from, to, name with unit, ticks], where a tick is a number or [number, text] and from may be the larger
              one, up = true when x is a height and runs upward, curve(v) = [[x, y], ...] from the model, with rising x and all inside the axes,
              given = [[x, text, side, up or down]] the points that are shown beforehand, look = two or three sentences { say, ok(g, t) } that are true for
              the computed curve; ok() tests the drawing g (at(x), max, maxAt, min, minAt, mean(a, b); t = the same of the computed curve),
              generously, since nobody draws to scale, then = the explanation, words or (t, v) => words with computed numbers; before(v) = a curve that is shown at the start, dashed
     lesson   the steps of the tutorial: { say, set, from, vs }
     runs     what the buttons play: { name, path(v) } gives [{ set, s }], values to go to and in how many seconds
     glide    the only values that a question or the tutorial changes little by little; the others are then set at once
     carry    (v, was) => v, for what depends on the values before, such as whether a tunnel has started
     still    true when there are no moving tracers
     path     (v, set) => [{ set, s }], how a question or the tutorial goes from the values v to the values set, in place of glide
     parts    the name of the number that is the strength of the chosen part, when the reader can add parts (f.parts)
     challenge  goals to reach: { ask, given, from, goals, hint, solution, then }; ask = the task in words, given = the names of the values that stay as they
              are, from = the values it begins with, where they differ from the first ones, goals(v, f) => [{ say, is, ok }] = each goal, the present
              value as text, and whether it is reached (from the numbers in f.out, never from the printed ones), hint = one step toward the method,
              solution = [set, ...], values to go to one after the other, then = the explanation. The goals are not reached at the beginning
              and are reached with the solution; tools/check-playgrounds.js tests both
   limits: [{ when(v, f), say }] beside params holds the warnings that depend on the state. when() sees the values and the Fig after make(),
   so make() may leave results in f.out for it. say is a text or (v, f) => text. The page shows them under the result, and warn in the result
   of build() holds them. src/playgrounds/text.json holds what the model line leaves out and what the results were compared with.
   and make() may set
     f.flow = { at(x, y), inlet: [x, top, bottom], out }   the velocity in units per second, for the moving tracers; null outside the
              flow. With box: [x0, y0, x1, y1] instead of inlet and out they start anywhere in it and live a few seconds
     f.handles = [{ name, x, y, to(x, y) }]      points to drag: to() gives the new value of the parameter,
              or an object with the new values of several. Everything that it changes needs a visible control
     f.pad = { x, y, w, h, down(x, y, v), move(x, y, v) }   a sheet to draw on: down() gives the new values where a stroke begins, move() where it goes on; v = the values just before. The drawing is a text in a
              hidden parameter with drawn: true, see CONV.ink in conv.js
     f.fields = [{ name, label, value, lo, hi, step, set(x) }]   number fields for what has no control of its own, such as the place of a point
              that is dragged; name is that of the hidden parameter, and the rest is taken from it unless given
              tap = the values that a click on it sets, on = true for the chosen one
     f.parts = { title, add, over, full, fullSays, list, none, items }     parts that the reader adds, chooses in the figure and deletes. add = [{ name, to(at) }]: the
              new values, at the point at or at a free place; over(x, y) = whether a part can be there; full = no more can be added; items = [{ name, says, where,
              label, on, at, value, lo, hi, step, set(x), pick, remove }] = each part, its strength as text and as a number, its place, and the values that choose or delete it
     f.fact(name, value)     a result for the table under the figure; rows() does it for its lines, and terms() keeps the model line
     f.tip = (x, y) => ({ title, tex, say, at })  the equation behind a point of the figure, with its numbers; null for nothing.
              shared/texmath.js sets tex, and knows the commands listed there
     f.save(name, label, cols, rows, about)     a table that the reader can save as a CSV file, besides the settings and results that every playground
              offers by itself: label = the text of the button, cols = the names of the columns with their units (u_m_s, T_K; none for a ratio, as in x_over_c),
              rows() = the numbers, one list for each row, about = a sentence or a list of them on symbols and signs, where the names do not say it.
              The file is <id>-<name>.csv. The name of the playground, the values of the case, the model line and the address of the case stand at the top,
              each after a #. Values are written with eight figures. A curve belongs in it as it is calculated, not as it is cut at the limits of an axis
     f.data = [{ name, label, file, about, cols, rows }]   the same where a playground writes its own file name and first lines
     v.ref = the values of a second case, drawn in gray behind the one of v, with v.tag = 'A' or 'B' for the one of v

   Scales and limits (the block "keys and limits" below); tools/check-playgrounds.js asks for them:
     f.colorKey(x, y, colors, labels, { w, h, title })   the colors of a field, from low to high, as a bar with its upper left corner at (x, y).
              labels = [[i, text], ...] stand above it; i counts the borders between the colors from 0, and i + 0.5 is the middle of color i.
              The title, quantity and unit, stands to its left. Every filled field needs a key with at least three labels
     f.machKey(x, y)     the same for the colors that tint() gives to a Mach number
     f.arrowKey(x, y, length, text, o)     an arrow as long as the text says, such as '1 m/s'. Every set of arrows needs one, and one scale.
              o = the look of these arrows; up: 1 for an upright one, up: -1 for one that points down
     f.steps(most, room, [a, b, c])        for quantities of very different size: { unit, k }, the first of the units a, b, c with which `most` fits
              in the length `room`; k = length for 1. The scale then changes in a few steps, and the key says it
     f.heads(points, o, [0.2, 0.7])        heads on a closed loop, at these parts of its length, that show its direction
     f.within(P, points, lo, hi, o, say)   a curve through values, cut at the limits lo and hi of the axes P. Where it leaves them there is an arrowhead,
              and at the farthest value say(y) as text. Never cut a curve to a flat line at a limit
     f.beyond(p, up, text, o)              such an arrowhead by itself at the point p of a limit, for a single value */
const Play = (function () {
  const { sin, cos, tan, asin, atan, atan2, sqrt, abs, PI, log, hypot, min, max } = Math;
  const G = 1.4, rad = d => d * PI / 180, deg = r => r * 180 / PI;
  // Colors of the figures: names of the tokens in style.css
  const K = 'ink', BLUE = 'exp', RED = 'comp', GREEN = 'stream', ORANGE = 'accent', GRAY = 'mach';
  const no = m => { throw new Error(m); }, beyond = m => { throw Object.assign(new Error(m), { theory: true }); };
  const range = (n, f) => Array.from({ length: n }, (_, i) => f(i));
  const fx = (v, d) => (abs(v) < 0.5 * 10 ** -d ? 0 : v).toFixed(d).replace('-', '−');
  function solve(f, a, b) {            // the root between a and b, by bisection
    let fa = f(a); for (let i = 0; i < 80; i++) { const m = (a + b) / 2, v = f(m); if ((v > 0) === (fa > 0)) { a = m; fa = v; } else b = m; }
    return (a + b) / 2;
  }

  /* ---------- gas dynamics: core.js and quasi1d.js for gamma = 1.4, angles in radians ---------- */
  const T0 = M => T0T(M, G), p0 = M => p0p(M, G);                                                  // total to static
  const areaRatio = M => AoAs(M, G), machOf = (A, sup) => Mfromarea(A, G, sup);                    // A/A*
  const pShock = Mn => nsFromMn(Mn, G).p21, mShock = Mn => nsFromMn(Mn, G).Mn2, p0Shock = Mn => nsFromMn(Mn, G).p0r;
  const turnOf = (M, b) => thetaOf(M, b, G), mu = M => asin(1 / M), betaOf = M => betaMax(M, G), nuOf = M => nu(M, G);
  function shock(M, th) {              // the weak oblique shock: { b, M, p, p0 }, p = p2/p1; null when it is detached or the flow is subsonic
    if (M <= 1) return null; if (th < 1e-9) return { b: mu(M), M, p: 1, p0: 1 };
    const w = oblique(M, th, G, false); return w.type === 'shock' ? { b: w.beta, M: w.M2, p: w.p21, p0: w.p0r } : null;
  }
  function fan(M, th) {                // Prandtl-Meyer expansion through th
    const w = pm(M, th, G); return w.type === 'exp' && w.nu2 < numax(G) - 0.02 ? { M: w.M2, p: w.p21, p0: 1 } : null;
  }
  const wave = (M, th) => (th >= 0 ? shock(M, th) : fan(M, -th));     // th > 0 turns the flow into itself
  const needFan = (M, th) => fan(M, th) || beyond('The flow cannot expand through such a large angle.');

  /* Shock-expansion theory for a diamond (half angle e; e = 0 is a flat plate) at angle of attack a. */
  function diamond(M, a, e) {
    const one = (th, name) => { const w = wave(M, th) || (th > 0 ? beyond(`The shock on the ${name} side is detached. Raise the Mach number or lower the angles.`) : beyond('The expansion is too strong.')); return w; };
    const f1 = one(e - a, 'upper'), f3 = one(e + a, 'lower');
    if (min(f1.M, f3.M) <= 1.0001) beyond('The flow behind the shock is subsonic, so shock-expansion theory does not apply.');
    const e2 = needFan(f1.M, 2 * e), e4 = needFan(f3.M, 2 * e);
    const f2 = { M: e2.M, p: f1.p * e2.p }, f4 = { M: e4.M, p: f3.p * e4.p };
    // Behind the trailing edge both sides have one direction, d (up is positive), and one pressure.
    const up = -a - e, lo = -a + e;    // directions of the rear faces
    const pu = d => { const w = wave(f2.M, d - up); return w ? f2.p * w.p : Infinity; }, pl = d => { const w = wave(f4.M, lo - d); return w ? f4.p * w.p : Infinity; };
    const d = solve(x => { const u = pu(x), l = pl(x); return u === Infinity ? 1 : l === Infinity ? -1 : u - l; }, -0.8, 0.8);
    if (!(abs(pu(d) - pl(d)) < 1e-6 * (pu(d) + pl(d)))) beyond('The shock at the trailing edge is detached. Raise the Mach number or lower the angles.');
    const t = tan(e), q = G / 2 * M * M;
    const cn = ((f3.p - f1.p) + (f4.p - f2.p)) / 2 / q, ca = (f1.p + f3.p - f2.p - f4.p) * t / 2 / q;
    return { f: [f1, f2, f3, f4], d, up, lo, cp: [f1, f2, f3, f4].map(v => (v.p - 1) / q), cl: cn * cos(a) - ca * sin(a), cd: cn * sin(a) + ca * cos(a) };
  }

  /* ---------- airfoils ---------- */
  // NACA 5-digit camber lines at a design lift coefficient of 0.3 (Jacobs and Pinkerton): [m, k1, k2/k1], by the second and third digits
  const FIVE = { 10: [0.058, 361.4], 20: [0.126, 51.64], 30: [0.2025, 15.957], 40: [0.29, 6.643], 50: [0.391, 3.23], 21: [0.13, 51.99, 0.000764], 31: [0.217, 15.793, 0.00677], 41: [0.318, 6.52, 0.0303], 51: [0.441, 3.191, 0.1355] };
  function camber(code) {              // [height, slope] of the camber line, as functions of x
    if (code.length === 4) {
      const m = +code[0] / 100, p = +code[1] / 10;
      if (!m) return [() => 0, () => 0];
      if (!p) no('A cambered airfoil needs a camber position: the second digit cannot be 0.');
      return [x => (x < p ? m / (p * p) * (2 * p * x - x * x) : m / ((1 - p) ** 2) * (1 - 2 * p + 2 * p * x - x * x)), x => (x < p ? 2 * m / (p * p) * (p - x) : 2 * m / ((1 - p) ** 2) * (p - x))];
    }
    const c = FIVE[+code.slice(1, 3)]; if (!c || !+code[0]) no('This five-digit number is not in the series. The first digit is 1 to 9, and the next two are 10, 20, 30, 40 or 50, or 21, 31, 41 or 51 for a reflexed camber line. Example: 23012.');
    const [m, k1, q] = c, k = k1 / 6 * +code[0] / 2, z = q ? q * (1 - m) ** 3 : 0;
    if (q) return [x => k * ((x < m ? 1 : q) * (x - m) ** 3 - z * x - m ** 3 * x + m ** 3), x => k * ((x < m ? 3 : 3 * q) * (x - m) ** 2 - z - m ** 3)];
    return [x => (x < m ? k * (x ** 3 - 3 * m * x * x + m * m * (3 - m) * x) : k * m ** 3 * (1 - x)), x => (x < m ? k * (3 * x * x - 6 * m * x + m * m * (3 - m)) : -k * m ** 3)];
  }
  function naca(code) {
    if (!/^\d{4,5}$/.test(code)) no('Type a NACA number with four or five digits, such as 2412 or 23012.');
    const t = +code.slice(-2) / 100; if (t < 0.01 || t > 0.4) no('Choose a thickness, the last two digits, from 01 to 40.');
    const [yc, dy] = camber(code), yt = x => 5 * t * (0.2969 * sqrt(x) - 0.126 * x - 0.3516 * x * x + 0.2843 * x ** 3 - 0.1036 * x ** 4);
    const side = (x, s) => { const a = atan(dy(x)); return [x - s * yt(x) * sin(a), yc(x) + s * yt(x) * cos(a)]; };
    // from the trailing edge along the lower side to the nose and back along the upper side
    const outline = n => { const X = range(n / 2 + 1, i => (1 + cos(2 * PI * i / n)) / 2); return [...X.map(x => side(x, -1)), ...X.slice(0, -1).reverse().map(x => side(x, 1))]; };
    return about({ label: 'NACA ' + code, yc, side, outline, t, tx: 0.3 });
  }
  function about(n) {                  // the largest camber and where it is
    n.m = 0; n.p = 0; for (let i = 1; i < 400; i++) { const y = n.yc(i / 400); if (abs(y) > abs(n.m)) { n.m = y; n.p = i / 400; } }
    if (abs(n.m) < 2e-4) n.m = 0;
    return n;
  }

  const foil = naca;
  /* The panel strengths are linear in the free stream, so an airfoil is solved once, for a stream along x and one along y.
     Any angle of attack is then a sum of the two, which is quick enough to follow a slider. */
  const cache = {}, bases = {};
  const few = (o, n) => { const k = Object.keys(o); if (k.length > n) delete o[k[0]]; };
  function basis(airfoil) {
    const N = airfoil.panels || 140, P = airfoil.outline(N), X = P.map(q => q[0]), Y = P.map(q => q[1]), mid = [];
    for (let j = 0; j < N; j++) { const dx = X[j + 1] - X[j], dy = Y[j + 1] - Y[j], th = atan2(dy, dx); mid.push({ x: (X[j] + X[j + 1]) / 2, y: (Y[j] + Y[j + 1]) / 2, s: hypot(dx, dy), th, c: cos(th), n: sin(th), c2: cos(2 * th), n2: sin(2 * th) }); }
    // influence of panel j on a point (x, y), on the direction th: [n1, n2, t1, t2] for the strengths at its two ends
    const act = (x, y, th, j) => {
      const { s: S, th: tj } = mid[j], dx = x - X[j], dy = y - Y[j];
      const A = -dx * cos(tj) - dy * sin(tj), B = dx * dx + dy * dy, C = sin(th - tj), D = cos(th - tj), E = dx * sin(tj) - dy * cos(tj);
      const F = log(1 + S * (S + 2 * A) / B), g = atan2(E * S, B + A * S), P1 = dx * sin(th - 2 * tj) + dy * cos(th - 2 * tj), Q = dx * cos(th - 2 * tj) - dy * sin(th - 2 * tj);
      const n2 = D + 0.5 * Q * F / S - (A * C + D * E) * g / S, t2 = C + 0.5 * P1 * F / S + (A * D - C * E) * g / S;
      return [0.5 * D * F + C * g - n2, n2, 0.5 * C * F - D * g - t2, t2];
    };
    const M = range(N + 1, () => new Float64Array(N + 3)), T = range(N, () => new Float64Array(N + 1));
    for (let i = 0; i < N; i++) {
      for (let j = 0; j < N; j++) { const v = i === j ? [-1, 1, PI / 2, PI / 2] : act(mid[i].x, mid[i].y, mid[i].th, j); M[i][j] += v[0]; M[i][j + 1] += v[1]; T[i][j] += v[2]; T[i][j + 1] += v[3]; }
      M[i][N + 1] = mid[i].n; M[i][N + 2] = -mid[i].c;
    }
    M[N][0] = M[N][N] = 1;             // Kutta condition
    for (let c = 0; c <= N; c++) {     // Gauss elimination with pivoting
      let b = c; for (let r = c + 1; r <= N; r++) if (abs(M[r][c]) > abs(M[b][c])) b = r;
      [M[c], M[b]] = [M[b], M[c]];
      for (let r = c + 1; r <= N; r++) { const f = M[r][c] / M[c][c]; if (f) for (let k = c; k <= N + 2; k++) M[r][k] -= f * M[c][k]; }
    }
    const G = [1, 2].map(m => {        // the strengths for each stream
      const g = new Float64Array(N + 1);
      for (let r = N; r >= 0; r--) { let s = M[r][N + m]; for (let k = r + 1; k <= N; k++) s -= M[r][k] * g[k]; g[r] = s / M[r][r]; }
      return g;
    });
    const V = G.map((g, m) => mid.map((q, i) => { let v = m ? q.n : q.c; for (let j = 0; j <= N; j++) v += T[i][j] * g[j]; return v; }));   // along each panel
    return { N, P, X, Y, mid, G, V };
  }
  function panels(code, alpha, given) {   // alpha in radians
    const key = code + '|' + alpha; if (!given && cache[key]) return cache[key];
    let b = !given && bases[code]; if (given) b = given.base; if (!b) { b = basis(given || foil(code)); if (given) given.base = b; else { bases[code] = b; few(bases, 12); } }
    const { N, X, Y, mid, G, V } = b, ca = cos(alpha), sa = sin(alpha), g = G[0].map((q, j) => q * ca + G[1][j] * sa);
    const pts = mid.map((m, i) => { const v = V[0][i] * ca + V[1][i] * sa; return { x: m.x, y: m.y, th: m.th, s: m.s, cp: 1 - v * v, up: i >= N / 2 }; });
    let cx = 0, cy = 0; pts.forEach(q => { cx += q.cp * q.s * sin(q.th); cy -= q.cp * q.s * cos(q.th); });
    let gam = 0; mid.forEach((m, j) => { gam += (g[j] + g[j + 1]) / 2 * m.s; });
    const at = (x, y) => {             // the velocity at a point: act() for th = 0 and th = 90 degrees, tangential parts only
      let u = ca, v = sa;
      for (let j = 0; j < N; j++) {
        const { s: S, c, n, c2, n2 } = mid[j], dx = x - X[j], dy = y - Y[j], A = -dx * c - dy * n, B = dx * dx + dy * dy, E = dx * n - dy * c;
        const F = log(1 + S * (S + 2 * A) / B) / 2, h = atan2(E * S, B + A * S), p = dx * c2 + dy * n2, q = dy * c2 - dx * n2;
        const u2 = -n + (q * F + (A * c + n * E) * h) / S, v2 = c + (p * F + (A * n - c * E) * h) / S;
        u += (-n * F - c * h - u2) * g[j] + u2 * g[j + 1]; v += (c * F - n * h - v2) * g[j] + v2 * g[j + 1];
      }
      return [u, v];
    };
    const out = { pts, at, outline: b.P, cl: cy * ca - cx * sa, clGamma: 4 * PI * gam }; if (given) return out;
    cache[key] = out; few(cache, 20); return out;
  }

  /* ---------- drawing ---------- */
  let measure = (t, size) => t.length * size * 0.55;
  class Fig {
    constructor(held) { this.m = []; this.facts = []; this.data = []; this.held = held; this.next = held ? held.slice() : []; }
    save(name, label, cols, rows, about = []) { this.data.push({ name, label, cols, rows, more: [].concat(about) }); return this; }
    fact(name, value, other) { this.facts.push([name, value, other]); return this; }
    // The end of an axis. While values are changed the axis must not follow every step, or the curve would seem to
    // stand still: it then changes only when the curve no longer fits or has become small. held[i] is how far axis i reached before.
    reach(i, x) { if (!this.held) return x; const h = this.held[i]; return (this.next[i] = h != null && h >= x - 1e-9 && x > h / 3 ? h : level(x)); }
    line(pts, o) { if (pts.length > 1) this.m.push({ pts: pts.map(q => [q[0], q[1]]), c: K, w: 4.5, ...o }); return this; }
    arrow(a, b, o) { if (hypot(b[0] - a[0], b[1] - a[1]) > 3) this.m.push({ arrow: [a, b], c: K, w: 4.5, ...o }); return this; }
    double(a, b, o) { const c = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2]; return this.arrow(c, a, o).arrow(c, b, o); }
    dot(p, o) { return this.line(range(13, i => [p[0] + 3.5 * cos(i * PI / 6), p[1] + 3.5 * sin(i * PI / 6)]), { w: 8, ...o }); }
    // text centered on y; at = 0 left, 0.5 centered, 1 right; halo: true keeps it readable over lines. "C_p" and "p_{0,1}" have subscripts.
    text(x, y, t, o = {}) {
      const size = o.size || 30, c = o.c || K, parts = t.split(/(_\{[^}]*\}|_.)/).filter(Boolean).map(s => (s[0] === '_' && s.length > 1 ? { s: s[1] === '{' ? s.slice(2, -1) : s[1], z: size * 0.7, d: size * 0.32 } : { s, z: size, d: 0 }));
      const w = parts.map(p => measure(p.s, p.z)); let at = x - (o.at == null ? 0.5 : o.at) * w.reduce((a, b) => a + b, 0);
      parts.forEach((p, i) => { this.m.push({ x: at, y: y - size * 0.62 + p.d + (size - p.z) * 0.6, text: p.s, size: p.z, c, halo: o.halo }); at += w[i]; });
      return this;
    }
    arc(c, r, a, b, o) { const n = max(8, Math.ceil(abs(b - a) * 18)); return this.line(range(n + 1, i => { const t = a + (b - a) * i / n; return [c[0] + r * cos(t), c[1] - r * sin(t)]; }), { w: 2.5, ...o }); }   // angles counterclockwise
    wall(a, b, o) {                    // a wall from a to b with hatching on its right-hand side, seen along a-b
      const l = hypot(b[0] - a[0], b[1] - a[1]), u = [(b[0] - a[0]) / l, (b[1] - a[1]) / l], n = Math.floor(l / 26), s = o && o.flip ? -1 : 1;
      this.line([a, b], { w: 7 }); const h = [];
      for (let i = 0; i < n; i++) { const p = [a[0] + u[0] * (i + 0.6) * 26, a[1] + u[1] * (i + 0.6) * 26]; h.push([p, [p[0] - u[0] * 14 - s * u[1] * 16, p[1] - u[1] * 14 + s * u[0] * 16]]); }
      h.forEach(q => this.line(q, { w: 2.5, c: GRAY })); return this;
    }
    key(x, y, rows) { rows.forEach(([t, o], i) => this.line([[x, y + i * 40], [x + 56, y + i * 40]], o).text(x + 70, y + i * 40, t, { at: 0, size: 26, c: o.c })); return this; }
    box(p, o) { return this.line([...p, p[0]], { w: 3, dash: 'dash', c: ORANGE, ...o }); }   // a control volume
    // axes with ticks; returns the function from values to slide units
    axes({ x, y, w, h, xr, yr, xt = [], yt = [], xl, yl, dx = 1, dy = 1, zero, grid, base }) {
      const P = (a, b) => [x + (a - xr[0]) / (xr[1] - xr[0]) * w, y + h - (b - yr[0]) / (yr[1] - yr[0]) * h], floor = base == null ? yr[0] : base, y0 = P(0, floor)[1];
      if (grid) { xt.forEach(v => this.line([P(v, yr[0]), P(v, yr[1])], { w: 1.2, c: 'line' })); yt.forEach(v => this.line([P(xr[0], v), P(xr[1], v)], { w: 1.2, c: 'line' })); }
      this.arrow([x, y0], [x + w + 34, y0], { w: 3 }).arrow([x, y + h], [x, y - 34], { w: 3 });
      if (zero) this.line([P(xr[0], 0), P(xr[1], 0)], { w: 2, c: GRAY, dash: 'dash' });
      xt.forEach(v => { const q = P(v, floor); this.line([q, [q[0], q[1] + 9]], { w: 3 }); if (!(base != null && v === xr[0])) this.text(q[0], q[1] + 28, fx(v, dx), { size: 24 }); });
      yt.forEach(v => { const q = P(xr[0], v); this.line([q, [q[0] - 9, q[1]]], { w: 3 }); this.text(q[0] - 16, q[1], fx(v, dy), { size: 24, at: 1 }); });
      if (xl) this.text(x + w + 44, y0, xl, { at: 0 }); if (yl) this.text(x, y - 56, yl);
      P.box = [x, y, w, h]; return P;
    }
  }
  const level = x => { const k = 10 ** Math.floor(Math.log10(x)); return +(k * [1, 1.5, 2, 3, 4, 6, 8, 10].find(m => m * k >= x - 1e-9)).toPrecision(3); };
  const nice = x => { const k = 10 ** Math.floor(Math.log10(x)), m = x / k; return (m <= 1 ? 1 : m <= 2 ? 2 : m <= 5 ? 5 : 10) * k; };
  const ticks = (a, b, st) => range(Math.floor((b - a) / st + 1e-6) + 1, i => +(a + i * st).toFixed(6));
  const cut = (p, step) => p.filter((q, i) => i % step === 0 || i === p.length - 1);
  const poly = (p, c, a, s) => p.map(([x, y]) => [c[0] + s * (x * cos(a) + y * sin(a)), c[1] - s * (y * cos(a) - x * sin(a))]);   // airfoil units, turned nose up by a
  const BODY = { fill: true, w: 5 };
  // Streamlines by a second-order Runge-Kutta march; vel gives [u, v], inside says when to stop.
  function stream(vel, p, end, h, inside) {
    const out = [p]; let q = p;
    for (let i = 0; i < 1500; i++) {
      const a = vel(...q), l = hypot(...a) || 1e-9, m = [q[0] + h / 2 * a[0] / l, q[1] + h / 2 * a[1] / l], b = vel(...m), k = hypot(...b) || 1e-9;
      q = [q[0] + h * b[0] / k, q[1] + h * b[1] / k]; if (inside && inside(...q)) break; out.push(q); if (end(q)) break;
    }
    return out;
  }

  /* ---------- text ---------- */
  // Symbols in running text as HTML: p₀, C_p, Cp, pB, Ae/At, V_∞ and the like get real subscripts
  const DIGIT = { '₀': '0', '₁': '1', '₂': '2', '₃': '3', '₄': '4', '₅': '5', 'ₓ': 'x', 'ₛ': 's', 'ₙ': 'n' }, SUB = t => `<sub>${t}</sub>`;
  const words = t => String(t).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;').replace(/_\{([^}]*)\}|_(\d+|[\wα-ωΑ-Ω∞]+)/g, (m, a, b) => SUB(a || b)).replace(/[₀-₉ₓₛₙ]+(?:,[₀-₉ₓₛₙ]+)*/g, s => SUB([...s].map(c => DIGIT[c] || c).join(''))).replace(/\bV∞/g, 'V<sub>∞</sub>')
    .replace(/\b[Cc][pldf]\b|\bC(?:L|Di?)\b|\bp[Be]\b|\bAe\b|\bAt(?=<sub>)|(?<=\/)At\b|\bc[tr]\b/g, m => m[0] + SUB(m.slice(1))).replace(/<\/sub><sub>/g, '');

  const num = (name, label, v, lo, hi, step, slide) => ({ name, label, v, lo, hi, step, slide });   // slide = [from, to, step] of its slider, where that differs
  const whole = p => ({ ...p, whole: true });      // for a number of things: a typed fraction goes to the nearest step
  const CODE = { name: 'code', label: 'NACA airfoil, 4 or 5 digits', v: '2412', text: true };
  const stalls = v => (abs(v.a) > 12 ? ' At such an angle most real airfoils have stalled, which inviscid theory cannot show.' : '');
  const list = [];

  // One value as a parameter takes it, from a text or a number: { x }, or { say } with the reason why it cannot be used, and then x = the nearest one
  const plain = x => String(x).replace('-', '−'), span = p => `${plain(p.lo)} to ${plain(p.hi)}`;
  function value(p, x) {
    if (p.lo != null) {
      const y = typeof x === 'string' && !x.trim() ? NaN : Number(x); if (!isFinite(y)) return { say: `${p.label}: type a number from ${span(p)}.` };
      const z = min(p.hi, max(p.lo, y)), w = p.whole ? +min(p.hi, p.lo + p.step * Math.round((z - p.lo) / p.step)).toFixed(9) : z;
      return z !== y ? { x: w, say: `${p.label}: the range here is ${span(p)}. It is set to ${plain(w)}.` } : w !== z ? { x: w, say: `${p.label}: only ${p.step === 1 ? 'whole numbers' : `steps of ${p.step}`}. It is set to ${plain(w)}.` } : { x: w };
    }
    if (p.of) { const o = p.of.find(o => String(o) === String(x)); return o !== undefined ? { x: o } : { say: `${p.label}: there is no choice “${x}”.` }; }
    if (p.text) return /^\d{4,5}$/.test(String(x).trim()) ? { x: String(x).trim() } : { say: `${p.label}: type four or five digits.` };
    if (typeof p.v === 'boolean') return x === true || x === '1' ? { x: true } : x === false || x === '0' ? { x: false } : { say: `${p.label}: 0 or 1.` };
    if (p.drawn) return /^[A-Za-z0-3-]{0,1600}$/.test(x) ? { x } : { say: 'The drawing cannot be read.' };
    return typeof x === 'string' && x.length < 40 ? { x } : { say: `${p.label || p.name}: not known.` };
  }

  /* ---------- files with commas ---------- */
  // Text for a file in plain ASCII, which every program reads alike: Greek letters and signs as words, raised and lowered figures as figures
  const GREEK = Object.fromEntries('α alpha β beta γ gamma δ delta ε epsilon ζ zeta η eta θ theta κ kappa λ lambda μ mu ν nu ξ xi π pi ρ rho σ sigma τ tau φ phi χ chi ψ psi ω omega Γ Gamma Δ Delta Θ Theta Λ Lambda Φ Phi Ω Omega'.split(' ').reduce((l, q, i, a) => (i % 2 ? l : [...l, [q, a[i + 1]]]), []));
  const RAISED = '⁰¹²³⁴⁵⁶⁷⁸⁹', LOWERED = '₀₁₂₃₄₅₆₇₈₉', SIGNS = { '−': '-', '–': '-', '’': "'", '‘': "'", '“': '"', '”': '"', '×': 'x', '·': ' ', '…': '...', '∞': 'inf', '√': 'sqrt ', '±': '+-', '≥': '>=', '≤': '<=', 'ₓ': 'x', 'ₛ': 's', 'ₑ': 'e', 'ᵢ': 'i', 'ₙ': 'n', '′': "'", '∂': 'd', 'á': 'a', 'é': 'e', 'ö': 'o', 'ü': 'u', 'ℓ': 'l', 'µ': 'u', '\u00a0': ' ', '\u202f': ' ', '\u2009': ' ' };
  const ascii = t => String(t).replace(/ ?°C/g, ' deg C').replace(/(\d) ?°/g, '$1 degrees').replace(/°/g, 'degrees').replace(/([A-Za-z0-9)]?)([α-ωΑ-Ω])(?=(.?))/g, (m, a, g, b) => a + (a ? ' ' : '') + (GREEK[g] || g) + (/[A-Za-zα-ωΑ-Ω]/.test(b) ? ' ' : ''))
    .replace(/⁻?[⁰¹²³⁴⁵⁶⁷⁸⁹]+|⁺/g, q => (q === '⁺' ? '+' : '^' + [...q].map(c => (c === '⁻' ? '-' : RAISED.indexOf(c))).join(''))).replace(/[₀-₉]/g, c => LOWERED.indexOf(c)).replace(/[^\x20-\x7e]/g, c => SIGNS[c] ?? '?').replace(/ {2,}/g, ' ').trim();
  // A result as the page shows it, taken apart: [number, unit]; a text without one number stays as it is
  function parted(t) {
    const m = String(t).trim().match(/^([−-]?\d[\d,]*(?:[ \u00a0\u202f]\d{3})*(?:\.\d+)?)(?: ?[×x] ?10([⁻⁰¹²³⁴⁵⁶⁷⁸⁹]+))?(?: ?([^\d\s,.±–−/=<>][^\d,±=]*))?$/); if (!m || /^(of|and|to)\b/.test(m[3] || '')) return [String(t).trim(), ''];
    const x = Number(m[1].replace(/[, \u00a0\u202f]/g, '').replace('−', '-')), e = m[2] ? Number(ascii(m[2]).slice(1)) : 0; return [m[1] === '10' && !m[2] && /^[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]/.test(m[3] || '') ? 10 ** Number(ascii(m[3]).slice(1)) : Number(`${x}e${e}`), m[3] && !/^[⁰¹²³⁴⁵⁶⁷⁸⁹⁻]+$/.test(m[3]) ? m[3] : ''];
  }
  const UNIT = /, ((?:10[⁻⁰-⁹¹²³]+ )?(?:%|percent|degrees|Pa|kPa|K|kg|t|N|kN|m|mm|km|s|chords|periods|knots|m\/s|km\/s|rad\/s|m²|m²\/s|kg\/m[²³]|N\/m²|1\/rad|D\/U|per m|m rms)(?: (?:of|per) .+)?)(?: \([^)]*\))?$/;
  const settings = (t, v) => t.params.filter(p => !p.hidden).map(p => { const x = v[p.name], u = p.lo != null && p.label.match(UNIT); return [u ? p.label.replace(', ' + u[1], '') : p.label, typeof x === 'boolean' ? (x ? 'yes' : 'no') : typeof x === 'number' ? Number(x.toPrecision(8)) : x, u ? u[1] : '']; });
  const head = (t, v, f) => [`Playground: ${t.name}`, `Settings: ${settings(t, v).map(([n, x, u]) => `${n} = ${x}${u ? ' ' + u : ''}`).join('; ')}`, ...(f.model ? ['Model: ' + f.model] : [])];
  // The values and results of the case, or of both cases that are compared: one line for each
  function results(t, v, f) {
    const all = v.ref ? [[v.tag, v, f], [v.tag === 'A' ? 'B' : 'A', v.ref, null]].sort((a, b) => (a[0] < b[0] ? -1 : 1)) : [['A', v, f]];
    return { name: 'results', label: 'Settings and results', file: `${t.id}-results`, about: [`Playground: ${t.name}`, ...(f.model ? ['Model: ' + f.model] : []), `The results are rounded as on the page.${v.ref ? ' The address below is that of case ' + v.tag + '.' : ''}`], cols: ['case', 'kind', 'name', 'value', 'unit'],
      rows: () => all.flatMap(([k, v, f]) => { let g = f; if (!g) { g = new Fig(); const w = { ...v }; t.make(g, w); } return [...settings(t, v).map(q => [k, 'setting', ...q]), ...g.facts.map(([n, x]) => [k, 'result', n.trim(), ...parted(x)])]; }) };
  }

  // held: how far the axes reached before, see reach(). Gives the marks, a note, the values used and how far the axes reach now.
  function build(id, values, widthOf, held) {
    if (widthOf) measure = widthOf;
    const t = list.find(x => x.id === id), read = from => {
      const v = {}; t.params.forEach(p => {
        let x = from && from[p.name] != null ? from[p.name] : p.v;
        if (p.lo != null) { x = Number(x); if (!isFinite(x) || x < p.lo || x > p.hi) no(`${p.label} must be from ${p.lo} to ${p.hi}.`.replace(/-/g, '−')); if (p.whole) x = Math.min(p.hi, p.lo + p.step * Math.round((x - p.lo) / p.step)); }
        v[p.name] = typeof x === 'string' ? x.trim() : x;
      }); return v;
    }, v = read(values);
    if (t.play && values && values.ref) { v.ref = read(values.ref); v.tag = values.tag === 'A' ? 'A' : 'B'; }      // a second case, to compare with
    const f = new Fig(held), note = t.make(f, v), warn = (t.limits || []).filter(l => l.when(v, f)).map(l => (typeof l.say === 'function' ? l.say(v, f) : l.say));
    const fields = (f.fields || []).map(q => { const p = t.params.find(p => p.name === q.name); return { lo: p.lo, hi: p.hi, step: p.step, whole: p.whole, value: v[q.name], set: x => ({ [q.name]: x }), ...q }; });
    return { marks: f.m, note, v, held: f.next, flow: f.flow, tip: f.tip, handles: f.handles, facts: f.facts, pad: f.pad, model: f.model, warn, goals: t.play && t.play.challenge ? t.play.challenge.goals(v, f) : [], fields, data: [results(t, v, f), ...f.data.map(d => ({ file: `${id}-${d.name}`, about: [...head(t, v, f), ...(d.more || [])], ...d }))], parts: f.parts };
  }
  // In place of a figure whose values the theory does not cover: a frame as large as the usual figure, with the values and the reason.
  function refuse(id, values, message, widthOf) {
    const t = list.find(x => x.id === id), b = [Infinity, Infinity, -Infinity, -Infinity], f = new Fig(), see = (x, y) => { b[0] = min(b[0], x); b[1] = min(b[1], y); b[2] = max(b[2], x); b[3] = max(b[3], y); };
    build(id, {}, widthOf).marks.forEach(m => (m.pts || m.arrow || [[m.x, m.y], [m.x + measure(m.text, m.size), m.y + m.size]]).forEach(q => see(...q)));
    const x = (b[0] + b[2]) / 2, y = (b[1] + b[3]) / 2, wide = (b[2] - b[0]) * 0.86, lines = [''];
    message.split(' ').forEach(w => { const l = lines[lines.length - 1], n = l ? l + ' ' + w : w; if (l && measure(n, 30) > wide) lines.push(w); else lines[lines.length - 1] = n; });
    const set = t.params.filter(p => p.lo != null).map(p => p.label.replace(', degrees', '') + ' = ' + String(values[p.name] != null ? values[p.name] : p.v).replace('-', '−') + (/degrees/.test(p.label) ? '°' : '')).join(', ');
    f.box([[b[0], b[1]], [b[2], b[1]], [b[2], b[3]], [b[0], b[3]]], { c: GRAY });
    const top = y - (lines.length * 40 + 50) / 2 + 20; f.text(x, top, set, { size: 30 }); lines.forEach((l, i) => f.text(x, top + 56 + i * 40, l, { c: RED }));
    return f.m;
  }
  /* ---------- parts that the playgrounds share ---------- */
  const ease = t => (1 - cos(PI * max(0, min(1, t)))) / 2, slope = (t, l) => (t > 0 && t < 1 ? PI * sin(PI * t) / 2 / l : 0);
  const terms = (f, t) => { f.model = t; return f.text(30, 880, 'Model: ' + t, { at: 0, size: 20, c: 'muted' }); };      // what is left out stays on the figure
  // The table of values, a line every 40 units: [name, value, color]. With a second case there are two columns, A and B.
  const rows = (f, x, y, list, v, other) => {
    const two = !!other, size = two ? 22 : 26, far = x + 460, near = x + 330, mine = !two || v.tag === 'B' ? far : near;
    if (two) f.text(near, y - 36, 'A', { at: 1, size: 26, c: v.tag === 'A' ? BLUE : GRAY }).text(far, y - 36, 'B', { at: 1, size: 26, c: v.tag === 'B' ? BLUE : GRAY });
    list.forEach(([name, value, c], i) => { f.fact(name, value).text(x, y + i * 40, name, { at: 0, size, c: c || K }); f.text(mine, y + i * 40, value, { at: 1, size, c: c || K }); if (two) f.text(mine === far ? near : far, y + i * 40, other[i][1], { at: 1, size, c: GRAY }); });
  };
  const OLD = { c: GRAY, dash: 'dash', w: 3 };             // the lines of the second case
  const tx = String.raw, n = (x, d) => (abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d), sci = x => { const e = Math.floor(Math.log10(abs(x))); return `${n(x / 10 ** e, 2)}\\times10^{${e}}`; };      // numbers for the equations
  const wrap = (f, x, y, words, o) => words.forEach((t, i) => f.text(x, y + i * 34, t, { at: 0, size: 26, ...o }));
  // the color of the flow by its Mach number: blue below 1, orange above
  const mix = (k, from, to) => `color-mix(in srgb, var(--${to}) ${(100 * max(0, min(1, k || 0))).toFixed(1)}%, var(--${from}))`;
  const tint = M => (M <= 1 ? mix(M, 'flow-slow', 'flow-sub') : mix((M - 1) / 3, 'flow-super', 'flow-fast'));

  /* ---------- keys and limits: the scale of colors and arrows, and curves that leave their axes ---------- */
  Object.assign(Fig.prototype, {
    colorKey(x, y, colors, labels, { w = 200, h = 14, title, size = 20 } = {}) {
      const d = w / colors.length; colors.forEach((c, i) => this.m.push({ pts: [[x + i * d, y], [x + (i + 1) * d + 0.4, y], [x + (i + 1) * d + 0.4, y + h], [x + i * d, y + h]], c, w: 0.1, area: true, key: 'color' }));
      this.line([[x, y], [x + w, y], [x + w, y + h], [x, y + h], [x, y]], { c: GRAY, w: 1.5 }); labels.forEach(([i, t]) => { this.text(x + i * d, y - 0.62 * size, t, { size }); this.m[this.m.length - 1].key = 'color'; });
      if (title) this.text(x - 14, y + h / 2, title, { at: 1, size: size + 2 }); return this;
    },
    // the colors of tint(): Mach number 0 to 4
    machKey(x, y, o) { return this.colorKey(x, y, range(16, i => tint((i + 0.5) / 4)), [[0, '0'], [4, '1'], [8, '2'], [16, '4']], { w: 200, title: 'M', ...o }); },
    arrowKey(x, y, length, text, o = {}) {
      const { up, size = 22, ...look } = o; this.m.push({ arrow: up ? [[x, y + up * length / 2], [x, y - up * length / 2]] : [[x, y], [x + length, y]], c: K, w: 4, ...look, key: 'arrow' });
      return this.text(x + (up ? 0 : length) + 14, y, text, { at: 0, size, c: look.c });
    },
    heads(l, o = {}, at = [0.2, 0.7]) {
      const d = [0]; l.forEach((q, i) => { if (i) d.push(d[i - 1] + hypot(q[0] - l[i - 1][0], q[1] - l[i - 1][1])); }); const all = d[d.length - 1], s = 1.2 * 22; if (all < 60) return this;
      at.forEach(k => { const i = max(1, d.findIndex(x => x >= k * all)), j = max(0, d.findIndex(x => x >= d[i] - s * 0.6) - 1), b = l[i], a = l[j], L = hypot(b[0] - a[0], b[1] - a[1]) || 1, u = [(b[0] - a[0]) / L, (b[1] - a[1]) / L]; this.m.push({ pts: [[b[0] + 4 * u[0], b[1] + 4 * u[1]], [b[0] - s * u[0] - 0.4 * s * u[1], b[1] - s * u[1] + 0.4 * s * u[0]], [b[0] - s * u[0] + 0.4 * s * u[1], b[1] - s * u[1] - 0.4 * s * u[0]]], c: ORANGE, w: 0.1, ...o, area: true, key: 'head' }); }); return this;
    },
    steps(most, room, units) { const unit = units.find(u => most <= u * 1.0001) || units[units.length - 1]; return { unit, k: room / unit }; },
    beyond(p, up, text, { c = K, side = 0, size = 20 } = {}) {
      const s = up ? 1 : -1; this.m.push({ pts: [[p[0], p[1] + 2 * s], [p[0] - 9, p[1] + 20 * s], [p[0] + 9, p[1] + 20 * s]], c, w: 0.1, area: true, key: 'limit' });
      if (text) this.text(p[0] + 16 * side, p[1] + (side ? 13 : 34) * s, text, { at: side > 0 ? 0 : side < 0 ? 1 : 0.5, size, c, halo: true }); return this;
    },
    within(P, points, lo, hi, o = {}, say) {
      const l = points.filter(q => !Number.isNaN(q[1])), far = 0.004 * (hi - lo), off = q => (q[1] > hi + far ? 1 : q[1] < lo - far ? -1 : 0), left = [], cross = (a, b, y) => (isFinite(a[1]) && isFinite(b[1]) ? a[0] + (b[0] - a[0]) * (y - a[1]) / (b[1] - a[1]) : isFinite(a[1]) ? a[0] : b[0]);
      let part = [], now = null; const put = () => { this.line(part, o); part = []; };
      l.forEach((q, i) => {
        const s = off(q), p = l[i - 1], was = p ? off(p) : 0, Y = k => (k > 0 ? hi : lo);
        if (p && s !== was) { if (was) { const x = cross(p, q, Y(was)); now.b = x; now = null; part = [P(x, Y(was))]; } if (s) { const x = cross(p, q, Y(s)); part.push(P(x, Y(s))); put(); now = { s, a: x, y: q[1] }; left.push(now); } }
        else if (!p && s) left.push(now = { s, y: q[1] });
        if (s) { if (s * q[1] > s * now.y) now.y = q[1]; } else part.push(P(...q));
      }); put();
      const [x0, x1] = l.length ? [P(l[0][0], hi)[0], P(l[l.length - 1][0], hi)[0]] : [0, 0], box = P.box || [Math.min(x0, x1), 0, Math.abs(x1 - x0), 0];
      const flip = l.length && P(l[0][0], hi)[1] > P(l[0][0], lo)[1]; [1, -1].forEach(s => { const g = left.filter(e => e.s === s), top = g.reduce((a, e) => (!a || s * e.y > s * a.y ? e : a), null);
        g.forEach((e, i) => { if (e !== top && (g.length > 9 && i % Math.ceil(g.length / 9))) return;
          const whole = e.a == null && e.b == null, x = whole ? (l[0][0] + l[l.length - 1][0]) / 2 : e.a == null ? e.b : e.a, p = P(x, s > 0 ? hi : lo), t = e === top && say ? say(e.y) : '', w = t ? 24 + t.length * 11 : 0, right = box[0] + box[2] - p[0], left = p[0] - box[0], go = whole ? 0 : e.a == null ? -1 : 1;
          this.beyond(p, flip ? s < 0 : s > 0, t, { c: o.c, side: whole ? 0 : go > 0 ? (right > w ? 1 : -1) : left > w ? -1 : 1 }); }); });
      return this;
    }
  });

  const kit = { G, nice, K, BLUE, RED, GREEN, ORANGE, GRAY, BODY, rad, deg, range, fx, solve, stream, cut, stalls, num, whole, CODE, T0, p0, ease, slope, terms, rows, OLD, tx, n, sci, wrap, mix, tint, beyond };
  // a table of f.data as the text of a CSV file; a text with a comma or a quotation mark stands in quotation marks
  const cell = x => { if (typeof x === 'number') return isFinite(x) ? String(Number(x.toPrecision(8))) : ''; const t = ascii(x); return /[",]/.test(t) ? `"${t.replace(/"/g, '""')}"` : t; };
  const csv = (d, address) => [...d.about.map(ascii), ...(address ? ['case: ' + address] : []), 'MAE 5020 Data-Driven Methods in Aerospace Engineering, K. Kara, Oklahoma State University. CC BY 4.0'].map(t => '# ' + t).concat(d.cols.join(','), d.rows().map(r => r.map(cell).join(','))).join('\n') + '\n';
  const calc = { foil, shock, fan, nu: nuOf, mu, diamond, panels, machOf, areaRatio, pShock, mShock, p0Shock, turn: turnOf, betaMax: betaOf };
  const ANY = 'Select any part of the figure for the equation behind it.';      // the last sentence of the box above the figure
  return { ANY, kit, calc, list, build, csv, refuse, value, words, add: t => list.push(t) };
})();

/* ---------- airfoils in incompressible flow: NACA 4-digit geometry, thin airfoil theory, a vortex panel method, the Joukowski airfoil ---------- */
/* Lengths are in chords, speeds in units of V∞ and angles in radians. A circulation is positive clockwise, a moment positive nose-up.
   The panel method is written apart from the one in figures.js, and tools/check-tables.js compares the two. Needs no other script. */
const AF=(()=>{
  const PI=Math.PI,{sin,cos,tan,atan,atan2,acos,asin,sqrt,hypot,log,abs,min,max}=Math;
  /* NACA 4-digit series: largest camber m at x = p, thickness t (all as fractions of the chord), with a closed trailing edge */
  function naca(m,p,t){
    const zc=x=>!m?0:x<p?m/(p*p)*(2*p*x-x*x):m/((1-p)**2)*(1-2*p+2*p*x-x*x), slope=x=>!m?0:2*m/(x<p?p*p:(1-p)**2)*(p-x);
    const half=x=>5*t*(0.2969*sqrt(x)-0.126*x-0.3516*x*x+0.2843*x**3-0.1036*x**4);
    const side=(x,s)=>{const a=atan(slope(x)),y=half(x);return [x-s*y*sin(a),zc(x)+s*y*cos(a)];};
    /* n panels (even), closer together at both edges: from the trailing edge along the lower side to the nose and back along the upper side */
    const outline=n=>{const o=[];for(let i=0;i<=n;i++)o.push(side((1+cos(2*PI*i/n))/2,i<=n/2?-1:1));return o;};
    return {m,p,t,zc,slope,half,side,outline,nose:1.1019*t*t};}
  /* thin airfoil theory for the same camber lines. With x = (1 - cos θ)/2 the slope is a + b cos θ on each of the two arcs, so the
     integrals for A0, A1, A2, ... are exact. */
  function thin(alpha,m,p,terms=60){
    const tp=m?acos(1-2*p):PI,arc=(k,t0,t1)=>[k*(p-0.5),k/2,t0,t1],arcs=m?[arc(2*m/(p*p),0,tp),arc(2*m/((1-p)**2),tp,PI)]:[];
    const S=(k,t)=>k?sin(k*t)/k:t,I=n=>arcs.reduce((s,[a,b,u,v])=>s+a*(S(n,v)-S(n,u))+b/2*(S(n-1,v)-S(n-1,u)+S(n+1,v)-S(n+1,u)),0);   // ∫ (dz/dx) cos nθ dθ
    const A=[alpha-I(0)/PI];for(let n=1;n<=terms;n++)A.push(2/PI*I(n));
    const cl=PI*(2*A[0]+A[1]),cm=PI/4*(A[2]-A[1]);
    const first=t=>2*A[0]*(1+cos(t))/sin(t),rest=t=>{let s=0;for(let n=1;n<=terms;n++)s+=A[n]*sin(n*t);return 2*s;};       // the two parts of γ/V∞
    return {A,tp,cl,cm,cmle:cm-cl/4,a0:(I(0)-I(1))/PI,first,rest,gamma:t=>first(t)+rest(t),xcp:0.25-cm/cl};}
  /* vortex panel method: straight panels whose strength γ varies linearly between their ends, no flow through the N midpoints, and
     the Kutta condition that the strengths at the two ends of the outline add up to zero. pts = outline as above. */
  function panels(pts){
    const N=pts.length-1,P=[];for(let j=0;j<N;j++){const [x,y]=pts[j],dx=pts[j+1][0]-x,dy=pts[j+1][1]-y,s=hypot(dx,dy);P.push({x0:x,y0:y,s,c:dx/s,n:dy/s,x:x+dx/2,y:y+dy/2});}
    /* velocity at (x, y) for unit strength at the first and at the second end of panel q: [u1, v1, u2, v2] */
    const unit=(q,x,y,self)=>{const dx=x-q.x0,dy=y-q.y0,a=dx*q.c+dy*q.n,b=self?0:dy*q.c-dx*q.n,r1=a*a+b*b,B=self?PI:atan2(b*q.s,r1-a*q.s),L=self?0:0.5*log(r1/((a-q.s)**2+b*b));
      const u2=(a*B-b*L)/q.s,v2=-(a*L-q.s+b*B)/q.s,u1=B-u2,v1=-L-v2,k=1/(2*PI),t=(u,v)=>[k*(u*q.c-v*q.n),k*(u*q.n+v*q.c)];return [...t(u1,v1),...t(u2,v2)];};
    const M=[];for(let i=0;i<N;i++){const r=new Float64Array(N+3),e=P[i];P.forEach((q,j)=>{const w=unit(q,e.x,e.y,i===j);r[j]+=-w[0]*e.n+w[1]*e.c;r[j+1]+=-w[2]*e.n+w[3]*e.c;});r[N+1]=e.n;r[N+2]=-e.c;M.push(r);}
    const K=new Float64Array(N+3);K[0]=K[N]=1;M.push(K);const raw=M.slice(0,2).map(r=>Array.from(r));
    for(let c=0;c<=N;c++){let b=c;for(let r=c+1;r<=N;r++)if(abs(M[r][c])>abs(M[b][c]))b=r;[M[c],M[b]]=[M[b],M[c]];for(let r=c+1;r<=N;r++){const f=M[r][c]/M[c][c];if(f)for(let k=c;k<=N+2;k++)M[r][k]-=f*M[c][k];}}
    const G=[1,2].map(m=>{const g=new Float64Array(N+1);for(let r=N;r>=0;r--){let s=M[r][N+m];for(let k=r+1;k<=N;k++)s-=M[r][k]*g[k];g[r]=s/M[r][r];}return g;});
    /* the strengths are linear in the free stream, so any angle of attack is a sum of the two solutions */
    const at=alpha=>{const ca=cos(alpha),sa=sin(alpha),g=G[0].map((v,i)=>v*ca+G[1][i]*sa);
      const vel=(x,y,k=-1)=>{let u=ca,v=sa;for(let j=0;j<N;j++){const w=unit(P[j],x,y,j===k);u+=w[0]*g[j]+w[2]*g[j+1];v+=w[1]*g[j]+w[3]*g[j+1];}return [u,v];};
      const mid=P.map((q,i)=>{const [u,v]=vel(q.x,q.y,i),w=u*q.c+v*q.n;return {x:q.x,y:q.y,s:q.s,c:q.c,n:q.n,cp:1-w*w,up:i>=N/2,leak:-u*q.n+v*q.c};});
      let cn=0,ca2=0,cm=0;mid.forEach(q=>{const fx=q.cp*q.s*q.n,fy=-q.cp*q.s*q.c;ca2+=fx;cn+=fy;cm-=(q.x-0.25)*fy-q.y*fx;});
      let circ=0;P.forEach((q,j)=>{circ+=(g[j]+g[j+1])/2*q.s;});
      return {g,vel,mid,circ,cl:2*circ,clp:cn*ca-ca2*sa,cd:ca2*ca+cn*sa,cm};};
    return {N,P,at};}
  /* Joukowski airfoil z = ζ + 1/ζ of a circle through ζ = 1 with its center at (-e, h), with the fraction k of the Kutta circulation.
     circle: the lifting cylinder in coordinates X at its center with the stream along the real axis; place(X): the point of the airfoil,
     turned so that the stream is level, in chords from the quarter chord. */
  function joukowski(e,h,alpha,k,cylinder){
    const a=hypot(1+e,h),beta=asin(h/a),map=(x,y)=>{const q=x*x+y*y;return [x+x/q,y-y/q];},circ=4*PI*a*sin(alpha+beta)*k,C=cylinder(1,a,circ);
    let lo=9,hi=-9;for(let i=0;i<=1440;i++){const t=2*PI*i/1440,x=map(-e+a*cos(t),h+a*sin(t))[0];lo=min(lo,x);hi=max(hi,x);}const c=hi-lo;
    const zeta=(x,y)=>[-e+x*cos(alpha)-y*sin(alpha),h+x*sin(alpha)+y*cos(alpha)],foil=(x,y)=>{const [u,v]=map(...zeta(x,y));return [(u-lo)/c,v/c];};
    const place=(x,y)=>{const [u,v]=foil(x,y),d=u-0.25;return [d*cos(alpha)+v*sin(alpha),v*cos(alpha)-d*sin(alpha)];};
    const te=-(alpha+beta),edge=abs(k-1)<1e-9||abs(sin(alpha+beta))<1e-12?cos(alpha+beta)/a:Infinity;      // angle of the trailing edge on the circle, and the speed there
    const speed=t=>{const [x,y]=zeta(a*cos(t),a*sin(t)),q=x*x+y*y,w=hypot(1-(x*x-y*y)/(q*q),2*x*y/(q*q));return w<1e-6?edge:abs(C.vt(t))/w;};
    return {a,beta,c,circ:circ/c,cl:2*circ/c,C,foil,place,te,edge,speed,stag:[PI+asin(min(1,C.g)),-asin(min(1,C.g))]};}
  return {naca,thin,panels,joukowski};
})();

/* ---------- numerical methods for the sections on data: least squares, eigenvalues, the SVD, dynamic mode decomposition ----------
   Matrices are lists of rows, snapshots are lists of long arrays. Parts of it come from Slide Writer (js/learn.js) by the same author.
     NU.random(seed), NU.normal(seed)   numbers that are the same each time: uniform in 0..1, normal with mean 0 and variance 1
     NU.mul, NU.t, NU.mv, NU.dot        products and the transpose
     NU.qr(A)                { Q, R } by Gram-Schmidt done twice; NU.lsq(A, b, lam) = the least-squares solution { x, r, ss, C }, C = (A^T A + lam I)^-1
     NU.chol(A), NU.cholSolve(L, b)     for symmetric positive definite matrices
     NU.symmetric(A)         eigenvalues l, largest first, and vectors in the columns of V
     NU.svd(A)               { U, s, V } of a small matrix, U and V as lists of columns, by one-sided Jacobi rotations
     NU.snapshots(X), NU.dmd(X, G, r, dt), NU.eig(A)      see below
     NU.pivots(rows, p)      the p rows that a QR factorization with column pivoting of the transpose picks first
     NU.bands(g, nx, ny, put, level)    the outline of g > level as SVG path data, put(i, j) = a grid point in units of the figure
     NU.field(g, nx, ny, put, lim)      colored bands of a field, red above zero and blue below, as SVG text */
const NU = (() => {
  const { abs, sqrt, hypot, max, min, exp, log, cos, PI } = Math;
  const random = seed => { let a = seed >>> 0; return () => { a = (a + 0x6D2B79F5) >>> 0; let t = Math.imul(a ^ (a >>> 15), 1 | a); t = (t + Math.imul(t ^ (t >>> 7), 61 | t)) ^ t; return ((t ^ (t >>> 14)) >>> 0) / 4294967296; }; };
  const normal = seed => { const r = random(seed); return () => sqrt(-2 * log(1 - r())) * cos(2 * PI * r()); };

  const dot = (a, b) => { let s = 0; for (let i = 0; i < a.length; i++) s += a[i] * b[i]; return s; };
  const mix = (X, w) => { const o = new Float64Array(X[0].length); w.forEach((k, j) => { if (k) { const x = X[j]; for (let i = 0; i < o.length; i++) o[i] += k * x[i]; } }); return o; };

  /* ---------- matrices ---------- */
  const t = A => A[0].map((_, j) => A.map(r => r[j])), mv = (A, x) => A.map(r => r.reduce((s, v, j) => s + v * x[j], 0)), mul = (A, B) => { const C = t(B); return A.map(r => C.map(c => r.reduce((s, v, j) => s + v * c[j], 0))); };
  function qr(A) {
    const n = A[0].length, Q = [], R = Array.from({ length: n }, () => new Array(n).fill(0));
    t(A).forEach((v, j) => { v = v.slice(); for (let k = 0; k < 2; k++) for (let i = 0; i < j; i++) { const s = dot(Q[i], v); R[i][j] += s; v = v.map((x, q) => x - s * Q[i][q]); } const l = sqrt(dot(v, v)); R[j][j] = l; Q.push(v.map(x => (l ? x / l : 0))); });
    return { Q, R };                   // Q as a list of columns
  }
  const up = (R, b) => { const n = b.length, x = new Array(n).fill(0); for (let i = n - 1; i >= 0; i--) { let s = b[i]; for (let j = i + 1; j < n; j++) s -= R[i][j] * x[j]; x[i] = s / R[i][i]; } return x; };
  function lsq(A, b, lam = 0) {        // with lam > 0: ridge regression, as least squares with extra rows
    const n = A[0].length, I = i => Array.from({ length: n }, (_, j) => +(i === j)), M = lam ? [...A, ...A[0].map((_, i) => I(i).map(v => v * sqrt(lam)))] : A, d = lam ? [...b, ...A[0].map(() => 0)] : b, { Q, R } = qr(M), x = up(R, Q.map(q => dot(q, d)));
    const r = b.map((v, i) => v - dot(A[i], x)), W = A[0].map((_, i) => up(R, I(i))), C = W.map((_, i) => W.map((__, j) => W.reduce((s, w) => s + w[i] * w[j], 0)));      // columns of R^-1
    return { x, r, ss: dot(r, r), C };
  }
  function chol(A) { const n = A.length, L = A.map(() => new Float64Array(n)); for (let i = 0; i < n; i++) for (let j = 0; j <= i; j++) { let s = A[i][j]; for (let k = 0; k < j; k++) s -= L[i][k] * L[j][k]; if (i === j) { if (!(s > 0)) throw new Error('not positive definite'); L[i][i] = sqrt(s); } else L[i][j] = s / L[j][j]; } return L; }
  const low = (L, b) => { const y = new Float64Array(b.length); for (let i = 0; i < b.length; i++) { let s = b[i]; for (let k = 0; k < i; k++) s -= L[i][k] * y[k]; y[i] = s / L[i][i]; } return y; };
  const cholSolve = (L, b) => { const n = b.length, x = low(L, b); for (let i = n - 1; i >= 0; i--) { let s = x[i]; for (let k = i + 1; k < n; k++) s -= L[k][i] * x[k]; x[i] = s / L[i][i]; } return x; };
  function svd(A) {                    // turns pairs of columns until all are at right angles
    const flip = A.length < A[0].length, U = flip ? A.map(r => Float64Array.from(r)) : t(A).map(r => Float64Array.from(r)), n = U.length, V = U.map((_, i) => Float64Array.from({ length: n }, (_, j) => +(i === j)));
    for (let turn = 0; turn < 40; turn++) {
      let off = 0; for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
        const a = dot(U[p], U[p]), b = dot(U[q], U[q]), c = dot(U[p], U[q]); if (abs(c) <= 1e-15 * sqrt(a * b) || !c) continue; off = max(off, abs(c) / sqrt(a * b));
        const z = (b - a) / (2 * c), h = (z < 0 ? -1 : 1) / (abs(z) + sqrt(1 + z * z)), k = 1 / sqrt(1 + h * h), s = h * k; for (const M of [U, V]) { const x = M[p], y = M[q]; for (let i = 0; i < x.length; i++) { const u = x[i], w = y[i]; x[i] = k * u - s * w; y[i] = s * u + k * w; } }
      }
      if (off < 1e-14) break;
    }
    const s = U.map(u => sqrt(dot(u, u))), o = s.map((_, i) => i).sort((i, j) => s[j] - s[i]), L = o.map(i => U[i].map(x => (s[i] ? x / s[i] : 0))), R = o.map(i => V[i]); return { U: flip ? R : L, s: o.map(i => s[i]), V: flip ? L : R };
  }
  function pivots(rows, p) {           // takes the longest row, removes its direction from all others, and so on
    const M = rows.map(r => Float64Array.from(r)), out = []; for (let k = 0; k < p; k++) { let b = -1, big = -1; M.forEach((r, i) => { const l = dot(r, r); if (l > big && !out.includes(i)) { big = l; b = i; } }); out.push(b); if (big < 1e-20) continue; const q = M[b].map(x => x / sqrt(big)); M.forEach(r => { const s = dot(r, q); for (let j = 0; j < r.length; j++) r[j] -= s * q[j]; }); } return out;
  }

  /* ---------- eigenvalues ---------- */
  // Eigenvalues (largest first) and vectors of a symmetric matrix, by Jacobi rotations. A = rows; vectors in the columns of V.
  function symmetric(A) {
    const n = A.length, a = A.map(r => Float64Array.from(r)), V = a.map((_, i) => Float64Array.from({ length: n }, (_, j) => +(i === j)));
    for (let turn = 0; turn < 30; turn++) {
      let off = 0, all = 0; for (let i = 0; i < n; i++) { all += a[i][i] ** 2; for (let j = 0; j < i; j++) off += a[i][j] ** 2; } if (off <= 1e-30 * all) break;
      for (let p = 0; p < n - 1; p++) for (let q = p + 1; q < n; q++) {
        const h = a[p][q]; if (abs(h) < 1e-300) continue; const z = (a[q][q] - a[p][p]) / (2 * h), t = (z < 0 ? -1 : 1) / (abs(z) + sqrt(z * z + 1)), c = 1 / sqrt(t * t + 1), s = t * c, ap = a[p], aq = a[q];
        for (let k = 0; k < n; k++) { const x = a[k][p], y = a[k][q]; a[k][p] = c * x - s * y; a[k][q] = s * x + c * y; }
        for (let k = 0; k < n; k++) { const x = ap[k], y = aq[k]; ap[k] = c * x - s * y; aq[k] = s * x + c * y; const v = V[k], u = v[p], w = v[q]; v[p] = c * u - s * w; v[q] = s * u + c * w; }
      }
    }
    const o = a.map((_, i) => i).sort((i, j) => a[j][j] - a[i][i]); return { l: o.map(i => max(0, a[i][i])), V: V.map(r => o.map(i => r[i])) };
  }
  const cmul = (a, b) => [a[0] * b[0] - a[1] * b[1], a[0] * b[1] + a[1] * b[0]], over = (a, b) => { const d = b[0] * b[0] + b[1] * b[1]; return [(a[0] * b[0] + a[1] * b[1]) / d, (a[1] * b[0] - a[0] * b[1]) / d]; }, less = (a, b) => [a[0] - b[0], a[1] - b[1]];      // complex numbers [re, im]
  function csolve(A, b) {              // a complex linear system, with row exchanges
    const n = b.length, m = A.map((r, i) => [...r.map(z => z.slice()), b[i].slice()]);
    for (let i = 0; i < n; i++) {
      let p = i; for (let r = i + 1; r < n; r++) if (hypot(...m[r][i]) > hypot(...m[p][i])) p = r; [m[i], m[p]] = [m[p], m[i]]; if (hypot(...m[i][i]) < 1e-300) m[i][i] = [1e-300, 0];
      for (let r = i + 1; r < n; r++) { const q = over(m[r][i], m[i][i]); if (q[0] || q[1]) for (let c = i; c <= n; c++) m[r][c] = less(m[r][c], cmul(q, m[i][c])); }
    }
    const x = []; for (let i = n - 1; i >= 0; i--) { let s = m[i][n]; for (let c = i + 1; c < n; c++) s = less(s, cmul(m[i][c], x[c])); x[i] = over(s, m[i][i]); } return x;
  }
  // Eigenvalues of a real square matrix by the QR algorithm with shifts, in complex numbers; the vectors by inverse iteration.
  function eig(A) {
    const n = A.length, size = max(1e-300, ...A.map(r => hypot(...r))); let H = A.map(r => r.map(x => [x, 0])), k = n; const out = [];
    for (let turn = 0; k > 0; turn++) {
      if (k === 1 || H[k - 1].slice(0, k - 1).reduce((s, z) => s + hypot(...z), 0) < 1e-13 * size) { out.push(H[--k][k]); H = H.slice(0, k).map(r => r.slice(0, k)); turn = 0; continue; }
      if (turn > 500) throw new Error('eig did not converge');
      const [a, b, c, d] = [H[k - 2][k - 2], H[k - 2][k - 1], H[k - 1][k - 2], H[k - 1][k - 1]], half = [(a[0] + d[0]) / 2, (a[1] + d[1]) / 2], e = less(cmul(half, half), less(cmul(a, d), cmul(b, c))), R = sqrt(hypot(...e)), th = Math.atan2(e[1], e[0]) / 2, root = [R * cos(th), R * Math.sin(th)], one = [half[0] + root[0], half[1] + root[1]], two = less(half, root);
      const mu = turn % 11 === 10 ? [d[0] + 0.4 * size * cos(turn), d[1] + 0.4 * size * cos(3 * turn)] : hypot(...less(one, d)) < hypot(...less(two, d)) ? one : two, Q = [], S = H.map((r, i) => r.map((z, j) => (i === j ? less(z, mu) : z)));      // Q = columns, by Gram-Schmidt done twice
      const Rm = H.map(() => H.map(() => [0, 0]));
      for (let j = 0; j < k; j++) { let v = S.map(r => r[j]); for (let again = 0; again < 2; again++) for (let i = 0; i < j; i++) { let s = [0, 0]; for (let r = 0; r < k; r++) { const z = cmul([Q[i][r][0], -Q[i][r][1]], v[r]); s[0] += z[0]; s[1] += z[1]; } Rm[i][j] = [Rm[i][j][0] + s[0], Rm[i][j][1] + s[1]]; v = v.map((z, r) => less(z, cmul(s, Q[i][r]))); } let l = hypot(...v.flat()); if (l < 1e-15 * size) { l = 0; v = v.map((_, r) => [+(r === j), 0]); for (let i = 0; i < j; i++) { let s = [0, 0]; for (let r = 0; r < k; r++) { const z = cmul([Q[i][r][0], -Q[i][r][1]], v[r]); s[0] += z[0]; s[1] += z[1]; } v = v.map((z, r) => less(z, cmul(s, Q[i][r]))); } const w = hypot(...v.flat()) || 1; v = v.map(z => [z[0] / w, z[1] / w]); } else v = v.map(z => [z[0] / l, z[1] / l]); Rm[j][j] = [l, 0]; Q.push(v); }
      H = Rm.map((r, i) => H.map((_, j) => { const s = i === j ? mu.slice() : [0, 0]; for (let q = i; q < k; q++) { const z = cmul(r[q], Q[j][q]); s[0] += z[0]; s[1] += z[1]; } return s; }));
    }
    const start = random(5), first = A.map(() => [start() - 0.5, start() - 0.5]);
    return out.map((l, i) => { const near = [l[0] + 1e-9 * size * (1 + i), l[1] + 0.7e-9 * size * (1 + i)], M = A.map((r, a) => r.map((x, b) => (a === b ? less([x, 0], near) : [x, 0]))); let v = first; for (let j = 0; j < 3; j++) { v = csolve(M, v); const s = hypot(...v.flat()); v = v.map(z => [z[0] / s, z[1] / s]); } return { l, v }; });
  }

  /* ---------- snapshots ---------- */
  // Snapshots x_0 ... x_(m-1), arrays of n numbers a time dt apart. SVD of all of them, through the m x m matrix X^T X.
  function snapshots(X) {
    const m = X.length, G = X.map(() => new Float64Array(m)); for (let i = 0; i < m; i++) for (let j = 0; j <= i; j++) G[i][j] = G[j][i] = dot(X[i], X[j]);
    const { l, V } = symmetric(G), s = l.map(sqrt), modes = []; return { G, s, V, U: j => modes[j] || (modes[j] = mix(X, V.map(r => r[j] / s[j]))) };
  }
  /* Dynamic mode decomposition: the r x r matrix A = U^T X2 V S^-1 that takes one snapshot to the next in the first r left
     singular vectors U of X1 = [x_0 ... x_(m-2)], with X2 = [x_1 ... x_(m-1)]. Eigenvalues l and modes U w. The amplitudes b
     fit all the snapshots by least squares: sum over k of |U^T x_k - W L^k b|^2 is smallest. tls = true: total least squares, which
     treats errors in X1 and X2 alike (Hemati et al. 2017). */
  function dmd(X, G, r, dt, tls) {
    const m = X.length - 1, G1 = G.slice(0, m).map(q => Array.from(q.slice(0, m))); let pick = null;
    if (tls) { r = min(r, m - 1); const E = symmetric(G1.map((q, i) => q.map((x, j) => x + G[i + 1][j + 1]))).V.map(q => q.slice(0, r)); pick = mul(E, t(E)); }      // onto the r right singular vectors of X1 and X2 together
    const { l, V } = symmetric(tls ? mul(mul(pick, G1), pick) : G1), s = l.map(sqrt); r = min(r, s.filter(x => x > 1e-7 * s[0]).length);
    const R = [...Array(r).keys()], C = R.map(j => { const c = V.map(q => q[j] / s[j]); return tls ? mv(pick, c) : c; });      // U = X1 C
    const A = R.map(i => R.map(j => { let z = 0; for (let p = 0; p < m; p++) { let y = 0; for (let q = 0; q < m; q++) y += G[p][q + 1] * C[j][q]; z += C[i][p] * y; } return z; })), e = eig(A);
    const c = X.map((_, k) => R.map(i => { let z = 0; for (let p = 0; p < m; p++) z += C[i][p] * G[p][k]; return z; }));      // U^T x_k
    const M = R.map(() => R.map(() => [0, 0])), h = R.map(() => [0, 0]), pw = e.map(() => [1, 0]), in_ = e.map(p => e.map(q => p.v.reduce((a, z, i) => { const y = cmul([z[0], -z[1]], q.v[i]); return [a[0] + y[0], a[1] + y[1]]; }, [0, 0])));
    c.forEach(x => { R.forEach(p => { let y = [0, 0]; e[p].v.forEach((z, i) => { y[0] += z[0] * x[i]; y[1] -= z[1] * x[i]; }); const d = [pw[p][0], -pw[p][1]]; y = cmul(d, y); h[p][0] += y[0]; h[p][1] += y[1]; R.forEach(q => { const z = cmul(cmul(d, pw[q]), in_[p][q]); M[p][q][0] += z[0]; M[p][q][1] += z[1]; }); }); e.forEach((q, i) => { pw[i] = cmul(pw[i], q.l); }); });
    const b = csolve(M, h), basis = R.map(j => null), U = j => basis[j] || (basis[j] = mix(X.slice(0, m), C[j]));
    const list = e.map((q, i) => ({ l: q.l, v: q.v, b: b[i], a: hypot(...b[i]), grow: log(max(1e-300, hypot(...q.l))) / dt, f: Math.atan2(q.l[1], q.l[0]) / (2 * PI * dt) })).sort((p, q) => +q.a.toPrecision(6) - +p.a.toPrecision(6) || q.f - p.f);
    return { r, A, list, U, s, at: t => R.map(i => list.reduce((z, q) => { const g = exp(q.grow * t), th = 2 * PI * q.f * t, y = cmul(cmul(q.b, q.v[i]), [g * cos(th), g * Math.sin(th)]); return z + y[0]; }, 0)), mode: (q, part) => mix(R.map(U), q.v.map(z => z[part])) };      // at(t) = the coefficients of the real field in U
  }

  /* ---------- fields ---------- */
  function rings(g, nx, ny, level) {   // closed lines around the places where g > level, in grid units; marching squares with a rim of low values
    const W = nx + 1, val = (i, j) => (i < 0 || j < 0 || i >= nx || j >= ny ? -1e30 : g[j * nx + i]), next = new Map(), id = (a, b, h) => 2 * ((b + 1) * (W + 1) + a + 1) + h;
    const where = e => { const h = e % 2, q = (e - h) / 2, i = q % (W + 1) - 1, j = Math.floor(q / (W + 1)) - 1, a = val(i, j), b = h ? val(i, j + 1) : val(i + 1, j), s = a < -1e29 ? 1 : b < -1e29 ? 0 : (level - a) / (b - a); return h ? [i, j + s] : [i + s, j]; };
    for (let j = -1; j < ny; j++) for (let i = -1; i < nx; i++) {
      const v = [val(i, j), val(i + 1, j), val(i + 1, j + 1), val(i, j + 1)], on = v.map(x => x > level), n = on[0] + on[1] + on[2] + on[3]; if (n === 0 || n === 4) continue;
      const e = [id(i, j, 0), id(i + 1, j, 1), id(i, j + 1, 0), id(i, j, 1)], out = [], into = []; for (let q = 0; q < 4; q++) { const a = on[q], b = on[(q + 1) % 4]; if (a && !b) out.push(q); else if (!a && b) into.push(q); }
      if (out.length === 1) next.set(e[out[0]], e[into[0]]); else { const mid = (v[0] + v[1] + v[2] + v[3]) / 4 > level; out.forEach(q => next.set(e[q], e[(q + (mid ? 1 : 3)) % 4])); }
    }
    const all = []; while (next.size) { const s = next.keys().next().value; let e = s; const l = []; do { l.push(where(e)); const k = next.get(e); next.delete(e); e = k; } while (e !== s && e != null && next.has(e)); all.push(l); } return all;
  }
  const n1 = v => String(+v.toFixed(1)), bands = (g, nx, ny, put, level) => rings(g, nx, ny, level).map(l => 'M' + l.map(q => put(q[0], q[1]).map(n1).join(' ')).join('L') + 'Z').join('');
  const LEVELS = [0.1, 0.3, 0.5, 0.7, 0.9], SHADE = [16, 36, 56, 78, 100], neg = g => g.map(x => -x);
  const field = (g, nx, ny, put, lim) => [['comp', g], ['exp', neg(g)]].map(([c, h]) => LEVELS.map((k, i) => { const d = bands(h, nx, ny, put, k * lim); return d && `<path d="${d}" style="fill:color-mix(in srgb,var(--${c}) ${SHADE[i]}%,var(--paper));stroke:none"/>`; }).join('')).join('');
  // the colors of field and paint from the lowest to the highest, for a key: LEVELS times lim are the borders between them, and no color in the middle
  const tones = (base = 'paper') => [...LEVELS.map((_, i) => ['exp', SHADE[i]]).reverse(), null, ...LEVELS.map((_, i) => ['comp', SHADE[i]])].map(q => (q ? `color-mix(in srgb,var(--${q[0]}) ${q[1]}%,var(--${base}))` : `var(--${base})`));
  // the same for a playground: joins the outlines of a level to one line, the ways between them are walked twice and leave no trace
  function paint(f, g, nx, ny, put, lim) {
    for (const [c, h] of [['comp', g], ['exp', neg(g)]]) LEVELS.forEach((k, i) => { const line = []; let first = null; rings(h, nx, ny, k * lim).forEach(l => { const p = [...l, l[0]].map(q => put(q[0], q[1])); line.push(...p); if (first) line.push(first); else first = p[0]; }); if (line.length > 3) f.line(line, { c: `color-mix(in srgb,var(--${c}) ${SHADE[i]}%,var(--bg))`, w: 0.1, area: true }); });
  }

  return { random, normal, t, mv, mul, dot, mix, qr, lsq, chol, low, cholSolve, symmetric, svd, snapshots, eig, csolve, dmd, pivots, rings, bands, field, paint, tones };
})();

/* Pictures and trained networks for the section on convolutional networks, written by tools/make-digits.py. Credits: THIRD-PARTY.md.
   digits: the first two images of each digit in the test set of MNIST, 28 x 28 bytes, i = the number of the image. shock: the photograph of two T-38 airplanes, 100 x 80 bytes.
   nets: the first of five trainings of each network, weights = whole numbers from -127 to 127 times scale; k = size of the filters, pool = then the largest of each 2 x 2,
   top = then the largest value of each map. results: shares of wrong answers on the 10 000 test images: main = five trainings, with dx and dy = moved by 0 to 8 pixels, mean of five;
   aug = trained with moved images; few = with n training images, mean of three; pass = the digits 5 to 9 with n images each, new = from random weights, frozen = with
   the filters of the digits 0 to 4, tuned = trained on from them; saved = the networks as they are stored here. */
const PICS = {"digits":[{"d":0,"i":3,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAuW/cofAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAl+/v9awAAAAAAAAAAAAAAAAAAAAAAAAAAAAAVxfv7/WsAAAAAAAAAAAAAAAAAAAAAAAAAAABuvvv7+/2pbT4AAAAAAAAAAAAAAAAAAAAAAAAA/fv7+/v9+/vcMwAAAAAAAAAAAAAAAAAAAAAAtv/9/f396t79/f0AAAAAAAAAAAAAAAAAAAAAP939+/v7k00+gPv7aQAAAAAAAAAAAAAAAAAAIOf7/fvciQoAAB/m+/NxBQAAAAAAAAAAAAAAACX7+/28FAAAAAAAbfv9+yMAAAAAAAAAAAAAAAAl+/vJHgAAAAAAAB/I/fsjAAAAAAAAAAAAAAAAJf39AAAAAAAAAAAgyv/9pAAAAAAAAAAAAAAAAIz7+wAAAAAAAAAAbfv9+yMAAAAAAAAAAAAAAADZ+/sAAAAAAAAVP+f7/eYeAAAAAAAAAAAAAAAA2fv7AAAAAAAAkPv7+909AAAAAAAAAAAAAAAAANn7+wAAAAAAtt37+/u0AAAAAAAAAAAAAAAAAADa/f1JSeT9/f/9/f39AAAAAAAAAAAAAAAAAAAAcfv7/fv7+/v9+/v7kwAAAAAAAAAAAAAAAAAAAB/m+/37+/v7/ea9IwoAAAAAAAAAAAAAAAAAAAAAPo79+/v7+/1rAAAAAAAAAAAAAAAAAAAAAAAAAAAASK77rUdIHgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":0,"i":10,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAPQMqdsF2dj0AAAAAAAAAAAAAAAAAAAAAAAAOs/Xs8v7+/v7161QAAAAAAAAAAAAAAAAAAAAAl/7+/tXAsrK0/v7xLgAAAAAAAAAAAAAAAAAAK+v+4kAcDAAAAoD8/60RAAAAAAAAAAAAAAAAADj+/WsAAAAAAAAAhvr+SwAAAAAAAAAAAAAAAAA//p4AAAAAAAAAAADd/p0AAAAAAAAAAAAAAAAAwv5nAAAAAAAAAAAAlv7VAAAAAAAAAAAAAAAAItzvOgAAAAAAAAAAAFT+1QAAAAAAAAAAAAAAAH7+qwAAAAAAAAAAAABU/tUAAAAAAAAAAAAAAADW7zwAAAAAAAAAAAAAVP7VAAAAAAAAAAAAAAAA1scAAAAAAAAAAAAAAFT+1QAAAAAAAAAAAAAAC9vHAAAAAAAAAAAAAABU/tUAAAAAAAAAAAAAAGL+xwAAAAAAAAAAAAAAov7RAAAAAAAAAAAAAABi/scAAAAAAAAAAAAAM+7+SwAAAAAAAAAAAAAAYv7HAAAAAAAAAAAAM6X+wwQAAAAAAAAAAAAAAELxxwAAAAAAAAAAA6f+4zcAAAAAAAAAAAAAAAAA1tUUAAAAAAAumMr+/j8AAAAAAAAAAAAAAAAAANb+zLS0tLS06/7+6pwKAAAAAAAAAAAAAAAAAABRzf7+/v7+/v786ngAAAAAAAAAAAAAAAAAAAAAABrS/v7+/v6ZaAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":1,"i":2,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAm/m0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAV/xSAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIfxAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAC30lgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABU/j8AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAyt8LAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIP7YAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAF/+wwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACM/k0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA57c0IAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAfP+lAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAKv+UQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABjo1wAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB4/p8AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAl/6OAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAOT+QgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD37/kIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACN/s0DAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAK1/55AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABcawCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":1,"i":5,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATf5rAwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAE+P+/gkAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFH+/qUBAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAfL/v5JAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA1/v76AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAhv7+tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAMT++DAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAADr+/u0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABv/v6EAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAo/7uHAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAPPz+3wAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAE/+/poAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACj/u41AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAc/P7SAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAVv7+gwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAGn+6hQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACv/swFAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAF0/7EAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA57+oAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAanWsAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":2,"i":1,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHR9q///ll0AAAAAAAAAAAAAAAAAAAAAAAAAAKn9/f39/f3aHgAAAAAAAAAAAAAAAAAAAAAAAKn9/f3VjrD9/XoAAAAAAAAAAAAAAAAAAAAAADT6/dIgDAAGzv2MAAAAAAAAAAAAAAAAAAAAAABN+9IZAAAAevj9QQAAAAAAAAAAAAAAAAAAAAAAAB8SAAAAANH9/UEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHX3/cYKAAAAAAAAAAAAAAAAAAAAAAAAAAAAAEz3/ec/AAAAAAAAAAAAAAAAAAAAAAAAAAAAAACA/f2QAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACw9v2fDAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAZ6v3pIwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAxv39jQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAATvj9vQwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAE8j9/Y0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIb9/a0MAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD4/f0ZAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA+P39KxQUFBQFAAUUFCWWlpaTCgAAAAAAAAAAAPj9/f39/f39qI+m/f39/f39/XsAAAAAAAAAAACu/f39/f39/f39/f359/epdXU5AAAAAAAAAAAAAHZ7e3um/f39m3t7KQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":2,"i":35,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACR9v9r//v7xMwAAAAAAAAAAAAAAAAAAAAAAAMz5/f39/f39/frrAAAAAAAAAAAAAAAAAAAAWPH7/eGOMQwMDGn9/W8AAAAAAAAAAAAAAAAAX+H9p3EOAAAAAAAQ0/11AAAAAAAAAAAAAAAAW+79qhwAAAAAAAAAAJb9dQAAAAAAAAAAAAAAYvvaMAUAAAAAAAAAAACW/XUAAAAAAAAAAAAAAHD9cAAAAAAAAAAAAAAJuPISAAAAAAAAAAAAAAAULQUAAAAAAAAAAAAAQ/3wAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAG+r4aQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAALJ39hAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAC739yxsAAAAAAAAAAAAAAAAAAAAAAAAAAAAAC5z99k0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAC5z9ykQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAC5z94kcAAAAAAAAAAAAAAAAAAAAAAAAeISGMo7r94iYAAAAAAAAAAAAAAAAAAAAAAAxR9P39/f39/f26RhcAABacTQAAAAAAAAAAAFDD/f39/f346qb4/f3wlkmQaDMAAAAAAAAAAAf4/f39/f3yaQAAa/L9/f31oAAAAAAAAAAAAAA5+v39/feHFQAAAAAVdbe3MAAAAAAAAAAAAAAAAHl7sIcQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":3,"i":18,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAwpkpIwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAyB/f39+qMSAAAAAAAAAAAAAAAAAAAAAAAAAACF/f39/f395UYAAAAAAAAAAAAAAAAAAAAAAAAAZf38kWZr7f33gAoAAAAAAAAAAAAAAAAAAAAAALX9pwAAAD3r/f2jBQAAAAAAAAAAAAAAAAAAAAD//SsAAAAAOsH9/aQEAAAAAAAAAAAAAAAAAAAAu/0gAAAAAAA37P39VgAAAAAAAAAAAAAAAAAAAJL9IABkvldXV5P9/XsAAAAAAAAAAAAAAAAAAABe/U4o+P39/f39/f3fVA8AAAAAAAAAAAAAAAAADlwMI/D9/f39/f39/f30WQoAAAAAAAAAAAAAAAAAAABLobP9/f39/f39/f3RKwAAAAAAAAAAAAAAAAAAAAADEBAnJhAQkfP9/bkwAAAAAAAAAAAAAAAAABQ6AAAAAAAAAAA60f39twAAAAAAAAAAAAAAAE3d908AAAAAAAAAAA3b/fBIAAAAAAAAAAAAAABa9/38OQAAAAAAAAAANfv9vwAAAAAAAAAAAAAAAHT9/TsAAAAAAAAAAGP8/ZEAAAAAAAAAAAAAAAAOvP3dniYAAAAAb9P2/f2RAAAAAAAAAAAAAAAAAAzd9v37+fn5+f39/f3IEwAAAAAAAAAAAAAAAAAAAF+35P39/f39/cN8FwAAAAAAAAAAAAAAAAAAAAAAABglikp+WCUHAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":3,"i":30,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABVxwf79/v3+rFIAAAAAAAAAAAAAAAAAAAAAAAC3/fz9/P38/fzzKAAAAAAAAAAAAAAAAAAAAAAAy//pt2bLy+r9/pcAAAAAAAAAAAAAAAAAAAAAAFGXMgAAACnB/P1vAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAvV/v3LAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHvV/P38UQAAAAAAAAAAAAAAAAAAAAAAAAAAADP9/v3+lxUAAAAAAAAAAAAAAAAAAAAAAAAAAAAK1P38/ejfelIAAAAAAAAAAAAAAAAAAAAAAAAAAAB73/79/v3+RwAAAAAAAAAAAAAAAAAAAAAAAAAAABQyg9X8/cAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAVov79ZgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFcv9/D0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIT9/lsAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFY79/OkeAAAAAAAAAAAAAAAAAAAAAAAAAAAAKdb9/tUAAAAAAAAAAAAAAAAAAAAAAAAAAAAAo/P9/KwKAAAAAAAAAAAAAAAAAAAAAAAAC62t/f/94FEAAAAAAAAAAAAAAAAAAAAAAAAAAIT8/fz9qxQAAAAAAAAAAAAAAAAAAAAAAAAAAACZ/fTLUgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAXMB6AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":4,"i":4,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAMuAAAAAAAAAARh0AAAAAAAAAAAAAAAAAAAAAAHnnAAAAAAAAAJSoAAAAAAAAAAAAAAAAAAAAAATD5wAAAAAAAABg0gsAAAAAAAAAAAAAAAAAAABF/IYAAAAAAAAAcvwVAAAAAAAAAAAAAAAAAAAt7NkMAAAAAAAAAMD8FQAAAAAAAAAAAAAAAAAAqPc1AAAAAAAAABL//RUAAAAAAAAAAAAAAAAAVPLTAAAAAAAAAACN/b0FAAAAAAAAAAAAAAAAAKn8agAAAAAAAAAg6PpCAAAAAAAAAAAAAAAAAA/h/AAAAAAAAAAAhvzTAAAAAAAAAAAAAAAAAAAW/KQAAAAAAAAAAKn8pwAAAAAAAAAAAAAAAAAACczREgAAAAAAABb9/WsAAAAAAAAAAAAAAAAAAACp/MdVVVVVgaTD/PxqAAAAAAAAAAAAAAAAAAAAKar1/Pz8/Ojn+/z8CQAAAAAAAAAAAAAAAAAAAAAAMVRUVFQAAKH8/AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB//PwtAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgP39AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAH/8/AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACH/PQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA6OxvAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAALNCAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":4,"i":6,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAWwIYgAAAAAAAAAAAPTQUAAAAAAAAAAAAAAAAR6/qpAAAAAAAAAAAP3PElAAAAAAAAAAAAAAAUvf2TAAAAAAAAAAAAi/1kAAAAAAAAAAAAAAAARv39FQAAAAAAAAAAK/6tDQAAAAAAAAAAAAAAFpn9YAAAAAAAAAAAK+f+XAAAAAAAAAAAAAAAAKP/zAsAAAAAAAAAAGj+ngAAAAAAAAAAAAAAAACi/bIFAAAAAAAACYPt/QAAAAAAAAAAAAAAAAAAov39v69GRkZGhcX9/akAAAAAAAAAAAAAAAAAADPk/f3+/f39/f79/dsjAAAAAAAAAAAAAAAAAAAAEUGJ/uiJiYks/f2hAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIv7OFQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAKD9RQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFX+8TIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACe/qUAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA5/QyAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAaP7oAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAND9nQANHgAAAAAAAAAAAAAAAAAAAAAAAAAAAADQ/ZpbzKEAAAAAAAAAAAAAAAAAAAAAAAAAAAAA0P3+/ZodAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD2+gBcGAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":5,"i":8,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAES8vLxCBVS8AAAAAAAAAAAAAAAAAAAAAAABLmdn9/f3X9v39AAAAAAAAAAAAAAAAAAAAI470/P39/f39/f39/QAAAAAAAAAAAAAAAAAAAD/9/f39/f391aqqqqoAAAAAAAAAAAAAABSESAA57uPuqHxFFAsAAAAAAAAAAAAAAAAAAAvO/U4AACAAHgIAAAAAAAAAAAAAAAAAAAAAAAax/YQKAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAyF/ekPAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABc/d8cAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAlv2uAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAOr99n8xAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD//f39+5NbeVUqKlUcAAAAAAAAAAAAAAAAAAAAi/39/f39/f39/f396KgAAAAAAAAAAAAAAAAAAAM12t77/f39/f39/f38fAAAAAAAAAAAAAAAAAAAAAAAQ0jI/f39/f39/a8AAAAAAAAAAAAAAAAAAAAAAAAAeP35mDOk/f2vAAAAAAAAAAAAAAAAAAAAAAAAADL9/f28/P39lAAAAAAAAAAAAAAAAAAAAAAAAAAJp/39/f36rwsAAAAAAAAAAAAAAAAAAAAAAAAAABe05/3dgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAF2VFgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":5,"i":15,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAADOE1v3+/cuiKQAAAAAAAAAAAAAAAAAAAGaOy8v9/P38l0YAAAAAAAAAAAAAAAAAAAAAAAD+/fTLjmZSAAAAAAAAAAAAAAAAAAAAAAAAAAAArPzLAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABXf6h4AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAev0yAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHv+WzMzMwoAAAAAAAAAAAAAAAAAAAAAAAAAABXf/fz9/P2sUgAAAAAAAAAAAAAAAAAAAAAAABXW/cuiZmbL3/79MwoAAAAAAAAAAAAAAAAAAAA9/asAAAAAABRwwP3UKQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABmy+ozAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABTV6FIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAPsvqcAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAU1fwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJn9AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACnp1AAAAAAAAAAAAAAAAHFcAAAAAAAAAAAAAB+t9CgAAAAAAAAAAAAAAFL9lwAAAAAAABVmZrfp1FEAAAAAAAAAAAAAAABS//3qmJnBrf3+/f7VjhQAAAAAAAAAAAAAAAAAAEeXl+j91MCXgzIyCgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":6,"i":11,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAfM/bAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAeW/Px9AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB1/Lo4AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAjfx2AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJr3MgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABr9xAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACW/cQAAAAAAAAAOVVVJgAAAAAAAAAAAAAAAAAA4f1gAAAAAACX4vP8/O59AAAAAAAAAAAAAAAACuXiAAAABDbl/f/qr+H/5B8AAAAAAAAAAAAAAG78lgAAGoD8/OOGHAAAsvw4AAAAAAAAAAAAAACf/HEAAJb9/LorAAAAAI38OAAAAAAAAAAAAAAAufxxACbt/ZcGAAAAAACNygYAAAAAAAAAAAAAAMb9cgCT/aMAAAAAAAAAmsUAAAAAAAAAAAAAAADF/HEArPy8AAAAAAAAGv2rAAAAAAAAAAAAAAAAxfxxABPn93oTAAAAAMj0OAAAAAAAAAAAAAAAGt78cQAAGcv8wQ0ATMj5fQAAAAAAAAAAAAAAAAC5/bMKAAAATCMdmv30fQAAAAAAAAAAAAAAAAAAHNH9xFI5OYPF/P3WUQAAAAAAAAAAAAAAAAAAAAAZ2Pz8/P38/PycEwAAAAAAAAAAAAAAAAAAAAAAABBni/CMi4soAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":6,"i":21,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAMbT99DIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAALj8/OikAAAAAAAAAAAAAAAAAAAAAAAAAAAAAELq/IgmOAAAAAAAAAAAAAAAAAAAAAAAAAAAABPs/LAEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABM/Pw4AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAi/2tAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFtT8RQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHT98DIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACd/c4AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA5v1mAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAOf/tIq0/f/93mEDAAAAAAAAAAAAAAAAAAAAAADm/fz8/PzT/Pz8dQAAAAAAAAAAAAAAAAAAAAAA5v3wt1lFB0Wr/PxVAAAAAAAAAAAAAAAAAAAAAIf9mQAAAAAADdf8dAAAAAAAAAAAAAAAAAAAAAB0/c4AAAAAAACb/HQAAAAAAAAAAAAAAAAAAAAAav/TBwAAAAAx6f10AAAAAAAAAAAAAAAAAAAAAACf/JoJAAAexfz8XwAAAAAAAAAAAAAAAAAAAAAAEeP8mkZR5PzjggAAAAAAAAAAAAAAAAAAAAAAAAAy4/z8/fy5MgAAAAAAAAAAAAAAAAAAAAAAAAAAADCz/L51BgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":7,"i":0,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAFS5n5c8JAAAAAAAAAAAAAAAAAAAAAAAAAAAAADe/v7+/vHGxsbGxsbGxqo0AAAAAAAAAAAAAAAAQ3JIcqPj/uH+/v765f7+jAAAAAAAAAAAAAAAAAAAAAAAEUIOQ0NDOxXs/moAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABT/dESAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAW6f9TAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAgf7uLAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAO/n+PgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIX+uwUAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAnN+DoAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB+/rYAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABL+/A5AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAT3f6mAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAADy/7bIwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJv7+TQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAH+D+cwEAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAIX+/jQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAD3y/v40AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB5/v7bKAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAef7PEgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":7,"i":17,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABK+f7+/vWnp4gZUDwAAAAAAAAAAAAAAAAAAAAAaP7+/v7+/v7++f78xXFHJwAAAAAAAAAAAAAAAAVjh2lpcsDAwOn+/v7+/vaBAAAAAAAAAAAAAAAAAAAAAAAAAAAtcnLL/v7+8A8AAAAAAAAAAAAAAAAAAAAAAAAAAAAACCOb/v6CAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJP7xIgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHP+/nYAAAAAAAAAAAAAAAAAAAAAAAAAAAAAACLz/vARAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABv/v6LAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAl8/70KAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAUsP7+cQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAjP7+3AIAAAAAAAAAAAAAAAAAAAAAAAAAAAAAWP3+8y0AAAAAAAAAAAAAAAAAAAAAAAAAAAAAP/H+/lMAAAAAAAAAAAAAAAAAAAAAAAAAAAAAEPP+/pMFAAAAAAAAAAAAAAAAAAAAAAAAAAAAAm/+/ssFAAAAAAAAAAAAAAAAAAAAAAAAAAAAADr+/v5UAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA7t/v/CBAAAAAAAAAAAAAAAAAAAAAAAAAAAAABS/v7CGwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJ+bBHAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":8,"i":61,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAKy8vAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAJbPn9/dDPz8+VQQ0AAAAAAAAAAAAAAAAAAAAJuP79/f3+/f39/v3VGQAAAAAAAAAAAAAAAAA3y/7+x39/PF1URJfe/qEAAAAAAAAAAAAAAAAAiv39xxMAAAAAAAAAm/3TAAAAAAAAAAAAAAAAAIr9/REAAAAAAAAASvH90wAAAAAAAAAAAAAAAABp/f1mAAAAAAAAIuX9/aAAAAAAAAAAAAAAAAAAAJX+5SgAAAAmmf7+/rQZAAAAAAAAAAAAAAAAAAATxv7PCSJI6/394IsNAAAAAAAAAAAAAAAAAAAAABHT/dfw/v3qgBEAAAAAAAAAAAAAAAAAAAAAAABm5f39/eRNDQAAAAAAAAAAAAAAAAAAAAAARqr+/v7+/v53AAAAAAAAAAAAAAAAAAAAABqC5v79/blzQNP9+BUAAAAAAAAAAAAAAAAAAKbo/f33oi4NB1v1/f44AAAAAAAAAAAAAAAAAACA/f390l1/n8z9/f3kDwAAAAAAAAAAAAAAAAAAAIbx/v/+/v7+/v7kIgAAAAAAAAAAAAAAAAAAAAAAG3OMzs7Oz857DwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":8,"i":84,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABksAYrmyXhMAAAAAAAAAAAAAAAAAAAAAAA9vw+5eAND5/v50AAAAAAAAAAAAAAAAAAAUMmvF9rcZAABR9f75WwAAAAAAAAAAAAAAABJU5v7+3VYAAAF9/f6yNQAAAAAAAAAAAAAAAACF/v7ZdgQAAD7K/vGDCAAAAAAAAAAAAAAAAABr9P7VLQAAAD7w/twdAAAAAAAAAAAAAAAAAAAs9v7RMQAAAB/x/t0bAAAAAAAAAAAAAAAAAAAAX/7+NwAAABHG/tocAAAAAAAAAAAAAAAAAAAAABvb/umQJyrM/s0KAAAAAAAAAAAAAAAAAAAAAAAAc/j+/vTp/t8YAAAAAAAAAAAAAAAAAAAAAAAAAAAmVKj1/v7+z3MJAAAAAAAAAAAAAAAAAAAAAAAAAAAO7P7mo+3001ABAAAAAAAAAAAAAAAAAAAAAAAAY/7+YwAAJeH+gggAAAAAAAAAAAAAAAAAAAAAAEf+5QwAAAACqv4zAAAAAAAAAAAAAAAAAAAAAABg/v4SAAAAAFH+xgAAAAAAAAAAAAAAAAAAAAAAUP7+EgAAAACD/ncAAAAAAAAAAAAAAAAAAAAAAAXW/k4AAAABt/Q/AAAAAAAAAAAAAAAAAAAAAAAAQP3fGAACfv6yAAAAAAAAAAAAAAAAAAAAAAAAAABX7t53sf7ZGwAAAAAAAAAAAAAAAAAAAAAAAAAAABKaxMRlGQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":9,"i":7,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAOlcEFAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABb4P39EwAAAAAAAAAAAAAAAAAAAAAAAAAAAAAc6/79/aYSAAAAAAAAAAAAAAAAAAAAAAAAAAAAkP3+/f397nMGAAAAAAAAAAAAAAAAAAAAAAAAH/H90Ln9/f3nGAAAAAAAAAAAAAAAAAAAAAAAAE/+wQAIYtv+/8kSAAAAAAAAAAAAAAAAAAAAAABW/VAAAAC2/f6/DAAAAAAAAAAAAAAAAAAAAAAAr/2bAAAA6v3+hwAAAAAAAAAAAAAAAAAAAAAAAFb90ChVpvvt/uwqAAAAAAAAAAAAAAAAAAAAAAAS7v3+/f25JNj9mAAAAAAAAAAAAAAAAAAAAAAAAETw//6RCACG/t8jAAAAAAAAAAAAAAAAAAAAAAAARJ6ODAAACa/9oQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABY/eISAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAqb9fgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAw9f0mAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAHP+rAkAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAV2v4uAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAB7+pQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAuvQqAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA7fTgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="},{"d":9,"i":9,"x":"AAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAkOInJx18lAAAAAAAAAAAAAAAAAAAAAAAAAC2Y6v7+/v7++tOXBgAAAAAAAAAAAAAAAAAALpnw/v7jpoX7yP7l4WgAAAAAAAAAAAAAAAAAmer+/ruOCAAAvyjG9t/9FQAAAAAAAAAAAAAIfv3+6YALAAAAANIrRv7+/hUAAAAAAAAAAAAASPP+5DYAAAAAAyB04fL+/6IFAAAAAAAAAAAAAEvw/t9tirKyqdL75/7+/ugmAAAAAAAAAAAAAAAJr/T9//7++/7+/v7+/KsZAAAAAAAAAAAAAAAAAAAQiMOwkpnI/v7+/pYQAAAAAAAAAAAAAAAAAAAAAAAAAAAAov7+8WMDAAAAAAAAAAAAAAAAAAAAAAAAAAAAdvr+/loAAAAAAAAAAAAAAAAAAAAAAAAAAAAAZPL+/tMHAAAAAAAAAAAAAAAAAAAAAAAAAAAANvH+/vI7AAAAAAAAAAAAAAAAAAAAAAAAAAAAAIP+/vRAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA35/v6YAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAzk/v7QCAAAAAAAAAAAAAAAAAAAAAAAAAAAAABO//7+QgAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA0f7+iQAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAOP/6RkAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAABx/2wAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAAA=="}],"shock":{"w":100,"h":80,"x":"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dnd6f4GDhoqOkZWYm56jp6mqssG5k25ne5CkurWKUD9ZeZihnqCkz6kPAQ6QimtfY4KrwMzU2trX1c7Mx8G+u7q4pZeYnq2rqqmpqaqnqKanpqWlpKSjo6Oko6OjoaGio6Kjon2Ag4WJjI6TlZebn6OlpqiywLeRamh7kKKwp3hQTGaIqaCVm6Obn8K8ISVfe2hiZ2BTVllban+Sp7fG0dfZ2NXU1bmanJ+3vbq4t7a2srCwsK+srKuqqqmqqqmqqainqKmoqKiEhomMkJOVmJueo6alpq67tpFsaH2RoqqYcU9QboukxNunhHh1fXypxTk/q6KlpJyXkImBeXJqZF9eYmlwgZKYmJ+Uj5KVnJ2hpqqtsrO2ubm8vLy8uru4uLi2trWyr6+wsK+ui46RlJWXm5+io6OlrbizkGxqf5WkpIxlUmB3jKG1yN3Ab1RZb4mSrLclGW5qY1xZWFddY2NkYmBdWlhWTEA3NDAzSoJ/h29GTE9PU1daX2JnbnR4foaLkJWanqGoqqytsbS0uJKUmJmdoKOkpaaut62LcG2AlaKdgGBXZ36Onq+8ztmlXl99l5yLZldeGgkpSmBhZ21vcXNzc3Jzcm9tbW1wdn2BgHyLjI2LdXFwbWpoZmRhX11dWVlZV1dYV1hZW19jZ2tucHSVmZ6go6Klp6+3q4lub4SXnZJ2XFpvgY6bp7LD2cJ5WniOh21PQUk5Pi8GCBxUu8W9u7axqaSemZKPkJKWl5mWkY2Kj5KNlIuEhIOCgoKBgYGAgICAf39+fnx8e3p4eHh2c3NxnqCkpKSnsLmoiG9xh5mbim5bYnWFj5mkrLfIypJgbYR4X01RY4l2NT44DgEACa3f0NDQz9DLwr27ubi2s6+sqaWioZKTkZiZlpWTkpKSkI+Pjo2OjY2NjIyLi4uLi4yMjIyMjKKipqqytqeFbnSJmZaBaF9re4ePm6Wqs8PIom1ic2tcWGZ7lL6tJyVDOAogaLrS1drc29jU1NLS0M7NycPAvru3s7OhlJeXoKajoqGhoZ+enp6dnJubnJuamZmZmJqYmJmYmJmlqbG3pIJud4+akHdkYnGBiJCZo6mvvsitd2FkXlVhdIebtc3UvpKbZVcvNiQxRU1UZ4idrbnEzNPa3+Hh3djUzsnKtpebmqSzsrGxr66tqqqqqKimpqWlpaSkpKOko6KioaOisrOigG96kpqLcmNnd4WLkpqip627yraAWFlfY2t9jZywyNLO0smdSxlYYE83OTIpHhMODBEYISw4SWNzg5ensri6t6CNkI+YkpGUl5uhpaiqrbCxsrW1trm5uLm5uLm1trO1tJyAcH2RlINqX2x8hImRmJ+kqLLCtX1PTlxodIGKmKm7y9PWzZE9GzJJW4CHZmRjYmJhW09KQzw0KB4VDwoLCQ8aJSoubnlzfjwbJSYmLS0xNDY8P0JHTVBVXGBla250eH2Bholue4yJdWFfbXqBhoyRlpygqbWodENAWmx2foWPnq68xNfZo0YOJ05bZGl7iXJqamloaGhlYmBfXFdQS0hJSkpQUldXVXB/eYFpT1JRTUxJR0lFRENEQUBAPj4/PjxAP0JDRkdDhn9rXmFteHyCh4yRlJWgraJwREFeb3V5f4mUnqm2ydm4VxUeQlleZWlqc4R5amxra2poZWFfXFpZWFpdYmZnaGdnZGJtfHh9dWBhYmFhYmFiYmJkZWVkZGVlZmdnZ2hoamlpaGVbZHB3eXyBh4yOkZehl2tERWJwcnR6g4yVnqWwysJuGBU5U1tfZGhqam18fWpsamloZmNgX2FjZWdnaGhoZ2ZmZWVkanZ2d3ZmZWZmZWZmZmZmZ2dnZmZnZ2doaGdoaGhpaWlnb3R2en2AhIeLkpyOZD9CX25wcHZ8hY2TmaW1sHchBi1MV1xgZGdpaWlsdHxpZ2dmZmZlZGVnaGhoZ2dnZ2dmZ2ZmZWZvcnR1aWVnZ2ZnZ2dnZmdnZ2dnZ2hoaGhoaGlpaWlpcXN2enx/gYOJlYdbPEBdbG5ucnh+hIqQmKmqdSwOID9PV15hZGVnZ2hnaW56a2VmZmdnaGdoaGhnZ2ZlZGVlZGVlZGNkbHFwdGxkZmdmZmZmZmdnZ2hnZmdnZ2doZ2hoaGhoaHJ2eHp7foaNfFA3RFxoa21wdHh7goaOn55sKA8qRkxQWF1hY2RlZWVlZWhsc29laGdoaGhmZWZmZmRkYmJjZGJkY2RkY2lubm9tZGNkY2NkZGRkZGVlZWVkZWVlZmZmZ2dnZmdzdnd5gIZ0SjM/Wmhpam1wdHh6e4aUkWUnESlBT1NUVl1hYmRjZGNkZGVnbW9yZmdnZ2ZmZGJiYmJhY2JhYmNhYGFgYWBla21ubWJgYWJiY2NiYmJiYmNiY2NjY2RkZGVlZWRmc3R8gGpELTxXZGZpbW5wcnV4foqGWiIMIkFPTlNYWlteYGFjY2NjZGVnZ2xtc2hlZWVjYmFfX19fYGBhYWBgXl5fX19eYGhsbW1jX2BiYmJiYWFgYGBgYWFhYmJjYmJiY2NiY3l5YT0vP1ZfYmZpbW5wcXF5hHlOIA8mPUdNUlVYW1xaW15hYmJjZWZmZ2Zoam5nZGNiYWBfXFxdXl5fYGBfXl5eX15eXl1jaGprZV9gYWJiYWBfX19fX2BfYGBhYWFhYWFhYWFZOC07U1tfYWZpbG5ub3d8cEYYECg9RkdMUVVYWFlaWlpeYWNjZGVkZGZkY2dpaWNjYmBfXlxbW1xdXV5eXl1dXV1dXVxdX2ZoaGZeXmBgYGBfXl5eXl5fX19fYGBgYGBhYWFhJjlSV1leY2Voamxuc3loPBMPJjpCRUtNUFNVV1dZWltbXV9jY2NjYmNjYlxlZWhhYmFgXl1bWlpbW1tcXV1cW1tbXFxbW11gZWNkXVxdXl5eXl1dXV1dXV1eXl9fX2BgYGBgYExTVVldYWNmaGlydmAyDg0nNj1DR0lMT09QVFZXWVpcW1xdX19fX19fX19ZYGFlYGBfX15dWllYWFhZWVpaWllZWFhYWFZZXGBfYVxZWVtbXFxcW1taWlpaW1tdXV1dXl1dXV5QU1hcXmFiZ25wViYJESYyOTw/RUlLS0xNT1JVV1laWlhZWltbXFtaWVpbV1hbYV9dXV1cWldVVVVWVldXV1dWVFRVVFNTVFZaW15aVVVWWFlZWVhYV1dXV1dYWVlaWlpaWlpbUVVZW15gZmNKHwULHzE0Nzs+QERHSktNTk9RUlNUVVRUVFRWVldXVlVVVlVTV1tcWVpZV1ZUUVFQUVFSUlJSUVBPT09OTk9QVFdYV1FRUlNUVVVVVFRUVFNTU1NUVVVWVlZXV1FUV1hbXkMXAQgcKCwyNzk7Pj9CREdJS0xMTU1OT05PTk1PT1BQUVBQT1BPS1BUVlNUU1JQTkxKSkpLTExMTE1MS0tKSEdJTU9TVFROTk9PUFJRUE9PT05NTE1NTk9PUFBQUVE="},"nets":{"plain":[{"out":32,"scale":0.00553146,"b":[0.1398,0.2941,0.009149,0.2521,0.01736,0.0847,0.2004,0.2549,0.2154,-0.009899,-0.1183,0.08981,0.05384,-0.1871,0.1736,-0.06163,0.09629,-0.01073,0.04491,-0.1396,0.1546,0.04297,-0.0591,0.1741,0.1545,0.1214,-0.01324,0.2875,-0.111,0.0368,-0.2485,-0.01325],"w":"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"},{"out":10,"scale":0.00678559,"b":[0.04227,0.2543,0.1808,-0.2049,-0.03519,0.2111,-0.06439,0.1028,-0.1767,-0.04021],"w":"DPnxNPy6HCHL0dW5+Ask/JLpsxS/EgfTx8Htzif08RDZSDUsrDH+Ic4QxuncCcjOIAUh/DC/2w37HREmI9HLzx8DB9gaL7Mj3/HEjyv66QAM6SbzC+XZnrTXJTvzLBIvyxML1BMP2ArUEeUtGyreMCXm3t2jCyIF5xgL2ADtFfUy6Tfr883P0hoKHCyiyCcSBe/iuSbyHcTf4SUMnhHFw+AegQ3s2lgT/v37QTXD+gQQ+QgKE9UhMin1uwrU4M8X+8mzKiPK/d64MCftryDswwrow/3tCNkWI7UFNdsXmxLqOucHKkrlGirg6teq4wkMvhEkswAx2BkpJ9IC9QwWv+KqALD62LTeuyAv6dz2Ah338SEYLvQdGvEE9O0SEBQKDPks/y3PMJ0ozBEt8Rf61A/xMfLU5A3KBwIJkhPfJ+I="}],"conv":[{"k":5,"pool":1,"out":8,"scale":0.00390811,"b":[-0.0009898,0.2324,-0.1054,-0.01257,0.003467,0.05507,0.02653,0.1616],"w":"FjTOprtBLRKezDpEzp23T3BV+fpHcTtkMidE8w/u3xTY07GrpuLT5/nH1LPGCkE8BSMlTCQPKvIq7PD5HCD4ND/i/R9PY8LtHUpSMzsLErP3aFbFxSVAHgihLU9SEqzzRj766V9P+OW7H+TJAB7cF/VaVc8RKSkmHx7uAbvApJeyzuXU0RxQDQ8xVlJlanEy4xppM/3RAQo5YkvH1YzE0Q6+gZDHNBMo5gthMmhRDU8pE1MMMy1QQ15GLBr7Tkw3x9S2/MOlhcA="},{"k":5,"pool":1,"out":16,"scale":0.00386947,"b":[-0.02901,0.02108,0.08125,0.02541,0.02623,0.03591,-0.05154,0.03516,0.08475,-0.05641,-0.07123,-0.01208,-0.0331,-0.05478,-0.02844,-0.03632],"w":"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"},{"out":10,"scale":0.00357348,"b":[0.0385,0.04521,-0.02365,-0.0334,-0.002442,-0.04227,0.003726,0.01744,-0.008699,-0.04769],"w":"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"}],"top":[{"k":5,"pool":1,"out":8,"scale":0.00471345,"b":[0.002212,0.3365,0.00695,-0.1082,0.002138,0.1501,0.01986,0.2215],"w":"GC3Lr9BFOPyiwkBR4KrGS3hpEws8bFBxMxon4Om4BCn02qD5+Re0uB/s5IHq/grjrvcrUzgfMQpA/+/3OTz+JTMUIy5OV+4EJ0ZMOjAOJN79TUjl4CgsFg+1NDw3AqcSPirbvEMy6tm9DNa+7xjmGPJMTe0WKCojMiH3BsSysau96cTL1B1TDBYxTFFmWmU1Bi9YKw4C9PQYSzzc4Zra6RXSlqndNBck6QZSJVQ5/EEqHk8TLCNFM0UqCwHsKicUxOXB5srIosw="},{"k":5,"pool":1,"out":16,"scale":0.00393787,"b":[-0.04545,0.06858,0.06632,0.001179,0.08735,-0.0483,-0.07976,-0.03905,0.03969,-0.0443,-0.1328,0.04716,0.02495,-0.0736,0.02512,0.02923],"w":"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"},{"k":3,"top":1,"out":32,"scale":0.00375668,"b":[0.1003,-0.05916,0.04716,-0.00453,-0.1598,-0.0958,-0.04184,-0.009671,-0.08062,-0.03275,-0.08984,0.0561,0.02623,0.07336,-0.03638,0.003691,-0.02519,-0.09254,0.04233,0.05208,-0.005814,-0.0466,-0.02345,-0.02303,0.02145,-0.07702,-0.01661,-0.004646,0.0226,0.004498,-0.03883,0.01491],"w":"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"},{"out":10,"scale":0.00322214,"b":[0.1491,0.01161,-0.09141,-0.03759,0.08108,-0.03314,0.07075,0.04135,-0.09395,0.1484],"w":"Xvw857Q80ckfStQZzS9E6NjEvsva9xXXBrQ7BUkqu0/M4jXi6gXwvyGh7hvWOQsX2sNlMgtcovVWyuDJ+AXxJBU527MNMp72zQ/oJdLZ9g+wNQMNvf8SMkAnUO3sCBHi8criPhwGBfs3ufzGLP/C7eBJIIHg7eMb0V/9JOAaCQDWLvna1qb3Qsk41hGoshDfPNQZRyi8t+UOBBMUr8RJDoHQOwlaE0hBsAPR1eEx9CckC9KD69YxHvTu7LLt5vnhiSo2CxIJOQ7HSR5KSrtYDK8G1u8DUB2Y293xDUzdp/4Q6THH+7I9uSTD6vEeLqca4Pn2OSUkEvcU/+VOuxZW3gi2JNu0NQ7IEu4UTyD0FbYnHhkFMugewMYvFf451QbbGPdANyWv+xddHskD1g9FDU5Jxw4O4/RH0rWz7MAYDs0="}]},"results":{"main":{"plain":{"test":[0.0462,0.044,0.0436,0.0482,0.0456],"dx":[0.04552,0.08568,0.2912,0.53056,0.72754,0.83664,0.89428,0.92356,0.929],"dy":[0.04552,0.09602,0.3283,0.66822,0.88664,0.9501,0.96136,0.96234,0.96056]},"conv":{"test":[0.0099,0.0099,0.0104,0.0108,0.0113],"dx":[0.01046,0.01436,0.02964,0.08996,0.2488,0.48252,0.68422,0.80266,0.86622],"dy":[0.01046,0.0172,0.05664,0.18824,0.4306,0.67082,0.81778,0.89176,0.92494]},"top":{"test":[0.0156,0.017,0.0117,0.0176,0.0163],"dx":[0.01564,0.01668,0.01876,0.02038,0.02406,0.03416,0.05934,0.09322,0.13724],"dy":[0.01564,0.02106,0.03834,0.06942,0.11124,0.17224,0.2553,0.34776,0.41608]}},"aug":{"plain":{"test":[0.1546,0.1673,0.1782],"dx":[0.1667,0.16183,0.15713,0.15453,0.1513,0.16283,0.2037,0.30187,0.4978],"dy":[0.1667,0.1617,0.15667,0.15927,0.14927,0.1565,0.23353,0.4339,0.65297]},"conv":{"test":[0.0235,0.0323,0.0298],"dx":[0.02853,0.02677,0.0265,0.02743,0.0289,0.03363,0.0443,0.0778,0.16033],"dy":[0.02853,0.02667,0.0272,0.0256,0.02843,0.0346,0.05753,0.13117,0.3019]}},"few":{"n":[100,300,1000,3000,10000,55000],"plain":[0.24977,0.1632,0.1142,0.08733,0.0791,0.04552],"conv":[0.19627,0.11907,0.05863,0.0337,0.02607,0.01046]},"pass":{"n":[5,10,20,50,200],"new":[0.22711,0.14709,0.11239,0.07186,0.03792],"frozen":[0.16931,0.10835,0.07474,0.04574,0.02537],"tuned":[0.18672,0.12377,0.08908,0.05308,0.03244]},"saved":{"plain":0.0464,"conv":0.0101,"top":0.0158}}};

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

(function () {
  const { BLUE, ORANGE, GRAY, K, fx, num, whole, terms, rows, tx, n } = Play.kit, { max, min, round, floor, abs } = Math, S = 28;
  /* ---------- three trained networks read a digit ---------- */
  const OWN = 'own', DIGIT = [OWN, ...Array.from({ length: 10 }, (_, d) => String(d))], NETS = ['plain', 'conv', 'top'], NAME = ['Plain', 'Filters, dense end', 'Filters, largest value'];
  const kept = {}, once = (k, make) => { if (kept[k]) return kept[k]; const l = Object.keys(kept); if (l.length > 60) l.slice(0, 30).forEach(q => delete kept[q]); return (kept[k] = make()); };
  const picture = v => { const X = v.digit === OWN ? CONV.ink(v.ink || '') : CONV.digit(2 * +v.digit + (v.second ? 1 : 0)), Y = CONV.move(X, v.dx, v.dy, v.turn); return v.fit ? CONV.fit(Y) : Y; };
  const solve = v => once([v.digit, v.digit === OWN ? v.ink : v.second, v.dx, v.dy, v.turn, v.fit].join(), () => { const X = picture(v), r = NETS.map(k => CONV.run(k, X)); return { X, r, empty: Math.max(...X) < 0.2 }; });
  const path = (...l) => l.map(s => s.map(q => CONV.point(...q)).join('')).join('-'), FOUR = path([[4, 3], [3.5, 5], [3.5, 7], [5, 7.5], [7, 7.5], [9, 7.5]], [[8, 3], [7.8, 5], [7.5, 7.5], [7.3, 10], [7, 13]]);
  const BASE = { digit: '3', second: false, net: NAME[1], dx: 0, dy: 0, turn: 0, fit: false, ink: '' }, MOVED = { ...BASE, dx: 5 }, SMALL = { ...BASE, digit: OWN, ink: FOUR };
  // pixels as filled outlines, one line for each of five tones; the ways between them are walked twice and leave no trace
  function pixels(f, X, w, x0, y0, s, top) {
    for (let t = 1; t <= 5; t++) { const l = []; for (let j = 0; j < w; j++) for (let i = 0; i < w;) { const c = max(0, min(5, round(X[j * w + i] / top * 5))); let e = i + 1; while (e < w && max(0, min(5, round(X[j * w + e] / top * 5))) === c) e++; if (c === t) { const a = x0 + i * s, b = x0 + e * s + 0.4, u = y0 + j * s, d = u + s + 0.4; l.push([a, u], [b, u], [b, d], [a, d], [a, u]); if (l.length > 5) l.push(l[0]); } i = e; } if (l.length) f.line(l, { c: `color-mix(in srgb,var(--ink) ${20 * t}%,var(--bg))`, w: 0.1, area: true }); }
    f.line([[x0, y0], [x0 + w * s, y0], [x0 + w * s, y0 + w * s], [x0, y0 + w * s], [x0, y0]], { c: GRAY, w: 2 });
  }
  const known = v => (v.digit === OWN ? null : +v.digit), one = q => `${q.best}, ${fx(100 * min(q.p[q.best], 0.9994), 100 * q.p[q.best] > 98.5 ? 1 : 0)}%`;
  Play.add({
    id: 'read-my-handwriting', name: 'Read my handwriting', theory: { solve, picture },
    params: [{ name: 'digit', label: 'Digit', v: '3', of: DIGIT }, { name: 'second', label: 'Another writer', v: false }, { name: 'net', label: 'Show the network', v: NAME[1], of: NAME }, whole(num('dx', 'Move to the right, pixels', 0, -12, 12, 1)), whole(num('dy', 'Move down, pixels', 0, -12, 12, 1)), whole(num('turn', 'Turn clockwise, degrees', 0, -180, 180, 5)), { name: 'fit', label: 'Cut out and center first', v: false }, { name: 'ink', label: 'Drawing', v: '', hidden: true, drawn: true }],
    play: {
      about: 'Write a digit into the large square, with a pen, a finger or the mouse. Or take one from the test set, and move and turn it. Three networks try to read it.', still: true, glide: ['dx', 'dy', 'turn'],
      runs: [{ name: 'Start a new drawing', path: () => [{ set: { digit: OWN, ink: '', dx: 0, dy: 0, turn: 0 }, s: 0 }] }, { name: 'Move across', path: v => [{ set: { dx: -12 }, s: 0 }, { set: { dx: 12 }, s: 8 }, { set: { dx: v.dx }, s: 1.5 }] }],
      steps: [
        { name: 'Five pixels', ask: 'The network with filters and a dense end reads this three, with 87%. We move it to the right by five pixels. What does the network say then?', pick: ['Still 3, less surely', 'Another digit, very surely'], right: 1, wrong: { 0: 'The filters find the same edges. But each place has its own weights in the dense layer behind them.' }, from: BASE, set: MOVED, vs: true, then: 'It reads 2, with almost 100%. A move of five pixels makes a wrong answer that is surer than the right one before.' },
        { name: 'Forget the place', ask: 'The third network has filters too, but of each map it keeps only the largest value. What does it read at the new place?', pick: ['3', 'It is lost too'], right: 0, wrong: { 1: 'A move changes where the largest value sits. Does it change the value?' }, from: MOVED, set: { ...MOVED, net: NAME[2] }, then: 'It still reads 3, with 90%. It has fewer weights than both others.' },
        { name: 'Center it first', ask: 'All training images were cut out, scaled and centered. We now do the same with the moved three. Who reads it?', pick: ['Only the third network', 'All three'], right: 1, wrong: { 0: 'What is left of the move after the digit is centered?' }, from: MOVED, set: { ...MOVED, fit: true }, vs: true, then: 'All three. The same preparation for training and use is often worth more than a better network.' },
        { name: 'Upside down', ask: 'This is a 6. We turn it by 180 degrees. What do the networks read?', pick: ['6', '9', 'They are not sure'], right: 1, wrong: { 0: 'A turned filter is another filter. Nothing in the network knows about turns.', 2: 'Look at the turned digit yourself.' }, from: { ...BASE, digit: '6' }, set: { ...BASE, digit: '6', turn: 180 }, vs: true, then: 'All three read 9, and so would you. For some tasks a turn must change the answer. Then never put turned images into the training.' },
        { name: '99% sure', ask: 'This five comes from the test set. The plain network has its answer with a probability of 99%. Is it right?', pick: ['Yes, almost certainly', 'No'], right: 1, wrong: { 0: 'Look at its bars. Which digit has the 99%?' }, from: { ...BASE, digit: '3', net: NAME[0] }, set: { ...BASE, digit: '5', net: NAME[0] }, then: 'It reads 6. The probability says how sure the network is, not how often it is right. Look at the page on calibration in the section on logistic regression.' }
      ],
      lesson: [
        { say: 'This three comes from the test set. No network has seen it in training. The small squares show what the eight filters of the first layer find in it: edges in different directions.', set: BASE },
        { say: 'Move the digit. The maps of the filters move with it, pixel by pixel.', from: BASE, set: MOVED },
        { say: 'But the answer changes. The dense layer at the end has a separate weight for each place. The network that keeps only the largest value of each map does not care about the place.', from: MOVED, set: { ...MOVED, net: NAME[2] } },
        { say: 'Now write a digit yourself. If it is small or not in the center, cut it out and center it first, as was done with all the training images.', from: SMALL, set: { ...SMALL, fit: true } }
      ],
      challenge: {
        ask: 'Move this four by at most two pixels, so that the plain network and the one with the dense end both read it wrong, while the third one still reads it right.', given: ['digit', 'second', 'turn', 'fit'], from: { ...BASE, digit: '4', second: true },
        goals: v => { const q = solve(v), d = v.digit === OWN ? -1 : +v.digit, s = abs(v.dx) + abs(v.dy); return [{ say: 'The plain network is wrong', is: `reads ${q.r[0].best}`, ok: q.r[0].best !== d }, { say: 'The one with the dense end is wrong', is: `reads ${q.r[1].best}`, ok: q.r[1].best !== d }, { say: 'The third one is right', is: `reads ${q.r[2].best}`, ok: q.r[2].best === d }, { say: 'Moved by at most two pixels, right and down together', is: String(s), ok: s <= 2 }]; },
        hint: 'A digit is 20 pixels high and less wide. In which direction has the training seen the smallest differences of place?', solution: [{ dx: 0, dy: -2 }],
        then: 'Two pixels up are enough. Most digits fill the full height of 20 pixels, so their upper and lower ends are always at the same place, and the dense layers rely on it.'
      }
    },
    limits: [{ when: (v, f) => f.out.outside, say: 'Part of the digit has left the image.' }, { when: (v, f) => f.out.empty, say: 'The sheet is empty. The networks still give an answer, because they have no way to say “nothing”.' }],
    make(f, v) {
      const q = solve(v), k = max(0, NAME.indexOf(v.net)), r = q.r[k], X0 = 60, Y0 = 90, s = 15, own = v.digit === OWN, d = known(v), G = v.ref, g = G && solve(G);
      f.text(X0, 44, own ? 'Write here' : v.fit ? 'What the networks get: 28 × 28 pixels, cut out and centered' : 'What the networks get: 28 × 28 pixels', { at: 0, size: 26 }); pixels(f, q.X, S, X0, Y0, s, 1); f.colorKey(X0 + 170, Y0 + S * s + 48, [0, 20, 40, 60, 80, 100].map(p => (p ? `color-mix(in srgb,var(--ink) ${p}%,var(--bg))` : 'bg')), [[0.5, '0'], [3, '0.5'], [5.5, '1']], { w: 240, h: 16, title: 'pixel' });
      // the first layer
      const M = r.maps[0]; f.text(X0, 630, M ? 'What the eight filters of the first layer find' : 'The plain network has no filters. The values of its 32 hidden units:', { at: 0, size: 26 });
      if (M) { const top = max(0.3, ...M.map(Z => Z.reduce((a, b) => max(a, b), 0))); M.forEach((Z, i) => pixels(f, Z, S, X0 + 126 * i, 660, 4.1, top)); }
      else { const L = CONV.net('plain')[0], h = Array.from({ length: 32 }, (_, u) => { let a = L.b[u]; for (let i = 0; i < S * S; i++) a += L.W[u * S * S + i] * q.X[i]; return max(0, a); }), top = max(1, ...h); f.line([[X0, 780], [X0 + 32 * 30, 780]], { c: GRAY, w: 2 }); h.forEach((a, u) => { if (a > 0) f.line([[X0 + 30 * u + 15, 780], [X0 + 30 * u + 15, 780 - 110 * a / top]], { c: BLUE, w: 18 }); }); }
      // the ten probabilities
      const bx = 600, by = 90, dh = 42; f.text(bx, 44, 'Probability of each digit', { at: 0, size: 26 }); r.p.forEach((p, i) => { const y = by + 14 + dh * i; f.text(bx, y, String(i), { at: 0.5, size: 26, c: i === d ? BLUE : K }); if (g) f.line([[bx + 28, y + 13], [bx + 28 + 300 * max(0.004, g.r[k].p[i]), y + 13]], { c: GRAY, w: 6 }); f.line([[bx + 28, y], [bx + 28 + 300 * max(0.004, p), y]], { c: i === r.best ? ORANGE : GRAY, w: 20 }); if (p > 0.01) f.text(bx + 40 + 300 * p, y, `${fx(100 * min(p, 0.9994), 100 * p > 98.5 ? 1 : 0)}%`, { at: 0, size: 24 }); });
      const list = z => [...NAME.map((t, i) => [t, one(z.r[i]), i === k ? ORANGE : K]), ['Right answer', d == null ? 'you know it' : String(d), BLUE], ['Weights', CONV.weights(NETS[k]).toLocaleString('en-US')]]; rows(f, 1080, 110, list(q), v, G && list(g));
      // the sheet
      if (own) { const put = t => ({ ink: t }), at = (x, y) => [(x - X0) / s - 0.5, (y - Y0) / s - 0.5], room = t => t.length < 1500; f.pad = { x: X0, y: Y0, w: S * s, h: S * s, down: (x, y, w) => (room(w.ink) ? { ...(w.dx || w.dy || w.turn ? { dx: 0, dy: 0, turn: 0 } : {}), ...put(w.ink + (w.ink ? '-' : '') + CONV.point(...at(x, y))) } : {}), move: (x, y, w) => { const l = CONV.strokes(w.ink), z = l.length ? l[l.length - 1] : null, p = at(x, y); if (!z || !room(w.ink)) return null; const e = z[z.length - 1]; return Math.hypot(e[0] - p[0], e[1] - p[1]) < 1 ? null : put(w.ink + CONV.point(...p)); } }; }
      const lost = !v.fit && (v.dx || v.dy || v.turn) && (() => { const A = own ? CONV.ink(v.ink || '') : CONV.digit(2 * +v.digit + (v.second ? 1 : 0)), m = Z => Z.reduce((a, b) => a + b, 0); return m(q.X) < 0.95 * m(A); })();
      f.out = { best: q.r.map(z => z.best), p: q.r.map(z => z.p[z.best]), outside: !!lost, empty: q.empty, d };
      f.tip = (x, y) => { const i = floor((y - by + 7) / dh); if (x < bx - 20 || x > bx + 400 || i < 0 || i > 9 || y > by + 420) return null; const z = r.z[i], w = Math.log(r.z.reduce((a, b) => a + Math.exp(b - 20), 0)) + 20; return { title: `The digit ${i}`, tex: tx`p_${n(i, 0)}=\exp(${n(z, 1)}-${n(w, 1)})=${n(r.p[i], 3)}`, say: 'The first number is the output of the network for this digit. The second one makes all ten probabilities add up to one.', at: [bx + 28 + 300 * r.p[i], by + 14 + dh * i] }; };
      f.save('pixels', 'The pixels', ['row', 'column', 'value'], () => Array.from(q.X, (a, i) => [floor(i / S), i % S, +a.toFixed(4)]), 'The picture that the networks get, rows from above');
      terms(f, 'networks trained on 55 000 digits of MNIST (Y. LeCun and C. Cortes, CC BY-SA 3.0), weights rounded to 8 bits.');
      const a = f.out.best; if (q.empty) return 'Write a digit into the square.'; return `${d == null ? '' : `The digit is ${d}. `}The plain network reads ${a[0]}, the one with filters and a dense end ${a[1]}, and the one that keeps the largest values ${a[2]}.`;
    }
  });
})();

/* ---------- TeX to MathML, for equations whose numbers change on the page ----------
   The build sets the fixed equations of a page with MathJax. Those of the playgrounds carry the current numbers, so they are set
   here, in the browser, as MathML. Only the commands below are known; any other throws, and tools/check-playgrounds.js reads
   the equations of every playground at many points. A line break \\ starts a new row. */
const texToMathML = (function () {
  const SYMBOL = { alpha: 'α', beta: 'β', gamma: 'γ', delta: 'δ', varepsilon: 'ε', zeta: 'ζ', theta: 'θ', lambda: 'λ', mu: 'μ', nu: 'ν', pi: 'π', rho: 'ρ', sigma: 'σ', tau: 'τ', phi: 'φ', psi: 'ψ', kappa: 'κ', omega: 'ω', Gamma: 'Γ', Lambda: 'Λ', Delta: 'Δ', Sigma: 'Σ', infty: '∞' };
  const OPERATOR = { times: '×', cdot: '⋅', Rightarrow: '⇒', rightarrow: '→', ge: '≥', le: '≤', ne: '≠', approx: '≈', propto: '∝', circ: '∘', dots: '…', '%': '%', '{': '{', '}': '}' };
  const SPACE = { ',': 0.167, ':': 0.222, ';': 0.278, '!': -0.167, ' ': 0.25, quad: 1, qquad: 2 };
  const BIG = { sum: '∑', int: '∫', oint: '∮' }, WORD = ['sin', 'cos', 'tan', 'cot', 'ln', 'max', 'min'];
  const ACCENT = { dot: '˙', hat: '^', tilde: '~', overline: '¯' };
  const STYLE = { mathrm: 'normal', mathbf: 'bold', boldsymbol: 'bold' };
  const esc = s => s.replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;');
  const mo = (s, more = '') => `<mo${more}>${esc(s)}</mo>`, row = l => (l.length === 1 ? l[0] : `<mrow>${l.join('')}</mrow>`);
  const PRIMES = ['', '′', '″', '‴'];
  return function (tex) {
    const t = tex.match(/\\text\{[^}]*\}|\\[a-zA-Z]+|\\[\s\S]|\d+(?:\.\d+)?|\s+|[\s\S]/g).filter(x => x.trim() || x[0] === '\\'); let i = 0;
    const fail = m => { throw new Error(`${m} in the equation ${tex}`); };
    const raw = () => { if (t[i++] !== '{') fail('A { is missing'); let s = '', d = 1; for (; i < t.length; i++) { if (t[i] === '{') d++; if (t[i] === '}' && !--d) { i++; return s; } s += t[i]; } return fail('A } is missing'); };
    const delim = () => { const x = t[i++]; return x === '.' ? '' : x === '\\{' ? '{' : x === '\\}' ? '}' : x; };
    const arg = () => { if (t[i] !== '{') return atom(); i++; const l = list(x => x === '}'); if (t[i++] !== '}') fail('A } is missing'); return row(l); };
    function atom() {
      const x = t[i++]; if (x == null) fail('Something is missing');
      if (x === '{') { i--; return arg(); }
      if (/^\d/.test(x)) return `<mn>${x}</mn>`;
      if (/^[a-zA-ZͰ-Ͽ]$/.test(x)) return `<mi>${x}</mi>`;
      if (x[0] !== '\\') return x === '-' ? mo('−') : '()[]|'.includes(x) ? mo(x, ' stretchy="false"') : /^[=+/<>,.:;'−–*]$/.test(x) ? mo(x) : fail(`${x} is not known`);
      const c = x.slice(1);
      if (SYMBOL[c]) return `<mi${/[A-Z]/.test(c) ? ' mathvariant="normal"' : ''}>${SYMBOL[c]}</mi>`;
      if (OPERATOR[c]) return mo(OPERATOR[c]); if (c in SPACE) return `<mspace width="${SPACE[c]}em"></mspace>`;
      if (BIG[c]) return mo(BIG[c], ' largeop="true"'); if (WORD.includes(c)) return `<mi>${c}</mi>`;
      if (c === 'dd') return '<mi mathvariant="normal">d</mi>';
      if (c === 'frac') { const a = arg(); return `<mfrac>${a}${arg()}</mfrac>`; }
      if (c === 'tfrac') { const a = arg(); return `<mstyle displaystyle="false" scriptlevel="0"><mfrac>${a}${arg()}</mfrac></mstyle>`; }
      if (c === 'sqrt') return `<msqrt>${arg()}</msqrt>`;
      if (c.startsWith('text{')) return `<mtext>${esc(c.slice(5, -1)).replace(/^ | $/g, '\u00a0')}</mtext>`;
      if (ACCENT[c]) return `<mover accent="true">${arg()}<mo${c === 'overline' ? ' stretchy="true"' : ''}>${ACCENT[c]}</mo></mover>`;
      if (STYLE[c]) { const s = t[i] === '{' ? raw() : t[i++]; if (/[\^_{}]/.test(s)) fail(`${x}{${s}} would be shown as code: put the letters into braces one by one`); return s.length === 1 && c === 'mathrm' ? `<mi mathvariant="normal">${s}</mi>` : `<mi style="font-weight:${STYLE[c]};font-style:normal">${esc(SYMBOL[s.slice(1)] || s)}</mi>`; }
      if (c === 'left') { const a = delim(), l = list(q => q === '\\right'); if (t[i++] !== '\\right') fail('A \\right is missing'); const b = delim(), side = (d, f) => (d ? mo(d, ` stretchy="true" form="${f}"`) : ''); return `<mrow>${side(a, 'prefix')}${l.join('')}${side(b, 'postfix')}</mrow>`; }
      if (c === 'bigg') return mo(delim(), ' stretchy="true" minsize="2.4em"');
      return fail(`${x} is not known`);
    }
    function list(end) {
      const out = [];
      while (i < t.length && !end(t[i])) {
        const at = t[i], under = at === '\\sum' || at === '\\max' || at === '\\min'; let base = atom(), sub = null, sup = null, prime = 0;
        while (t[i] === '_' || t[i] === '^' || t[i] === "'") { if (t[i] === "'") { prime++; i++; } else if (t[i++] === '_') sub = arg(); else sup = arg(); }
        if (prime) sup = row([mo(PRIMES[prime]), ...(sup ? [sup] : [])]);
        const k = under ? ['munder', 'mover', 'munderover'] : ['msub', 'msup', 'msubsup'];
        if (sub || sup) base = `<${k[sub ? (sup ? 2 : 0) : 1]}>${base}${sub || ''}${sup || ''}</${k[sub ? (sup ? 2 : 0) : 1]}>`; out.push(base);
      }
      return out;
    }
    const lines = []; while (i < t.length) { lines.push(row(list(x => x === '\\\\'))); i++; }
    return `<math display="block">${lines.length > 1 ? `<mtable displaystyle="true" columnalign="left" rowspacing="0.6em">${lines.map(l => `<mtr><mtd style="text-align:left">${l}</mtd></mtr>`).join('')}</mtable>` : lines[0]}</math>`;
  };
})();

/* What a reader has done, kept in this browser only: { <slug>: { p: [numbers of the solved problems], done: true } } under "mae5020-progress".
   A page shows it in every element with data-progress="<slug>" and data-of="<number of problems>", and sums it up in data-total="<slug> <slug> ...". */
const Progress = (() => {
  const KEY = 'mae5020-progress', plain = o => (o && typeof o === 'object' && !Array.isArray(o) ? o : {}), all = () => { try { return plain(JSON.parse(localStorage.getItem(KEY) || '{}')); } catch (e) { return {}; } };
  const of = slug => { const r = plain(all()[slug]); return { p: Array.isArray(r.p) ? [...new Set(r.p.filter(n => Number.isInteger(n) && n > 0))] : [], done: r.done === true }; };
  const keep = (slug, r) => { const o = all(); if (r.p.length || r.done) o[slug] = r; else delete o[slug]; try { localStorage.setItem(KEY, JSON.stringify(o)); } catch (e) { /* no room or not allowed: the page works without it */ } paint(); };
  const solve = (slug, n) => { const r = of(slug); if (!r.p.includes(n)) { r.p.push(n); keep(slug, r); } }, finish = (slug, on) => keep(slug, { ...of(slug), done: on });
  function paint() {
    document.querySelectorAll('[data-progress]').forEach(e => { const r = of(e.dataset.progress), l = [r.done ? '✓ marked as read' : '', r.p.length ? `${r.p.length} of ${e.dataset.of} problems solved` : ''].filter(Boolean); e.textContent = l.join(', '); e.hidden = !l.length; });
    document.querySelectorAll('[data-total]').forEach(e => { const l = e.dataset.total.split(' '), n = l.filter(s => of(s).done).length; const m = l.reduce((s, k) => s + of(k).p.length, 0), all = [...document.querySelectorAll('[data-progress]')].filter(q => l.includes(q.dataset.progress)).reduce((s, q) => s + +q.dataset.of, 0), to = l.find(s => !of(s).done), a = to && document.querySelector(`li a[href$="learn/${to}.html"]`);
      e.replaceChildren(); e.hidden = !n && !m; if (e.hidden) return; e.append(`${n} of ${l.length} sections marked as read, ${m} of ${all} problems solved.`); if (a) { const q = document.createElement('a'); q.href = a.href; q.className = 'inl'; q.textContent = a.textContent; e.append(' Next: ', q); } });
  }
  // the page read last, under "mae5020-last": the home page offers to continue there. The path that a reader follows, under "mae5020-path": the links below a section go along it
  const read = k => { try { return plain(JSON.parse(localStorage.getItem(k) || '{}')); } catch (e) { return {}; } }, write = (k, o) => { try { localStorage.setItem(k, JSON.stringify(o)); } catch (e) { /* not kept */ } };
  const last = (S, id, page) => { clearTimeout(last.t); last.t = setTimeout(() => { const n = document.querySelector('.beside .next'); write('mae5020-last', { slug: S.slug, title: S.title, url: S.url + '#' + id, page, next: n ? [n.lastChild.textContent, new URL(n.getAttribute('href'), 'https://x/' + S.url).pathname.slice(1)] : null }); }, 400); };
  const follow = slug => write('mae5020-path', { slug });
  function goOn() {
    const e = document.getElementById('goOn'); if (!e) return; const o = read('mae5020-last'), text = s => typeof s === 'string' && s, ok = u => typeof u === 'string' && /^(learn|start|paths)\/[\w-]+\.html(#[\w-]+)?$/.test(u); e.hidden = true; if (!text(o.title) || !ok(o.url)) return;
    const done = of(o.slug).done && Array.isArray(o.next) && text(o.next[0]) && ok(o.next[1]), a = document.createElement('a'); a.href = done ? o.next[1] : o.url; a.textContent = done ? o.next[0] : o.title; const b = document.createElement('b'); b.textContent = done ? 'Go on:' : 'Continue:';
    e.replaceChildren(b, ' ', a, done ? `. You marked “${o.title}” as read.` : text(o.page) ? `, at “${o.page}”.` : '.'); e.hidden = false;
  }
  function along() {
    const at = document.querySelector('[data-way]'); if (at) follow(at.dataset.way); const e = document.querySelector('.beside[data-ways]'); if (!e) return;
    document.querySelectorAll('.inpath[data-path] a').forEach(a => a.addEventListener('click', () => follow(a.closest('.inpath').dataset.path)));
    const w = JSON.parse(e.dataset.ways), l = w[read('mae5020-path').slug]; if (l) e.querySelectorAll('a').forEach((a, i) => { a.href = l[i].url; a.firstChild.textContent = l[i].what; a.lastChild.textContent = l[i].title; });
  }
  addEventListener('pageshow', goOn); along(); goOn();
  addEventListener('storage', e => { if (e.key === KEY || e.key === null) paint(); }); addEventListener('pageshow', paint); paint();
  return { of, solve, finish, paint, last };
})();

/* The rank of the pages for a question. Only calculation, so that it can be tested without a page (tools/check-search.js).
   An entry is [title, address, kind, where, theme, more words or the definition, other names]. A word of the question has to be in the
   title, the entry or the text of the page, at the beginning of a word. When no page has all the words, those with the rarest of them
   come first, and the reader is told so. */
const Find = (() => {
  const KIND = { Definition: 6, 'Start here': 6, Topic: 5, Section: 4, Playground: 3, Review: 3, Path: 2, Course: 7, Basics: 5, Schedule: 3, Tool: 2, Notebook: 0, Page: 1 };
  const SMALL = new Set('a an and are as at be between by calculate can compute could derive did difference do does explain find for formula from function get give has have how i in interactive is it its keep large many mean means me most much must my need of off on one or really should so solve some step that the their there this to use used using vs versus was what when where which why will with work works would you your'.split(' '));
  // other spellings and other words for the same thing
  const ALSO = { aerofoil: 'airfoil', aeroplane: 'airplane', airliner: 'airplane', aircraft: 'airplane', swept: 'sweep', centre: 'center', modelling: 'modeling', vapour: 'vapor', colour: 'color', metre: 'meter', optimisation: 'optimization', linearised: 'linearized', discretisation: 'discretization', behaviour: 'behavior', komega: 'k-ω', kω: 'k-ω', minimise: 'minimize', maximise: 'maximize', rho: 'density', yplus: 'y+', delays: 'delay' };
  const flat = s => s.replace(/Γ/g, ' gammacap ').normalize('NFD').replace(/[\u0300-\u036f]/g, '').replace(/[’‘']/g, '').toLowerCase();
  const clean = s => ' ' + flat(s).replace(/[^a-z0-9α-ω+]+/g, ' ').trim() + ' ', stem = x => (x.length > 3 && /[^s]s$/.test(x) ? x.slice(0, -1) : x), start = x => (x.length > 1 ? ' ' + x : ` ${x} `);
  const root = x => (x.length > 6 ? x.replace(/(ations?|ating|ated|ing|ers?|ed|ly|es?)$/, '') : x);      // only for the closest pages
  function prepare(rows) {
    let list = rows.map(r => ({ r, title: clean(r[0]), names: (r[6] || []).map(clean), all: clean(r.slice(0, 6).concat(r[6] || []).join(' ')), text: /^(Page|Start here|Tool)$/.test(r[2]) ? r[1] : '' }));
    const at = new Map(list.filter(o => o.r[2] === 'Section').map(o => [o.r[1], o]));      // the first page of a section is the section
    return list.filter(o => { const s = o.text && at.get(o.r[1].split('#')[0]); if (!s || s.title !== o.title) return true; s.text = o.text; return false; });
  }
  const kept = ask => { const every = ask.trim().split(' ').filter(Boolean), some = every.filter(x => !SMALL.has(x)); return some.length ? some : every; }, words = ask => kept(ask).map(stem);
  function score(o, ask, w, inText) {
    const phrase = ' ' + w.join(' ');
    return (o.title === ask ? 40 : 0) + (o.names.includes(ask) ? 40 : 0) + (o.title.startsWith(phrase) ? 12 : 0) + (w.length > 1 && inText(o, w.join(' ')) ? 4 : 0) + w.reduce((n, x) => n + (o.title.includes(start(x)) ? 10 : o.names.some(m => m.startsWith(' ' + x)) ? 5 : o.all.includes(start(x)) ? 1 : 0), 0) + KIND[o.r[2]];
  }
  // the number of changed letters, up to 2; two letters in the wrong order are one change
  function far(a, b) {
    if (Math.abs(a.length - b.length) > 2) return 3; const d = [...Array(a.length + 1)].map((_, i) => [i]); for (let j = 1; j <= b.length; j++) d[0][j] = j;
    for (let i = 1; i <= a.length; i++) for (let j = 1; j <= b.length; j++) { d[i][j] = Math.min(d[i - 1][j] + 1, d[i][j - 1] + 1, d[i - 1][j - 1] + (a[i - 1] === b[j - 1] ? 0 : 1)); if (i > 1 && j > 1 && a[i - 1] === b[j - 2] && a[i - 2] === b[j - 1]) d[i][j] = Math.min(d[i][j], d[i - 2][j - 2] + 1); }
    return d[a.length][b.length];
  }
  let known = null, from = null;
  function vocabulary(list, texts) { if (from === texts && known) return known; known = new Map(); from = texts; const add = (s, k) => { for (const x of s.split(' ')) if (x.length > 3 && /^[a-z]+$/.test(x)) known.set(x, (known.get(x) || 0) + k); }; for (const o of list) { add(o.title, 5); o.names.forEach(n => add(n, 5)); } for (const k in texts || {}) add(texts[k], 1); return known; }
  function spelled(w, list, texts) {      // the question with the nearest known words in place of the unknown ones
    const V = vocabulary(list, texts); let changed = false; const all = [...V.keys()].map(k => ' ' + k).join('');
    const l = w.map(x => { const y = stem(x); if (x.length < 5 || !/^[a-z]+$/.test(x) || all.includes(' ' + y)) return x; const most = x.length > 8 ? 2 : 1; let best = null, b = [3, 0]; for (const [k, n] of V) { if (n < 2 || k[0] !== x[0]) continue; const f = far(x, k); if (f <= most && (f < b[0] || (f === b[0] && n > b[1]))) { best = k; b = [f, n]; } } if (!best) return x; changed = true; return best; });
    return changed ? l.join(' ') : '';
  }
  // "a plane" is an airplane, but "plane flow" and "the plane of symmetry" are not
  const airplane = q => q.replace(/\b(an?|the|my|your|do|does|can|how|why|are|is|big|small|large|heavy|paper)(\s+)(planes?)\b(?!\s+(?:flows?|waves?|walls?|jets?|shocks?|sheets?|surfaces?|stress|strain|mixing|couette|poiseuille|channel|of|through|at|normal|parallel))/gi, (m, a, s, p) => `${/^an?$/i.test(a) ? 'an' : a}${s}air${p.toLowerCase()}`).replace(/\bplanes?(?=\s+(?:fl(?:y|ies|ying)|stalls?|lands?|landing|takes?|taking|wings?|crash|turns?|climbs?)\b)/gi, m => 'air' + m.toLowerCase());
  const other = s => s.trim().split(' ').map(x => clean(ALSO[x] || ALSO[stem(x)] || x).trim()).join(' ');
  /* texts is null until the text of the pages is loaded. → { hits: [entry …], near: the last ones have only some of the words, all: how many have all of them, mean: the spelling that was used } */
  function find(question, list, texts) {
    question = airplane(question); let ask = clean(question.replace(/\bk[\s-]*omega\b/gi, 'k-ω').replace(/\by\s*plus\b/gi, 'y+').replace(/\brans\b/gi, 'rans')); if (!ask.trim()) return { hits: [], near: false, mean: '', all: 0 };
    const inText = (o, x) => !!texts && !!texts[o.text] && texts[o.text].includes(start(x)), strict = a => { const w = words(a); return list.filter(o => w.every(x => o.all.includes(start(x)) || inText(o, x))).map(o => [score(o, a, w, inText), o]).sort((a, b) => b[0] - a[0]).map(x => x[1]); };
    let hits = strict(ask), mean = ''; if (!hits.length) { const b = ` ${other(ask)} `; if (b !== ask) { ask = b; hits = strict(ask); } }
    if (!hits.length && texts) { const s = spelled(kept(ask), list, texts); if (s) { mean = s; ask = ` ${s} `; hits = strict(ask); } }
    // a week of the schedule names many words, but it answers no question of three words or more: it goes to the end, and does not count
    if (words(ask).length > 2 && !/ week /.test(ask)) hits = hits.filter(o => o.r[2] !== 'Schedule').concat(hits.filter(o => o.r[2] === 'Schedule'));
    const all = hits.length, sure = hits.filter(o => o.r[2] !== 'Schedule').length; if (!texts || sure > 3 || (sure && words(ask).length < 3)) return { hits, near: false, mean, all };
    const w = [...new Set(words(ask).map(root))].filter(x => x.length > 1 || /[α-ω]/.test(x)), pages = list.filter(o => o.r[2] !== 'Notebook' && o.r[2] !== 'Topic');
    const N = Object.keys(texts).length, weight = w.map(x => { const n = Object.keys(texts).reduce((n, k) => n + (texts[k].includes(start(x)) ? 1 : 0), 0); return n ? Math.log(1 + N / n) : 0; }), sum = weight.reduce((a, b) => a + b, 0);
    const pts = o => { let s = 0, had = 0; const t = texts[o.text] || '', long = Math.sqrt(300 / Math.max(300, t.length / 6)); w.forEach((x, i) => { const n = t ? t.split(start(x)).length - 1 : 0, title = o.title.includes(start(x)), name = o.all.includes(start(x)); if (n || title || name) had += weight[i]; s += weight[i] * ((title ? 1 : name ? 0.5 : 0) + (n ? 1 + 0.6 * long * Math.log(n) : 0)); }); for (let i = 1; i < w.length; i++) if (t.includes(`${start(w[i - 1])}`) && new RegExp(` ${w[i - 1].replace(/\+/g, '\\+')}[a-z]* ${w[i].replace(/\+/g, '\\+')}`).test(t + o.all)) s += 0.5 * (weight[i] + weight[i - 1]); return [s * had / sum + 0.1 * KIND[o.r[2]], had / sum]; };
    const more = !sum ? [] : pages.filter(o => !hits.includes(o)).map(o => [...pts(o), o]).filter(x => x[1] > 0.34).sort((a, b) => b[0] - a[0]).slice(0, 10).map(x => x[2]); if (more.length && !sure) return { hits: more.concat(hits), near: true, mean, all: 0 }; return { hits: hits.concat(more), near: more.length > 0, mean, all };
  }
  return { prepare, find, clean, words };
})();

/* Finding the way, on every page: the list of all topics under the bar, the search, and on the home page the place in the menu. */
(() => {
  const $ = id => document.getElementById(id), body = document.body, root = document.querySelector('meta[name=root]').content, bMenu = $('bMenu'), map = $('sitemap'), find = $('find'), q = $('q'), hits = $('hits');
  { const a = map.querySelector(`[data-section="${location.pathname.split('/').pop().replace(/\.html$/, '')}"]`) || (body.dataset.part && map.querySelector(`[data-part="${body.dataset.part}"]`)); if (a) a.setAttribute('aria-current', 'page'); }

  /* ---------- the list of topics ---------- */
  const menu = (on, back) => { map.hidden = !on; bMenu.setAttribute('aria-expanded', on); if (on) { const a = map.querySelector('[aria-current]'); if (a) a.scrollIntoView({ block: 'nearest' }); } else if (back) bMenu.focus(); };
  bMenu.onclick = () => menu(map.hidden); map.addEventListener('click', e => { if (e.target.closest('a')) menu(false); });
  document.addEventListener('pointerdown', e => { if (!map.hidden && !map.contains(e.target) && !bMenu.contains(e.target)) menu(false); });
  map.addEventListener('focusout', e => { if (e.relatedTarget && !map.contains(e.relatedTarget) && e.relatedTarget !== bMenu) menu(false); });

  /* ---------- who made the site: the box behind the logo of the university ---------- */
  const who = $('who'), bWho = $('bWho'), box = (on, back) => { who.hidden = !on; bWho.setAttribute('aria-expanded', on); if (on) who.querySelector('a').focus({ preventScroll: true }); else if (back) bWho.focus({ preventScroll: true }); };
  bWho.onclick = () => box(who.hidden); document.addEventListener('pointerdown', e => { if (!who.hidden && !who.contains(e.target) && !bWho.contains(e.target)) box(false); });
  who.addEventListener('focusout', e => { if (e.relatedTarget && !who.contains(e.relatedTarget) && e.relatedTarget !== bWho) box(false); });
  addEventListener('keydown', e => { if (e.key === 'Escape' && !who.hidden) box(false, true); });

  const noKeys = () => { try { return JSON.parse(localStorage.getItem('mae5020-look') || '{}').keys === false; } catch (e) { return false; } };      // the switch in Appearance
  /* ---------- search: the titles and terms are loaded when it is opened for the first time, then the text of all pages. find.js ranks them ---------- */
  let list = null, texts = null; const script = (src, done) => { const s = document.createElement('script'); s.src = root + src; s.onload = done; s.onerror = () => { if (!list || !list.length) { list = null; $('found').textContent = 'The search could not be loaded.'; } }; document.head.append(s); };
  function load() {
    if (list) return; list = [];
    script(body.dataset.search, () => { list = Find.prepare(window.OASEARCH); look(); script(body.dataset.words, () => { texts = {}; for (const k in window.OATEXT) texts[k] = Find.clean(window.OATEXT[k]); look(); }); });
  }
  // a piece of the text around the first of the words
  function piece(u, w, title) { const all = window.OATEXT[u], t = all.startsWith(title + ' ') ? all.slice(title.length + 1) : all, at = w.map(x => { const m = new RegExp('(^|[^a-z0-9])' + x.replace(/[+]/g, '\\+'), 'i').exec(t); return m ? m.index : -1; }).filter(i => i >= 0), i = Math.min(...at); if (!at.length) return ''; const a = i < 50 ? 0 : t.indexOf(' ', i - 50) + 1; return (a ? '… ' : '') + t.slice(a, a + 130).replace(/\s+\S*$/, '') + ' …'; }
  function look() {
    hits.replaceChildren(); $('found').textContent = ''; const w = Find.words(Find.clean(q.value)); if (!w.length || !list || !list.length) return;
    const { hits: l, near, mean, all } = Find.find(q.value, list, texts), used = mean ? Find.words(Find.clean(mean)) : w, n = near ? all : l.length;
    $('found').textContent = (mean ? `Shown for “${mean}”. ` : '') + (near ? `${n ? (n === 1 ? 'One page has all these words' : `${n} pages have all these words`) : 'No page has all of these words'}. ${n ? 'After it, the' : 'The'} closest pages:` : n > 30 ? `The first 30 of ${n} results` : n === 1 ? '1 result' : n ? `${n} results` : texts ? 'Nothing found. Try another word.' : 'Searching …');
    for (const { r: [t, u, kind, where, cls, says], text } of l.slice(0, 30)) { const li = document.createElement('li'), a = document.createElement('a'), b = document.createElement('b'), s = document.createElement('span'), more = kind === 'Definition' ? says : texts && window.OATEXT[text] ? piece(text, used, t) : ''; a.href = /^https?:/.test(u) ? u : root + u; a.className = cls; b.textContent = t; s.textContent = where ? `${kind} · ${where}` : kind; a.append(b, s); if (more) { const p = document.createElement('small'); p.textContent = more; a.append(p); } a.onclick = () => find.close(); li.append(a); hits.append(li); }
  }
  const search = () => { menu(false); load(); find.showModal(); q.focus(); q.select(); }; $('bSearch').onclick = search; q.oninput = look;
  find.addEventListener('click', e => { if (e.target === find) find.close(); });
  find.addEventListener('keydown', e => { const l = [...hits.querySelectorAll('a')], i = l.indexOf(document.activeElement), to = e.key === 'ArrowDown' ? l[i + 1] : e.key === 'ArrowUp' ? l[i - 1] || q : null; if (to) { e.preventDefault(); to.focus(); } else if (e.key === 'Enter' && e.target === q) { e.preventDefault(); if (l[0]) l[0].click(); } });
  addEventListener('keydown', e => { if (e.key === 'Escape' && !map.hidden) menu(false, true); if (e.key === '/' && !noKeys() && !e.ctrlKey && !e.metaKey && !e.altKey && !e.target.closest('input,select,textarea,[contenteditable],dialog')) { e.preventDefault(); search(); } });

  /* ---------- on the home page: which part of it is on the screen ---------- */
  const parts = document.querySelector('.front') ? ['schedule', 'learn', 'playgrounds', 'bridges', 'tools', 'reference'].map($) : [];
  if (parts.length) { let wait = 0; const spy = () => { wait = 0; const end = innerHeight + scrollY > document.documentElement.scrollHeight - 4, s = end ? parts[parts.length - 1] : parts.filter(e => e.getBoundingClientRect().top < innerHeight * 0.4).pop(), id = s && s.id; bMenu.classList.toggle('on', id === 'learn'); document.querySelectorAll('.menu a').forEach(a => { if (a.hash === '#' + id) a.setAttribute('aria-current', 'true'); else a.removeAttribute('aria-current'); }); }; addEventListener('scroll', () => { if (!wait) wait = requestAnimationFrame(spy); }, { passive: true }); spy(); }
})();

/* The offline copy, new versions and questions, on every page. */
(() => {
  if ('serviceWorker' in navigator && /^https?:/.test(location.protocol)) navigator.serviceWorker.register(document.querySelector('meta[name=root]').content + 'sw.js').then(() => navigator.serviceWorker.ready).then(r => r.active.postMessage({ page: location.pathname })).catch(() => {});
  // a page that stays open asks from time to time whether the site has a newer one, and offers to reload; it never reloads by itself
  const home = new URL(document.querySelector('meta[name=root]').content, location.href), mine = document.querySelector('meta[name=build]'), name = location.pathname.slice(home.pathname.length) || 'index.html';
  if (mine && mine.content && /^https?:/.test(location.protocol)) {
    let last = 0, later = '', note = null; const MIN = 60000;
    const offer = v => {
      if (note) note.remove(); note = document.createElement('div'); note.className = 'toast fresh'; note.setAttribute('role', 'status'); document.body.append(note);
      const button = (t, f) => { const q = document.createElement('button'); q.type = 'button'; q.className = 'btn'; q.textContent = t; q.onclick = f; return q; };
      note.append(`A new version of this page is available.${document.body.classList.contains('reader') ? ' Your marks stay.' : ''}`, button('Reload', () => location.reload()), button('Later', () => { later = v; note.remove(); note = null; }));
    };
    const ask = async () => {
      if (document.hidden || document.fullscreenElement || note || Date.now() - last < 10 * MIN) return; last = Date.now();
      try { const r = await fetch(`${home.href}pages.json?t=${last}`, { cache: 'no-store' }), v = r.ok && (await r.json())[name]; if (v && v !== mine.content && v !== later && !document.fullscreenElement) offer(v); } catch (e) { /* no connection: ask again later */ }
    };
    setTimeout(ask, 4000); setInterval(ask, 15 * MIN); document.addEventListener('visibilitychange', ask); addEventListener('pageshow', e => { if (e.persisted) ask(); });
  }
  // questions and errors: the panel is loaded when it is opened, or when a reader comes back from signing in on GitHub
  const panel = document.body.dataset.panel, talk = by => { if (window.Ask) window.Ask.open(by); else { const s = document.createElement('script'); s.src = panel; s.onload = () => window.Ask.open(by); s.onerror = () => { if (by) location.href = by.href; }; document.body.append(s); } };
  if (panel) { document.addEventListener('click', e => { const a = e.target.closest('a[data-ask]'); if (a && !e.ctrlKey && !e.metaKey && !e.shiftKey) { e.preventDefault(); talk(a); } }); if (new URLSearchParams(location.search).has('giscus')) (window.Reader ? window.Reader.ready : Promise.resolve()).then(() => talk()); }
  // the page about the site: keep all of it on this device, or only what was opened
  const w = document.getElementById('bWhole'), says = document.getElementById('wholeSays');
  if (w && 'serviceWorker' in navigator) {
    let whole = false; const send = m => navigator.serviceWorker.ready.then(r => r.active.postMessage({ offline: m }));
    navigator.serviceWorker.addEventListener('message', e => { const m = e.data && e.data.offline; if (!m) return; if (m.failed) { w.disabled = false; says.textContent = 'The download stopped. Check the connection and the free space, and try again: what has arrived is kept.'; return; } if (m.of) { w.disabled = true; says.textContent = `${Math.round(100 * m.done / m.of)}%`; return; }
      whole = m.whole; w.hidden = false; w.disabled = false; w.textContent = whole ? 'Keep only what I open' : `Keep the whole site on this device (${m.size} MB)`; says.textContent = whole ? 'All pages are on this device. The PDFs of a section are added when you open it.' : ''; });
    w.onclick = () => { w.disabled = true; says.textContent = whole ? 'Removing …' : 'Starting …'; send(whole ? 'less' : 'whole'); }; send('ask');
  }
})();

/* =====================================================================
   The page of a playground: controls, figure, moving tracers, the equation
   behind a point, two cases, tutorial, questions and challenge, the values in words
   and tables, the address of a case, and tables to save. The figure itself is made by the
   playground's figure.js; its format is in figures.js.
   ===================================================================== */
(function () {
  const $ = id => document.getElementById(id), W = 1600, H = 900, { abs, min, max, hypot } = Math;
  const game = Play.list[0], { runs = [], steps = [], lesson = [], draw = [], glide, challenge } = game.play, SVG = 'http://www.w3.org/2000/svg';
  const svg = $('pg_svg'), stage = $('pg_stage'), scroller = $('pg_fig'), tip = $('pg_tip'), esc = s => String(s).replace(/&/g, '&amp;').replace(/</g, '&lt;').replace(/>/g, '&gt;'), rich = Play.words;
  const make = (tag, cls, text) => { const e = document.createElement(tag); if (cls) e.className = cls; if (text != null) e.innerHTML = rich(text); return e; };
  const button = (text, fn, cls = '') => { const b = make('button', ('mini ' + cls).trim(), text); b.type = 'button'; b.onclick = fn; return b; };

  /* ---------- the figure ---------- */
  const ruler = document.createElement('canvas').getContext('2d'), small = matchMedia('(max-width: 699px)'); let big = 1, tight = null;
  const widthOf = (t, size) => { ruler.font = `100px "Source Sans 3", system-ui, sans-serif`; return ruler.measureText(t).width * size * big / 100; };
  // On a phone the whole figure fits the screen. Its labels are then drawn larger where there is room: each run of text (a label with its
  // subscripts) takes its place from the figure laid out with larger text, at the largest of these sizes at which it meets no other label and stays in the figure.
  const LARGE = [1.8, 1.45], plainWidth = m => widthOf(m.text, m.size), textBox = (m, k) => { const y = m.y + 0.62 * m.size, h = 0.4 * k * m.size; return [m.x, y - h, m.x + k * plainWidth(m), y + h]; };
  const meet = (a, b) => min(a[2], b[2]) - max(a[0], b[0]) > -3 && min(a[3], b[3]) - max(a[1], b[1]) > 1;
  function enlarge(marks, v, held) {
    if (!tight) return marks;
    const own = marks.filter(m => m.text != null), others = LARGE.map(k => { let o; big = k; try { o = Play.build(game.id, v, widthOf, held).marks.filter(m => m.text != null); } catch (e) { o = []; } big = 1; return o.length === own.length && own.every((m, i) => m.text === o[i].text) ? o : null; });
    const runs = []; own.forEach((m, i) => { const p = own[i - 1], next = p && abs(m.y - p.y) < p.size && abs(m.x - p.x - plainWidth(p)) < 0.3 * p.size; if (next) runs[runs.length - 1].push(i); else runs.push([i]); });
    const view = svg.viewBox.baseVal, at = own.map(m => [m.x, m.y]), before = [...tight].join();
    for (let again = 0; again < 2; again++) {
      const boxes = own.map((m, i) => { [m.x, m.y] = at[i]; delete m.k; return textBox(m, 1); });
      runs.forEach((run, n) => {
        for (let t = tight.get(n) || 0; t < LARGE.length; t++) {
          const other = others[t], k = LARGE[t]; tight.set(n, t); if (!other) continue;      // a label never grows again until the figure is opened again: no flicker
          const l = run.map(i => textBox(other[i], k)); if (l.some(b => b[0] < view.x + 4 || b[2] > view.x + view.width - 4 || b[1] < view.y || b[3] > view.y + view.height || boxes.some((c, j) => !run.includes(j) && meet(b, c)))) continue;
          run.forEach((i, j) => { boxes[i] = l[j]; own[i].k = k; own[i].x = other[i].x; own[i].y = other[i].y; }); return;
        } tight.set(n, LARGE.length);
      });
      // labels in one line have one size: the smallest among them
      runs.forEach((a, n) => runs.forEach((b, m) => { if (abs(at[a[0]][1] - at[b[0]][1]) < 2 && own[a[0]].size === own[b[0]].size && tight.get(m) > tight.get(n)) tight.set(n, tight.get(m)); })); if ([...tight].join() === before) break;
    } return marks;
  }
  // On a phone the results stand as text below the figure; in the figure they are left out
  function bare(marks, facts) {
    if (!tight) return marks; const names = new Set(facts.map(f => f[0].trim())), values = new Set(facts.map(f => String(f[1]).trim())), gone = marks.filter(m => m.text != null && names.has(m.text.trim()) && marks.some(q => q.text != null && q !== m && abs(q.y - m.y) < 2 && values.has(q.text.trim())));
    return marks.filter(m => !(m.text != null && (gone.includes(m) || (values.has(m.text.trim()) && gone.some(q => abs(q.y - m.y) < 2)))));
  }
  const color = c => (/^[a-z-]+$/.test(c) ? `var(--${c})` : c), r1 = x => +x.toFixed(1), points = l => l.map(q => r1(q[0]) + ',' + r1(q[1])).join(' ');
  function mark(m) {
    const c = color(m.text != null && m.c === 'mach' ? 'muted' : m.c);      // gray lines are lighter than gray words may be
    if (m.text != null) return `<text x="${r1(m.x)}" y="${r1(m.y + (0.62 + 0.35 * (m.k || 1)) * m.size)}" style="fill:${c};font-size:${r1(m.size * (m.k || 1))}px${m.halo ? ';paint-order:stroke;stroke:var(--bg);stroke-width:7px;stroke-linejoin:round' : ''}">${esc(m.text)}</text>`;
    const dash = m.dash === 'dash' ? ` stroke-dasharray="${r1(1.6 * m.w + 8)} ${r1(2.4 * m.w + 8)}"` : m.dash ? ` stroke-dasharray="0.01 ${r1(1.6 * m.w + 7)}"` : '';
    if (m.arrow) {
      const [a, b] = m.arrow, l = hypot(b[0] - a[0], b[1] - a[1]), h = min(0.5 * l, 8 + 2.8 * m.w), u = [(b[0] - a[0]) / l, (b[1] - a[1]) / l], e = [b[0] - 0.9 * h * u[0], b[1] - 0.9 * h * u[1]], s = 0.38 * h;
      return `<polyline points="${points([a, e])}" fill="none" style="stroke:${c}" stroke-width="${m.w}" stroke-linecap="butt"${dash}/><polygon points="${points([b, [b[0] - h * u[0] - s * u[1], b[1] - h * u[1] + s * u[0]], [b[0] - h * u[0] + s * u[1], b[1] - h * u[1] - s * u[0]]])}" style="fill:${c}"/>`;
    }
    if (m.area) return `<polygon points="${points(m.pts)}" style="fill:${c}"/>`;
    return `<polyline points="${points(m.pts)}" style="fill:${m.fill ? 'color-mix(in srgb,' + c + ' 14%,var(--bg))' : 'none'};stroke:${c}" stroke-width="${m.w}" stroke-linejoin="round" stroke-linecap="round"${dash}/>`;
  }
  const first = Object.fromEntries(game.params.map(p => [p.name, p.v]));
  const now = { v: { ...first }, held: [], flow: null, tip: null, handles: [], fields: [], facts: [], warn: [], goals: [], bad: false };     // what is on the page
  let run = null, next = null, mode = 'explore', dragged = null, given = null, sheet = null;      // given = the values that a challenge does not let change

  const reach = () => max(11, 13 * W / (svg.getBoundingClientRect().width || W));      // a handle is taken within 13 CSS px of its middle
  function show(v, asIs) {             // draws the figure for the values v; false when they cannot be used
    if (given) v = { ...v, ...given }; if (game.play.carry && !asIs) v = game.play.carry(v, now.v);
    const held = now.held; let marks, note; $('pg_bad').hidden = true;
    try {
      const b = Play.build(game.id, v, widthOf, held); marks = enlarge(b.marks, v, held); note = b.note;
      Object.assign(now, { v: b.v, held: b.held, flow: b.flow || null, tip: b.tip || null, handles: b.handles || [], pad: b.pad || null, fields: b.fields, data: b.data, facts: b.facts, warn: b.warn, goals: b.goals, model: b.model, parts: b.parts, bad: false });
    } catch (e) {
      if (!e.theory) { $('pg_bad').innerHTML = rich(e.message + ' The figure is unchanged.'); $('pg_bad').hidden = false; return false; }
      marks = Play.refuse(game.id, v, e.message, widthOf); note = e.message; Object.assign(now, { v, flow: null, tip: null, data: [], facts: [], warn: [], goals: now.goals.map(q => ({ ...q, is: 'no result here', ok: false })), bad: true });      // the handles stay, to go back
    }
    if (!now.bad) marks = bare(marks, now.facts);
    svg.innerHTML = marks.map(mark).join('') + (now.pad ? `<rect class="penpad" x="${r1(now.pad.x)}" y="${r1(now.pad.y)}" width="${r1(now.pad.w)}" height="${r1(now.pad.h)}"/>` : '') + now.handles.map(h => `<circle class="reach" data-name="${h.name}" cx="${r1(h.x)}" cy="${r1(h.y)}" r="${r1(reach())}"/>`).join('') + now.handles.map(h => `<circle class="grip${dragged === h.name ? ' on' : ''}" data-name="${h.name}" cx="${r1(h.x)}" cy="${r1(h.y)}" r="11"/>`).join('');
    $('pg_note').innerHTML = rich(note); $('pg_note').classList.toggle('playbad', now.bad); now.note = note; tell(); sync(); goals(); settle(); if (tipAt) explain(tipAt); showBar(); stir(); return true;
  }
  const plain = v => { const o = { ...v }; delete o.ref; delete o.tag; return o; };
  function set(name, x) {             // one value, or an object of several
     stop(); if (!next) requestAnimationFrame(() => { const v = next; next = null; if (v) show(v); }); next = { ...(next || now.v), ...(typeof name === 'object' ? name : { [name]: x }) }; }
  function jump(v) { next = null; show(v, true); }      // to values that are right as they are

  const fit = () => { const on = scroller.classList.contains('large'); tight = small.matches && !on ? new Map() : null; $('pg_large').setAttribute('aria-pressed', on); $('pg_large').textContent = on ? 'Fit the screen' : 'Larger figure'; };
  $('pg_large').onclick = () => { noTip(); scroller.classList.toggle('large'); fit(); show(now.v, true); }; small.addEventListener('change', () => { fit(); show(now.v, true); });

  /* ---------- the values in words: warnings, tables and what a screen reader hears ---------- */
  let shownWarn = '', heard = '', rest = 0, moved = false; const cells = { is: [...document.querySelectorAll('[data-is]')], out: $('pg_out') }, put = (e, t) => { if (e.dataset.t !== t) { e.dataset.t = t; e.innerHTML = rich(t); } };
  const written = (p, x) => (typeof x === 'boolean' ? (x ? 'yes' : 'no') : typeof x === 'number' ? String(+x.toFixed(3)).replace('-', '−') : x);
  $('pg_text').classList.add('live'); document.querySelectorAll('#pg_text .now[hidden]').forEach(e => { e.hidden = false; });
  function tell() {
    const w = now.warn.join('\n'); if (w !== shownWarn) { shownWarn = w; $('pg_warn').replaceChildren(...now.warn.map(t => make('p', '', t))); $('pg_warn').hidden = !w || !!sheet; }
    if (small.matches) $('pg_facts').replaceChildren(...now.facts.flatMap(([n, x]) => [make('dt', '', n.trim()), make('dd', '', x)]));      // on a phone the numbers in the figure are small
    cells.is.forEach(e => put(e, written(null, now.v[e.dataset.is]))); if (now.model) put($('pg_model'), now.model);
    // The names of the results can depend on the state. Each present value goes to the row with its name (the second of two equal names to the second
    // row); a result that the first values do not have gets a row of its own, below
    const seen = {}, key = t => { const k = t.trim(); seen[k] = (seen[k] || 0) + 1; return k + '#' + seen[k]; }, left = new Map(now.facts.map(q => [key(q[0]), q])); Object.keys(seen).forEach(k => delete seen[k]);
    [...cells.out.rows].filter(r => !r.dataset.more).forEach(r => { const k = key(r.dataset.name), q = left.get(k); put(r.cells[2], q ? q[1] : '–'); left.delete(k); });
    const more = [...cells.out.rows].filter(r => r.dataset.more), extra = [...left.values()];
    extra.forEach(([name, value], i) => { const r = more[i] || cells.out.appendChild(make('tr')); if (!more[i]) { r.dataset.more = '1'; const h = make('th'); h.scope = 'row'; r.append(h, make('td', '', '–'), make('td', 'now')); } put(r.cells[0], name.trim()); put(r.cells[2], value); });
    more.slice(extra.length).forEach(r => r.remove());
  }
  // After a pause, never while a value moves: the address of the case, and the result for a screen reader
  function settle() { clearTimeout(rest); rest = setTimeout(() => { if (run || dragged) { settle(); return; } if (sheet) { keep(); return; } const t = [now.note, ...now.warn, ...(given ? [reached() ? 'All goals are reached.' : `${now.goals.filter(q => q.ok).length} of ${now.goals.length} goals are reached.`] : [])].join(' '); if (moved && t !== heard) $('pg_said').innerHTML = rich(t); heard = t; moved = true; keep(); solved(); }, 700); }

  /* ---------- the address of a case: the values that differ from the first ones ---------- */
  const caseOf = v => { const q = new URLSearchParams(); game.params.forEach(p => { const x = v[p.name]; if (x !== first[p.name]) q.set(p.name, typeof x === 'boolean' ? +x : typeof x === 'number' ? +x.toPrecision(10) : x); }); return String(q); };
  const address = () => { const c = sheet ? 'draw' : caseOf(now.v); return location.href.split('#')[0] + (c ? '#' + c : ''); };
  function keep() { const c = sheet ? 'draw' : given ? 'challenge' : caseOf(now.v), h = location.hash.slice(1); if (h !== c && (c || h.includes('=') || h === 'challenge' || h === 'draw')) try { history.replaceState(history.state, '', c ? '#' + c : location.pathname + location.search); } catch (e) { /* the case is then not in the address; the button still gives it */ } }
  function fromAddress() {           // the values in the address, each through the check of its range; null when it holds no case
    const h = location.hash.slice(1); if (!h.includes('=')) return null; const v = { ...first }, no = [];
    for (const [k, x] of new URLSearchParams(h)) { const p = game.params.find(q => q.name === k); if (!p) { no.push(`“${k.slice(0, 20)}” is not a value of this playground.`); continue; } const q = Play.value(p, x); if (q.x !== undefined) v[k] = q.x; if (q.say) no.push(p.hidden ? 'A place in the link is outside its range.' : q.say); }
    return { v, say: no.length ? `The link does not fit this playground everywhere. ${no.join(' ')}` : '' };
  }
  function open() { const c = fromAddress(); if (!c) return false; stop(); if (given || sheet) pick('explore'); now.held = []; jump(c.v); $('pg_link').textContent = c.say; return true; }
  const called = () => (challenge && location.hash === '#challenge' ? 'challenge' : draw.length && location.hash === '#draw' ? 'draw' : '');      // the task that the address names
  addEventListener('hashchange', () => { if (called()) { if (mode !== called()) pick(called()); } else if (location.hash.slice(1) !== caseOf(now.v)) open(); });
  $('pg_copy').onclick = async () => {
    const a = address(), done = $('pg_link'); let ok = false; done.textContent = '';
    try { await navigator.clipboard.writeText(a); ok = true; } catch (e) { const t = make('textarea', 'sr'); t.value = a; document.body.append(t); t.select(); try { ok = document.execCommand('copy'); } catch (x) { /* shown below */ } t.remove(); $('pg_copy').focus(); }
    done.textContent = ok ? (sheet ? 'Copied. The link opens this drawing task.' : `Copied. The link opens the playground with ${caseOf(now.v) ? 'these values' : 'the first values'}.`) : `Copy this address: ${a}`;
  };

  /* ---------- the numbers as files: the settings and results, and the tables of the figure ---------- */
  function files() {                   // one button for each table; they stay while values change
    const box = $('pg_save'), l = now.data || [], key = l.map(d => d.name).join(); if (box.dataset.key !== key) { box.dataset.key = key; box.replaceChildren(make('span', 'note', 'Save as CSV'), ...l.map(d => button(d.label, () => save(d.name)))); } box.hidden = !l.length;
  }
  function save(name) {
    const d = now.data.find(q => q.name === name), a = document.createElement('a'); a.href = URL.createObjectURL(new Blob([Play.csv(d, address())], { type: 'text/csv;charset=utf-8' })); a.download = d.file + '.csv'; document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 60000);
    $('pg_link').textContent = `Saved as ${d.file}.csv. The first lines name the case and the model.${now.v.ref ? (name === 'results' ? ' It holds both cases.' : ` It holds case ${now.v.tag}, the one you change.`) : ''}`;
  }

  /* ---------- controls ---------- */
  const syncs = [];
  /* Parts that the reader adds, such as sources and vortices: f.parts of the figure. Buttons above the figure add one (a click, or dragged to its place), a
     list among the controls names those that are there, and a small bar beside the chosen one changes its strength or deletes it. */
  let barOpen = false, showBar = () => {};
  function partsBox() {
    const strip = $('pg_add'), items = make('div', 'ctl partlist'), bar = make('div', 'partbar'), ghost = make('div', 'partghost'), chosen = () => now.parts.items.find(q => q.on), go = v => { stop(); next = null; show(v); };
    strip.setAttribute('role', 'group'); strip.setAttribute('aria-label', 'Add to the figure'); strip.append(make('span', 'note', now.parts.title));
    const adds = now.parts.add.map((a, i) => {
      const b = button('+ ' + a.name), add = at => { const to = now.parts.add[i].to(at); if (!to) return false; noTip(); go({ ...now.v, ...to }); return true; }; let from = null, held = '', skip = false; strip.append(b);
      b.onclick = () => { if (skip) { skip = false; return; } if (add()) { barOpen = true; showBar(); } };
      // dragged from the button: a label follows the pointer, and over the figure the new part itself
      b.addEventListener('pointerdown', e => { if (e.button || b.disabled) return; from = [e.clientX, e.clientY]; held = ''; skip = false; b.setPointerCapture(e.pointerId); });
      b.addEventListener('pointermove', e => {
        if (!from || (!skip && hypot(e.clientX - from[0], e.clientY - from[1]) < 8)) return; skip = true; const [x, y] = place(e), over = x >= 0 && x <= W && y >= 0 && y <= H;
        if (!held && over && now.parts.over(x, y) && add([x, y])) { held = (now.handles.find(h => h.on) || {}).name; dragged = held; barOpen = false; showBar(); }
        const h = held && now.handles.find(q => q.name === held); if (h) set(h.to(x, y)); ghost.hidden = !!held; ghost.textContent = a.name; ghost.style.left = e.clientX + 'px'; ghost.style.top = e.clientY + 'px';
      });
      const end = () => { if (!from) return; from = null; ghost.hidden = true; if (held) { dragged = null; svg.querySelectorAll('.grip.on').forEach(c => c.classList.remove('on')); barOpen = true; showBar(); } setTimeout(() => { skip = false; }); };
      b.addEventListener('pointerup', end); b.addEventListener('pointercancel', end); return b;
    });
    ghost.hidden = true; document.body.append(ghost); bar.hidden = true; bar.setAttribute('role', 'group'); stage.append(bar);
    const name = make('b'), less = button('−', () => step(-1)), more = button('+', () => step(1)), slide = make('input'), value = make('span', 'num'), drop = button('Delete', () => remove());
    Object.assign(slide, { type: 'range' }); slide.oninput = () => { const q = chosen(); if (q) set(q.set(+slide.value)); }; slide.setAttribute('aria-label', 'Strength'); less.setAttribute('aria-label', 'Weaker'); more.setAttribute('aria-label', 'Stronger'); bar.append(name, less, slide, more, value, drop);
    const step = d => { const q = chosen(); if (q) go({ ...now.v, ...q.set(min(q.hi, max(q.lo, +(q.value + d * q.step).toFixed(6)))) }); };
    const remove = (q = chosen()) => { if (!q) return; barOpen = false; go({ ...now.v, ...q.remove }); stage.focus({ preventScroll: true }); };
    showBar = () => {
      const q = now.parts && chosen(); if (!barOpen || dragged || run || !q || now.bad) { bar.hidden = true; return; }
      put(name, q.name); put(value, q.says); Object.assign(slide, { min: q.lo, max: q.hi, step: q.step, value: q.value }); slide.setAttribute('aria-label', `Strength of the ${q.name.toLowerCase()}`); less.disabled = q.value <= q.lo; more.disabled = q.value >= q.hi; bar.hidden = false;
      const k = stage.clientWidth / W, w = bar.offsetWidth, h = bar.offsetHeight, x = q.at[0] * k, y = q.at[1] * k, left = scroller.scrollLeft; bar.style.left = max(left + 2, min(left + scroller.clientWidth - w - 2, x - w / 2)) + 'px'; bar.style.top = (y + 22 + h < stage.clientHeight - 30 * k ? y + 22 : y - h - 44 * k - 8) + 'px';
    };
    stage.addEventListener('keydown', e => { if (e.key === 'Escape') { barOpen = false; showBar(); } else if ((e.key === 'Delete' || e.key === 'Backspace') && barOpen && e.target !== slide) { e.preventDefault(); remove(); } });
    addEventListener('resize', () => showBar());
    let key = ''; syncs.push(() => {
      const l = now.parts ? now.parts.items : []; adds.forEach(b => { b.disabled = !now.parts || now.parts.full; b.title = b.disabled ? now.parts.fullSays : ''; });
      const k = l.map(q => [q.name, q.says, q.where, q.on].join()).join('|') || '-'; if (k === key) return; key = k; const i = [...items.querySelectorAll('button')].indexOf(document.activeElement);
      items.replaceChildren(make('span', 'head', now.parts.list), ...(l.length ? l.map(q => { const row = make('div', 'part'), b = button(`${q.name} ${q.says}`, () => { barOpen = true; noTip(); go({ ...now.v, ...q.pick }); }), x = button('×', () => remove(q)); b.append(make('span', 'note', q.where)); b.setAttribute('aria-pressed', !!q.on); x.setAttribute('aria-label', `Delete the ${q.name.toLowerCase()} at ${q.where}`); row.append(b, x); return row; }) : [make('p', 'note', now.parts.none)])); if (i >= 0) { const b = items.querySelectorAll('button'); if (b.length) b[min(i, b.length - 1)].focus({ preventScroll: true }); }
    });
    return items;
  }
  // A field for a number. It is read on Enter or when it is left, so that 25 is not taken for 2, and it says what it had to change.
  function field(t, box, p, get, use) {
    const said = make('p', 'note playbad'); said.id = t.id + '_say'; said.setAttribute('role', 'status'); box.append(said); t.setAttribute('aria-describedby', said.id); let typing = false;
    const tellIt = m => { said.innerHTML = m ? rich(m) : ''; t.toggleAttribute('aria-invalid', false); }, step = p.step || 1, write = x => { t.value = +(+x).toFixed(3); };
    const read = () => { if (!typing) return; typing = false; if (!t.value.trim() && !(t.validity && t.validity.badInput)) { tellIt(''); write(get()); return; } const q = Play.value(p, t.value), r = q.x === undefined ? null : use(q.x); tellIt(q.say || (r && r.say)); write(q.x === undefined || (r && r.say) ? get() : q.x); };
    t.oninput = () => { typing = true; }; t.onchange = read; t.onblur = read;
    t.onkeydown = e => { if (e.key === 'Enter') { typing = true; read(); } const d = { ArrowUp: 1, ArrowDown: -1 }[e.key]; if (d) { e.preventDefault(); read(); const x = min(p.hi, max(p.lo, +(+t.value + d * step).toFixed(6))); tellIt(''); if (x !== +t.value) { const r = use(x); if (r && r.say) tellIt(r.say); else write(x); } } };
    return { sync() { if (!typing) write(get()); }, clear: () => tellIt('') };
  }
  function sync() { syncs.forEach(f => f()); files(); const ref = now.v.ref; $('pg_compare').setAttribute('aria-pressed', !!ref); $('pg_compare').textContent = ref ? 'Stop comparing' : 'Compare two cases'; $('pg_swap').hidden = !ref; if (ref) $('pg_swap').textContent = `Change case ${now.v.tag === 'A' ? 'B' : 'A'}`; }
  if (game.play.parts) now.parts = Play.build(game.id, now.v, widthOf, []).parts;
  game.params.filter(p => !p.hidden).forEach(p => {
    if (p.name === game.play.parts) $('pg_controls').append(partsBox());
    const id = 'pg_' + p.name, box = make('div', 'ctl'), label = make('label'); label.append(make('span', '', p.label)); label.htmlFor = id;
    if (p.lo != null) {
      const [a, b, st] = p.slide || [p.lo, p.hi, p.step], row = make('div', 'row'), r = make('input'), t = make('input');
      Object.assign(r, { type: 'range', min: a, max: b, step: st }); r.setAttribute('aria-label', p.label + ', slider'); Object.assign(t, { type: 'number', id, min: p.lo, max: p.hi, step: 'any' });
      box.append(label, row); const f = field(t, box, p, () => now.v[p.name], x => { if (x !== now.v[p.name]) set(p.name, x); }); r.oninput = () => { f.clear(); set(p.name, +r.value); };
      row.append(r, t); syncs.push(() => { r.value = now.v[p.name]; f.sync(); });
    } else if (p.of) {
      const s = make('select'); s.id = id; p.of.forEach(o => { const e = document.createElement('option'); e.textContent = e.value = o; s.append(e); }); s.onchange = () => set(p.name, p.of[s.selectedIndex]);
      box.append(label, s); syncs.push(() => { s.value = now.v[p.name]; });
    } else if (p.text) {
      const t = make('input'); Object.assign(t, { type: 'text', id, inputMode: 'numeric', maxLength: 5, autocomplete: 'off' }); t.oninput = () => { if (/^\d{4,5}$/.test(t.value.trim())) set(p.name, t.value.trim()); }; t.onchange = () => set(p.name, t.value.trim());
      box.append(label, t); syncs.push(() => { if (document.activeElement !== t) t.value = now.v[p.name]; });
    } else {
      const c = make('input'); c.type = 'checkbox'; c.id = id; box.className = 'check'; c.onchange = () => set(p.name, c.checked); box.append(c, label); syncs.push(() => { c.checked = !!now.v[p.name]; });
    }
    if (p.name === game.play.parts) syncs.push(() => { const q = now.parts && now.parts.items.find(q => q.on); box.hidden = !q; if (q) put(label.firstChild, q.label); });
    $('pg_controls').append(box); if (p.name === game.play.fields) $('pg_controls').append(make('div', 'fields'));
  });
  // number fields for what is dragged and has no control of its own: f.fields of the figure
  const extra = document.querySelector('.playctl .fields'); let shown = '', fields = [];
  if (extra) syncs.push(() => {
    const key = now.fields.map(q => [q.name, q.label, q.lo, q.hi]).join('|');
    if (key !== shown) {
      const had = document.activeElement && extra.contains(document.activeElement) ? document.activeElement.id : ''; shown = key; extra.replaceChildren();
      fields = now.fields.map((q, i) => { const box = make('div', 'ctl'), t = make('input'), label = make('label', '', q.label), mine = () => now.fields[i] || q; t.id = label.htmlFor = 'pg_' + q.name; Object.assign(t, { type: 'number', min: q.lo, max: q.hi, step: 'any' }); box.append(label, t); extra.append(box); return field(t, box, q, () => mine().value, x => { const o = mine().set(x); if (o.say) return o; set(o); }); }); if (had && $(had)) $(had).focus();
    }
    fields.forEach(f => f.sync());
  });
  $('pg_reset').onclick = () => { if (given) { attempt(); return; } if (sheet) { sheet.again(); return; } stop(); now.held = []; document.querySelectorAll('.playctl .playbad').forEach(e => { e.textContent = ''; }); jump({ ...first }); $('pg_link').textContent = ''; };

  /* ---------- runs: through [{ set, s }], to the values set in s seconds ---------- */
  function play(path, label) {
    stop(); next = null; const me = run = { label }; let i = 0, from = now.v, t0 = performance.now(); runButtons();
    const step = t => {
      if (run !== me) return; const { set: to, s } = path[i], k = s ? min(1, max(0, t - t0) / 1000 / s) : 1, v = { ...now.v };      // from the present values: what carry() has changed stays changed, or every second frame would show the old case
      for (const n in to) v[n] = k === 1 ? to[n] : typeof to[n] === 'number' ? from[n] + (to[n] - from[n]) * k : from[n];
      show(v, path[i].asIs); if (k === 1) { from = now.v; t0 = t; if (++i === path.length) { stop(); return; } } requestAnimationFrame(step);
    };
    requestAnimationFrame(step);
  }
  function stop() { if (run) { run = null; runButtons(); } }
  function runButtons() { [...$('pg_runs').children].forEach(b => { const on = !!run && run.label === b.dataset.name; b.textContent = on ? 'Stop' : b.dataset.name; b.setAttribute('aria-pressed', on); }); }
  runs.forEach(r => { const b = button(r.name, () => { if (run && run.label === r.name) stop(); else play(r.path(now.v), r.name); }); b.dataset.name = r.name; $('pg_runs').append(b); });

  /* ---------- two cases: the one shown is changed by the controls, the other stays behind it in gray ---------- */
  $('pg_compare').onclick = () => { stop(); const v = now.v; jump(v.ref ? plain(v) : { ...v, ref: v, tag: 'B' }); if (mode === 'explore') explore(v.ref ? '' : 'Case A is kept in gray. The controls now change case B.'); };
  $('pg_swap').onclick = () => { stop(); const v = now.v; jump({ ...v.ref, ref: plain(v), tag: v.tag === 'A' ? 'B' : 'A' }); };
  // To the values of a question or a step of the tutorial. from = where it begins; vs = keep that beside the result, as case A.
  function toCase(q, begun) {
    let v = plain(now.v); if (q.from && !begun) v = { ...v, ...q.from };
    jump(q.vs ? { ...v, ref: v, tag: 'B' } : v); if (game.play.path) { play([...game.play.path(v, q.set).map(p => ({ ...p, asIs: true })), { set: q.set, s: 0, asIs: true }], ''); return; }
    const n = Object.fromEntries(Object.entries(q.set).filter(([k, x]) => typeof x === 'number' && x !== v[k] && (!glide || glide.includes(k))));
    play([...(Object.keys(n).length ? [{ set: n, s: 1.2 }] : []), { set: q.set, s: 0, asIs: !!glide }], '');
  }

  /* ---------- explore, tutorial, questions, challenge ---------- */
  const say = (text, acts) => { const l = [make('p', '', text)]; if (acts) { const a = make('div', 'acts'); a.append(...acts); l.push(a); } $('pg_say').replaceChildren(...l); };
  // The box above the figure is as high as its longest text from the beginning, so that the figure does not move at each step. l = [paragraphs, buttons] of each state
  function room(l) {
    const box = $('pg_say'); box.style.minHeight = ''; if (!l || !l.length) return; const t = box.cloneNode(false); t.removeAttribute('id'); t.removeAttribute('aria-live'); t.setAttribute('aria-hidden', 'true'); t.style.cssText = `position:absolute;visibility:hidden;left:0;top:0;width:${box.offsetWidth}px`; box.parentNode.append(t);
    const h = l.map(([texts, names]) => { const a = make('div', 'acts'); a.append(...names.map(n => button(n))); t.replaceChildren(...texts.map(q => make('p', '', q)), a); return t.offsetHeight; }); t.remove(); box.style.minHeight = max(...h) + 'px';
  }
  function explore(text) { say(text || `${game.play.about} ${Play.ANY}`); }
  function tutorial(i, focus) {
    room(lesson.map(q => [[q.say], ['Back', 'Finish']])); const q = lesson[i], back = button('Back', () => tutorial(i - 1, true)), go = i < lesson.length - 1 ? button('Next', () => tutorial(i + 1, true), 'go') : button('Finish', () => pick('explore'), 'go'); back.disabled = !i;
    say(q.say, [back, make('span', 'note num', `${i + 1} of ${lesson.length}`), go]); toCase(q); if (focus) go.focus({ preventScroll: true });
  }
  /* The order in which the choices are shown. As written, the right one is too often the second. Two choices, or three that run from less to more, are
     turned around for every other question; others change places with a neighbor. The order of a question is always the same. */
  const RUNS = /\d|\b(less|more|same|stays?|unchanged|smaller|larger|rises?|falls?|grows?|doubles|halves|up|down|upstream|downstream|before|after|earlier|later|left|right|never|always|slower|faster|closer|further|louder|mostly|completely|both|neither|nothing|nobody|none|wider|lower|higher|zero|most|least|near|not at all)\b/i;
  const order = Play.order = q => { let h = 7; for (const c of q.ask) h = (h * 31 + c.charCodeAt(0)) >>> 0; const l = q.pick.map((_, k) => k), odd = (h >>> 5) % 2; if (l.length === 2 || q.pick.filter(t => RUNS.test(t)).length > 1) return odd ? l.reverse() : l; if (q.right === 1 && l.length === 3) return odd ? [1, 0, 2] : [0, 2, 1]; return l; };
  function question(i, focus) {
    const q = steps[i], jumps = steps.map((s, j) => String(j + 1)); stop(); room(small.matches ? null : steps.flatMap(q => [[[q.ask], [...q.pick, 'Show the answer', 'Question', ...jumps]], [[q.ask, 'Not this one. ' + q.then], [...q.pick, 'Next question', 'Question', ...jumps]]])); jump({ ...plain(now.v), ...q.from });
    const others = steps.map((s, j) => { const b = button(String(j + 1), () => question(j, 'nav')); b.setAttribute('aria-label', `Question ${j + 1}: ${s.name}`); if (j === i) b.setAttribute('aria-current', 'true'); return b; });
    const answer = k => {
      picks.forEach((b, j) => { b.disabled = true; if (j === q.right) b.classList.add('yes'); else if (j === k) b.classList.add('no'); }); see.remove();
      $('pg_say').append(...(k == null || k === q.right ? [] : [make('p', 'wrong', 'Not this one. ' + q.wrong[k])]), make('p', '', (k === q.right ? 'Right. ' : '') + q.then)); toCase(q, true);
      if (i < steps.length - 1) { const n = button('Next question', () => question(i + 1, 'pick'), 'go'); shown[shown.length - 1].after(n); n.focus({ preventScroll: true }); } else others[0].focus({ preventScroll: true });
    };
    const picks = q.pick.map((p, k) => button(p, () => answer(k))), shown = order(q).map(k => picks[k]), see = button('Show the answer', () => answer());
    const nav = make('span', 'nav'); nav.append(make('span', 'note', 'Question'), ...others); say(q.ask, [...shown, see, nav]); if (focus) (focus === 'nav' ? others[i] : shown[0]).focus({ preventScroll: true });
  }
  /* A challenge: goals to reach with some of the values given. The marks in the list follow the figure; the explanation comes when all goals are met and
     the values rest, or with the solution. It stays then, so that the reader can go on and look for another way. */
  const reached = () => now.goals.length > 0 && now.goals.every(q => q.ok); let list = null, end = null;
  function goals() { if (list) list.replaceChildren(...now.goals.map(q => { const l = make('li', q.ok ? 'met' : ''); l.append(make('span', 'mark', q.ok ? '✓' : '○'), make('span', '', q.say), make('span', 'is', q.is)); l.firstChild.setAttribute('aria-label', q.ok ? 'reached' : 'not reached'); l.firstChild.setAttribute('role', 'img'); return l; })); }
  function solved() { if (given && end && !end.done && reached()) { end.done = true; const p = make('p', '', ' ' + challenge.then); p.prepend(make('b', '', end.shown ? 'One solution.' : 'All goals are reached.')); end.replaceChildren(p); } }
  function attempt() {
    stop(); given = null; moved = true; now.held = []; const start = { ...first, ...challenge.from }; given = Object.fromEntries(challenge.given.map(k => [k, start[k]])); list = make('ul', 'goals'); list.setAttribute('aria-live', 'off'); end = make('div', 'end');
    const help = button('Show a hint', () => { help.disabled = true; end.before(make('p', 'note', challenge.hint)); }), see = button('Show a solution', () => { end.shown = true; play(challenge.solution.map(set => ({ set, s: 1.5 })), ''); });
    say(challenge.ask, [help, see, button('Start again', attempt)]); $('pg_say').firstChild.after(list); $('pg_say').append(end); jump(start); lock();
  }
  function lock() { game.params.filter(p => !p.hidden).forEach(p => { const on = !!sheet || (!!given && p.name in given), box = $('pg_' + p.name).closest('.ctl,.check'); box.classList.toggle('given', on); box.querySelectorAll('input,select').forEach(e => { e.disabled = on; }); }); }
  /* A curve to draw before it is shown (draw.js). The axes take the place of the figure, and the values are fixed. The words come below the axes, so that these stay
     where they are when the curve appears. Each line of the list is true for the computed curve; its mark says whether it is true for the drawing. */
  const desk = make('div', 'desk'), told = make('div', 'told'), sheetBox = make('div'); if (draw.length) { desk.hidden = true; desk.append(sheetBox, told); told.setAttribute('aria-live', 'polite'); scroller.after(desk); }
  function drawing(i, focus) {
    const q = draw[i], still = matchMedia('(prefers-reduced-motion: reduce)').matches; stop(); now.held = []; jump({ ...first, ...q.set }); fixed(true); told.replaceChildren();
    const see = button('Show the curve', () => reveal(true), 'go'), again = button('Start again', () => sheet.again()), skip = button('Show it without a drawing', () => reveal(false)), hint = make('span', 'note'), acts = [see, again, skip, hint];
    if (draw.length > 1) { const nav = make('span', 'nav'); nav.append(make('span', 'note', 'Drawing'), ...draw.map((s, j) => { const b = button(String(j + 1), () => drawing(j, true)); b.setAttribute('aria-label', `Drawing ${j + 1}: ${s.name}`); if (j === i) b.setAttribute('aria-current', 'true'); return b; })); acts.push(nav); }
    const ready = () => { const k = sheet ? sheet.share() : 0; see.disabled = k < 0.8; again.disabled = !k; hint.textContent = !k ? 'Draw in the axes below.' : k < 0.8 ? 'Draw over the whole width.'.replace('width', q.up ? 'height' : 'width') : ''; };
    sheet = null; const s = Play.sheet(sheetBox, { ...q, values: now.v }, small.matches, () => { if (sheet) ready(); }); sheet = s; s.again = () => { s.clear(); told.replaceChildren(); skip.hidden = false; ready(); s.svg.focus({ preventScroll: true }); };
    function reveal(mine) {
      const g = mine && s.facts(); s.show(still); see.disabled = true; skip.hidden = true; again.disabled = false; hint.textContent = ''; const l = make('ul', 'goals');
      if (g) l.append(...q.look.map(k => { const on = k.ok(g, s.truth), e = make('li', on ? 'met' : ''), m = make('span', 'mark', on ? '✓' : '–'); m.setAttribute('role', 'img'); m.setAttribute('aria-label', on ? 'as in your drawing' : 'not in your drawing'); e.append(m, make('span', '', k.say)); return e; }));
      const open = button('See it in the figure', () => pick('explore')), a = make('div', 'acts'); a.append(open, ...(i < draw.length - 1 ? [button('Next drawing', () => drawing(i + 1, true), 'go')] : []));
      told.replaceChildren(...(g ? [make('b', '', 'The computed curve. ✓ marks what your drawing has as well.'), l] : []), make('p', '', typeof q.then === 'function' ? q.then(s.truth, now.v) : q.then), a); open.focus({ preventScroll: true }); if (told.getBoundingClientRect().bottom > innerHeight) told.scrollIntoView({ block: 'end', behavior: still ? 'auto' : 'smooth' });
    }
    say(q.ask, acts); ready(); sheet.reveal = reveal; if (focus) s.svg.focus({ preventScroll: true }); keep();
  }
  // While the reader draws, the figure and what is said about it are away, and the values cannot be changed
  function fixed(on) { sheet = on ? sheet || {} : null; desk.hidden = !on; scroller.hidden = $('pg_note').hidden = on; $('pg_warn').hidden = on || !now.warn.length; document.querySelectorAll('.playrun').forEach(b => { b.hidden = on; }); lock(); }
  const extraMode = (name, text) => { const b = make('button', '', text); b.type = 'button'; b.dataset.mode = name; b.setAttribute('aria-pressed', 'false'); $('pg_modes').append(b); };
  if (draw.length) extraMode('draw', 'Draw a guess'); if (challenge) extraMode('challenge', 'Challenge');
  function pick(m) {
    stop(); mode = m; room(); barOpen = false; if (given) { given = list = end = null; lock(); } if (sheet) { fixed(false); show(now.v, true); } document.querySelectorAll('#pg_modes button').forEach(b => b.setAttribute('aria-pressed', b.dataset.mode === m)); noTip();
    if (m === 'explore') { if (now.v.ref) jump(plain(now.v)); explore(); } else if (m === 'tutorial') tutorial(0); else if (m === 'challenge') attempt(); else if (m === 'draw') drawing(0); else question(0);
  }
  document.querySelectorAll('#pg_modes button').forEach(b => { b.onclick = () => pick(b.dataset.mode); });

  /* ---------- the equation behind a point ---------- */
  let tipAt = null, cross = null;      // the point explained, and the crosshair of the keyboard
  const place = e => { const b = svg.getBoundingClientRect(); return [(e.clientX - b.left) / b.width * W, (e.clientY - b.top) / b.height * H]; };
  function noTip() { tipAt = null; tip.hidden = true; pointer(); }
  function pointer(p) {                // a ring at the point explained, and the crosshair
    svg.querySelectorAll('.spot').forEach(e => e.remove()); const g = document.createElementNS(SVG, 'g'); g.setAttribute('class', 'spot');
    g.innerHTML = (p ? `<circle cx="${r1(p[0])}" cy="${r1(p[1])}" r="9" style="fill:none;stroke:var(--accent)" stroke-width="4"/>` : '') + (cross ? `<path d="M${cross[0] - 24} ${cross[1]}h48M${cross[0]} ${cross[1] - 24}v48" style="stroke:var(--accent)" stroke-width="3"/>` : ''); svg.append(g);
  }
  function explain(p) {
    const q = now.tip && now.tip(...p); if (!q) { noTip(); return; } tipAt = p;
    const eq = make('div', 'eq'); eq.innerHTML = texToMathML(q.tex); const shut = make('button', 'shut', '×'); shut.type = 'button'; shut.setAttribute('aria-label', 'Close the explanation'); shut.onclick = e => { e.stopPropagation(); noTip(); };
    tip.replaceChildren(make('b', '', q.title), eq, make('p', '', q.say || ''), shut); tip.hidden = false; pointer(q.at || p);
    const k = stage.clientWidth / W, [x, y] = (q.at || p).map(z => z * k), left = scroller.scrollLeft, right = left + scroller.clientWidth; tip.style.left = tip.style.top = 0; tip.style.maxWidth = min(560, scroller.clientWidth - 12) + 'px';
    const w = tip.offsetWidth, h = tip.offsetHeight, end = stage.clientHeight, up = y - h - 16, down = y + 16;
    let a = max(left + 4, min(right - w - 4, x - w / 2)), b = up >= 4 ? up : down; if (up < 4 && down + h > end - 4) { b = max(4, end - h - 4); a = x > (left + right) / 2 ? max(left + 4, x - w - 18) : min(right - w - 4, x + 18); }
    tip.style.left = a + 'px'; tip.style.top = b + 'px';
  }
  stage.addEventListener('click', e => { if (tip.contains(e.target) || e.target.dataset.name || e.target.closest('.partbar')) return; if (grabbed) { grabbed = false; return; } barOpen = false; showBar(); cross = null; explain(place(e)); });
  stage.addEventListener('keydown', e => {
    if (e.target !== stage) { if (e.key === 'Escape') { noTip(); stage.focus(); } return; }
    const d = { ArrowLeft: [-1, 0], ArrowRight: [1, 0], ArrowUp: [0, -1], ArrowDown: [0, 1] }[e.key], s = e.shiftKey ? 80 : 20;
    if (d) { cross = cross ? [max(0, min(W, cross[0] + d[0] * s)), max(0, min(H, cross[1] + d[1] * s))] : [W / 3, H / 4]; pointer(); e.preventDefault(); } else if (e.key === 'Enter' && cross) explain(cross); else if (e.key === 'Escape') { cross = null; noTip(); }
  });
  stage.addEventListener('blur', () => { if (cross) { cross = null; pointer(tipAt); } });

  /* ---------- points to drag ---------- */
  let grabbed = false;                 // the click after a drag or a tap on a handle belongs to the handle
  // a sheet to draw on: f.pad of the figure
  let pen = false; const sheetAt = (x, y) => now.pad && !now.bad && mode !== 'draw' && x >= now.pad.x && x <= now.pad.x + now.pad.w && y >= now.pad.y && y <= now.pad.y + now.pad.h;
  svg.addEventListener('pointerdown', e => { const [x, y] = place(e); if (e.button || (e.target.dataset && e.target.dataset.name) || !sheetAt(x, y)) return; pen = true; grabbed = true; stop(); noTip(); svg.setPointerCapture(e.pointerId); e.preventDefault(); set(now.pad.down(x, y, next || now.v)); });
  svg.addEventListener('pointermove', e => { if (pen && now.pad) { const [x, y] = place(e); if (sheetAt(x, y)) { const q = now.pad.move(x, y, next || now.v); if (q) set(q); } } });
  ['pointerup', 'pointercancel'].forEach(k => svg.addEventListener(k, () => { if (pen) { pen = false; setTimeout(() => { grabbed = false; }); } }));
  svg.addEventListener('touchstart', e => { const t = e.touches[0]; if (t && sheetAt(...place(t))) e.preventDefault(); }, { passive: false });
  // the handle nearest to the finger, where the areas of two of them overlap
  svg.addEventListener('pointerdown', e => { if (!(e.target.dataset && e.target.dataset.name)) return; const [x, y] = place(e), far = h => hypot(h.x - x, h.y - y), n = now.handles.slice().reverse().sort((a, b) => far(a) - far(b))[0].name; dragged = n; grabbed = true; stop(); noTip(); svg.setPointerCapture(e.pointerId); e.preventDefault(); const h = now.handles.find(q => q.name === n); if (h.tap) { set(h.tap); stage.focus({ preventScroll: true }); } });
  svg.addEventListener('pointermove', e => { const h = dragged && now.handles.find(q => q.name === dragged); if (!h) return; const q = h.to(...place(e)); set(...(typeof q === 'object' ? [q] : [h.name, q])); });
  ['pointerup', 'pointercancel'].forEach(k => svg.addEventListener(k, () => { if (dragged) { dragged = null; svg.querySelectorAll('.grip.on').forEach(c => c.classList.remove('on')); setTimeout(() => { grabbed = false; }); if (now.parts) { barOpen = true; showBar(); } } }));
  // A finger on a handle moves it, not the page
  svg.addEventListener('touchstart', e => { if (e.target.dataset.name) e.preventDefault(); }, { passive: false });

  /* ---------- tracers that move with the flow ---------- */
  const cv = $('pg_flow'), trace = $('pg_trace'); let specks = null, seen = true; trace.checked = !(window.matchMedia && matchMedia('(prefers-reduced-motion: reduce)').matches);
  $('pg_tracebox').hidden = !!game.play.still; trace.onchange = () => stir(); if (window.IntersectionObserver) new IntersectionObserver(l => { seen = l[l.length - 1].isIntersecting; stir(); }).observe(cv);
  function stir() { if (!specks && now.flow && trace.checked && seen) { specks = { list: [], t: 0 }; requestAnimationFrame(drift); } }
  function drift(t) {
    const c = cv.getContext('2d'), f = now.flow; if (!f || !trace.checked || !seen) { cv.width = cv.width; specks = null; return; }
    requestAnimationFrame(drift); if (document.hidden) return;
    const w = Math.round(cv.clientWidth * min(2, window.devicePixelRatio || 1)), h = Math.round(w * H / W); if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
    const dt = min(0.05, (t - specks.t) / 1000 || 0), [x0, y0, y1] = f.inlet || [], any = Math.random, born = f.box ? () => ({ x: f.box[0] + (f.box[2] - f.box[0]) * any(), y: f.box[1] + (f.box[3] - f.box[1]) * any(), on: 0, left: 1 + 4 * any() }) : () => ({ x: x0, y: y0 + (y1 - y0) * any(), on: any() * 0.2 }); specks.t = t;
    const go = (p, h) => { const a = f.at(p.x, p.y); if (!a) return false; const b = f.at(p.x + a[0] * h / 2, p.y + a[1] * h / 2) || a; p.u = b; p.x += b[0] * h; p.y += b[1] * h; return f.box ? (p.left -= h) > 0 : p.x < f.out; };
    if (!specks.list.length) for (let i = 0; i < 170; i++) { const p = born(), k = any() * 320; for (let j = 0; j < k; j++) if (!go(p, 0.05)) Object.assign(p, born()); specks.list.push(p); }
    c.setTransform(w / W, 0, 0, w / W, 0, 0); c.clearRect(0, 0, W, H); c.strokeStyle = getComputedStyle(cv).getPropertyValue('--stream'); c.lineWidth = 3.4; c.lineCap = 'round'; c.globalAlpha = 0.65; c.beginPath();
    for (const p of specks.list) { if (p.on > 0) { p.on -= dt; continue; } if (!go(p, dt)) { Object.assign(p, born()); continue; } c.moveTo(p.x - p.u[0] * 0.045, p.y - p.u[1] * 0.045); c.lineTo(p.x, p.y); }
    c.stroke();
  }

  /* ---------- first paint, and again once the font that sets the widths is there ---------- */
  fit(); explore(); if (!open()) show(now.v); if (called()) pick(called()); addEventListener('resize', () => svg.querySelectorAll('.reach').forEach(c => c.setAttribute('r', r1(reach())))); window.PlayPage = { game, now, show, pick, question, tutorial, explain, noTip, address, drawing, get sheet() { return sheet; } };      // for the checks in tools/
  if (document.fonts && document.fonts.load) document.fonts.load('100px "Source Sans 3"', 'ABab01θρ').then(() => { if (!run) show(now.v, true); });
})();
