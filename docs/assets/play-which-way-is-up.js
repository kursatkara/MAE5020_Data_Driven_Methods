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

/* The roll angle of a small motion sensor that is moved by hand, measured in three ways. Used by the section on the Kalman filter and its playground. Needs nothing.
   Data: D. Laidig, M. Caruso, A. Cereatti and T. Seel, BROAD, 2021 (doi:10.3390/data6070072), CC BY 4.0, trials 12 and 25, seconds 28 to 168. Changed: means of ten readings, rounded, and one angle of three. Written by tools/make-attitude.py.
     ATT.dt                    time step in s
     ATT.hand, ATT.taps        two runs, the second one with taps on the sensor:
       .rate()                 rate of the roll angle in degrees per second, from the gyros, mean over each step
       .acc()                  roll angle in degrees from the direction of gravity in the accelerometer, mean over each step
       .true()                 roll angle in degrees at the end of each step, from eight cameras */
const ATT = (() => {
  const A = '#%()*+,-./0123456789:;=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^_abcdefghijklmnopqrstuvwxyz{|}~', K = A.length, H = K * K >> 1, read = (s, d) => { let v = null; return () => v || (v = Float64Array.from({ length: s.length / 2 }, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) * d)); };
  const hand = { rate: read('R0R0R0R/R0R1R0R0R/R0R/R0R/R0R0R0R0R0R0R0R0R/R0R/R1R0R/R0R0R1R0R1R0R1R0R/R0R/R0R/R0R0R0R/R1R0R0R0R0R/R0R0R/R1R0R0R0R0R0R0R0R0R1R/R/R0R/R0R0R0R0R0R0R/R0R1R0R0R0R0R/R0R0R/R/R/R0R0R0R1R0R0R/R0R0R0R0R0R0R0R/R/R.R/R.R0R0R0R0R0R0R/R0R0R0R/R1R0R0R/R/R0R0R0R0R0R0R/R0R0R0R0R0R0R0R/R0R/R0R/R0R0R1R0R1R0R0R0R/R/R0R/R0R0R0R0R/R1R/R0R/R0R0R0R0R0R/R0R/R0R0R0R1R0R/R0R1R/R0R0R/R0R/R0R0R0R0R/R0R0R0R/R0R0R0R1R.R/R0R/R0R1R0R1R0R/R1R/R0R6R3R;R3R1RDR%R4RFR7R2QlR*Q|R?R:RLS>TTU3VxNJItOtQ5QyVZSFR+S?T/Q4MeQpVDS)PORzQvQgTnLBO.T9PaQUT@MJUQVwT2U5NAPdUbR:QATsUePFN,OXT>SmR~^a^[NXS@T3LdJLRdQhL_PUP>KiKSJULKLYUnUUSSU9WOT8RLROQkPBS[TkSMPlPmS-QUTFShPaRoSMQKNYRCS;R>QAQvNfQ^T[R8SjSQS#TVQtTbPiS0VuT}PiQqQYQ;Q~QMQRPZRwUDT#RQT>T9StRIQeRcRiQ{Q1OwPoRwTVTPQ%N{PWQPR,Q#P=Q~PANPPxVEULRTL)JrMOQyQ{M9R.TsTJQsNwR#X>Q:P,OnMFK{QwT/OsPgS?S7R7WsU4SCTEUMXTS5Q>SSQ[U>UbVdQ}PRQXQWPrQ_QRR,QzP6T)TPT)S*S}T=Q=Q[R6RWR3S3UXS?QoRtO_NOQ:OTN~PSO1SlSLPOOmOtMjOWP;QaQhRqR4T]QzMpNFREV=VERaSRQNN7QWU+S6QEPMNiP:OHQxU?R2OJPYSbT.QBRm[aWPSoT*UjSVR#RUT4TDSKPCQmT>SEQAQ+OPNpU#T>O}RTXIO9NmRBO5PGOkT[QXR6QpOKQmP;O]S%P)OTS0WYQQP.ROQbQmTUX6T-Q.T:RtLoO*RLRFNGMVN9PlRQPwQuP%O9U(SnQ5S7UbUYPiNSPrR9P-UpTkP*QkS6R7P;TYPxQjVzWJX6Y.WCO+Q}ZeRPMyRTQENfNwQ]X1X:Q3QZS~R=N}NDRtQ-QROBKVOuPYMKP*NGR;SjNnO6SWP^OpS*T:PVP+QQR+S]RvOMNIPKTEY4UcQ>SOQNS:UFU3T8V*YpQ@KsMAP@SDR@NzN3VUULQISqT*UKRdScTUU=P{NtPzUjSoQ{Q4R(NKQ3O6R@SZO2QsT(RsR9QeQDR?VER|QmSaS1POLnIsL4R1PqMPORWOU>MhVyYTNEN3ThM-UuZMTFS+S[I8R|Z/GKTM[cO?QMS|[(P/KCG0L7QxKAO^_GUPLqSrY?V5MGSyTkTpOFNcZyW}PjSkVMS4VgWNOaN[RaNuN_OOQGOhPLSHPoPxVoQBR,S]S;OELdM[JMO3Q1MmOZP^O}QYNcQRVJPrUlSbIwToT7Q3WzXRT(Q/OYP%ScTmW?X4W6QlR]SuP?PbW4UYSRWITSR}PLM%PzUGMuR5QPQpS6SMRFRxT3QWP+OyQKO~DpB[IzShV2TSTQR_P|MGP(TaZ_ZwG5I(W2P]O]VkQ3P@XMV2HFS(Y+MKW,]tN;P(TCKxMPUOUaRIS9N6R-OUNSU^TpRLXzQBTqTFQ=VGZyR~S}ODRaTHQJPULAKTKRVt]4SNPSQGM:O^S0N6HrP|QBSfO;OTT4SSWcUvQ#S>UUT,VGN%VwRfNpNJJmR>M(P]UfQOL:VoODLFNaPyN;O7O_U_UGPZV9VLVSVDRfQRSyT+VZWBSiZkSoO+U7RMQ8T3PXPiP>P]RlOxS0RiSvR/RSS#OtN_P5NGMyTST9PYQXJcIkSSN+L(Z@SfMWR_TCS0SQQx[KWFL-M-ToSPFVORODI>OWT|PjQKVRSZVcUqSUW8TfN|VdULJ4RYUPJ]WhWqV|VcQPT.TbR4X6X>Z5Y*W|P3P]QhJGP:Q-RBRXMONdSHT+UeTDS%MVQoSGN8PjR2P@P:VDPkMIS?SLLFM6RUQ*Q+OfP?P7K?RbR_P|TfRiOuPiPqN;RGU~ThPqRtP(PtTLSmQ[Q^MtQ^Y8LpO*O/MfT6TSOaS1TqQHS/VaS[SOT?UkSXS)Q2R/M}L:N@PJMiPPN)KkRTR-QxUDYQZ9VYUzY9R#K(NFNNONRvVXTJNYQmR4VVVXT1V%QNRkVOSZR?R6SWS6NOO@U.R1L1OnP5PhPPMMP2Q|T:RrSpRWSVQ+R5NVNbS_VETDU7TuSfS)VMRIPJW~QwOLMRP^S5PeSFWzRWPSRbS/R4RlUpWkR+P3PfLqMiQkR5JWQZP=TURGR%R,NGM}RFPyMSRDSdO1MJPWR]T|P|T-S{Q]PHQhV#S+UFTWTJUkWnTAT,VSWjS9RfTXS2T/RTQSPJP%VZTcQ)R)TuUFTmRFQ=QJR+MHP8T%NfPeUeKMNWSJL>M0XHR8J1WbUqK=TgV+R:TVQzM;REO^R8P]N^R5RQROP)QCRPU9QfSdU^T(RmO1NVT6S1RgRkRnR9UGU.QBO5U>SNOYTqWmTMUHRuP9S#O]JWPiT]SVLSPBRJNnKUL7NGNtO?PnO|NEZ*U0LQYbXrNqQhZNTFS6T6PJU+PDGxNmP0O)OaQ|UWT:P{T#R8L6NcSGOvSgQsO5R5VDRMQ_U[VcS?P)TdTJQQN:Q#O9OQQLQuQeOQMnS0SfS1QrXsV>XZ^oUEP-QkT9RfK]N0RfToS+QtVFQ[NLO,TlR5SaSzRvR)SGTSR_P[R*R;NnP@UIRiPaNVP{Q7OBQ?S8VaZ@T+RaRtS}TYQdNpPFQcOBO5TgUzR7J9OsStQdS.R?OtQqU]OsLTR~T^QPPTMEMOSTX]RvO|P,ThW9QJN}P2O4QCO:QsVTRWObPxNPPESPTFW{U8PVPlXISZLSP4OYNdX:cL^]PsR1OkK5QQIWJdRtRXNKKeL|LnL;QmU:PYP9U=SGSIXxV}PkPXO6OTP.NWL2SYWUSWSgWdSTR?T@U^TDTNSfThVLVESkNPNSU4P|M=QSVVQ[SCR1UPP^J;NwPcPFQwQ8Q,QFP|PcP?R%QzR0OiNvQANeR}SfV=RrSFT^NkQ?PjL~KaU1RcU2][VvVRVnN=QwP?R^O#QNS@ReO-QWT4Q7SSSLOVP_XHUGNTSUUVPpS-U5UtQ?SiQ[O[OePBSXTAR[QlPMT4R}M9L7OYV(OGLdQ>NmPDTXTbVgX*P_M|RbM^HeOYO=ToPdS/WuSMR;R)TvP)RDXWUwReT)S(SWR^QFQSR~S~QhO}NHQ,QGN6OLR0N)QIWkV{UwTwUhXpTiQJV3U7VNV-PLK*PgS0UHQcN4U9UpOtR(UgRsN8MLS2S]KmQ)Q@MiO+RrP-UjOAJ0P;SpM-Q/T-JnJvR4P;UKT?OrO:WxT7OcSzY1YtRURISWQSRHUbQiR(Y/U:O0RAT9QVRTXzSnP2N)S2U>R,RBNsN*Q*R:S)UGX)T6P8M.OGRgPWOPO.QqVBOjOcTBQhTHQsQCQfX+XtNcS#XhQ{SGP^PEKYW/ZHQGRpU-SNKbPBP8N[U/OjH0IYD}JoOnT~U5ShURLEK?[[L8B_Wwb+Q=RD]cV:VDT)RAWfUSSBW9TsQ(QfWcO;E]K%Q_SkQ4PoP.O}QmORQ:QiR=U~Q_M_TBR1KkSmR=P5V-MvOWPENzQqLEW,ayK(S^aDKWP#_qPZIkWgPJP7T9NDMmU;PFO3X0X%Q?T^YZP+NgQ(W{]#KLHISJSbL+R/XfRlQiU.MsTQVVOuQ4PIQ~OGKXN}SNSaQ^RnS]NVQXR*J#X,ZuAIJ0TURIQ+VFUQPgT|VsSkOdWFR%JZSGX;N7PfQvPaP%Q{U+RMPbM(J(N,U?W%WxV0T}[8Y,R6SDTcP>NKO>NiN7ONS9ONQwR)R|PzOKS^SEX.V9NwO]Q=S_TJMnK=SBRiNeLFMIN%J.OBS-JmKvU6W[]F^lXVS,PaV;Z5QaQ?Y=S_PBRFPON2NxRAS-Q9KgJjS?X8RkNARMQ8KLL2VHOuIuVL]:T5S?Y,RHQ+WvS%TvU:SwUkTZNJN.O?P#RgRDMOOiQ#LiQ*Y(ULOsOoXdSnP1SYQQSYQ/L)RFQBLTOHQ9U7W>ORMJSHUUQ6O/PwSvQ>P>OkOBJ[L4O7SzRSTvS+QVQEMZSFTbTnOEUvXrTlT-V6UEV;P:S,X5W:R:RKT%ScR,P9NIS%Q:PDS)QeMWPRQoLmR_WlPTP*Q[OhS>PnMFSrR4MfMcRMQ.JoWkYVK~PeV@TPW.WiQ5RaV0S:R,S;RbP.PqVJOxKBQaRsK>KpUc^~YZTAUJXUToP.P+T8QjMYUNR#LoM9SbPVL}P4SbOxJaP.N(P=ZHQAL,S/TEY*QIM/T^OdI5QIW+UrU[U@P#PkPpL(WO^hK{JYV?S8RmQrO]NSQWPpX#RfEzOR[?R,Rf^FZbQdSxTqQBMqPRX1R5R.QGO}Q/KuR5S/P/SaQuZ~Z)PkPGOZLUWuU#KBS%UHRdT0P2N@TPRiI{R0UdB1ERWiS*L4UsbdMpGWQsSTOHJ6PpW-SJOBSMTQT9M}Q_X|R+N7SLXyX3NuR=[IVaP%JyR5ShQ.T@YsTYN0SASjOyS~SVP2ToPDTiUAMlSOT2UmQ-OdU0O(Q3V(PxQ9W>Q~R6WXUsPGOOWIOvLVPRLBR_N#Q)ZcMQP;TLRYVwSyN>S?R%K6KiP~UMSIP>P:V+REL?P#TMMyK6SfT^TtVVU;UAT2N|M+V/U3P3NhOXWDXAN:OGRILcN9SLS0TbXCVpZxZxT|RKRJPxGAKWUfKDG.MySPUZUtQJNPTTULLAO2OvRZVCOKM3N6K2MLWeRJOlTPPASM[fScW)Y*PbSDUUQ)SwU1V(W)TXOjTHVfQXP3SDPdQtPeSeTcU)R0QXQLS2TfTuQwRIQxN~OfQ{Q=P^QcOPN#QEO+IOMgQbLXK3L8N-N{MNSxW^UWX>Y_VxWjRqSuWDL.IAQ,M1OtVYZ;OUNEZLS5NqUiTaLwNeP{S[MOKYM9PwL#LQTdQKVnTmP@UmSiR4Q%[aTaM>QuY?RyR[UvSvRHPbV{VyRQT[QYSDUSN,KKMdJNSvU5McKvU-W{P1QVQ9QfVjU:RQR_OdR(UtNRRESKPhR:S.QDYPR0HgRZYwK@HNX-StIGO#RxMqSOU[KnNOX?RQOIVaRvQ1T%W1TyPNP/RqZ_R*MxVuS?ULTtEwMdXjQaS%TaO_MhKQWKVvOuRJQeQvQvTAP_TETsNdWpZVO9QsVvT:SVO5TFUySSR7UFQ#KVU/XUIYQqZaO4PgV*M8KlP0O/Q{Y}QoP@PdOCOxQHP*NuQsYVTwQpSvTtNoP|ZkSRJrMvUaW)LeL|UNUdQ:R4S5PxQfQeORSLOtPXVKQZQzP{ReUBS/SUPFO|RTQ9NwKbRnXeSpMtS*VWU9NqO1S4Q9RcXLSoRLU?RrV1V*LsVnRbD_S6XYM#Q2VpYPQ]H8NYQDOcLhLdIWP@WiSTR,W,UAMCR4VRWWYVVcTOR}TiXGNIXHRLL4T*Rvc8LhTAS:PoMnFJMGO{GnI{MtW?TAHZT,ZNN5I}YbV7KRKVPsTaLaQ>U+Q/T_T[S@QVJsO4TpNRPCUKNoM1O0O?MdVYQ}SLYgS1QaO=P%YIWfLCQ*T*N@OkViVHY5XiU;YkYRW9ZnSaUGQoT9R5Q:PpS/QUSMT_TWRZQ%PGP)I|R[N,GAJdM~P-Q8KZPnU6MWDMG[Ut].NrU.a9UhP4OVNnStK:V/UQJ.QlO>HnKGM}RcU9V1T>QhT(QXVHVcR=U|U~MLQTT3NzXXV%PuY3RZM*[HYZTMXnW;TKV)O9Q]TqVvOqP#X4UVPWS=K8GKRON:M:QqN:HMQ{XDS_TpT;XZQ,QK[TP|F~QqNMI^NsM6N>WLOPQxWJM)NrQ4N_IsK%Q7N]T-V0U+YQXsUUU}Q_OwS|W|VRMrL}QIMsS:S>THUjT>RpXHTfP0S6UaO}SkTyUpRjSHQ2VZWyN*LoOHO:RaQlS6X|N>F5T0YMRpVjO1PbW~SPOEO8P2NwR8O>U1STH8NrTHN7J>O5NwRYU=PDP/WqTAL[LgS;UhU^S#QwNTHfOESWS?WXT.UUVrWDV{V.UNQLR:RfQ5Q{OvP.PhPwPXRnS;QnMUQ/S;ODJ}U7X-R2TuRCO[RkPlI#NGQ)QyPtTqTzOeVKT[OnVMX0UOTaNSO4T2NJM4S3Q{N/QLSzKOP9R4KiR_T.RhV)S_VDX>XIW7U^Q[TnW[PjPTSQQiQYQ_NxOcRsVETcR,S-QBOdNEQ?RNOdOdOmNuP.OkOsP:OKL]P8UIPZLwQgV?OfP?^~Y5RSSbSFNpQDV#SjOTTlRIO{QoS_RTQtVpSVQ}UESYZ%VuS/V/UXSoQJR@SPT|PdRBRhNaM(MEMTPoPxOQO~QaT1NyNDSoR8KoLsRhS]OkOhSTShSXVCTCRCR2OtVmSAQHS?LbL^U|Q]K)RYV/U1VUU]P=SCVtV#X-U4PFQ+TwVkVQRwMZKKOZLoNZR3NvMbSWSYO#LzNKJ}HBORPyLLQjUiU>LFLUP0RUNpLqSyO#LIU1ZAY5X%Z}W[WuV|WSZcVbV{PNQgVtSfQ1QHOqKZNxU0S{LcOZV#M[LmQlM[IQLeR~OWNqV}UKK+PtV*NBQ+RLPCWISaO@TnTQSyUYVVTAVTXRWOZ{W.TyVASfMiXH[%IyM.SaLBHlKyK,F5K9I_N{SXTfO=U:RPEOF*V5PjGlPqX7VfSo[JV2PsWTSIP:S;T?VqN6S/R-UBWINVX7[KS8N3VtVJReU+ZsSzKwRJRdO_TWZ/T%QeOdSrM3EQI}P0J?GgP,PuT?MLPkS~HoI0W]R7L8OMOHQNa.ZfEdRYY;KwWMNWU.T~TIU[R-S}W7U=P+S{Q6NWUsOMP@Z9VRRnYhL>KqX-WQRvRQV7U0MSN3Y;TaMLQwY)S%NTU+UmR-NsK=MTQwRsRkRJOiSyTrQfL{JgOxWcSmMWQ}TzQrRiSTQtSHPbSNR@SLX.JnL@UQPWRJWTR_OhQLP(QgWVSxS%WuRoR@RtV3P8NgQ.SuU}QGO>RQTiS5PHQ8TaO^OMNsPyM{M{SyRYRYR}RFV@SPNPW/V(QYVOL3YVW)O2VKU#_)PeC{Q~MvMRKpSsS~R1XzU0UcRBRyV%V2NiChN_RTS,OjS)R,T5T;TcVqTYMYIANAQXGTBfG8O#S9ScWZTxMkRdPGN=LLUSVoHNTD]MC+SR[JCOSRMEVFw?PEF+ZNOBSGUPT*T@ToVz[eU6JiS#QnQIP:T)NjQtQYS}QOS/R%OgVJTEO5RYR@O7OxROQ:N~JARNSHNaPuNbNjS{Q_M{N/P~TG]oV5M0NETMQ/:jVcaYH>RpN#Me[GLtUWXXUMU0XBS,RoYjRMN{LIO/XgSIIcSGVmUdX+T[Y%VtV^TVR@R:LcOtK1NJO-MaMwO9UEV*SSPyOOLlN;S[O6SAVKRPTXXqPyS+PlO6UGW/OOKfL^SwUlS@PdZ#QmK.MQS1W5P)NFNzRRRBP.NXPmR>SFPzP(RER;S4QyR>U^SkOBP#SUS?R2SrQlQ~QLR)S>QGPUP|R]RbQXR|R[PyR5R(OwRDSDQXSESNQ)Q[T1S=OiRxRnSdRLQRSZU1SAS@TDT=UTT_TkRkPyT#R}RORRRgRbR:R*R,R2R:R:RtS)RVSBRwRMPxS#RgPnRARZQIQeQ|P~PXRZQ6RaPwPpR@R;Q}R3R7RBRXR(R.R.R1R=QoQsQeQYSRR.R#R=R9R)QyR)R+R*Q{R+Q~Q{QLR*QSR4R0R+R/R3R0R.R0R0R0R0R-R1R1R/R/R.R/R0R0R0R/R/R/R0R0R/R1R1R0R/R1R0R0R0R/R1R0R1R0R/R1R0R0R0R1R0R0R1R0R1R0R0R0R/R/R/R0R0R0R/R/R0R/R0R2R0R1R0R0R1R/R0R/R0R0R0R1R/R/R/R0R/R0R0R0R1R0R0R0R0R0R0R0R/R/R/R/R1R0R0R1R1R1R0R/R0R/R1', 0.05), acc: read('QgQpQfQmQ^QyQbQoQnQmQqQnQtQnQ|QgQtQrQnQrQZQrQkQmR-QoQsQvQfQtQlQlQ{QzQuQoQrQmQiQvQbQnQoQ^QpQrQqQlQrQyQtQqQmQnQyQgQmQmQgR#QyQoR*QpQfQfQgQYQqQpQoQeQiQvQoR(QmQrQuQhQyQqQnQsQoQvQwQwQtQfQxQlQsQZQfQwQ}Q|QsQqQhQrQrQjQ|QpQ|Q|QjQhQhQhQlQgQfQfQiQwQcQjQdQoQnQeQ_QgQtQjQrQeQxQnQlQpQnQkQYQoQjQbQaQgQvQsQhQtQxQqQiQyQgQuQbQtQfQgQoQtQiQxQeQkQkQsQpQsQuQ~QoQmQ_QpQpQoQuQnQeQyQpQoQwQzQeQWQmQgQlQgQgQlQrQiQlR%QvQfQeQuQyQqQmQkQuQfQ[Q{QlQjQbQxQqQ|QqQgQfR8QxRVR*QpRKPWQRR0R6QEROS3QbTCV3O3OGR|Q+RpT0S@R7QmRKPaPJRtUUTyS+R}OWQiPXN9P@QSQ7T(P2QhVBT:UJUZQ2RyTwR%S(VKTLQiQ}PYRhUjT][zX*S+UGVPOsOVQJNZQ5WVW2R}PxN;JgLiNeM2QvV4WzYiXnViT^U[UBTJV7TOT|U?SoSyS|QpQ_SEPYOfQLQEO}RfP9OCR>P,Q?RDPXR7KsL-KdEtJuM]KOMUO_N(P5PEQAPbO|PjQWNyOyP{RJSQRiRCTZTBTrTNR^QPQISmUdT,SVR|R)RFPPONRXQ)O.R>SjUHV3R[O|P5T|R0QKVzXLXGWFVq]c_y^va(a-YaVIYXTnNqPUOcLyP{U5Q_S7S,R}TYRGSFSxS~SZUQUdUUVsVoU}UEUcU%UXSkROQIReR#OeRIQVP9O-LwK6GcI4K1H5L,O/KSNFP*N2Q=N~MIR7Q|OBQUO@L1MJMLLVO|O#MfR1Q%M4RvS?R0V7V%VJUmSkT>WZY7XFWxYYY2X^]3[jZuU}UbT[ROOkS?THTHVEWtX%VWRgS(R*RERLRqPiS{RGPUTQRkRbUpR,NOU5WHQ~X*VmT/QJT*R{RTWRT[SJUxQoOUTES=OqVDY4SASUTAP_R+UFS[QUSjT@QlR?Q@RnVJUmQuO{ONM:OZPXNlOcSJO2NeN:ORP)QeO/S/RZP>U?TTR3SHSbMFRJUkPuQDSuPqQ}X4V>NuXS]aV0WqZ[T9QxQ>NIR-TtRWT6YT]0U6V]XYSlUDR%LqOSQ(P?P#QlUWRRRUUyT*ONMMO^MiN%OIOwPOSUR;N%M}N~N[ScRJQOPEPeONOqS1QQT*VFUsT8PYS4QqMYQAQPUlUNTVUDWqU6TzTfVKUsUbS.V.UBTjQ?U1SQSdUBQnT@RQOaRDRhU)WFUcR,VbWRT^X{XGWTVkU5OWS1S|P|P8QESlRYSDW@[/SKU,P?K{NZS.Q?UXUZO,X.U:LAT^ODNnN6T0YKW(T?QiR,P%LlSJXTSKQ8O%VPRtQnT2RdS9M5P@W/ThT%UgS=R:VQWlUuXQUmTqWKUmVvUhRHQkQwS4VzXbX,XXZ=VKTbT}RLTUT-RnQcOsPVO{N:R^QxW+]TX;V%W.Q/PUQ.S/UCTaPxPaLTIvIyN.QURLSlT[PDN]PoN/M:OnP=ONP6P(TDSQS_RyP2RjToW3XHY}WxT}RAMXSuVmPDOHU7X>WwZBU{U2VGOaPdUNZ6XLRZU^UJR,USU#U2X_^@ZpWSZrT0O|U4TFQBVQT,O;KlNQMrL9KXKdOiMhLhT#PTOMRuLPN}K/GhNqNeQUVvNrO)PxP{N;K.JaKIOzR1R_U;SoSLTXUVRxQWQrTBV1UTUiSLR^VfT4P.WiSqXA[-XSa#_}WJW^ZfVSUcWUT4QUWNWfU%SpT:T~REPWL[P7PhM9JmFbIiK0LkLhL%L+O^LuKdODO=NVN4K5LFObR}S/QuPpR-QbUPU;RKPzS;R=OCN;LAKxP4RASaXCUJUQX.XCRcQ-WNTjT8TMS8R8VyW7^:[cUjU{ZhVLRdX3SNP_QVRROTP,M^JdJxJGH(KEHpGpMfM.M|S2OxKQO2OKP/P5PZLjMCLsNLPWNVR;VQQdUvUUPPNbLSNSQkP-ThVn[x]_[D^(XAZ>Y}X4Y+Z4X1b6ee^1]saW_^Z]ZiZ}ZxZ2Ye]tY>VJXxTJX>^fZPUEScN9IKK>OCK|K(HOF,KhL{M[M0O3I{L^IoIPM?JOEVImIgJ9I;FmGxJKK7JJK>K}M~NJPiSCSiRcQ~RLQYQ{R8OYQRQ}RtSGUi]8YZWa]9_V]V[n[=V]XtZY]YXiStR/T2XYY3VyTHOSQBOsMwL/KdO5M2J@MCQ%M^N:NtMvO8NNM?MKNAM-MHODOPQBPDQPMUKDK_KSOHPZOPMkLnMUM>S0WVXPVLU*U)R0QwWVX-VwW=WQY9]7a=d[bB^P^@]0]SYT[|VITOSbTZS9R{SaSPS,Q;P)OwO:RNPLN/P2N}NdNtLGPVN|L}I4KVKALSNFO2M*QdSSP@SfS?QyQPPmSPU/RdU?TjSBUAV,VOUjS}VvX(UAVTUlU?VTS^U|XyWvX[Z{T@V>X=S-Td^3S-Pv[oVbR8XWViROXsUhR}W^WsU%VXV:U6X/VhVXVSV@U;RvQsR~RdU>SaTZTqT#SdS[Q-QXRxROS-SSUKS*ONQLR^S#UFU5T0W8T}S%UeZuXvWEYvXHSXRGQbQ4Q@PdP)M(RXW8R8U6YUTNP>S2QaPVT5PmUj[iTST*Y3R4OWQ%MvQKQlR{R+R{Q[R9PbP_PLO+NANYQPNjPDR,SZPARCR|RXQqRmS1RWQiR|PbSBP~O-KoL;JUIHHnDXG+J7K5LvP/UMV*SpTyT%ToS,UtWHWpU[X;Z-XYY;[f[>[5_WaYaCbKaS[}XWW>TaS}QxR(TYS9QgSTQrTlVUU9VaVYX>ZcYTXnZgYJVsUSWXVcTdQlSdS3SkU/SLQaSsSFOgNcNbL(L3K}KcKMPGScRtT%RnUXV{T>QeR}T%S~S,TIUZRYR{Q?PUSNQGR6SLQ:OlSWWbV?UMT*POMSS0XcVnYS]8ZKYlX?RaRAVIVGUeU=S0O0KRMxM{L/MsO(N*OlRdR[R}R2PwQMQkOnNTNwNOKCMoQaPZPYRRQMP|QEP8OLPRR0R.Q%U>VcUjSMUWTDTMTSTQZNVxQbTBS:OuPfSASHRUSoSbOXOgO2NDOCPgNrNVOMO8SiP#PoQRO=OBTxOsO]RBM5MsQ*NuT*SJR;QjTzStS5UFULV)SET(QWPNT/S*Q>TZU~RpO,RZP?OUOpSHQ7PmQAOyNeM[NPR+RmRjR;QmSfR]P0MfQyT[RZSjRDPlRrS]SuYnZMVTZs]]U%UJRsP{Q>N-QFQ]S.Q^T)SWP>RESDRQRZQkRmT1SrT{S{TUTeSnQbS*QBR=QkT1RUO1O2OPQ;T+RKUOWKRyS/STQcS/T[Q>SAX3X#Z)U8QSW@XhV|WL[-ZYTiSxYkSQQ)SoQfP4SnQDR4VXP%N/UMR4QQ[lVxN(QOOYO7MfNrM>N3QYNxKSLaT8T}U.VCT[TZW>V5SuU7U;S5QrS|UqS5TxW?V?S6RrU;V_W}WuTaQ{QlQ+R=T~W(Y(Y=VeXBYEUkU>SwT(VRSvSoUeUHT@TaQxQ0YFWVRV^[]u[f]hW@RFNmV*TFTqXhWgYNTtT1T|UcV_VLXrW[VjR3N+OzMVPzSVLbRjU?JLH7O^QsLgQ;RqP8S9Q]SOU;R1T*X.VfTsX_[oWlU*V5W.WqVOVKV.SPU*U9S7QsSjTcN8R(UIO(Q>V@OGSJSkM|Q.QlP}P8L-SlO^IpSeQXMhVj[.UjVcUIRCRQP~OYRZSQQCOITRS)R|Y4X;UoSwQ*WRYZSZS6USQ%OMSdTKSbV3V)PzTcS#R}UIXHV#QoOxNcR)SMPhSlVQQBTqSZMCYEXNM~NFTxTDOAX-T|QPR[Q8M~RmSmRSQ/TXQjOjQoR(P6P>P[S7S?T?S/P0O[OnNVP2OwQ?UVU@U^W)W@UzVoVyUCQjQDOwNZNEMhPqN}OyN1KQQqS/P@OwS4U|U.RwT3U3S]Q+N8MGLPJVL=J3EVExLhRDReU2T1LvMIS-R%QvX;V9S^UcVFVQUEU.VjY2WaUbTNVZWPU-W?XBX,QwT,UCN>L1NpNHJqOJNkHkKoJ@JpKuL8KjO%OIK{M8NQM?QUR6O8S2O.M^P}TCRFLIOfT,PSP,R]QVQlS;T*VwUeSgQMQ8TUUWQLSnU6X)WFVnW@YlY0WXU^W|UHP)LpL#L)KnJ-OeOjMOMvO9N#NlOZOLNiO/MTO;OHLXN/QIP4Q(SVQtR]T=RGS[UhSNRXS@Q%N.PzN[O%TmUNQrSELHN^QmI[NbRJL}OyMeO9NLMzT~T:R^QYP,NcO?QnQ]TIW+UkVuVdSMO4PpPIM,K%KBIhG3FiKLMkMxMBMqO9P;NhPXTZQ)S?W{X2ROSRTtQtQ:S+TPQWP2RlQ1UaY[RnQHP;QqTAO(OtQrLVL]P5Q{R=Q?RfR]OpM1L|ROSjPuRwUxURTkRzRcRaQWSUX=SXMqQEQ5LONOU+SyStUQRWR>QVSMT>R#TKRQSARwMwR2ROOdOKTdU9T/TCS9PJVuYqUoTVR8OmSjQoN%URWQS9UM^2S0K~RkS>QlQ+S=R1L.J?KFM{LMJXK,N]LEM+MgN4NQKUMZN*OAMdQwR[S}O0QEO3O)MIMrO@NEK}P;RcN/NnRSRlRTUwU-V+VbSgUOQmP3TcVEU.SoTgO:NiS3QQQeVcWsUpY^ZFXNRXV@X^Vt]JWNV(XJQ]SBR=R[PXMjS#TkMQQdU%T?TlRUSDW/VQV@T3U#TgOsSRVLRJR5QwNIL4M_P%R2QfOJNIQXNSN+MuLQMYMEK0MCO2MUNKR/O4N3O.MlOISSS1U;XUWqRB]Lb2[5b{]dZz_.eBflhkf2]IWqTTScX8W^XuVgRGS>T)Q]RsPWN#M#O7MVN>S)QgQ(UgRZP?R:Q2PHUXVIT3StR|N6KDJiMZLQLZJ{NaNRNmNrM{OwTIT6SVV+W%RRWGWKV-XiYMTfTjTAKuKkPMMjL}QEN:KvK1IyLEM^L*N>Q*NYQ]PzVSVDLZRNRdQ%VlZRU]S2U~X~Yh[zcTcP_T^O_XaGZ8Zf_s^2YEXfTOW+UpQ)U%U2P.NTRVR8K~KTMMMTO(Q*MdLjKuG@N7OjQ-RyPYQvR@PCR[PfPDUPR=MOL[PMQ-OwPiP0PrSlS8UfTJPtUFPwP?S}R_QhV?TqUE[8T>QGR|T?L]OeRsOfPlSYMiNqSHPwOhP;R%ODNsOHNeOPO_RLPTNJMrOtRAOMQ?RFR;WwT|PHVgX5V)XgW{UoMAMURyNWO~PuP)N[PTT.QfY@UhR+YmY(S7T(U%WBQfSXV4QdUbYcTiU@TiXqV.SJ])[-UpYaWPTtS@RaQbUuVkU%S5SNRgShS}RwQ7RVWBSjRSTRVrRkVc^9Z?U_W5^#Z,TNT:U_S/Q_TxWbVkX/T+TIUyPrU2XiWST|TLS]S/VbVRR4W?YYT^S.P?M.PcOuI{M#OLLmK0NhLHM|Q/QRRxQTO|RzTzPvSd_4Z^XI^3ZoWAX5_|e=cTc[g-g5fOfxa^YO])]QXdZoa#[x[^Z/UfXDTAVHX.TPYBW5TtXwO7O{Nw^/ZDWiZ|S)TbMYKvRCP^K1OgNwP|N?K;OWQ;IBI_QbMkL5LIMQPoLHO,P[NpNQP,P+Q=NvRdTVSJV@U9S}V#W?VvYKYvTbW-X(XsY>T7Y}a)[RYcXzTaRsPFLBQ-TcK?S4ZbSC_gZG]%aSXVXYSPRVVTSmT8WZWoW:U4S#V~R7P{W:RoM]V]V6PWPIL=JIQDIBBKCvGEJ2KBNRTVR8QyO1MwM|OJScRNQ,REQhQKQ4Q_T|W2[NZ(YpUQTZVjSaUnYIV3TyUqN}T>X.TJ[^^VSaT*UjS+UIWyXxWlYdRmQzVBX6S*X6_HU>Z7^}N[S?U:MmP^S+KdGvPnOPN,P8PlNEM7OHT_OgOlP^TeSHREPlOPQ5OdO+P:PJQFRVRvO*PtR,T@UxUlWGZ>Z%]A]JY%VhUS[WZDSzViX7VRWFU?ShT4Q{VrXTUpRuX/XTV(T}X:U#QxT3P@QOSDLrISOJO:KTL3T.NvLILlImNtQASxUbVVVHWaRiQPTaQPQ7RrW~TxU^XKZhW7VYRqT:V6VQU)Wj]O[PU,T;VxVZVP])]IVUUnW%S5VITpQ}TLUpRZOFS/UITVW|SIR{SXQBQuS7P.MqQVP.MTM:L1MHJYHwKvN#K]KuK/JhPWJqLGLXJ;M#IaK_LNK/NmOSRHT-XBW{YeW5XJ_2[Q_FdwazaCeefZc|dh][X6UCS9TLPhNqN{N6PCOqNnLeM/LnLaMLNZO0OmQORVQgPCQ[N4LsP.P~PeQVP8NpOfQ5QETnW-VTXlXtTFQvTMSVQpS/V=W^TaYP]h]i^e]2][Z#Xh[1XsW(W}U1TNS7ShR=QFQSMwNXLzN@T~SFURXAW}VLSqP2R0SAS^X#Y%ViV)Q~PpQNPRNpNLPGQ#NMOES+P>M]MhOQQuQeSeUxUYV}X7WCXSVRVyY3Y-]i^d[fcAfjc%_T]oX^V[X(TcT#V(U.V?WZReQ.OWMFOLQ2O/LvMKKpK:OKOUN*MQNYLfLCP:PHM}PpV,U8V]WZZOYsV}VfWFXmU}WNXNP[NrOZP/P2QxQ{OoRTNkOeR[URS6RHTTROP;QBP}NSM{OdR2N[KgOuO^M*Q8QxMkMJKjNzOuN3Q)O]HYITL}KzO?R0TuX=WzYr](^OZcZyZHUWUBPxQPPuOZP1QZN#MqUaTOPfW;YPWYY5](Za[fZxXRY=Z/TWUNau]HSNX)[lQkMDP=S8NXQ4PSJ)HhDzBaDkCKJ#J~K+MHK(O#JDHZP0QlP3OmTNS@RDRmWgTuViXzVxR>SkTvSyUlZ.]3Z[WkYeY|RDQ_QDRFN?J6PKNzI.O5SCP]Q)KOHvL%R?NhL/S}OYQDP%M?PmPSSPTmTfUhVWTLSuT8PkSNPoN5NvP:M=TGU*QZR/R0R)OZP7SsWRNlR/T_O#MJNdOOKmOYQkR@TuPMOSS0P9NiQoO.M,Q:UHUJP_Q#W-UkTPU>R)RpQ{WzNVRQVNOQT,VDWsUdRuRkR>RES>USRsR,Q/PnR)R;NtR8SMQ~P+N~Q*NFNSNEO=Q.RcPeVTZ.[PY>[|]3[,]N[nXoQMRjQ0OxQ;OUS]V0RXR,T%PXTdNUO]ZQS4UzRWU)^VU0UnWmVES,QAU/PeT]UpW/WJUGU,X>]JWkUSVBT;ShSIRSNQLTMtMeNyNeNrOITVXGVTSpP?OQK}K8PSLTN|RYNxLsO/PHKjJNSqNbI)SqR)M{NT@xMjV)KwQ@QSOzQPPbRHOqPiT?WoSnS,QCQYR%RAPWOTRKSyU^ThTNQ[RdRTNILmN8M>LVR>U,ViS)PqRcMXKbLfJUMIP4O}N-OKKuNzTRP6M*R#U-IiF.SVNyO7Q8JzPvN4J^LqK(KXNZR%RoW9Z;Y1TpOYO1R*M:MkP2NdOqNuM5OQM1PMQJT^S2T_RVQNR:N6OJMoN[P{R(QmM=MANrNbL6LZOEQGQVS;RBR@R~PXPZT7QsR-NTL[MzR=O_REUTQ-PAN,MMN2O]MlNjQ/ONLWL/KbK/OSP_OqO+M/LWMnO7OuQ?OMK-K=LbMcN5N|O-M8N)OSM{L:NMNOM?OYQEPdN6NvN?M/LWKNKmO8NpM6MeP.M5LUNKQ/NSNBO,N^OvNMP,PiQ[PTRKRPQ{QoSPR8Q|QrS4S7S,RgS1S3RaS3R-T,RTQtU5S:QuT:T>RIREU^SHSrR6RgRoQeS*SxRLRZRaR4RWRER4S,RYRCRfRBRIS,R>RER,RnRORbRHR_RTRORaRXRJRIRIR4RKQmQwRfQ{R8R8QuR.R0QxRLRBR,R,R.Q~RBR3Q|R2R+R0R?R1R,R4R7Q|R7R#R(R5R*Q|R.R-R5R0R)R3R2Q{R5R1Q}RFR9R/R2R/R+R;R;Q|R=R(R3R%R-R(R,R/R4RAR-R:R8R5R*R/R,R;R5R0R-R0R,R6R*R.R(R#R(R=R0R*R1R@R4R)R1R6R;R1R%R:R1R0RIR)R+R,R7R1R9R4R4Q}R@R#R,R(', 0.01), true: read('QpQrQlQmQjQpQmQmQiQoQmQhQpQlQnQmQoQnQsQnQnQoQqQpQtQqQqQqQpQnQpQkQpQqQiQpQpQoQoQnQmQoQiQjQkQgQmQgQjQkQkQkQkQhQkQkQnQhQlQhQhQhQeQhQjQfQcQjQ_QkQmQiQdQkQgQdQmQcQlQmQnQgQkQlQiQlQfQhQhQgQjQkQkQjQbQlQjQkQiQkQgQhQiQjQjQpQlQjQkQmQeQhQlQkQnQqQkQfQjQfQhQjQkQgQjQmQjQhQmQlQiQjQgQgQkQlQeQiQiQlQjQgQkQhQiQgQiQkQkQjQhQiQjQiQkQhQgQeQeQkQjQhQjQiQkQmQjQiQkQlQcQlQlQkQiQgQmQfQkQsQiQiQhQlQiQhQjQjQkQlQdQiQeQgQjQkQiQgQhQgQeQjQiQjQgQkQlQkQlQmQnQpQqQpQ{QvQwQ}Q~R%QyQ{QvQxQvQ}R@RiSHT%S>Q|QVQGQEQ}RCRJRHRURDQmQpRdRgRLRSRSRURxQzQPQgQMQJQbPzQXRGRlS;RRRER~S%RvSPT#SbRzRXR~S:SOUcWKVqW)WCV@U1U9U-T3SxSURGQ8OvNsM}NeO;OSP.Q%QFQJQPQHQ-QHQpR)QmQVQgQaR)R9QyR.R@R3QWQ^QpQjQaQWQ%P~QDQGQgQ|R2RRRNRsR_RuSfT5SuSoSfS[SUSLSCS-S=SrT4T:TaU(UAU=U9UFUOULU;TrT^TtUDUkUWT~TgT^TkTMSyT#S_S)RtS]T6T;S7QxQ1Q2P}P3P7PeQ*P}PLPSQWQGQ(PZOhNcNgO(NWNJNaNoNxO{PHPbQ%QbRhRyRmR{RxSLT)TmTmTSTKTHT4T+SzS}SsSXSvT?TZThU/UKU;U7U6U9U:ULV,V8V4V?UnU8U(TVT)SiS;STSiSJS#RYQrQLQ-Q*Q%Q8Q9QbQWPjP3P:Q%QnQrR3QzQ?Q?QnQoQcQFPjPLO|O}PYPUP*OqP0PMP@PSR5S+SCShTFT]TYT_T~UMURU4U4UWUjU]UPT|TOU#UATyU0V3UVU(U(TRT6SnT8T-T0T(SXSSS5RlRxRSR.RES:S*RiRnRjRdS5T9TRTDTkTgSlSBSFSFRcQvQ:P~Q,PvPpPKOxPSPfPZPoQPR#QiQ.PyPyP]QDQdQBQ?QOQMQ7Q_QGQJR:S7T>UMVAUiUsWAW@V[VfVTUvUEU@VHWFW:W0WPWQVuV@VMV>V2URTJT-SfRxRTQwR#R9QXQ1QGQ+PkP}Q?PyPZPSPQPnPxPJOiOPOxQ3QbQWQjQaQuRNR}SCT/UGU2T0S>S%S4S3RWQvRiS@S3SPSpTFTMTeU8UhUPTvTkUGUcU[UPUITrTcT2T>TMS{S|T?TJTJTET6T?T{U+U+UBUTU4T8RgQnQmQUPePFQEQjQ.R#S7RFQuR9QKR2SZSyT.T6RaS)T4RER|TMSwSoT@UiU@T*R0Q8Q0OsOaQiR5QDQeS*SYRrS5SZT(SIR{TUUMU:UYVEVVWIX;WmW>WCVhV/UdUVU6TzU/TpThUWUJUMUcUtUATDSWR=QlQTPmPEP-OgOZN~N{O_ONP.P7NsOJObOXPbQfR#QnQFQ-QHQlRcSiTWTPTYTsTjTYUTV,VEW9WaWoWOV[VRV|V=VCV6V5VIV[VGVVVtVpVOV.V%UTS/PPO4OPP2PVP|Q%PiOvO[P.QdR{PzOVPIP*OjPVP@P(Q:QgP,PKQOPcQgSMRhRORjQZPxQVR*R1R>Q[QaQ.PWQ8QbQoR|RmSDS^SUTGUnU{V;UiUzV@V5UpTmS^RWSWU8UIU5T|T1SdStS+QTQKQ?QXP}PZP{Q6R7RkRXRtSJSpTOSoTaTaT/SFR6R4QBQ+QaQHPVQBPiOjO7NwNAMoMLN,NVN?O,OkP[QAQFQ@Q^QyRgSVSyUHU]U.UgUfUZUxU_UMU/TqT}TZTmTwU8U6U@UJU#TJT,SFRgS;SQS=S,QfPFP_OmNuPGPKOeOpP6PGPWP_RBS.Q~Q6QgQmOnOMNrMGL|MPM5M4MtN5N|OTOpPgQ+PWQJQoPTPgQ2OyQ#Q{RqSVSMSqT>TDUIVPWtY-Z#Y_YKY>WwWaWNWTWXVfV9VNVsWKWtW{W3W5WAV]VKVTV.UwV]V?UQUjU~TtT0T4S{SlSCS+R]QRQ_Q^QQQyQ}QXQFQ)PJPNQ4QXQHQIQ0PsQ8QZQGQ@PYPXQePmP8O^NtOBO^O=OSOxOjP/PoQ+QBQgRFRZRkR]RYQqPmP3OoO,NmN#L{M+M)M)MdO+PIQ6QwS1RxQiQ-PRP(P6Q%Q>PbPYP_QNR7RZS7S(S=S}T9T4T:TST]SwSQT#SxRtROR1Q}Q]PmPOPRPqQ%QIQ^QqQOQIPiP7PWQ>QdR8ReR}S1SuSnS^T]TVT*S>S)S5RwSBTCTAT-T5T@TATNU4V/V*UfUKTQSjSiSYRER?QzRJRKRHRFQcQ(Q+PlO~P.P@OjNuNaNoO5N{OHOcOYO:O?OwP-PaQ-QPR5SBSRSyTpU^UrV1VUVhW/W7W/VkVRW;WMW?W@WoXGY-Y1XhXYXPWbWKWcW*VvWPV;UjUvToT.U6U-SmTuUAT0TbU@UCUnU_TqTtTKTLT0STSTS^S_S>S4S>SpShT(T]TyU)TMSwTBTSTYTiTsTxUMUzUgU;UuV,U_V5W2WXX4X;X0X;W[V@V/VVVfUkU^UZTsSbRbR)QOP}PlPEOkQ8QSPaR-S3RXRcT,TJTcT}TgU4TgR}RQR-QYQ0Q2QlR,QtR6R3Q+PVPfPFP^PSO~P-PrPrPoQPR9RDR-RWRxRjR2QxQIP{PvPpPkP9OVOiP%P-P1QDR(S?U;UgUGUEUeUhTXSyT(TYTdThUMU@TZT5TZT[TwU6UFUKU^V,V/UrUqUpU=U%UWU_UFTiTUTESuSjS}TpV6VJVUVcW.WNWEVjVTVQU{UKU|VjVPU1T{U:U:U>U=TtT~UPU)T#T>T[TUTNSZRXR|T%T7SkSFS~ToTeT5SpSTSFR^R[SFSGS%RgR+QlR(RMSSS{SaSMT^TkSnSRR~ROScVIX=W{X*WPVGV7T[SKSUSZRrQjPsOxN{N}OTO:NxOPO^OzQ5QxQ^QFPuPLP+OHNJNlOgOzP?Q:QPQPQwRRRrS>SVT*TnURUeU*TUU(TmSxSyTaT]TqTuUNU,ShS:R|RdRZRIRAR5Q{Q^Q?Q;Q9Q=PlP9P,OTOkP(PgPmQ-QGPrPfPKOLNNN~O*ObQPR:S-SjS/S*RiRpR@R=RJRSQ}Q|R;R/RHRYR/QzS)STRvS:SgSUSiTATuTpU+T|TST.SmT-TNTUTPT5TSTWShRfRBR}RPQXQMPsPZP~QORFSDR~RBRIQQOzOQO)OQO6OQPMPdP_PdQ0PlPvR#RZRfS%S8SKSLSESASPSmSeS?ReRTREQ]Q9Q2PNPKQKR8RsSDT*U8U]UVV>VnWYX;WqV_VMV^W:W,VNW+W_W@WEW|X%WAVUVoV{UsUeUPTiT@TJT,TfT+RjRORbQiQ_QxPTOHOFO,ObP#OTO3P5PLP)PMQhS%S#S,SBS;SCSySpSvU1UWU%U-UJUBURVcVyVWUvV1V]V[V^V%UIU8U:UIU}V~WEW#V2UcUjUTU*TTTUU6TqTCTeTbT}T{TnTvV#W)VIVdWiWfWvW^W:V5W8XTXIXWY.Y8X,WlWGVpWFVlU*SNQ9O~OaP9PgQ(QWPNOWQ,OnM>NMPePQPhRSS8S{T7TDUCUwV5W*WRW=W@X:WVUJT>T:TPT:T#SaSDS9RjR_RZReSIS4RKRtRkQkR,Q~QlRJQbQ?PuPIP?OBPNR_Q:QoS{RdRVTdT6R}SxSVSCS^RyRCRpRPR+S2T*SsTLUbU:TcTVUeW=U|TMTcTqSmSzU,U1U1UXTqUGV%UZUKU4U5T]SNR}S@SPSISVSkS1S.S#QZRsT-Q7O{PKPFP9Q#QSQDQuRaRrRQSIS;Q~RFSBR^RNRHR0QlQkRCRGR.Q.OhO1OfPXQYR9RoTLUTUWUlV7UoU8TcT.SJS#S3RfReRcRqRZR6RNRfSjTDSlSHS:SUSvS(Q}R7R=Q[PZOpO*McM9MIL*K0KcLbNSPPQTQ^QKR8SYSISLTbToTQT[T@S]S,S)S5S#QrPaPzQ|R#QHQIQ3O|O.OtOBN%NwP^PvQ8RGRER?S:SFSsTKTeUJUgU*TESvSUScS^RpRSR6QHQBRQS%RVR>SISZSASTSLSdSMRNRZRBQEPuPlQGR6QaPwQ5QmQVQ+PvQ7Q(PfP>OjNLMGL}M0MAMiMtMmMXLsM0MXMxMUN;OHOlP7PvQPR0QoR+S3SySyT(TFTZTWT6ScSpS[SCSOSGRURCR6QBQNRPR.QnQbQ@QWQ?PQPoPgOzO3O9NyMiN|P%N|NqOUO~PyQqQbQlRKR[R[RpRuRTRKS.R]QPQMQPP>O;O|R*S@ScTAUIUoUJU4UTUFT]U:U,T1SGSaSARMR/RGQwPaPEOYOJPqPWO_OsPAQQQ;PNPtP@NiNiO[P;PsQIP{PgPJOKPVRKQ:P0PtQ%Q2Q)PIOjOdOjPnPcNTN=OlOeO~Q|SGSNSlT,SnS*RtSvSrSxSgSGS1R*R7R>Q|R8RAS{U7TwT]T1S:TETeSVSiTCTKTlTDSjT8T8RoRvSCPJNQOROTNQOFQkPpO0O-OCNhMLM@N3NEMrN/NUNrN0N5O>O5NVNtP0Q,PNP_R7RyRMQ?QEQZQNQyS:SZRxS3SFS)SISWS=ShSMS{TISdS|TDTyTdTFT}T=T/TjTVTTUMUFUOVLW)V^V;W1V]UfUITNTSSkSjU1T=T%TGTPUEUUTvU/U(SkRgRWS4SKS+RlSNSIRHR1RPQfPXPuQ>QkRUS-S_SzSERUSAShSJRnRKSNTISbS=S9R?Q^QvR)RXScTPV,WVX#X)X)WlUnTrULT2R@QhQ}R[SAS-RTS#SNRKQxQTQeRGQtQ%PBO,NKOGOBO#ODN{OFPzQ8R3S>R~S;SlS_T#TPU8V+VJV(VPW9W+VkV~VgV]VJVfW6WbWaWTWMW_X5XYXOXWXUW{WYWRWAW-V|VPUkUiU.SZRsRlQhPVOTNqN7MLMqNlOSPWQoR_S]SbT.TvShRAR/Q:PwQmS/RYR+SSSWS+SnT3S8R_RRRfQrPlO}OhNdMqN>N2N|OFO1OhOyOsOkQPQmPxP|R1R4RBRzS?S@S+T#TfTmU@U9UPV+U=T4S@R)RLRsR#Q%Q^RWR7R/QzQvRhS8SASHRxS#SURyR~S7RwS+S2S,TNT:RcRrT1RfQ@RDROPzPOPUOnP*P[OLN{O~P#ObPRPNP@PeQWQ~QfQHQ_S4S(RKS6SJT#TGR:QbRjR[RqS7RjQxPtQxRZR:R@R7R3R4RSR=RfS.RWSdU#TQTRUCU_UrUGUoVPVfVjW@V~UrVWWOU}V3WSV|VtWQVSUMU1TUTTUwUwUXU6TeTFT?SzSDSGTeU*U0ULUrU9U4VaViUNTqUTV>U>TMU.U[UNURUbUOUJU?TtU+T^TOU4U+U(TmTzUQU_UtUUU:U>U/TRSMSZTaTtT6TMU7UdU+T]TkTXTgUqV/V3VqV~WkXGWLXMXCV*VGWBVPV=W1X=X%VHUsUhU>TFSEQwQeRdRtRzSoT:SNSQTFUDV]W>WeWyXNYJXmYsYiXqY,YO[xZ|[G[U[>ZFXHW_W6UGT#S:T=TKRoSDT]SqRZS~TUSBR6R0RSQVQRR+Q}RBRfRxRfQRQ)QIPlPUQ#PIOUO*NTMoNRNMNlP.P:P7OfOOPqQaPdPVPtP0OnP]Q>R]SjTCUdVyWrYGYTZ1Z(ZLZJZ:Z(Z3Z,ZFZp[9[>[,ZhZAXyY(X:VDU*TCT#SiR]RNRxQ{OZMrNcP?OaPJRoSAS+RKR*Q}PwQxR8PiPUO}NGMTLpL}MON7NQNONjNcOJP2P3PuQRPdPiQ*P]QpRER9SPSHRbTAUSV+WEWwX?XxX;X8XgYTY.XrYwZJZ5ZBXxW6W9VQUcUaTuS=S@T@TYU(UPVUV@VAWqWMUZU[TsSHRuQ{QNRCQoQyRkQsQHQ1PPN~MvMfM-MLN/N_OzQ0QhRFR8QyR?SDT+S>ROR?QVQqR(RPS,SHSXTbU.TeT~UVU6URV(VaVhVzVgWbXVWgVrVEUrUtUsV0W;VHTGTuV,V:W#VGV?W@WNW2VhV;UiUoU3UuUzT@SrT2SJR.Q]Q#Q,Q^Q:Q%QyR6Q3PCP[Q=QuR*R*Q;OeOGO]OsPnQ4QjRWSPT@T~UUUHUQURUHUDTxTZTET3SrT)T8T,SAS5SERgQWR/S.S/SYSWS3S@RxQDPhPVPQPBQ/QSQ*QwR6QrRaSdT=TcSvSRSmS.R@RURLQjQcQuPePOPDO=OOOhOsPTPnQYR_SfTXU0U#UYVMV.UtV6V2V+UzUHT{U0UuV@VAVPV=UqU9U.U6ThTES|SLS/RbR@Q|QNPTPBPrPSOaOcPFOvOlQuRxS%S=SMRrRnSYS^S5S{SvSVSMSlScS]TWTaTVU,UPVtW[WoXVY9YHY6Y@YWZ*YgYmYiY0X:WHVXVEV1UfUEUCUbU,TRTnTgS[RjRvS2RfRDRXRtS4S}T=TET@T,TpTwTpT}S}S2SsSgRSRdSEStTZU4TsU(UqVUWYX%WdWVX,XzYiYlX~WuWJVMUoUkU5TOTjT{TGSTRrQYOyOVO7N?N@N}OKNFMPM1M7LYKiL/KPJQK-LUMkNkPDQ;R7S*T+UQV?W*VfVgWTWpWXWQW(UxUMV#V>UDU#UXTdSsSlRxQJPVPeP7OhP^Q+OpOiPCO_OROUO?P9PHOzPMPwQ9QqRZR~SqTxV*W[XCXgYTYlY/ZQ[hZ=YSYaXUVuUnTKRJQ4OjO@OTOzOOP/P+MkKuL[L6JNJEKLL1LTN0NcNTOKOUO=OLOtP[OxP1P0PjQXQ#R:SjSqS#T/TdTpU9W0WEVJVLVUV0V^X-XEX7WiW{W%TlSJS%QUOqOROFO_NpNfN~M?KxLvLlKlKDJpJsM8NKL;LZMVL^MNLpMIMrNDNxNvO@P3PZP9PYPBOtPTP0OrQ>QwR7SER7Q9R-S%S?SJT0TXSXS.THTgStS|U,U5TTU1UjUfU0SwS4S1S;SDSER|SCSgS^RbQMQ0R-R@QQQSQ}QvR/R@R=RLR7RLRIRiSdRAQMR#QhQqRgRiRHR2QnQrRlR~S;T;TFTJTVU=ToTAT0TTU0TyTKTVT}U1TlTfU7TgT=SeSQRgR/RHRLRTRbRlSSSbS,S{TVTRU3T3U]V:UvVXW6Y=XiVFVGUYToSiT3TFTUU^V>VmVgV~WhXSWcU2TjTZTzTWThTXTzUCU}VZV}V3T[T#SkQmO5MFLyM1MQNONmN/N7MwM8L>LwMZKuLSN*KHKxM5JcK-J-KJQ>PSNhP2OWOxPNPoQ:QkR^T?TmSQS[S_SARzSCRaRMRMRkR_RyRpRKSBSbS8S@SCRiRHRORFQdPEPKPWO|OgO.NWNvNnN+MIM;MfOVP0O8NZO+N[JjK}M~LCLVKbK5L[K_LFMJM~NYO^OpO~Q?QIPpOlOCPMPbO(OBPEPgQmR>SDT4U+URUSUWTTT+RsR9QdP|P:OnPJQ*Q>Q(PUOXN~O9NcN}OdOgP>QFQ1QBQ%PXQ6Q}QMPBOMOpPNPXPFQkQ[PMOWOlPjPKO]O/O5O;NsN:MuM}N6MxM_MhMhM|MtMfN>NNN2MUM}NDN:NPNONYNJNNNhN]N?N7NFN=N=NYNPN>NPNSMtMwN9N3N9NSN@N=N]N^N@NTN^NgNpNiO*OjOwP%PCPvQAQfRHRQR9R[ReRnRdRpS,S,S-S*S+S-S0S5STSZSsSzS}SiSrSvS[SlSzSpSYSXSGS;S:S/S,RlRTRXRVRWRXRWRYRaRaR_R^R_RaRYRXRTRTR^R]RiRkRnRiRiRhRbRbRXR^RZR]RKRMR7R:R:R5R8R:R:R:RDR9R=R=R=R=R:R?R9R;R:R:R8R7R7R8R8R:R:R9R;R5R=R9R:R9R8R2R2R2R4R9R9R:R4R0R)R.R,R+R,R1R/R1R-R,R)R/R3R3R0R.R.R1R6R2R-R2R0R1R3R1R0R,R.R1R.R0R0R.R.R-R2R/R0R5R0R-R0R.R3R1R3R0R0R4R0R1R1R0R1R1R2R1R2R/R-R/R-R/R3R2', 0.01) };
  const taps = { rate: read('R1R0R1R1R2R1R0R0R0R0R/R1R0R1R/R1R/R1R0R0R/R0R0R1R1R0R0R/R1R1R0R0R0R0R1R0R1R0R1R0R1R0R2R1R0R0R0R0R0R0R0R0R0R0R0R1R1R0R0R0R0R0R0R/R1R0R0R0R0R0R0R0R0R0R/R0R0R0R0R0R0R0R0R/R0R1R0R/R0R1R0R0R0R0R0R1R0R0R/R0R0R0R/R0R1R/R0R0R0R1R/R0R0R1R/R0R0R0R0R1R0R1R/R0R1R1R0R/R1R0R0R0R0R/R0R0R0R/R0R0R0R0R/R0R1R/R0R0R1R/R/R0R/R0R0R0R0R/R/R/R0R0R/R0R0R/R1R0R0R1R/R.R0R1R0R/R/R0R0R0R0R.R0R1R0R0R/R/R0R0R1R0R1R/R/R/R0R/R/R0R.R0R0R/R0R0R1R0R1R0R0R/R0R1R.R0R1R0R0R0R0R0R0R1R/R1R0R0R0R0R/R0R0R/R0R0R/R0R0R0R/R0R1R0R0R1R0R1R1R0R0R0R0R0R/R0R0R1R0R0R0R1R/R0R0R0R0R1R0R1R0R0R0R0R0R/R1R0R1R0R/R1R0R0R1R0R0R0R1R0R0R/R/R0R0R0R/R0R/R0R0R/R1R0R0R1R1R0R1R0R1R0R0R0R1R/R0R1R0R0R0R1R/R1R0R0R0R/R.R/R/R1R1R/R1R0R1R0R/R/R/R1R0R0R1R1R0R0R1R/R1R0R1R/R0R/R/R/R0R0R/R/R0R0R0R1R0R0R1R1R0R0R0R1R/R1R/R0R1R/R/R/R0R0R0R0R0R0R0R0R/R0R0R0R0R1R1R/R0R0R1R0R/R/R/R0R0R/R/R/R0R0R/R/R0R0R0R1R0R1R1R.R/R1R0R/R0R0R0R1R1R/R/R0R0R1R0R/R/R0R0R/R/R1R/R/R/R0R0R0R1R0R0R0R0R0R/QaQjR+R6R1R/RAR-R>RFR>R8RZRGQzR@RLR%RiS+R0R5RKRFR4T.TzSoPJNrN_R_UFVBTISvQ{P%PwTrVjUnRNRSPjQOP;R*T>TQRcOuNxR]Vj]0UNM*OLOeJRLbN+O4QdRNSFO.M0OaQ@P7R:SmScUUT~QHOnOBRJSzTDSGQVO3Q}T>TJU8RtQ1SkTnQ[SQSEQAQbRHRQSUVJT%O9SvS9R)Q1RtT1S%ReR2RbR1P+O]OnOQRNR[Q3P9OpN[MgN6N8OARTTUR3KKMwReRaR%T.U-RnQESJTnT/Q(OVOiPnT=SzPzW@YhR[U2WeTnRaPnR.PxRpSER3R(QUQ?OfP{ODUTVfR+N5OGPcSaSuRpPZN=N;NiNCOEObN~NlNqRHSdQCOdR+T3SKQIQtR]R?RpRRT1THPlQ}WST>QwW^^UW0R5SaT)PUQoQiS*RzSBRXPgP?QhR(R|RwRfPVNwO-LZL}O_O+M?N6OFPuTCTuQ5PMRvTxShQXP6VgYyTaO-QGT)UtS=QgR/QGQgOiQ[Y3UIQ1N]N6O[SGT:Q=R%OTK^NZRCPCNwQhQ{RmPmS?RZKZOHWBR(OESkR[SyR?REWPRxU,W/T@W?PhL=SnVJRlT3R>Q5K3M?RhT3RlR9PkUWT9OKM1O%UISiQ@ZDW^R8U]R=I@PGVYO0RQX@K]I@YZSGJJZ>GVE(SQZ#P|QF[oTfLpQkU3V1QQVGW^TMRMPnXRT>P/ReWgP,LnN[PWPAOFQ|ROItZHZDSuJ^IXM=O_QkQ>TgVpM-JOSlP@N*MBSuc-U|FTU%WWPWZ4RVHkQ9[VUxT+U5PmMxOB]|QCJxURW+S7P^N9PhQoMeUZU/PjSSUpR9O%QQOaQ+RfMpPdSeNVP0O:U4X.T(VvJFGxSWP,QuYPTYU>NPNDQhOdRNP|P4OMOSQ:QaU1OOP8QBM(QrU]QIT>VQSVRRUIXuThTqY,WaW%VjL6RpT#NKSNQ+Pm4idWeoR9FLLDZ,[/TSPBT*S3R-PYO_QnV0QZMkLnKlN-N%NhPcNuMIQsQySPQ]PzS@X6Q8QuXVUnUPTgV4RIO#QTPpS0WwUwU2P{S4M]LsUNU;S7UaQfR0SwQ6O%MQO0L.L+PcP0QPQYPNRQS3T:SGHoJxbP_ZNeDVQnXkWNT:RXQVOENBSoRHO3R+W)VuT6PaSSPMQ*TcU@XVXFV@R4SLQ*SYZ)W%V2ShNNP]P}IrKSMjSYQwN4LlLfKQNiSsP.J|O5N5SaQPO_VyT,O/WvWCI~PNW#RAQTSaTdS0T9PmUTUeRGUTXEX=V]UdR=Q-SrN|O@R)NCJERcTcPDL@LWSWS=SIY^O}ORVVZ>SHTDL7HWK>TLROJ~TVbl[vG8SqU;L-CZI)OtOkHuNpS2VEV1R^R|S)SkYVS9TyQCUSMVPJYQW7PhQsQ>P[P*NcOtOsPZL3JhS2Q?O6TPVhRkJlOJSKQ7O5TaQwJ[XD[|N7R]QhY3P~GrZ%b:iIWjPJW[]:UcOjM(NEP#O?MWP1PYMPM7VERMMcQ2WG[^Y,W2T_V4Q0KbMuZ~X7P/QQRKJyGSO.P1OSKZLYN{OOS)TcR8SjQCH4LNUOQ,NLSaWnU2M+QQQhXzQgPmVMK+PoT(Z^[6T]b6VaRLR?TeXgMGKeJkLPCXDDO+NfE8NpV;L/QYSvNiSST@M~T)YbTAV{^/R[QkT6V*U]V%SeOPPpXVY:QlQVW8]_SfPrT7QeNPM.NaP0OQP#NtMrQ_T*Q%O;P,UESZS|U6ZfSiJNMqQLUSQ2T9U|RgX2UDRiN@HUO#Q3L+MoN_FcJvTZOJUJWlSJS,QrWfQhUBXKQJTNQcSVRTOSTgX~S#W1V{NkSBQIM7W;T8K(O5SkNpJpTFYeUSO]R1TkVNW5RkOzP.RKR_O@P%P/SFP:NCQMRmRtMhK}NWP~S[W7SaP8Q_ObN>TNSWUOX.UyW8MqLGYkW~P2I?HxPVXOOSHuUcV*QXXBVvQnPAQiQ3N7R.SuO3R[OSP:V9X=T@MMF4PSU+NiSvX5_rW/VYY^Y^V#SDTeU*MyO:PTOZORPDRjQdN5NVMSJbH{G[HSMPT@R0QrU@VlSQR+VLSyViZmTpOlK(IEO*ReU_TYPQU-]_ZmU:RLR;QSW%SfPUSOU#TsQmQbPMOnMmLtK-BmOAV.Q[IKIoNSRzUST/T8QuRkRSV-TqR)Q0RQP2Q7TBT8R5QhVuTIQPQWZMUAD]J?V-QtL>O)XvZ6SlYz]8SDQpR)RwWaX2QuV+[]UlV[ZmQrO?PMMjSCRvGbJrLDZvP4JNOrTsO:M:MnLwK;N4S)WdYSSMT*VoR+OjRbUEW7RnPKYOTkONRwP8OiPURYT=NFFMKkQdSoQtRVV~NOF#Tg^(S,F0J.WjW*S/SnStRZLrHtOnXWQ0K{UYSAOYP3OiXYZQShRbNQR8U,YLWdH.M]S?WcUIJdMbPzXaP/RnW4Q7PVXv[UOXRtNOL%RjXLSFR0OpFXO1LxE3KBSuUEOjUvUsP|_e[xJ5RJU@M~R6WZSeRgSeR2PaPdM:IxHJNLV.UNRbU?T}O2NVX3Q8S=QNVuYRV4VfUiPsMWLa>qWW[4RsDMIYV*YWTcP2LFKUNyQOQqRMQ7SvV,SmMCPAX{OWM{RuQLWP[eQ2R~YpU%KFLBNwJ>GPKvY/TZR;Xx^xX7Q*W]T|V;]nY?PUSGNaRUM]V5NADNPTHpHf[aZkUAXSSbVLcjT6PjVDN2YlZfKFEQOoEQIQTgIpPZV,T7N.TZK6>=D=KjU(ZRV3^8j?XmORQrNmTCQOQ;SkK}NYP:cBS_NjVt^bP,LiXdQPMiVbSvF~H5PgI5NQYGUiLPJrQnXFW1OqP?V(YbTfLeGlNaPnTkXjN1MGP(I{R|]KSRV4amUOJbJeRKOXCQLufkccOpKsa5_BSUUySERKXtXMS;U)X~UQPpX7RrAuN[RaL.L1P(I~IINDU+VcS%V6R1K=OcSdLDI-GzNGQLJ8GeL.TAQWL}Y~f8WbNX^Di0VdXZ^cK%RrHxK,RjM_NHQ*]WQSQHW_UXJiOed@X2GRN~Q2GHD?OvQrHKT6WuY4J^FZK:Tc]bWiS)PEOcOST:THOlUvVCS:UIT;Q7MQT2X8TGP{SVWUW#L]M+U@MO>7KcWDP3NwZ}cL_xe-_4W*W8RdN,Y?RuDnJ]OyIeOyKaQIN^JDP|NaapXOH-Y)W}RRTr[3gXW}G)H/SZIfF3LzL@EZCzV]XrR}V6XqTna3fPUWJlPJVeQaMWTH[=T~IEMaLLT(X*JVM~RSH.N:QNIaL#MGIJHAI3KsRKPJRXWpJVNM[(VvOAN*SYV+[7Y?TsT4P5SI]6SqQ-XnV)RsOaTFRsNNR+TYP+MLSpR)LIO4RgWZX4LFH+OpTHTURcR{RXQ6RJTpU8RISPRMTNRdOyOGTVPDJDMLW^Z>UDQ?PxRVR%PGQ=S0O5N2PVT-TbX;T,P.UrUgVzQ+OOU)U~VL[5V}MZCYSlS}HhH2OPSi]v[;RGWoZDYfU(RXQNJ6WyUHH=KxQZG+IBS4YhPqa]T=GJRj[yWoVER@WbWEHtG*KqS0U*QiN~StVVQNNhMfN(NJQHRzM,K;S+ZWR(OZRRUhS:QTW0RAVNY7U%PJ]#T8M%KpZ;SgJqQ}TlI/SEYiN_PNRIYjN%OSRIK#O5SbPpV,RePyNvLyDqCLOuO1M[SVYHPzT6Z{HrPqg*SIZ/Z.P[ULdef@KpKzX)SsEOOxblNpG/SWS-P2IAQrXRG/HQWVJ:OEQ=N0SlM;JqNUNDK>LKPhQZROO3S]W;MtNadnSE?2I~Y/WIYBS|RMReRgSONbL>NPS)RnOpLiM^R+RvToZFUmV]ZOWs[2UoS;PBM3TRS~MRMUR,SoT?U@JXUVWrUEZ6Q#M8itWqKGX#XLNU]RWIP*L6K_NLKHPmQ+SbL9MGTnSEQKT4M^L=TnM6P3HmH?PBUQX|NcNOVTWDS>WZXSW]S)XEY8LeW%WSPUMvNhUsTzMYRqSLL%SxK+LfS;PDV1N#H2OuJ^VpVeB3JdR8GSUQT;IqR3V}R}OEUjSUMcJuS{LwVaM;WlUrG.Zj]|FxU;WkF8ShT,KNXdQjL;PFKKR4XlWYb5XlRWP-KxVDYiSnK+OCJ_R7T-PbTvTSSfTD[?LWKCYmS-P:S)LPX7QRQ_N{L[X@I5OG[YJ/VnX6P.WrZ9PcZ)TGGLR{PgVr^hdb^7KTF9I~C~H:L8E^G8T}R)Sg^vULM#Y-XnU?S]ZCX=T.UcPzXKZ^I|RKTkUFP?DZSHG;F.J:JwN6N*P,b8QDJ%VLUGTsUrShS+U#R:RoNzJ~NdM@]m^RI@>KMGSAXo[lT_ScTBQxL8HeQgXOZTTVWXZ,ZKS-Y-S}ITQd[=HPEP_=ZcN|O,I}PqU#M~MVRCRCO^J4X+Y#T=ZPZO^WTjVg]IS9QhOfK{J/S.N~P5ScZPNbMQVIPdRRH6JQN@UuTAMoP)NVGzLxNmEzF]LDR[N(MxP_M?M?SHU7S2Y]_hYJW3bIS#L{Y)UuVpQqTNN#RFNQRKVZH%XW]OWo[=VdRkSgN9H:QIS#SCPSMuK:QlSEMFPHZuW@HWT6TaIQQ|KHP>K7HbaXWhD]e)[=Br]Ab8F*Sea~RMRyW+QkS]R)RiR}N[RpOmMeRDMkJqQ?RKS6JeLQROPZWT[5M0U+TJfcRV?~QmNVLUHLJfNeOlQYN-[@RhPbV4Vm[:XP]*csQiNzNOQRO{BiF*U@ItF-L0PNMAPJPEJvM{V*Q=JqZhWPSAV(VL[?ZyYOSbXqI9N/QrDVVDNERLA6H>X(W9N>Y_a6N;b*_nM7PM]SSSJHQ|TdL9C)P5VGPhXuQVK4[AcGJmGLROW-X?R^OwQ5U1S?NTNrPaOQL?MeUhUbU_bMV0JMZ7WKFuP-SiQHfJSOQ4YKNNA3V([kJVMqbX^zLMS}Q7J+O2LuMtPnLFJ.MmV4[%V-SUIBM7^}UTOFK]NSQyS~MHIl]LZ%OBN#TGX0P-O|W=X>WvRp_E_ZK+NDT6@9S^WRG,V2XJS?QuI}_t[zMbZEW4PyP9F@SyV6?dX;YMB,I>IdP9XvHBFyT[K/P]X]VbZ{YvYvSuYkSoMETlU:LiP=SdMGM:LWORUCPnP2Y-RtJcXk[eU%[*UmG3JIYxNdJxYELRLpPsRWTeUgYdUhP~ORMCNpP7RkOYVvMsX5azT_]YVLQmQ5V}IdQXGbKqMfPDW@MQf*Jl.pbQcr2CVei@I/OIfE[EKR[8QxPyWWY/WGU#W(XPQ=RYS?P[RLPLG)LDZYQMD9Y.RWHMVAKyW*NQGsSkSvH#OfYaShV@Q}YFTRJ9SeY.MlRfTIP|OcI]W,NBNn_GEtGjY6I{LXXtMTBhKVX@[1QBXEVvMtQ*PBS(SpN>NYP@I4Pz[BSqICQc[CTVPPTFSKLjMmS7KHHbWCXDN]X9ZyFzTbN,>~XTX4MK^:_0UrW,JLY.W:MvRVS{G;HzU_Q:MRZ~SaP:SWT%XPN6OHXuX>J|H+Q7U-EULhaSZiLSK>W/Z}U-N|VaR6DBK[RVK}_DdvHCGxUFV:QwbEf{O]SeD0R2dTKPMxW7]iYsQEYeXTSKO@XpUMMmO?PKU6JgGbJ1a+_uM1CKC:U|QzSKV#O*X1XSS?MpH#NPS0LCLbU%Q-RzWbRyU1TgR?S/VURj_eYxR]QBQYN(OCP:M5OrOkKoM^QvKzN*V4O(MiRpSHQ?W0Q]MKU)QyXFQUTvQxQ+]MQJK3R|HbNWQpTtMvQ%S+UpUzSXQQRKYaS#H9QakEInBJ[HJhHWS5UgP[O8^wUPGu_dXsOR]5KgMDT[SHTHNcPVN>MyLGYSKFEdRIS5TTMUQVOeU5U@H+NPPbTASZPNP3YlQKNbW%ZCSqNCVz]EO,OvNGInWMTVN(Q6PcB}A#g-^SSQh(ULGiT1O)KEONK~PkQsSBX0S~KkMWVyUROBRXLSKyPH[LS[NQXUTcV{QcSbYUQ|Qa[)SgF7N)SoJ{HQL*W*_/VgOXRJPDNgKnNCS>OUL=TNQEV^U=V^RUEsYfKnE?fIOLPlZeV^S_OxW}R;cBPBL#UlJ^N,_/IzJcXfP+HZP{V]MgN+QQWDEHMWgwUvR5V6P9OkK]GjU1WbH6O6V9P5NPQ,YlS^PsUdVkS>SPQ9XWXBPbO.U_NdU6Tq;@]?Qe?WW,OjIOT|NzOxUnN>W.XINhS=W>TsNxTKRQHVWEJxO3Z?U5W*_-guQ2_bY=HbK|NIEcEJZ,_KK0EgU)Y-WZ_qJPIk^9DGDtYpD5WeXc8v_ul_=*D9VQL~O1a#ZBODMTJ|FxL5N[NtQmNoN^OXQiNzVqQQHGUJ]LO2Y}[VQ0_Ij-NbJ|W8YwPzPUWmT|QDTgW-Y8aWSEIGOTNfS*YaUPP%S[OIQ|TPOYPKM4KEMcQILgNpQAIwPHO^QRUsPxJtR1^XQ>S3XFRvQ/USQL[:_cOHRzXMM=NPMePJLRKcVxWYJTOuY;T+NCV:QQNrK9GqTqVKMiJ^P=V}U[NBPvSpSZRePPRyUVP>OZP}OmW7R}S-WgI?F9T4Sz]0[YR8QTXE]VVbL,UnaSW3QbVuSoHnN;UNRcRrNEOuOfP+XgM4OMTGNTQyNuL.PoYCT(MkSQSbTBV.L;CtD6R-OcHKIaQ/Z6OvNsS4O.MnUgQPM?Y^WiP)V2V%Q,OjRFR>R5QwSxT[O@QlTJRAPlT+TRO|OKPXP=QVQfOhQGQQSnTJS9QaR,SVR+NnQFQMQbT7U2QzRFS=QiQ{ULQWQ]U?PtO~TkS.OYR@RZR8QyRrR{RvPgQ]RlQXQhR(R:QZQxRMR=R:QiQiR,S4Q7OgSeR+R2R*R6R7R.R(R0R;S>R>Q~R-QyQ|QrR+R#QnQ|QwQjQqR*Q~Q|R(R9R.R+R0R2R/R.R.R2R0R.R.R1R/R/R/R0R/R0R0R0R0R0R/R/R/R/R0R0R0R/R0R0R/R/R0R/R/R1R0R0R/R/R/R/R/R.R0R/R0R/R0R0R0R/R0R0R0R0R/R0R0R1R/R/R/R0R/R0R/R0R/R0R0R0R.R/R0R/R0R0R0R1R/R0R0R0R.R/R/R.R.R0R0R/R/R/R0R/R0R/R0R1R0R0R0R0R1R0R1R.R0R/R/R0R0R0R/R/R0R1R0R/R/R0R1R0R/R/R/R/R/R0R0R1R0R0R0R.R/R/R0R0R/', 0.05), acc: read('Q~Q{R%Q}Q~R#Q}R(Q{Q}Q}Q~Q~R#Q|Q~R#R(R%Q|Q}Q}R#R(Q|R#Q~Q|R(Q~R#Q}Q|Q{R#R#Q|R#Q{R#Q~Q|Q|R%R#R#R(Q}Q~Q~Q~Q~Q|R%R%R%Q|R#Q~Q{Q~R#Q}Q|Q{R(Q}Q~Q}R#Q}Q~Q~Q}R#R#Q|R#R%R#R%Q{Q|Q~R%Q|R%Q}R%Q~Q~Q}R#Q~Q}R%Q|R#Q~Q}Q{Q|R#R#Q}Q}R%Q~R#Q|Q~Q{Q|Q|Q|R#Q~Q{QzQ~R%Q|Q|R#Q~Q}Q}Q|Q}Q|R#Q}Q{R#R%Q~Q|Q|Q}Q|Q|Q|Q~R#Q{R#R#Q}R#R%Q|Q~R#Q}Q}Q~Q}Q~Q}Q~Q}Q}QzQ|R#Q|Q|Q{R#Q|Q~Q|Q|Q~Q}QzQ~Q~Q{Q}Q~R#Q~Q}R#R#Q|Q~R%R)R#Q~Q}Q{Q|Q~Q}Q|R%Q~Q~Q~Q|Q|R#Q|Q~Q{Q}R#R#R#Q}Q|Q{Q~Q}R#Q~Q}Q}R#Q}Q{R#Q}R#R%Q|Q~Q{R(QzQ}Q}R%Q~Q{Q~R#QzQ~Q}R%Q|Q~Q|Q~R%R%R#Q~Q~Q}R#Q~R#R#R#R%Q|Q}Q}Q~R*Q}Q~Q~R%QzR(Q~Q~Q{Q|Q~R#Q|Q}Q}R#Q|R%Q{Q}Q}Q}Q}R#Q~Q}Q|QzR%Q|Q}Q|R#Q|Q{Q}Q}R#Q~Q}Q~Q~Q}Q}Q~Q~Q~R%Q|Q~R%R#Q|Q~Q}Q~Q|Q}Q~Q~Q}Q}R#R%Q|Q{R%Q~Q}Q~Q}R#Q{Q}QzR%Q~Q}Q~Q}Q|Q}Q{R(Q}Q~Q|Q{Q~Q|R(R#R#R(Q}Q}Q}Q~R#Q}R%Q|Q|Q}R(R%Q~Q|R#R#Q{Q|Q}Q~R#Q|Q~Q}Q}R#R%Q~Q~Q~Q|Q~R(R)Q|Q~Q|Q|Q}Q}Q|Q~Q~Q}Q|Q~R#Q{Q{R#R#R#Q}Q~R)Q~Q|QzQ{Q~Q~Q~Q|Q{Q}Q}Q}Q}Q~R(R(Q}Q{Q}R%R#R%Q}R#R#Q}R#Q|QyQ|Q|R(Q~R#Q}Q}Q}Q~Q{Q}R#Q|Q}QzQ{R(R)QtQzQyQuR#QyQ~R+R+R1QkQiR*R8QxR-REQuR#R8R)R#R@R@QVQkRCRARDRURJR8R7RHRRRbRnS*RmRVRRRCRJR4RQRfRkRfR9QuQdRERwRrS,SKSYS/RRQsR-R;RLRNR:RDR[RORIRXR?R>RiRwRVR9RWRtRiS*SMRhR:R_RAR4RbRWRARZRBQzR[RgRIRFQjQ,Q%QYPhPyQLQHQ@Q%PwPsPyQ3QRR:RFR,R4QYQ4QMQZQLQxReRvS%S(ROR3RBRRQiQOR?S(S9S]T8T?T=TOTKT;T%SHRkR-Q}RXQqQ8Q}Q]PmQTQrQyQgR2QKQ+QUQPQ.Q2Q:PrPfJ~Q%RPRUQ3PDPCP^PmQ?QsQqQAQIQgQcR3RfRsRvRcS%R~R_RfS(SRScSrSnSdSNS-RlS4RzQkQyRSQPPkQYQYP}QhRTR;RER(P]P>OzOUOqO^OxPDPLPZPsQ5PmQHQhQBQmRgRwS5SBSLSST2TGTCT-SiSMSIQvQ%R2RgR7QlQIQ=QFQQQjQUQeQ^0VR[S6RZQ|QfQFQLR*QoQrR#QcQMQeQgQWQIPkPYQDQCQOQQP8PtQ}Q:Q[QmQJQlQHR;RGQ:QVQKQfRFPrP?QYQ,P|QlQkQDQVQgQYR6RTQ{RLS9RUR6R+RAR~RlRZR}RWRHRbRAQ[R7R;QlRBR?PsQ9RGQESRSUQ-PbPqPjP+Q[RhR,QFQNQ;QWQIRkR]R@Q3Q~RqR_QaRvSFR@RCR~S*R}RkSFRwRRSYRrQTPwQ8Q5QfR.QlRGRIP]QBR>Q2PoQ.QtRlRDPtQ=QbR;Q]QAQ-QkR:RlS9R[QjPiQeRqQ*QJRzS0S)R|R6R;QIPdQSR(RJRrSYRmR*QbQ=QbR,QuR%QzQrPjO|PHOYP;P6N|OeP)OCPPPjPpQZQjR>S(SxT>TiU#TUU;TyTKTxSjS]SLRRS8SPRrS#R:PiP=P}OqP%PlPsPpQdP]PPR#Q9QEQ3QdAoPdSGS%QEPHPzRBS*S8S2S]SeS[SARhS+S,R]RDQuQPQUQeRBS;RuRlSBSNT+TlTfTqU#SXSsScS8S6ReR3Q8QAQ)PbQ0P{P_PbPQP^P*P(PVP0P9O~OsPXPpQPR;R=R|RuS>SfSXSZSMSQSbS?SM)5NpTCTNT.R/QOR3S)S[S-R[R+QAQaRFR0QnRIRRReS8SmS_S?S@S#R~R^RGQpQ5Q+PBPgQHQ5QUQ:PDPePIOzP#P]QTQ}R,RMRRRQSfTOTKTST4T1TVT,TSU(T=TtUmU5T@SzShSDR,QZPzP[P%OzPOOfOdOuOXP,PtQ/QIQqR7QWR^SxLzS6TNRNPyP-P#QhRXT%T|T[SiS(RRR[RkQqQAQgRxR+P~QLRIRNQeS:U}SrRLQJPLP/QwQrS+SIRdQjQ,PZQ0RVRyR^QpQ-PDPkQFQKQ2PyQ,QYRJRGR8RBR4QAR+RfRBQlQsR2QaPQQzQvPKQ#QZP^P0R5QyQ;RSRFRoPyQ6QJRJS_R2QbQPQuR2RQRhRqSDSHS2S6*jVlRkRRQ,P,P]Q(RURwS(SdSqRuR_RiSMSNRwRSROR?RVS5ShS]S4RaR.Q{R@R1RoSxR^PvQeR9P]Q)RGRnQtQxQxS/SRR0SHRqQ*Q;PKPtOxPHPzPLPZPGQ1Q,POPkQcRHR:R|T>SySfTxTOT;TIS|TSTpTTT9S}T2RfS2RhQ3PoPJPAPCP[P2ONOjP]PgP)OePiQ)PKQ:R)R#R1RBRCR:R>RMR=2TQ{Q~R1QUR%R:QqQcR>RkR>RgS3T+TUSKS7S2RcS3SqS_R]RDR6QsR,R+QBP>OjNEOTPkPmQoQERLS0QsRyS%RYRpSJS%RKRYRUR[RERzR[RcSAR*QXRfRNR?RLRdQfQBQ{R9R7RFR8R.RWS+RfRQR2R]RGRMRORRRWQx3JRuRvRMQ4P>POPgQJQeQdR5RXR3RBRVRRRiRpSkSaRGSCSxSMS6R.PzQmRMO[PcR*Q4SvU:SVSNSgR3RvRIRQRpRnRIS:ShTBTGT^SBR@RuRXR{SgT(SRRCQlP{P+OvOXO?OENqNRN[NaNXO=P4POQ1Q{QbQtQcPiPRQFPYPxR:R>SYUEU3UdVjX+X_Y.XQWFV5TrT/TJS]S2SfRwR1QPPNP:Q9QqQOPuO|PGQ0QTQkR5ReRrRE.MQ=Q;Q8PAOJP,PLPsPiPePrQ#Q7R0RlRvRjR_ROQwQmRZRUQsRBSBR|R~S1SRQzQ#QPR0RcSDS.ReR@RMS5QlQpQnQ3QlR^RTR=S*S>SATUT[U5TbTISZTQSIRvQhR%QVP3O[P4P(PDQ>Q{RGRKR:S|VTW>V~X*XzX^X#W2W8UlTiTgTvS}SBS(RgRER[QuPyObO]O?NoOYPrQ>Q:F,OmR*QHOmOWPpQaPuP-OSOwPOPPQ,RCRYQZQ^R3QYQJRST|X4X9WNW:W*W#WrY6V}ULT|SbTxT)RjRYS{T?QmQhQQPRQ]S/R;PuP,N{NeOhP+OZP_PXPuR.PpP(PsPHPYP~PeOfP1Q0O8OMQ{R2RzT2T8T/U(U:UyW#V;UfS{RdR>R{RcS*RWR7PVPDPSP_PcP%P=PjRFRlRtRKRSMFQTRVRGPmP)PWQIQgQUPVOfOPOcPTQ2Q>Q*QCQnRQR:SETESnT@SrSSTDScRpT=UUU/U,U-RiQCPZQ.R}SsRWSkSUQPQoPxP;O|PfQaRjR}T8R{ROSKRbSbSLR,S3SYS-RtQ_Q=RBR4Q:QvP}PwQZQFPPP^OGO0OjO[PBN@OMPlO_P+QLP/P/RRRPQ(QdUmW=V:W3WVUlUPTiTdTqULS=SxSLQwQXPoP_OyP(Q*QPQcRERjRARU9rRgRER;QIP9Q0QnQZPnOINXO(P5Q,QFQvRLRqT-SySgT,SDR]T0TAT,V4VlU[UGUfU;R|QES^UTS5S-T)T6SmSXR5QBP|QPQhR3S*T,T,SDTCSrSKS~S2RDRBRQQvR.QUQrQbQWQ4Q-Q@QNR3QbP9PCSOSxR>RSSZSpS%S~VIUrS[SPTfU,UEWwVrUeTTSuT^TbSmS4R|S9QyQWQEPNOSP+QBQ7P|R(QcQ0R6SG,fM5RxRoQUPLOMOkQ(Q+PUOfO(O%O[Q*QrRKS7SoTJTbU9U2TITMU)TBS}T{VaU4TUUETpR1Q3R[QPQ;RoT#U.V9V1U7TWT/SSSRT:SwS@TaSnSsS]SvT%R}Q~RsS4TbRuRcREQ;OHO+PcP}P|PEO6OWNJMbNNN9M)NpO~P6R)SkR%VCZDZ#YvWrV.VEUAU%VAVMU[UpT;RCR2RfS0TPTCSgTZTgUcV{VfUyUQTjUMT^RkSgRTP*QdR#RlQ{OMOzOPOHOmPHPiQ]Q[PsOXP*PXR(RdR%QUQ,PUQ6RAQsR6STSHRTPqRARuRZQMQ6RfS(S5S@S#RwR[R?R[R_RVR_RZRGS/}2R/QxPUP*PtQ}R,QEPZOwP9P{QVR5RSR3RNS1SaSzTtTfTrTrTlTKS?RdRoRAS9ToU/S4SPTmSpR6QxQKRrSyR-RwS|SYSxS{T%S>SEStSoRsSvS=RsQ8S)ROR[T=SeQ}RtReQ~R?RsT5ToTjT@T;SgRQQaQOQ|RKR2R#RsQwR5ScTVS_S>UqVCTaV?VcU}U>V;TnT9TMTFSFTQU#U(T5T5TBSpS[T-T*S*SnS#R*QSR5RXR>SIS[SDSlR7RZSrS(S7SPRlQ5QxRBQRQ}SgSjRXSXRWPiRnR*PqRXPuPPQ8SrT.R|S0T@T%RzTiU5TPT^THTdT5SMTYT}SBTgT@RES7RYR.RRSdRhQGP]PhQQPpPHR1RkSPRzJ^RWSXPgO?RTT3SvRLP_PpQaS3SoS#RsQwQ~RyRhR1QJQ0R^S5RFR?R^RqSfSiREQrQ6Q_T7R3O}P4PwR.QoO[RCRRQ0T=S.Q?RyT/T3U[T_S2T+UzV~VpT%RDRER]RvRZReRbT3T0S@RIQlPyP}PQO1N6MWN(Q,S.Q9Q5QTQQSZS|SjU3TaUeYMZ}ZXZuZXYGVETvW5V/UyUoRnRhRHQYS0QZQCQKP*PNOXOcStS@PdP_PwPcR>NvMEQZV(UYVIXRTHRKQ)Q6RVQJQHQYPKP6Q^Q3RfU+SQR@U-TJT1T>S2RZQXPGPdOLN|NeNpP.OTNVNjNkNZM[MbO1NrNoUCPdO#TQW5R.QVWmVSVNUbQzSMS*S7VIVMULSYQ9Q(Q*PPQiPmPUP=PYQ1QjQ@QWQxQcRFS_U%T^RyT]V3TTShSSP4QUSuRsTZVDQQQARCQCQLQoR0PvPLP/OvQ-PjP6QCR>SURsSFSeRxSnR3RGRqP?P1Q~Q3RKPeP:P7P,PMSRS~T(ScR6R5|:RJTPS>OeP%RLR.R(QGOxP[QcQqQhQOQLRbRvR3R]SJQbR8T7S9RnT|TsRiS:T-SWU5SwR=T8UISKR[RDQ1P?PcPlPsQXR0RiRxRbT8TDS}S@S>S>T9TUS(RaRrSHR0R7Q]QjR@QzR4RTS1RfSKStSXSlT:SmQMP?Q:R^Q6QnQMO,PIP;OXPZRVQePRQbPXPBRKRqSNS^RmS+SBSRQKRlQ*PTO_NfNyPNPUP?PtPNP1Q,RERMSxUwW3WpX?XtZn[gY2W3W+U)V+TcR8RhPuQdToRERoT%Q7P*R3RWQ)ShRQPnPROENgNJM7M/LLM>O,OLPYR#P>Q5R/P^QGQ[QJRFQ(RXTBTRUJV%UMV4W:WMXEV{VGVUTzT}RcS)S5QYQcPjQyR3P2PIPKO]P;OiOgO=LsN2ORNhNfQDO9MTQ*Q#McN]PvP2R;SQSlU-TTThT~U3U^VvVPV(V?T%SYS=S[S8Q4QRPyP_O7O}O>NPO9O4O|OyPGPXPbR,RKOsO(PYPVQ@SFSIQxRpQZOaPrQiRVReQdQ-R:S3R[RXS%RvRbQrQnR4QLR)RSQ)R)S)TKR5Q_P?QOQ]RRUTU@R:QSRVR:R+SyTFS@RXR@R-RFQkR(S+SHS.RLQfQuRQRQRWQXR5R#QjR*QoQtR6R2Q+QXRSR*R=S3SqS;PyOYN|NTNUP(QzQjPpQ{QWP3QnR|R4S,TrT~SJUIWuWqXyYtZh[RXbVDVFSgTfVeT}U;R}PmRqRxRDS-QEPCN{N#OHO;OcOyO:N,LYLPMLNTO]QpQUQ=RLQ~S)T4R|SHT7RsR_T(SLS=TiTTSQT~T^RJSFS1QfQ*Q0RJRvUZVjV-SgROQYQ9R8QTRBSWQjSbT]T>T,TfRnR{SgS@SxS:S4S*RzR7SGUCRoRgTnRoQkTmSZQnROSCR1RrT^SUR2QRRJR/QvQvQ:PnRDQJPUQ0QsPDREV)UdV|WhVtX;X/XSZ1XMW]XDWNW+WBU}V@V.VNVMShR=RGQfR-Q^PiQbPjQUQeP0PlQMPUPCOqO^P7QQP>P+P6PJQ^R*RUQgQ5SFT]TESiR~RrQ{N8SPTYRzQ_S5RfQkR4SGSXShT4S(R-R6RGRZR2R6RZPiQWPhPXQ:Q=PrRDR>SuSnSfTBSNR_ScS2QCQLQQPYQ.QoQ9P~PpQ8QyQ(QSSDSLRSRXS,*ZOMR(RrR^RKTJU8TmSaRMS3SQRrS{TOSgUBSrR]RIS,S.PeRSSiRNQwR:TlUNStReSOTdRwRGRlR1PtPQPyPqQIPmQiRoSERbS?U6UCU4TESzUqWjYzY|ZJ[V[g[4XLV1W1V?TSUiTlSWSdRhS,RqS(RIQjR(PxQaRCR1QvR.Q-Q(P>OOP;OwNyObPWOIQ(RDQkR*S)R,RpT[TKUITaUOW{WwVoUyW@WjW4W|W%U}UfUFU(S8RrROQVQ#Q*P1QJR0PwO{RtT?QyR.RBQ/PMRDSIQzSQVQV/UoTBR=RaR}S0SBRDSHQjQkS*RiQvR~SmQtRzRLQhR7R,Q{S;SlQ|R^S8Rn.9TpS1S:ReR,SESjS>RHQiSXT2T%TjT#SkT;RMRMS8R+OaPKR-R@SKTFS>RBQlSHSYR9R?SsSHSJTBS=QzQxS6S3RwRKQZQ%QIRxRxS=S_S=R2QkS(RGP~RwT7RlS9UhV)6RRjR.RGS6T-SrSKS1RDQ9RqSZR[S*R+QKR|R7RZRJSKTaRfS7RaQHR3QdQvSdSMQdRWTGS+RmRGQ9S2TgS2S,S1RBQCR4SfSGR{SoS3PCPqQ{S6SkS2S6SQQvQ5Q}R0RfSxJ>SQR|QxO3N^OSOvPKPHMbM5NTO{RGTVWXXFXQW(WPX^W{X.WGW-W?V4U6UTThSNR[R,QDP]P7O.N1MtN?OWQ/NBOuOnNpMmN+OEPbQPR)QgQkQkP~BxTcTJQ,PfRBRISnR~PoRRR-PKPlP5NiOCOVOMRERrQ#PyOqO*O|QkS.SyS|RKQfR~SPT:T%TGTGTKSEShU?T}TEU#SQS^TVS]R~T9SIR[RKR0R;PvPYPRO}P/QCQ@RfSGRWR-Q6QHR/SSS1T%TWRqRzSKTiSjQiR0QpQgRGS-R?RER:QaSPS{SRSCTxTNSXS]SsRfS%SiT6UIU%TJUYTeSuSgSDR>Q7Q_R^RBQdRBRTQqQuR-Q:Q:HcP8RJSfSDSjRmRIQ@P(PQQ8QlRBRLRIR;QsR6R0RURoRGR~SYRSRqRgR/R{RnQZR,SMT(SBRvTATxSrT#ToSIRnS.RuT^TOS_TxS:SAT(SMRfSiT~T-S~SwS-S;SJSQRwR?S-SIR~RCRUS-RCPpP6QSQyQBQYQiP~QbQnP~Q^REQzR?R]R-ROR,QfR6R1QjR8R5Q:QHR+QgQjRFRORCRMQZQ>R*Q]Q6QqQ=PuRARbR2RdR7PrQURDQfQZRMQtQPQoQSQ?RXRmQpR-RAQdQaRdRtQ|QUR?R*QrR#RKR;QfR-RGQjR>R9R8QiQ|R)RBR.R#QtR=R5QjQ{R4QwR+Q~QyR%R*QzR2R.R,R%R-Q|R,R%R)R+Q|R%R+Q|Q~R)QxQsQ{QvQsR%Q~Q~Q|Q{Q~Q~QxQ|Q|QzQ{Q}Q|Q|Q|QyQ|Q|QyQ~Q|Q~Q{Q|Q|Q}QzQ{R#Q}R#Q}QzQ}Q}QyQzQ{QzR%Q~Q{Q}R#Q}Q~Q|Q}Q}R%Q~Q{Q|Q|Q}Q|Q{Q{Q{Q|Q{Q}R#R#Q|QzQ{Q}Q}Q{R#Q{Q}Q}Q~R#Q~R#Q{Q}Q|Q}Q}Q~Q|QzQ~Q}Q}Q~Q|Q{Q|QyR#QzQzQ~Q~Q{QyQ{Q{Q}Q|Q|Q~Q|QzQ|Q|Q~Q|Q{Q~Q|QyQ~QzQ|QzQ}Q|Q|Q{Q|Q{Q{Q~Q}Q}Q{Q{R#Q|Q}R#Q}Q~Q}Q|', 0.05), true: read('QyQvQxQzQvQwQzQzQzQwQ{QzQzQ{QxQzQ|QyQ{QzQ~QxQxQ~QzQxQzQ{QyQzQxQ{Q{QzQyQ{Q{QxQyQuQzQ{R%Q~Q}QvQ|QzQyQyQyQyQxQ{Q{QvQzQwQ|QyQyQwQzQ{QvQyQxQyQxQxQxQyQtQ{Q|QzQ{QxQ}QzQ}QwQvQyQ|Q{QyQ}QyQyQzQyQzQ{Q{QyR#QxQxQyQzQyQzQxR*QuQxQxQxQzQvQxQxQwQxQzQxQxQxQxQwQxQxQ{Q{QxQ~QyQzQ{QxQ|QxQyQ|QzQyQyQyQ|QzQ}Q{Q~QzQzQ|Q{Q|Q{R#Q{Q~R(Q|Q|Q}R%R+Q~Q|Q{R)Q}Q}Q}Q{Q|Q|Q{Q}R#QzQyR#Q}Q{Q{QyQyQ{QzQ{QxQyQyQyQxQzQyR#QwQ{Q{QyQyQzQzQ{QyQzQzQxQ|Q{QyQ|QzQ{QuQyQzQzR%QxQyQzQ|QyQyQzQyQzQzQyQ}QyQ}Q{QyQ|Q~QxQ|QxQ|QvQ}QxQzQzQzQxQ{QyQzQxQ|QwQyQxQzQyQxQxQwQxQzQvQzQyQyQyQwQ}QyQxQxQxQ|Q{QvQyQ|QyQzQyQwQyQzQxQyQ{QwQzQyQyQ}QvQxQzQ{Q{QzQyQzQ{Q{Q}QyQxQyQxQzQxQyQzQzQyQzQ{QxQ{QvQyQ|QyQxQ~QzQzQyQzQzQ~QxQzQzQ{QyQyQ|QwQ{Q|Q{Q|QxQzQyQzQ|Q|QvQ{QyQzQyQvQxQyQ{QvQyQwQzQxQwQzQzQyQwQzQxQxQxQyQzQyQ{QzQyQ{QxQyQzQyQ{QyQyQzQyQwQxQzQxQ~QwQvQvQyQvQxQ{QxQ{QwQvQyQxQwR#Q}Q}Q}R#R(R%R#R#Q~Q|QwQvR(Q{QyQxQwQxQyQxQwQwQyQ|QwQ{R*R#R#R#R%R-R#R%R(R/R+R%Q|QxQzQyQvQ{QxR%R(QyQwQzQuQvQyQ|QyQuQrQnQnQqQhQqQhQnQoQwQvR3R1R,R.R-R1RERORHRUReRiRpS/SbT)SVS1RQRgS;SmT4TPT>SdSZT%T}UbU|V(UgUUU>U@UaU~V%UdU5U=V1WzXMWMV}VPU*T8S[S0S,S2SDRhQsQHQ=PzP}Q@QYR4R_RPR,Q[Q_R+RJRVRKQvQxRARgS@SDS9SWT#SxT-T>T/T(T+T5TLU=UMU#UCUOUMUAUKUlUxV)V*V5V/UiUCT~TRT]TfTWT9SlS2RJQhQ(PUPeQ3P}OhO.O=OCOCOfP8PAP5PNPxQ=Q)PXP1O}PEPZPLQLRaRoSJT@T^T_TaThTFTPT^TYTXTOTBSyShSASxTeT^SwSKS8SXSsT#SaS#RDQjQ.PZP4OeO0NWN_NuNgN?NANfNxNkNiNkNoN|O*OJOkOROSPKPjPkQrSlTPTPTpU2ToTmTcTqU%U7U@U%ThTdT^ToT}U*TlT6SdRjQwQOPtP.OENsNfO1OXOJO5ODOpP-O{O_PTQtR9QgQVQtRWRhRfRcRVROR%R)S=SjSUR~R>QoR,RER8R.QaPSOzOyO^O,O.O(O5N}O;O>N/MiN]NTN1NGNQNnNmNyOnO{PRQFQjR^R9Q6QZRCRIRlRnRVQFPXPhQ(Q1Q3Q#Q_R#QOP_P2PgPxPwRJS:S8SsShR5R+RkR9RISIR0PkR1R-P|RAP>N4NROqOVOZQ>QYPcPaQ7QpQeRWSSSyS{SmTyU;ToU(V+UNTiS~SmSTS)S+S)QOR{TCTQSGQgPtPOPKP>PlQVPWOFO^OBNRM_N6PiQ5O9OxPdPWQ{QsP>PBQyRWRxSHS3RFR,SvSTRMS/SxT*ShS-R{RnR6RrS>S+SDS~SySKS;RpRbRfQ{QmR-QJQ,P[Q9R5RVS>QjP4PMP(P0QHQrRIQfQ/PyPWPYPAP5OcO8O*O%OQN~NdNPMdMjN9N,NYO8OMOSP.QDQkR>SUTLU?U}TqUKUGTfTwThT6OWRfV#UkSLR^T-U]UxUYUzV.V3UpUHUOV5V+UCT8S0REQdQ4P{PGO_OXOXOlOfOPOePbPQPaQmRNR~SJT-T2SXSES1SFTIU*UXUFUST^SjTKTwU2UiU^UeV%UmU?TJSpRqQnQWQ7Q/P}PhPmPzQGR0OVNuQISgR^PGPOQbRlRqRxRnRAQjR/R+QVQ[RMS3S@S1SRS8S.SQT(U-V8W#V~W9W-WMXxYeZJZUYxYWY8WmVfU~VDV8UTTXS]RXR+RGQyPgP5OVOrOcOKP:PNP#Q.QmPHP8Q%P}PwQ8QZQsR3Q{RZS3S8SrTzU}VtWWWXWCWSVrVQVUUaTXThU,TwSaRlS,S[SdToTGSzThV/VBVfUSSuRmS>S6Q~RTU9VYTmU5U_TIQxPHP*OUMzMJM_NGO-O1OBONOnQ/Q>QjQgR>QCP~RFS+R~S%RvRiRFQdQ?PrPVOKN>NQN?MmN;O%O%MfMDMVMDLtMDM7K{M7NhN)N4N2ONO#MGNpQNU2UvUkV]XJY%X[WiW,VhV+U=TuTlSwS2SuSzSPR|S|UbVnWaX1XwXpW^W1XZYPY9Y.Y*WpUtUDTyTIS9R?QkQDQXR)R-RFR0PDOVP.OqO;OVPUPwP-O|P%Q1P~PnQOP5P0POR,SLT-VTW:W?W8WqX}X.W.UeT]Q}OvOFN[LML*LaKUKZKtK>KYKtK,K[LsM6N6OyOuOtP:PxQTR8RNQ{Q_RkS|StStTlVwW.VxW.VxVNU_U1TjTES}S,RBRTRsRaR7QrRXRgS3SfU5U@S{S@S@SoSbT;TuTzU}VOVYUkT3SoSRRLQmQ*O.MyNEMrNUOLObOqOtPrPfQFRBR7RZRPRiRhRDRwS~T5U2UwUIUWU3TSUaU|TlT6T_SzRoS0TGToTCTHTpUXVSVWV5UmV%UrUUU>U*U9TtSwSpT)T2SGR@QfQcQmRfRyRZRUR*QLQyR5RpSoTRUATFS]U%U}UTSyRKR>SFRhQ;Q{RURSS_TITBT#SySfS#S,S@RkRsRER1R{SzT>SEQ?Q0QSP~QBRSTbULV;WWXvY[YpZ=ZrZ/YTYHXyX?WuWxWkW6VeUkTURsQ,OENgO.O-O1OlPVPePhQMQlRaT4TXT/RtQCPsP~Q^R%QmROTBUgV8V>V;V6W-W;V|W5WiXAXAX>WzWTVeUTT8QsQiR3QyPGO7NFN]O9O[OyOvP)P2PkQ9Q6Q(Q,PfPZP|QCQEQDR8RTRJRKSuT;QpP^QEQ9P6OjQ)RFRaT2UsV(U|U|V/W1X%X%XoZL[%[x^@^:]g]M[a[|[sZ@XoX#YPX|WeWOWyWGVRUmTxSfS(S.T5ULUYV%VoVeVCVNW(WwW}WqY5YQY)Y8XpXEX.X9X]WdUeTaTaTxTrTxUiT|RyScUUUNSBRIS2T#T7TXTzT|S{RGR1S:R|QyRUR_R8QtQQRkT*TDTESlSmTAU[VOTaS~T;U@UdTLSdSXToTBTVUAU0TuV7WgW:WEV]U_UmVnW#W#VQTVT/S+PoOhP/P]P5P{QSQNShU3SoS}TKSgSoTcTuU%U?UDU#ThStRDPhP6PzQNQ^R-RWQ}QMRLR6RMRESBTRUBV>VuV[UqTBQERvT*S{QWP^Q(R=RfRBQCP:OfOaOcOcOUOxPYPpO|OkPrP>OdOhObPiRFR5ROSqT7R|R#QJO|N+M2NFNhNqP-R/R}RpSlT=U)V{X,WsX(WQWNVeWMVMTBSyR7PfRQSpTYUTUlVWYFYOYGY~YEZi]%ZOXUX/UiTMToSCS7SxT:SXT)RaO;M(L+L^N*NlP|TfU[U7U.TST|TlTiTvSoS7S;UxV1U?V;X2W]VpWzWhV~WqX/UvT@S}RHQuS>SXRVQBQFRQSUR{R^SGT_U%T*R@QlQ]R0S/RGQ[Q8OoP7Q|R3S)UGUqTVSASCRiP6O[R|UGTpSyV>X;XSY5Y7YDZS[R[e]B^Q_(^ua(_s]7[d[eZ[YYY7WbV5UKV#VgW.WmWUVIV-VDUCSkR(QSQBOuN.M3MWMELSN1Q6R(QSSjW?WyY=Z~YkYrX6W?W;VKUkUeWdWAWCXEXoWGW+YqZ[XqXCX3VBSaSHS9Q[R#S1T9RrPtOhPER1S)S;RzRQR#RJRlRLS3StT0TeU)TjS~TOUUUyUcU~V|WdVaUvVLUEQxQ#QuQNQ.RgUEWbZY]P^C_4_6^X_u_m]L[@ZeYHXsWlW]VqUUUJTjWDX1VOWcX^X^Y5Z}_Ca+^-[S[gZ.X2W2V+SvQdR_SkS|TnV(VZY+]/]Y[>[+[n[aZu[J^#^A[n[%Z/ZW[:Z3YZYUWmWCW(USTQSaR/PLNeMgMrMTMeNeM4LfN;O*NLMjN)NaPCQOQyR8Q{R@T#T0T*U@U}UxUXV#V6UMUeV3UfTrU@U#SwSOSYTUUMTKReRHRqS9S=SSSUSCSJSzTMTSTiTmU4U6TOT1TXT0RfR(S-TnUCTvTlTmThTMTGTdSzS@S,SSSxTzU4TxU[V@W+VoVLW(W[XLZ#ZnYpWIWnW{V>T[T6T^VZX+X0Y3ZX[k]8]E]*Zo[v]CZXYaYIWRV,VPW[WUYvZ-XBXcZ>[M]+[y^(^i]+Z-Y.YAYeYYY,YSZ5Z)YNX^WzWJWFWQVVUIUhW6W+V^VgWCWJWJX?X@Y,ZBZeZU];]S[ZZc]5]@[/[7[UZ+ZI[SZ}Z[Zc[pZ|ZWZPY6XqX~XkYLYQY>XaWrU=RtRRQyQ6QSRfROR|TBRXRiUuV(WWXrXZYB]Ga9^}^0_4_H]2]3_]^l].]F]X]/ZPZ[[VYNX)XwWLW-VlV=VPU[TGSiS3QqPzPcPbPeP7PWQEPOP%RwRmOTNGOZPSQnQ}R0R>RHRZQrPuPBPOPZP4O/NKNHNSO1PWQ8R#SKTQV#V]VkVLU^V1VFUVThToU(UTUxTbUGVBVzX?WtWL[6[zZw])]y]L_Aa*_a^X]Q[lZ^ZOZ@ZTYLXiY7YMYFYcXmWtX@WDV}U4SZSJT,U4TVT%ToU_UpVyX.Y.YEZV[RZf[b]R]3[JZx[[[|[2[B[MZNZkYQXYXkXTY3X>VUV0ToUyVLS[RVRDPYQCQMP0P8Q-Q4PjQHQ[PgO[OoO#OfNqP)PIN]PDQxP%PkQSOHOnP#O%P2OyNwN[MMMaNbOlR6S;S?RkQlRVSsS}RtR=Q)Q4QUQFQnRERUS(T^SJRKSlSrS]SbRjSuS^S^RvR.S(QFQ4R[Q4R6S(RoSvUBU+VTV]TyU)TmUiWmZu]S[8Y7WeU;SYRSP=NWO,N~OKQNQoQ-RBSJSwT8UeV_W)WUWHX]Z#XPXhY.YhY5V~W2U0S*Q_PEOiN|NsQ=PqO_PDP{QGR(R>RUR|S*S/RTQ@PcO;Q:RyQ*MkM/MDN^P=P[P|QAQ4P0NXNbOjQ1Q]RUS|U>UUVjVwUKURVzU/S6UHV_V1UVT1T(TOSdR}S(S#RNQ7RCSMSuUJVyXvY@Z6[w].[{[YZMY5Y9XbXGXhZ8YHXpYPY@Y7WFV2UTV8VOUgUMTjS(R6QOOAMELKLSKhK-JjI|I6IKI}J7KVMbNoOpR:R1QLRbSBT0T*TRSbSpS)SHSrRESKU>V8W|XzY;Y0XIVtVcViW(V[U|T_TWThSySpUKV:TWU*UBS|SqR[RFPvO]R+RcPRSaTnRBT0VNT=T{W0W4W?X/X+XCX6XBXIWqX#WWVmVpV%TuTgTpTySZR^RjRXScT|T6T]U=XOX6U0U,TUSWQpPZP#OaONNqPLPKP4PxQhSETIVHY5XtX9W[WPV}TBROR|QHOCNEN%M4LyLXKEJmKRK9J-KeLRLjMEN4OeQ?RZRxT.RIQvQYOIP*ONOHL2JoKwLhL+MZOdO0QgSbR_RXTDTFS(S*SMR:O_OQP/OtQ,PgOHQ;SfR:P[PdQ_RdRlRMR9RkRyR9QcQGPwOqO4OpPHQ)S^T-R{TQU+S1S.S7SIVNVLVOWdViStToVFTtTBW,XxWyX;W|V^V,U-TJT6S2QkQ-QrSIT+T=R]R)T.TXT)RyRERCR_QbPLRFSVS#RERpSmSFS/S}U)U|V6XXZYYAXqXyUoVGW7U?V8W8WEW6V+XHYZX{ZK[A[1ZdXbY>Y]VXWrXiU}TOR{RkSvR(PBP]O9O6P8Q/RbT)U?U_V}W/VCVsW@VEV-VAUMT^SdSBSpSUSDTUTWSCTbVAVkXCXxVsUjW*V;U5VGU>TMT8TETlUPVoWGW4V[UkU7TrTzTVUGTaV,X?XdZZ[9[4[1[pZOZ>X=W=VMVHW(VPYtWtRFU;WER%SHVUTzTmWyY4X?YmYbYVZX[r]^^3_5a5_wa-a9a%a*_g]r[y^H^7Zp]7[|ZU[:Z4[/Z4XQXwX}W6W(X=XZY9Y;ZQZmYMYuZ|Z4ZKZaZXYsXKYDXbXGZ8WtV:WHUwU1V>U:R[Q[RpT>T6ULV%UDU9TvU4UMTdT.SdR/R*SXSdR9RgSuTDT.TVTbSdR{S.QnPCQBR=QhRqT3R;ReQuNqP0PzP8RGTCU,UcTMUnVQUfUyV7T#RNS5RqR4SlSoSeS{T@UOTgTZU~VjUFSPSJSpQCP]R~T=S9R7S>TpU:T^UVUFRtQoR%PgSKUwSrR=RuSmSiVKYNXxY.VZVwYPX8WhXaZW[v[f^1_:_R^xa0aS_r_C_/_d^?[MZ9]m_f^i[#X^YCY9Y]Z7YjZr[x]*[7YSX{Y,X%W8WaWNWaXTXgY6Y]YYYsZ]Zv^5_B_I_;_.^G]u]P[X[@ZmYbX}XwWhW4WrW>VUVkV{VuWqW]VvWCWEXLXFXrXcXdZOZ1Y/Y/WLVuVuW8VKVQV]W7W}WwWvW}YBYMWeW~[}Z%WgY4WgV5VLW#VfVEXPXlW;YXZOZ0[lZMYsZEZUZpZ7YsY/XHW_XgWFUSUWUjV,UMU;TnU_UpT0SWSBSbSlSOSCTZTESqTiV0VIUoVyXTX#W]V}UTVYVqVAV*UpRbP#SvULUtYYYeX#X>WEVJU|T}ToTjU)U|VFU>T]UHUPUPUZTKS3R{TYTdTCUSUsVhVYW#X9X+X>Y]YhWeW1WCUpT1S2T3V:VuVOVUV@UZTTSuT3SXR[S%RtSdT?U;U%R{TMRzQ1T9SYSQU#UhUoUbVZVnYHXsW{XTW)VcXZW(U~W.V]T}U)UcTtT5T%T{RTR7UVV+V2VpVGV)TeS-ShT_RoROS5RrR-R,SFSUSGT-TpU+UAU9VFWGW(VUW,VKW6WESjUfU4R4S.ROQ.QbQ)PxQ=PoQ[RQQzR9S/SLRxSZSBQeR]Q7Q#RARtT2V3YBY;[R]TZzY|Y6VwTbVMXKW*TyUuVqWrZ1XHW1Y1V=T>UMR~TETyQ*SaWMSUQRR3Q7PmS0TGSsS*QkOvNtNEMkMlM6LVL-KzKIL=L+JZK?LwLFMsOGO6QaU;TMS9T>UbUCU%V,VPVJVvWgY9[U[WZ1YZY#Y8ZT[(ZeZvZLZLZpZKZ-Y6W}W;W/V.U]UES{SdS8S7SqSUR;RSTHT5TJUNUNUFUyUqW_YeY4YMZSYaX|X4WuVhUlViWNV-UxW.WGVlWbWLVsURSeT:TtT%RlRQSMSyS@S4SJScShSMS_T9StSNS>R}SsSyT4U)SGQNQuR7T%UTUTURVaXNY.X,Xu[7[{[|]r]{[CZn[D[K[QZlZMYzYiZqYqYXYvY9Y9XSWPWLXfXsX0XJX_Y.YoX]V.SqSxS?QcP5PDQaQ1PcPpP8OLP4OyO3PTQKP|QwRPR5QsQ{Q~R(Q}RCRfR7R5R_RQR=RjS*ReR5QtQ_QTQLQ0PwPlQ7QNQVQ_QCQRQMPpPlPaPVQ.QUQ]Q^Q|QzQyRcRIR>RuRVR@RoRjRXRiRhRURLRSR~R~RjRXRfRYRPRUR]RWR[RbRdRhR[RVRTRbRKR)RAR>RAR;RAR;R;R;R9R>R]R]R[R[RWRURPRKRFR>R8R7R1R-R+Q~Q~R%Q|R#Q{R*R%R%R+R(R%R%R%R%Q~R*Q~Q}Q}Q|Q}R#Q}QzQvQvQvQvQvQvQzQvQrQuQvQtQuQtQwQxQyQzQzQyQxQyQzQzQzQzQzQzQ{QyQyQzQyQ}QzQzQvQyQxQzQyQzQvQxQzQ|QyQzQyQyQyQyQyQxQyQxQyQyQyQyQ|QyQ{QyQxQyQyQyQzQyQyQxQvQvQzQyQxQyQvQ|QzQyQyQ{Q|QyQyQyQyQyQyQyQyQzQ}QyQyQzQyQxQvQyQyQxQyQxQzQyQzQyQyQ|QyQyQ{QyQyQyQyQxQyQy', 0.01) };
  return { dt: 0.035, hand, taps };
})();

/* The Kalman filter. Used by the section on it and by its playground. Needs numerics.js only for draws, attitude.js for angle().
     KAL.steady(q, r)                  one number that stays as it is except for random steps (variance q), read with the variance r: { before, after, gain } in the long run
     KAL.scalar({ x, P, Q, R }, u, y)  one number: for each step k the forecast x + u[k], the variance P + Q and the update with y[k] (null: no reading). A list of { xf, Pf, K, x, P, d }
     KAL.angle(run, o)                 angle and offset of the gyro (b) from run.rate and run.acc, with the state (angle, b), x' = [[1, -dt], [0, 1]] x + (dt rate, 0):
          r = standard deviation of the accelerometer angle in degrees, q = growth of the error of the angle by the gyro in degrees after one second (random walk), w = the same for the offset in degrees per second after one second,
          offset = false: the offset stays 0, gate = 0 or the number of standard deviations beyond which a reading is not used, off = [from, to] in s without accelerometer, p0 = [standard deviations at the start], back = true for the way back too
        gives { t, x, b, s (standard deviation of x), sb, d (innovation), S (its variance), used, xs, ss (smoothed) } as arrays
     KAL.score(run, k, from)           { rms, share inside two standard deviations, claim = mean standard deviation, size = RMS of the innovations over their expected size, corr = correlation of an innovation with the next one } from the time from on
     KAL.dead(run, offset, from)       the gyro alone, from the true angle at the start, with a fixed offset taken off */
const KAL = (() => {
  const { sqrt, abs, max, min, floor } = Math;
  const steady = (q, r) => { const p = (q + sqrt(q * q + 4 * q * r)) / 2; return { before: p, after: p * r / (p + r), gain: p / (p + r) }; };
  const scalar = ({ x, P, Q, R }, u, y) => y.map((v, k) => { const xf = x + (u[k] || 0), Pf = P + Q, S = Pf + R, K = v === null ? 0 : Pf / S, d = v === null ? null : v - xf; x = xf + (d || 0) * K; P = (1 - K) * Pf; return { xf, Pf, K, x, P, d }; });
  function angle(run, { r = 4, q = 0.05, w = 0.0005, offset = true, gate = 0, off = null, p0 = [2, 1], back = false } = {}) {
    const rate = run.rate(), acc = run.acc(), n = rate.length, h = ATT.dt, A = () => new Float64Array(n), o = { t: A(), x: A(), b: A(), s: A(), sb: A(), d: A(), S: A(), used: new Uint8Array(n) }, R = r * r, qa = q * q * h, qb = offset ? w * w * h : 0, F = back && { a: A(), b: A(), c: A(), x: A(), y: A(), p: A(), m: A(), v: A() };
    let x = acc[0], b = 0, a = p0[0] ** 2, c = 0, v = offset ? p0[1] ** 2 : 0;      // P = [[a, c], [c, v]]
    for (let k = 0; k < n; k++) {
      x += h * (rate[k] - b); a = a - 2 * h * c + h * h * v + qa; c = c - h * v; v += qb; const t = (k + 1) * h; if (F) { F.x[k] = x; F.y[k] = b; F.a[k] = a; F.b[k] = c; F.c[k] = v; }
      const S = a + R, d = acc[k] - x, use = !(off && t >= off[0] && t < off[1]) && !(gate && abs(d) > gate * sqrt(S)); o.d[k] = d; o.S[k] = S; o.used[k] = use ? 1 : 0;
      if (use) { const K = a / S, L = c / S; x += K * d; b += L * d; v -= L * c; c -= K * c; a -= K * a; }
      o.t[k] = t; o.x[k] = x; o.b[k] = b; o.s[k] = sqrt(a); o.sb[k] = sqrt(v); if (F) { F.p[k] = a; F.m[k] = c; F.v[k] = v; }
    }
    if (F) { // the way back, Rauch, Tung and Striebel: x + J (xs of the next step - its forecast), J = P E' (forecast covariance)^-1
      o.xs = A(); o.bs = A(); o.ss = A(); let xs = x, bs = b, pa = a, pc = c, pv = v; const e = n - 1; o.xs[e] = xs; o.bs[e] = bs; o.ss[e] = sqrt(pa);
      for (let k = n - 2; k >= 0; k--) { const P = [F.p[k], F.m[k], F.v[k]], j = k + 1, D = max(F.a[j] * F.c[j] - F.b[j] ** 2, 1e-300), M = offset ? [F.c[j] / D, -F.b[j] / D, F.a[j] / D] : [1 / F.a[j], 0, 0], E = [P[0] - h * P[1], P[1], P[1] - h * P[2], P[2]], J = [E[0] * M[0] + E[1] * M[1], E[0] * M[1] + E[1] * M[2], E[2] * M[0] + E[3] * M[1], E[2] * M[1] + E[3] * M[2]];
        const dx = xs - F.x[j], db = bs - F.y[j], da = pa - F.a[j], dc = pc - F.b[j], dv = pv - F.c[j]; xs = o.x[k] + J[0] * dx + J[1] * db; bs = o.b[k] + J[2] * dx + J[3] * db;
        const T = [J[0] * da + J[1] * dc, J[0] * dc + J[1] * dv, J[2] * da + J[3] * dc, J[2] * dc + J[3] * dv]; pa = P[0] + T[0] * J[0] + T[1] * J[1]; pc = P[1] + T[0] * J[2] + T[1] * J[3]; pv = P[2] + T[2] * J[2] + T[3] * J[3]; o.xs[k] = xs; o.bs[k] = bs; o.ss[k] = sqrt(max(pa, 0)); }
    }
    return o;
  }
  function score(run, o, from = 0, to = 1e9, key = 'x', sd = 's') { const T = run.true(); let n = 0, e = 0, i = 0, c = 0, m = 0, z = 0, zz = 0, last = null, u = 0, big = 0; for (let k = 0; k < T.length; k++) { if (o.t[k] < from || o.t[k] > to) continue; const q = o[key][k] - T[k]; n++; e += q * q; big = max(big, abs(q)); if (abs(q) <= 2 * o[sd][k]) i++; c += o[sd][k]; if (o.used[k]) { const s = o.d[k] / sqrt(o.S[k]); m++; z += s * s; if (last !== null) { zz += s * last; u++; } last = s; } else last = null; } return { rms: sqrt(e / n), share: i / n, claim: c / n, size: sqrt(z / m), corr: zz / u / (z / m), big }; }
  function dead(run, offset = 0, from = 0) { const g = run.rate(), T = run.true(), h = ATT.dt, k0 = floor(from / h), l = []; let x = T[k0]; for (let k = k0; k < g.length; k++) { if (k > k0) x += h * (g[k] - offset); l.push(x); } return l; }
  return { steady, scalar, angle, score, dead };
})();

(function () {
  const { BLUE, RED, ORANGE, GRAY, K, fx, num, terms, rows, OLD, tx, n } = Play.kit, { max, min, round, abs, sin, cos, PI, sqrt } = Math, H = ATT.dt, FROM = 8, END = 140, START = 50;
  /* ---------- a measured motion sensor, and the Kalman filter that finds its roll angle ---------- */
  const REC = ['Carried by hand', 'With taps'], USE = ['Kalman filter', 'Gyro alone', 'Accelerometer alone'], RS = ['0.08', '0.3', '1', '2', '4', '10', '30'], QS = ['0.006', '0.02', '0.05', '0.2', '0.5', '1'], GATE = ['no limit', '5 σ', '3 σ', '2 σ'], LIMIT = [0, 5, 3, 2];
  const kept = {}, once = (k, make) => { if (kept[k]) return kept[k]; const l = Object.keys(kept); if (l.length > 30) l.slice(0, 15).forEach(q => delete kept[q]); return (kept[k] = make()); };
  const solve = v => once([v.rec, v.use, v.r, v.q, v.off, v.gap, v.gate].join(), () => {
    const A = v.rec === REC[0] ? ATT.hand : ATT.taps, T = A.true(), N = T.length, F = v.use === USE[0], t = Float64Array.from({ length: N }, (_, k) => (k + 1) * H), o = F ? KAL.angle(A, { r: +v.r, q: +v.q, offset: v.off, off: v.gap ? [START, START + v.gap] : null, gate: LIMIT[GATE.indexOf(v.gate)] }) : { x: v.use === USE[1] ? KAL.dead(A) : A.acc() };
    const e = Float64Array.from({ length: N }, (_, k) => o.x[k] - T[k]); let m = 0, s = 0, big = 0, u = 0; for (let k = 0; k < N; k++) { if (t[k] < FROM) continue; m++; s += e[k] * e[k]; big = max(big, abs(e[k])); if (F && !o.used[k] && !(v.gap && t[k] >= START && t[k] < START + v.gap)) u++; }
    return { T, x: o.x, e, t, s: F ? o.s : null, rms: sqrt(s / m), big, left: u / m, b: F ? o.b[N - 1] : null, sc: F ? KAL.score(A, o, FROM) : null }; });
  const BASE = { rec: REC[0], use: USE[0], r: '4', q: '0.05', off: true, gap: 0, gate: GATE[0], t: 12.5 }, REST = { ...BASE, r: '0.08', q: '0.006' }, TAPS = { ...BASE, rec: REC[1], t: 73 }, nice = x => [0.5, 1, 2, 3, 5, 10, 20, 30, 50, 100, 200].find(u => u >= x) || 200, half = (g, z) => round(g * z);
  Play.add({
    id: 'which-way-is-up', name: 'Which way is up?', theory: { solve },
    params: [{ name: 'rec', label: 'Record', v: REC[0], of: REC }, { name: 'use', label: 'Angle from', v: USE[0], of: USE }, { name: 'r', label: 'Noise of the accelerometer, degrees', v: '4', of: RS }, { name: 'q', label: 'Noise of the gyro in 1 s, degrees', v: '0.05', of: QS }, { name: 'off', label: 'Offset of the gyro as a state', v: true }, { name: 'gate', label: 'Leave out readings beyond', v: GATE[0], of: GATE }, num('gap', 'Accelerometer off, s', 0, 0, 80, 10), num('t', 'Time, s', 12.5, 0, END, 0.1)],
    play: {
      about: 'A small motion sensor was moved by hand while cameras measured its true angle. Give the filter its noise, and see how well it knows which way is up, and how sure it is.', still: true, glide: ['t'],
      carry: v => ({ ...v, gap: 10 * round(v.gap / 10) }),
      runs: [{ name: 'Run through the record', path: v => [{ set: { t: 0 }, s: 0 }, { set: { t: END }, s: 28 }] }],
      steps: [
        { name: 'The gyro alone', ask: 'The accelerometer alone errs by 3.9 degrees and feels every push. The gyro is smooth. We add up its rates and use nothing else. How far off is the angle after 140 s?', pick: ['Less than 5 degrees', 'About 70 degrees'], right: 1, wrong: { 0: 'The gyro shows about 0.5 degrees per second too much, all the time. What does this add up to?' }, from: { ...BASE, use: USE[2] }, set: { ...BASE, use: USE[1] }, vs: true, then: 'About 71 degrees. An offset of only 0.5 degrees per second adds up. One sensor is right in the long run, the other one from moment to moment.' },
        { name: 'The noise at rest', ask: 'The filter uses both and errs by 0.29 degrees. We give it the noise that the sensors have on a table, 0.08 degrees for the accelerometer in place of 4. What happens?', pick: ['It gets better', 'It gets worse, and surer'], right: 1, wrong: { 0: 'In the hand the accelerometer also feels pushes. The filter now takes each push for a rotation.' }, from: BASE, set: REST, vs: true, then: 'The error doubles, and the claim falls to 0.01 degrees. Look at the innovations: they are almost 50 times as large as the filter expects. This shows without any camera.' },
        { name: 'Without the offset', ask: 'Back to the good noise. We take the offset out of the state, so the filter believes the gyro. What will its error look like?', pick: ['It is large and never goes away', 'It is large at first and then goes away'], right: 0, wrong: { 1: 'The accelerometer pulls the angle back, but the gyro pushes it away again in every step.' }, from: BASE, set: { ...BASE, off: false }, vs: true, then: 'It stays near 7 degrees, where the pull of the accelerometer equals the push of the offset. The filter claims 0.2 degrees. The innovations have the same sign all the time.' },
        { name: 'One sensor is gone', ask: 'The accelerometer is switched off for 60 s. How large does the error get if the offset is a state?', pick: ['About 2 degrees', 'About 30 degrees'], right: 0, wrong: { 1: 'This would be the gyro alone. But the filter has had 50 s to learn its offset.' }, from: BASE, set: { ...BASE, gap: 60 }, vs: true, then: 'It gets to 2 degrees. The band grows during the gap, as it should. Now switch the offset off: the angle runs away by 37 degrees.' },
        { name: 'A finger taps the sensor', ask: 'In the second record somebody taps the sensor. The error is 0.85 degrees, and most of the time the truth is outside the band. We leave out each reading that is more than 2 σ from the forecast. Does it help?', pick: ['Yes', 'No, we lose readings'], right: 0, wrong: { 1: 'We lose a quarter of them. But which ones?' }, from: TAPS, set: { ...TAPS, gate: GATE[3] }, vs: true, then: 'The error falls to 0.48 degrees. During a tap the accelerometer does not show gravity. But be careful: a filter that is too sure of itself leaves out good readings and never finds out.' }
      ],
      lesson: [
        { say: 'Blue is the true roll angle from eight cameras. Orange is the angle from the accelerometer. It is right on average, but it feels each push of the hand.', set: { ...BASE, use: USE[2] } },
        { say: 'The gyro alone gives a smooth curve that drifts away.', from: { ...BASE, use: USE[2] }, set: { ...BASE, use: USE[1] } },
        { say: 'The Kalman filter uses both and also finds the offset of the gyro. Below is its error, and in gray the band of two standard deviations that it claims.', from: { ...BASE, use: USE[1] }, set: BASE },
        { say: 'The band is only a claim. With the noise that the sensors have on a table, it becomes as thin as a line, and the truth is far outside.', from: BASE, set: REST, vs: true }
      ],
      challenge: {
        ask: 'Tune the filter for the record with taps. The error must be below 0.5 degrees, the truth inside the band at least 90% of the time, and the innovations about as large as expected.', given: ['rec', 'use', 'off', 'gap'], from: TAPS,
        goals: v => { const q = solve(v), s = q.sc; return [{ say: 'Error below 0.5 degrees', is: `${fx(q.rms, 2)} degrees`, ok: q.rms < 0.5 }, { say: 'Truth inside the band at least 90% of the time', is: s ? `${fx(100 * s.share, 0)}%` : 'no band', ok: !!s && s.share >= 0.9 }, { say: 'Size of the innovations between 0.6 and 1.4', is: s ? fx(s.size, 2) : 'none', ok: !!s && s.size >= 0.6 && s.size <= 1.4 }]; },
        hint: 'Two changes are needed: something against the taps, and more noise for the accelerometer.', solution: [{ r: '10', gate: GATE[2] }],
        then: 'Leaving out the taps alone brings the error down, but the filter stays too sure of itself, because the pushes last for many readings. More noise makes it honest. Now try the same values on the other record: they work there too, and this is the real test.'
      }
    },
    limits: [{ when: (v, f) => f.out.sure, say: 'The error is more than three times as large as the filter claims. Its noise or its model is wrong.' }, { when: (v, f) => f.out.left > 0.3, say: 'The filter leaves out more than 30% of the readings. Then its model is wrong, not the sensor.' }],
    make(f, v) {
      const q = solve(v), G = v.ref, g = G && solve(G), F = !!q.s, X0 = 110, W = 880, i = max(0, min(q.t.length - 1, round(v.t / H) - 1)), top = l => l.reduce((m, x) => max(m, abs(x)), 0), pick = (l, P, a = 0) => { const o = []; for (let k = a; k < q.t.length; k += 4) o.push(P(q.t[k], l[k])); return o; };
      const up = nice(1.02 * max(top(q.T), top(q.x))), lo = up > 60 && min(...q.x) > -20 ? -20 : -up, A = f.axes({ x: X0, y: 90, w: W, h: 270, xr: [0, END], yr: [lo, up], xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [lo, 0, up / 2, up], dx: 0, dy: up < 6 ? 1 : 0, xl: '', yl: '' });
      f.text(X0, 44, `Roll angle in degrees over the time in s. Blue: true, orange: ${v.use === USE[0] ? 'filter' : v.use === USE[1] ? 'gyro' : 'accelerometer'}`, { at: 0, size: 26 }); if (v.use === USE[2]) f.line(pick(q.x, A), { c: ORANGE, w: 2 }); f.line(pick(q.T, A), { c: BLUE, w: 5 }); if (v.use !== USE[2]) f.line(pick(q.x, A), { c: ORANGE, w: 2.5 }); f.line([A(q.t[i], lo), A(q.t[i], up)], { c: K, w: 2 });
      // the error and the band
      const big = max(top(q.e.slice(round(3 / H))), g ? min(top(g.e.slice(round(3 / H))), 3 * top(q.e.slice(round(3 / H)))) : 0), ue = nice(0.98 * big), cut = x => max(-ue, min(ue, x)), B = f.axes({ x: X0, y: 500, w: W, h: 310, xr: [0, END], yr: [-ue, ue], xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [-ue, 0, ue], dx: 0, dy: ue < 1 ? 1 : 0, xl: '', yl: '' }), rim = s => pick(Array.from(q.s, z => cut(s * 2 * z)), B);
      f.text(X0, 454, F ? 'Error in degrees, and the band of two standard deviations that the filter claims' : 'Error in degrees', { at: 0, size: 26 }); if (F) f.line([...rim(1), ...rim(-1).reverse()], { c: 'line', w: 0.1, area: true }); if (F && v.gap) f.line([B(START, -0.94 * ue), B(START + v.gap, -0.94 * ue)], { c: RED, w: 9 }).text(B(START + v.gap / 2, 0)[0], B(0, -0.94 * ue)[1] - 34, 'accelerometer off', { at: 0.5, size: 22, halo: true });
      if (g) f.line(pick(Array.from(g.e, cut), B), OLD); f.line(pick(Array.from(q.e, cut), B), { c: ORANGE, w: 3 }); f.line([B(q.t[i], -ue), B(q.t[i], ue)], { c: K, w: 2 });
      const list = z => { const s = z.sc; return [['Error, RMS value', `${fx(z.rms, z.rms < 10 ? 2 : 0)}°`, ORANGE], ['Largest error', `${fx(z.big, z.big < 10 ? 1 : 0)}°`], ['The filter claims', s ? `${fx(s.claim, 2)}°` : 'nothing'], ['Truth inside the band', s ? `${fx(100 * s.share, 0)}% of the time` : 'no band'], ['Offset found', s ? `${fx(z.b, 2)} °/s` : 'none'], ['Size of the innovations', s ? `${fx(s.size, s.size < 10 ? 2 : 0)}, expected 1` : 'none'], ['Readings left out', `${fx(100 * z.left, 0)}%`]]; }; rows(f, 1080, 110, list(q), v, G && list(g));
      // the artificial horizon at the chosen time
      { const C = [1320, 690], R = 130, arm = (a, r, c, w, d) => { const z = a * PI / 180; f.line([[C[0] - r * cos(z), C[1] + r * sin(z)], [C[0] + r * cos(z), C[1] - r * sin(z)]], { c, w, ...(d ? { dash: 'dash' } : {}) }); }; f.line(Array.from({ length: 73 }, (_, k) => [C[0] + R * cos(k * PI / 36), C[1] + R * sin(k * PI / 36)]), { c: GRAY, w: 3 }); f.text(C[0], C[1] - R - 44, `The sensor after ${fx(q.t[i], 1)} s`, { at: 0.5, size: 24 }); arm(0, R, GRAY, 1.5, true); arm(q.T[i], R - 12, BLUE, 12); arm(q.x[i], R - 12, ORANGE, 5); f.dot(C, { c: K, w: 12 }); f.text(C[0], C[1] + R + 30, `true ${fx(q.T[i], 1)}°, ${v.use === USE[0] ? 'filter' : v.use === USE[1] ? 'gyro' : 'accelerometer'} ${fx(q.x[i], 1)}°`, { at: 0.5, size: 22 }); }
      f.out = { rms: q.rms, sure: F && q.rms > 3 * q.sc.claim, left: q.left };
      f.tip = (x, y) => { if (x < X0 || x > X0 + W || y < 80 || y > 820) return null; const k = max(0, min(q.t.length - 1, round((x - X0) / W * END / H) - 1)); return { title: `After ${fx(q.t[k], 1)} s`, tex: tx`\hat\theta-\theta=${n(q.x[k], 2)}^\circ-(${n(q.T[k], 2)}^\circ)=${n(q.e[k], 2)}^\circ`, say: F ? `The filter claims a standard deviation of ${fx(q.s[k], 2)} degrees.` : 'Without a filter there is no claim.', at: B(q.t[k], cut(q.e[k])) }; };
      f.save('angle', 'The angle', ['t_s', 'true_deg', 'estimate_deg', 'error_deg', 'claimed_sd_deg'], () => Array.from(q.t, (t, k) => [t, q.T[k], q.x[k], q.e[k], F ? q.s[k] : 0]), 'Roll angle from the cameras and from the chosen method. The last column is 0 if there is no filter');
      terms(f, 'errors from 8 s on, noise of the offset 0.0005 °/s in 1 s. Measured by Laidig and others, BROAD, 2021, CC BY 4.0, records 12 and 25.');
      return F ? `The error is ${fx(q.rms, 2)} degrees, and the filter claims ${fx(q.sc.claim, 2)}. The truth is inside its band ${fx(100 * q.sc.share, 0)}% of the time.` : `The error is ${fx(q.rms, q.rms < 10 ? 1 : 0)} degrees, and at most ${fx(q.big, 0)}.`;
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
