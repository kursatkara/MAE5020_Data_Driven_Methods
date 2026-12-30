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

/* Vibration of a bearing that fails, in volts. Used by the section on spectra and its playground. Needs nothing.
   Data: IMS, University of Cincinnati, and NASA (run of February 2004, bearing 1): 2000 revolutions per minute, a record of 20 480 readings in one second every ten minutes until the outer race was broken.
   They were read by a copy on GitHub, and the mean size of all 984 records agrees with the table in classics.js.
     VIB.day0, VIB.day5       two whole records, 0 and 4.9 days after the start, 20 480 readings each
     VIB.ridge                for some records: { day, a }, a = spectrum of the envelope (band 3000 to 6000 Hz, Hann window), the largest amplitude in V of each group of 4 lines from 0 to 800 Hz
     VIB.line                 for every sixth record: [day, amplitude at 234 to 238 Hz in the same spectrum]
     VIB.alarm                 first of six records in a row above the largest value of the first 500, counted from 0: for this line divided by the median from 150 to 400 Hz, and for the RMS value
     VIB.parts                calculated frequencies of the parts in Hz; VIB.turn = revolutions per second */
const VIB = (() => {
  const A = '#%()*+,-./0123456789:;=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^_abcdefghijklmnopqrstuvwxyz{|}~', K = A.length, H = K * K >> 1, read = s => { let v = null; return () => v || (v = Float64Array.from({ length: s.length / 2 }, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) / 1000)); };
  const a = read('QLQSR5QJPjQ.QkQOQ>RmS/QxQORSSZS2RzQ3QXR2QXQQR5RSQbP{Q@QSQ}R-R?QzPgQ0RGS(QzPlP_Q5Q}QnQ[PsQ5QEQ)PxQsR(RQQEQnR-QpR:R5R-RDR^R0QxQEQLQ[R(R7Q5PnPxQJQuPjQ>R^R-RLRpS;QkQEQ.RBRhQJPbQ8QBQgQQRBQsQGQkR=Q:QXSFRpRDR5Q^RBQQOMOcQgR-PRQ8RSRdR2R(Q8RDSFRNR+S(RGPvQ0Q^QBPEP.Q5QkQ^P}QiRGRGR-QiQSR?RQQnQ[R0R(Q0Q.QGPvQ3Q[PnQ+P}QnQLR2P{PYR0R=SKS;R2QnPjPjRIQ[QQQ@PbPOOjQbRwS-S4RXQXRDQdR(RzQgQ)QOQ}QXP>QkR0QLPlQJRwRpR-Q+R^SwRQRrQkQ^R5R(Q+RQR?POQ>RZR:R#R:QuQzRpR0QzS(RLQpQSQgQsRpQiPqPbQbQuQ}QJQ+RBS?R=Q@RfR0QsQkQLRDR0QbQ^R0RQQuRQRIP}Q)P{RLQ}RaR?RSSmS(RBRIS9RzQkQ)Q8QnRIRQQ3PeQpS(RpQ:Q%R|SoS9Q3Q5S*RwQJPEQ0R+QuPxQ0QLRaR0QORQSURXQbRSS;SKRmQ}Q.QsQXPlPbR7RQR5RGR^R?Q}R|RfQxRaRUQuRXR=QgQgQiPTO{Q+Q8R#R5QbQnQdQ}R^R+QiQdQxS/RDQ%QBQ>R?RDQ>Q.PTQ8QiQbRURDR0RNSURmRSR2QbQpS-QuPMPbQ:Q^R(QVPMQJRIRfRkRfRkR0R?S-RSRLR2R(QdPgPgQ3QbRGR+Q:QzQkQbQ8QuRpRzRIQXQ^QxQsQ3P}Q5QLQ)QQPeR5PqP8RDRrRrR#QuR+QsPnP[PxQSQgP8Q3QGPqPVP_Q:RIR~R2RNR~R+QiQnR:RNQOQxR2QsQ>QGR-QEPjRLS-RUQ@QpRNR?RmR-QdRZPMPgR-PxPlQEQ0R2Q5QEP_Q3R(R^RwS*S?S*QiQQRQRrQzR5R7Q%PqQ%QBPnQ5QEQ[RGRNQxQxRmRBQGQ.Q@QBQgRLQxQ)Q^Q@Q+PxP_RIRSRLR^R|R(PnR|SDPHQOSaRGPHP;RzS;Q@Q0R+T*RwQ@R0S(SAS(QsQsR-R2Q5Q>RXRaQ%Q%R(RaR?Q.QgRZT]RdRSQdQpRQS(RhPMP>R+RkQ5P_Q8QkR5RUS(RrQBPlQJRNSUS2RXR(QGQJPqQ@Q:Q+Q)U.StRXS-RpR2PlQJStRmR(S(QBQ5QiS{QOOUP{RGRXQQPgRhScS(QSR+RkRuR+Q%R^RmR0P3PeRdRuQ>PnQnRrRaQuR5RUSRTMQLOjR=THR^P8PJRdRzR|Q[PnRzS-R#RDRmS;RGR5S7S?S/QuPOR?SAR#OqPbQzR0QbQ.Q:R+RuR+QQR=RfRkR?PxP3PMQOQBR:QpQGQkQ)QpR?Q^QSQQRXRfQdQ^S(RLQSQOQOQ:R#Q@P{QJQbQkR=RBQkRpRhQ@SAQnQ}Q)QERwQJO{P}QBRQQiOqPTRDRURQQ5Q3Q[RBRSQ>R-R=RLR7PePxQbQ^Q8PVQ+QkRNQdQ@RDR|RaS4U1QdQ@Q[OcQVQLQBP*Q5S9QJQSRuRmRmRdRSRZQ[QJR7RaRXQ8PgQLRDR0PgOtQLRdQsQgR:RZRrQGRXTCRdQ>PAS/RLRSQ+NyQ)RSQLQ0QVRUSPStSFRURZQzQ)QORdS4QOQ)QLR0Q:QGQQQdQ8QGQxR#R?R:RpRXQzQ[Q[RNTCS/PgPnR5R-QxRaQGQsRdQzQER+RDRkQ}RNR=R5QuQXQ3QnQ[QXQxQJQJQXQsQ^R7R-QiRUSoSWRSQdRSRDQ+QSR7QSQ@R(R:QOQ[QbQXQpRmR^SIR+Q^QSQER#QuQbP8PlRhRpP3PER:QJQ>S/S-S*R:Q0Q)S*S9QLPeQXR5QLPAPgQxQ^QnQ^S4RpR?QiQGR=R+P{RfRQQOP,PJR=QnQ%QLPgR+ScR:PbQERfQdQkR~S2R+Q%QVR#Q)PbPlQBQGQ:Q^R:R?Q}RDR5QnQnQgQnPnQ.QQQiQsPjP[QsQ+QnR7QORLQuR=S*RkQ%Q+RSR|R0QuQdQLQsQ0PYQXR0QBR#S4S*RNQ}QSQBRIQ}Q>QxR|R^PlR7PjQERdQsQ+QdR0R?R=SWRkQVS;S;R0R|R2OUPES9SIRuQgP;QLTAT1QuR#SPT%S9Q3RaT>SmQGOPQ.RSS(PjP;P8RQR0PVQ[RZRXRUQsRfT,RBR?S~T;QBNPPqSKRNQ@OoOjQiT%SZQbRaRGRGR-RfRzR:PvP.PnQxQVQ)Q%Q^RDRSR2QkRXSURmRzS7SaR?R=RLRaR=QJP{PqQGR?R-R-QxQ}RURDQzR2RLT/RGRIQ}R0QzQERBRhR+R?Q.QpRLR0R+RIQkP}QzR+QsQzR7R(RQR(PnP_Q8QzQ@P8P6QGR-QJR?QxRfQgQQSDRkQ3QXQ0Q3Q}R(QpQLQ)QiQnRDQbR(RkQVQiSoS?P_OcQOS7S*QuPRQ@RQR(PTP[QsRuR=Q8Q.RZRQQGR+RmRBQ@QXR?R?QiPJQ+R7SIQSQGQ[R=RGQLQkQ^QnR+R-QbQbPxQ0QLP}QJQ5P1PbR(RIR-QLQ0R-Q}Q@R(QxR#PqQ)R7R(PePVQOQ5PqPVQ0QgR-Q[PlQnRSR(PnPeP%P{Q>POQdQVPqR=R(R0Q[QzRwRDQ[Q@RpRdQLPeQdQsQnQ@QQQ@Q8PsPlQXQVQ}R+QzQuR5R?RBQQP[PlQJQ@PYP8Q5QsQEQOQbRkRIRdRwQXP_R0RzQzQ:PqQQQOPnPsQnRNQJQGRDR5QGQGQXShR^QJQQQBRSQ^PHQBQ+PxPlQ8Q3PlP[R(S(RXRIRaRQRSQiQxQiRXQLP_R+RUQbRmSWRUQiR(R2SjT1S4QdR=S9QxR:R7Q5Q)QXQVRdR:QpQpRDRaR2QkQ^RaR~R~T,RZQnQXQ+QkRIRaRDQ}S/RkS-S2R|RIQkRNS9R^RSRZRkRkRDR(QdQJR-S9QbR?R(R(RBR5RaRkR^RhRhQpRuS2QJQGR-R-R2R=QbR+S(S4R?RIS*TFRwRGQQRSSZRDQxS4RrRLP}QSR(QLR=RwRLQgR?RhRSRDR2RdRDRfR7QkQ%QOR0QXP}Q+QXQ[Q}RGRZRIRNR7SwRfQzQQQ^RLPjPYQLQgQ8PvQzR2QuQiQuRLR2RkR~RZR2RkR-S*R5QOPJPvQpRBQnPYQGR:RaQbQ)QOS(SKRdR:RpRuQgQSQBRBPeP*QsR+QnQuR(R5R2R-R(QiRaS;Q0P_QQQuQ}P[OMPCQ3QsQXQQQdQxRZR(Q)QJQQQ@QsR(QVP6P}QJQ:P*OmPOQEQEPxQOR2QxQpRUQ}R5Q@PHRGPeP}RIQnP}O{PCQzQOQ:Q)RaS;QpQJQ^QdR?QdQ5Q@PqQ5QVP[PgPJQbQdQ0Q^QnQsR5QxR0QzRrQ}Q5Q0Q:Q5QBPgP8Q3QOQ5Q5Q.Q:QzQ}QpQ:QxRGQsQgPTP}Q5Q5Q+PjQ@R-RGRBQ>QbQuQkQbQOR?R^RaR-Q@QnRaQ@Q[Q>PjR(QLQVQLQ8Q3QgRDR?RBRkRSR0RBQ^QQQ%QQQxQsQBR+R-QXQbQQR2R#RfRBQ>P}R-RUQ+OqPbRIQpPYPqQxQ0R-RaR+Q}QsQ}QJQXS2SjRIQsRGR2Q3Q.P}QOQpR(QsRmSAT;R~RfSWQiQ@S9SyR^QkR2R2QsR0R#QEQJRhRXQXS7RuQSR|S7QGQGRGR?RXR^QkQsRIR#Q@PqP%R?R|R-RpSNRmQdRdR~R2RUR-QnR-R~Q[Q+QOQBQGR?TgS{RmRIQXRGRLR=R2QpQpPeRdSIR-PAQ@RSR:RIQ3PgQLQuS-SPR?R:RXR-Q>QxQnQEQbQJQ@Q3QkQ.PxQERNRhRZRLS7S*RXRzRkRdQVP[QVR7R?QgP_P>PYQkRuQdQdRUS~SyRzQuR5R5PqOYQORuR5PYPJQiRZR=Q>QgRISISZSWS9RmR?Q[QSQ8PxQ.QdPqQXS*S-SUQgQ:QSR(RUQuSARQQpQzQbQ5PHPJPqPxQpQpQbQiRQRuS-QSQGRkS;S(RIR=RBS*SWSKQ>O;QVRdRGR7S/RmR#RkQzPOQXSASARUQXP,P6Q^Q3P;PgQ.R5RaR=R+RpS(R=R+R0RXRuRfR0QLPeQVS(P6PJQ:P_Q8R=T4RXR0SrS(QdPRPqRDQQOoN-PJR#R#PgQ8R(QuS/RaR5RLS*RGS4QnQ.RaPxPnS;SRPnNyO(Q)RrRpQLQ@SmTbRfR#QiRIRrPxPbRrS/PgOvQnS*RIQ8PJP{RNS]S;S2RGRzSKQgOAQnS?PjQpR5QVQ0Q@QgRhSFS;RhQxRUQJR5RhRdRUR~RwQ+PMPvRDQzQ^Q+QVQ@P}QiPTQ+SWRXRpScVBQ@PJQdORO]PRQ>Q)P,R+QgP3P}Q@RhRrQzQ}Q3R#QiPgPCQxQiNpO(QdSIR#P_QEQBRaT;S2RaRSRIQ}RZSKQVP>POQLQEQ.PeP.Q%R5QSQxR5Q^RaR(QSRdS?RkQEQ0RIRGQ:P[QdQgQOQ8Q@RXR?QVRaRuQSR0SNQpQSRuR#P6O/O9PbQdPvPOQsR~RSQuS4SKTtR^Q:QxS-SeP}PJQXQ8PgP6P>Q+Q[RNR+S?T>QQOmQ+RIS*SWQuPvQ%RmQpQ5QJQJQ>QkRGS?R0QOR7R7S*QLQpRSQ^Q5P{Q:R?PsP%OjPgRSRBQkR2QuR+RLQgR0R5QXR0Q^P[OvQVR5RBQEP}QxQiQSQuRuS;RdR|SPR|R7QQPeOMQuQERBQ^PbQzQQPxQ>QiR7QVQzQ}QVRdS(QBP.QXRrQpP_Q+QGR5RDQuQ^QnRhS*RLS9SPS/R=RLRfRQQzR+Q[R#Q)PvQnR=QkQXQJQJRDQnRdRhRIRSRGS(Q}QGQ[PqR-RfRBQGPbQgPTQxS(SFR^R7QQSwTeR+QuQ)QiQ8PsP[PbQXRGRBRGR5R#RaRLQ.RDTKSwQJQ>QSR:QnQnQsQsR7RLR2Q}R:RZS*R0QQR7RUR+Q>PgQsQ[QLPbQ+Q@PxPEQVRLR=QJQSRuS*RGQgRNT/QkQpRaR2RZQ0P;QkQJQ^RZRLRZRrR^S~QGP%S4S{R#RwQbPlQOQgP[Q5QkQkQ>QpQ3RIS2S2RfR5RUR(Q[RuQzRUR-R?R0Q[QGR0Q}Q8RQR~RhRfS]RrRLR-QdQBQEQJQVR#PMPbQVQGPsQ3QgR5S;SDRNQ@Q0RrS/R5QOPHQ.Q^Q+P,Q:RDR-P}Q+QBR+RkRQR0S-RaQ:PHPjR~Q:PJPMQ+Q.Q8QBQgRdRpRGQOQdSNScSNQ:R#R~RZQBPMP3PqQxQzQnQ}QuR-RBRIQBPnQgQVQzR^RBQ5PYPTQ5QgQ[Q%QOS*RhQ>P;QxRmS;RSRfQxRkQzPlQxQxQEP{PVQBR(QXQQQzRfQXQ)RDSDSNRhRLRfR=QXQnR:QxQ)Q5QJQuR7RBRQRQQSQiRUR5RDR0RrS(Q>Q>R=Q}QJP{P_P{QOR#S9RkS-S(R^RmRdS-RURNQkQJR0R?QnQ5RNRIQxQxQEQ8RGR=T>TCS(R0RaRmQ:Q>QVQ^QXQLQLQ:QkR0QVQ}R?RGRURIR7R5QxQsRaQ>QiR5R(Q3PMR#QiP{Q+PqQ+RrSRS/Q}RuR7Q@RLQbQxR2PCQ>QLR+QBOeP}RIRzR:Q3QBRpSRRaRQS;RwQVQ5QzR|QsQ.Q^RQRGQdQ^R+RaR0Q}R7Q^QXRkSWRIQ+QpR^SFQxP6P}R5RdQxR?RaS/R+QdSKQLPTRBSIS]R^QXOeQ}SNQ@PJQJSNRBQsQ.PqRXR^RSQ8QJR-QGR2R(Q8PMQ3QpPEP_PqQ)R=RNRBQ%Q0Q5TOS4POPeQGR:R#QbPgQQR-QsQVRXQ}PvQkRGRBS-S7RGQgR-QiQzQkP_Q:QOQER7QiQbRUQnQBR-QxR:SDSDQ>QOR7QLPeQEPnPMPVQJP}PVQdQEQSQ8Q^QSQ}RwQ^PRQuR5RuQzP_PxQVQkPjQ>RzPJR7S{PTRNTeQQPeRDR5P>Q5QdQ[QnPgPnQ)Q^QQQpRBRURLQgQsR|RLR-QSQ%R=R5QkQ5QVQxR?RBQ)QuR?RfR0SUSjRhR+QER+RfR-QzQ:QbQzPHPvQ3QBQgQpQpRNR:Q5R#RhPgP}RdPqPbR^Q^P,PqPxP[QGRSQVP_R#RdRIRZRZRSRGR7Q^QSQzPOOyPERfQbRBS/R=R:RaR-QOR2SZQJPHQuQkRzQkQQP;QiR7Q^QbQ@QQQ8R#QbQSR^S]RBQ3P[QxRuSDR=Q8QGQ[QsQXRBQgR=R?RaRaRdQsQgRhRpRBQiR-R2QzQiQ3QGQgQ0P1PlQOP[RISyScQiP}R0QdRmQ)PER^S/R:QgRBPxPHPxQ}PHR#S-RuS2RQRzTKS4PVODQ8RaQxR7R0RSRZQVQJQSR~RrR|R~RQRQSKRZQBR:R#Q:PgQ3Q}QSPxQQQgQxPeQGRdRSRQS;RmQ)QkQnQOQ^QpPYQJQzQbR(R~RmQzS*R2QkR2RGQpR#R2R-PTPxP{OhOePjQ>Q%QVR=RQQnQ:RGRzRaR#R+RXRDR0R=R+PYP,PxP{Q@Q:QpR=RBQnQOQxRDRNQxR-S(R#PvPnQ)QpPlPAQ.R=R0R?SeRzRLQgRaR|R0RwR:QsRfQnQbQzQkQdPvPYPvR#RaRzQzRmRfQdQ>POPeQpQ8PYQzRDPROhQuR7PTP3P{PMS]U5R0Q@RDRdP[QEQdPTNXQ0RIRmQ>QBS7RDQgRUQBR7R:RXR|QuQdQpR7R-PePnQVQ0QBRZQuQpQzR?RNRpSUR^P[P.Q>R0QdQbRLQ3PVQGQgPqQ:Q^R7QEQgRdSaU:S?QdR0PxP{QsQuQ@R0R(QLQ^RuR|RzQ}QnRQRmRdR(SFR?RGPvPAQpR-Q[QiQ^R-RZRhS9RDQXR^S-RzRkRXSRRUQzPbQSRzR+PEOqQVRpR?QVQSRuS9QuQbRmRuQkR7ShSrRXQ>QpQkPCOKPxRUSWRrQbQ5R0R:QgRIS(QbPsQBRwSFQSPTP1POQuQQQ+Q.QXRmSNR~RIQsQkR-RzR=P[QgS7RfQEPCQ5R(RBQ>QEQdR+S-QgS4RUR#RGQnR+QpPTQJRpS/R:P_QiRDQnQdRQRGQ@QOR:ShRmQ[Q.QQR+Q+QkRLS(QXP,R:RNRXQzQxRmR(R-RZR|R#OWPsRZQ^OFOeR+RfPYO~R#R:Q^Q3Q+RNR:Q[RhQzQkRfS9PvMSStS4RUQSPlR7R?RmR+Q+RBQiQ:QJR-R=QbPqQ.QgQiQ^PnPjR#RwRZQEQSR(R5S-QnORP3R(ShP.ORQBR0RIPxPVPbQER#RIRUQER0S?QgR7O{Q[S?QbPRPHQsRSQ+PYQiRmRBR2SPRrQdQ:PHQESKSZQnPbQGRaRzQJP*P{RGQnPqPjR+QxR:RLQuQzRXQzQ>PEP.R:QQQpQGR7RLP{Q>R5RuR=RGRrQOPJRmTFQpPxQ%QXSDRrQpO~QBS4QQP}Q:RLRrRUR0S7SNQsPgR#S]S-Q)OmQ%R#QgQ%QgQsQbP{SISRQzQ%RhScR+QGR(R^SRS4Q^QQQuQbQ^QLQ.Q.QLQ.QiR2RkR5QgRBRuR5PbR(QpQkQ>Q^S(RhPnR5R5QQR^QpR5R5PTQGR5RURrQ5Q)Q@Q^QdQ+QQQXQJQQQERwR2Q>R7RdR0QSQEQ:QzQ}QQQ.QGR5R-QnQsQJR#RBRZS4S-RNQEQOQuQORDP1PAPVP[QxQBP}QBQ0QLQnR2QkR+RkRNQOQdQEPlPqP_PHQ>QzQnQBQVRfQ^Q[RBR:R?RfS(R|RGQ5P[PsR(R+Q}PlQBR(RpRhQ[R:RkS*RNR+RQRzRrRDPxQ3Q[QpPYOWPlR:R=QzQuQiQnRwSKR~S;RdQkQ.R(R=R?O{PVRBQzRURIQJQXRQRZR5RLRhSRSyTjRUQxSKT*RLQpRaQ0SAT1RUQQSITYS(RDRrRIRfS(QxQsQkR0RNR(Q+QBQOQdR?RIQpQuRXSPR~R5QpQpRXRNR-Q^Q[QOQGQxQbQ>P{R7RaRmR:R:S;SZRuRBR+S?R:PvR=R-R=R#QSQ8R(RhQdQgR5SmTRTlStQgP,PvPjRmStSrP,OWS2SrR?R+QGR#R?Q%PAQxU:SaO~Q[SjRGQ[R=Q)QJShS2Q%Q:R:QXPAPnRQQiQEQzR7RSRNQiQ.Q>QzQ3PeQ>R=P}PvQzR+QBRDQzQzRdRSQ}Q}RzR=PxQ0R-Q^PlR+QLPCRIR=R7S-R5QkR?S7R(QuQXP}QpS?RBO{P8QsR~PnO{QbR+QuQxR7QdQXQnQ8QSQ8P6P_PjP;PTP_PjQBQXRaQVR7R7R5R:QiSAS/R^R+Q3Q3Q5Q5QJQ:QXQ}QQPgP{QSQLRmRGPsRDR=PRO~QQR:Q^PJP%PjQbPlP>QGR=Q^POQ.R#RBR^Q[Q5RUR2QQPYQ@Q@QiQQQ)Q@QEQkR#QzRfSKRUR?QLQSQxQQQuRdQBRIQ0P.QEPVQ:Q>RGS(R-R+RLRpRDRDQ[QXQkR2QQP}Q0QQR-R2QXRIRkQnQdRQSNRBRwRDR2Q^QJPMQ5R-QVQ^QxQ}R?QGQ[S7SrRNQBQ[RQRXQxR#RNRDRBQQQSQxQnRIRmS4RZRBR=QdQ>SKT,RdR7R#R+Q.RLRwPlQ.RNQuPqQ}RmRNQnS7S(Q}PVPARGTKSIP{Q:RkSAS;QBPYQLRDR^P{S*TASARQQER7RwSjRXQgR:QsR(QsQGQVQ}Q5PTQxSRRDQ}RIR7S4S4RQR=R-S/QSQ.RaRaRrQkQsQiRURXQzR^SIS(R7RuS4R:R=QOQ}RSRLQgQGRDPnR7RUQOQ%RGR^RIS/RuR?QxQbQ^R?R2QuQSQpR^RzRmR#QsQzRXS4S2QsQnRQRmRQRmQgQ+R#R^Q@PRPjQxQuQ>Q[RURQQ5P_RQScQdPgPnQxRDPYPOPnQpQgPCQ:RDRwRQR+RNRfRNR2RaRQQVQ%PbQ)Q3PvPbQ+QSPxQ@QQQuR^R:QzR7QdQ[QBQpTOR#QGPAOcPRPlPEPCQ)RwQzQiRaRDR#QsRDQ}RUQLQBPlQGQ)PgQ3QGQXQ+R7RmRfQiQLQbR^QdPRPnQ0Q.PvP3PHP_Q.QnQ)Q@R?RkR=QzQ5RDRGQ[QEQ^Q@O~P%QOR0PeP;PnQpR+QgQGR7RXR^RDQQQ@QEP1PERIQBPOP}Q[R=R0R(Q^RkSDSwR0S-QsPqR(R5QSP[OqP*Q)R-Q}PxPsR(RDQzQ5QQQuRZRrRfR:Q+Q[RIR^Q0PJP}QiQ^QEQ8QOQ^QnQXRQS-R7R2RUR?P}OyPnRpRDP}P1Q8R=QpQpQ8R5QbQiRhS(SDS?QzPvQ.R-RNQ3P{Q[QdQ[QGQsR=R=QsQuQ[RIR|R:QQQ}RUQiPqPnQ5R:QnQdQ[RpSIR-R0S*QBQLRpRpR0RIRXRLR:QdQLPqP}QSQBQ+QORpSIR|R5SAS9R:QOR|T8RZR2RQSNRmQ>OYOoRwT>R0Q+P;RwTAS{RuQBQ}RwR^QzR|RfQQPnQxQ^PlPVQ0PgR(RZR2RGR|R+Q+QsRwS2RaQxP}QLRXR0PJQ%TgS7QsRdS9RpQpRhTFRhQ8PVQORdRmQJPCQbS2RkP_P3Q^S2RzR=RGSrScQbQ%Q>QSQ3Q5R0R?R^RZQbQQS]SmPJOcRkU.SyS{RDRaRUR:Q.P%PbQzS/RhQdQ}RSRkQzQiQ}QzRfS7RwRuR?R#Q%P}QVNmODQsSNT;R5P[QXSRSKQ+PxR+RSRBR:Q:PjQXQEQ+Q5R2RaRfRhR#RfR:QGQsRLR(QXS/SARNQuPxPePHO{QbRZRzP{PgS2SyR~PAOtQ0RzSARIQXQ@QLQ:PvOoPbQ)Q}SDQxQ@R7RhR:QgQSQEQsQQQXP}PqQ3PjQ:QOR^Q)PAR=SPSKQkQJRNR?S2POQ%S{RhQ8PjQbRUQbQJQ>POO{PeS{U5RUQEQpS7RUQiQkQ:PbQSR~S;QkOoOtQ^R:R=QEQ>S/RpRhRaRDRpRQPjRQR-QdQSQGR7Q[Q+PsQ%R7RIQgQ.R|TARLS?T,SWRIPTPjPnQQQJQ5R-R=S4Q5Q:RfS(R2QiR=RzQVQzSAQSO*OAQ[RQPYP*Q+RrS-Q+QkRrQuQnRXSFR|QbR+QpQ^S*R(Q@PbP[R(R^QzQ>R?S2RLQOPHQXR|T%RGQ)QSQOQ)PjPTQLQiR|QxPqRXQxQ8Q}SPTKR~Q^Q>QJR#P1OjQiS(RGP}Q)P{P{Q0QJR-R-Q+PxQuR~R~Q.OvP8PePAP*QJQEQ.QuQpR^RQQiQgRuSDRQQiQiRLR|R?Q.Q+QEQXQ.PnQbQuQ8R5RURGQsQpRNRdR:R7R-Q^PgPjQ3PvPnPeR2RfQzQkR-QxS2SjS-R+S2S;R7Q.Q+QkR?PYP}R5Q}QuQiQiRDQsR+R:S;RhR#R(RQQpPYQ.Q@QxQxQ@QQRzR0R#T6S2RXRSQnQgQ^RUSFR?Q@P,PvQOP>P{R+R:QQQ5QnRGR~RwRGRLRmR|RXR#RNRdQOPnQ0QSRBR7QLQgRpS9S?RrRdS(R|RrRDR5QpQ:Q%QgQQQGP{QiQkRrR0R^QsQQR:QsRSRwR|RwQBPqSDRGQ%P{Q@Q:POPqQJQsR:S]SDS/W?TCOWQES]S;R#QsR^Q@RDQpOeOWQ[S]R(QdS]TCS*RQRzS4RSQSQEQsR+QkPjQXQsPMPEQ)Q^QQQLRfR?QLSKShS(QVPeQQQgS4RXQxQ0RXS*QzPVR?QnR+S-R5QXToRdP8QdRUR:QxPnOYQ@QJQ8PxP;QOR+RLR:QsR=RBQzRmS;Q0PRQ+RUR7R+Q>QGR+RBRIQkQpRGSFRkS*RDQnQsPlQ:R+Q0PCQ>RIQxQSPxQnRNR+R#RpRURGQzRBQpRXQnQxQdOqPOQbRUQgQ)RrRBQVQJQxRhRBQuQ%QSRDQnQ)Q)QsRLP}PJQOQnP>P3Q.QBRQTFT*R?SPSNPEOFQ%TOR5OYPMQnRZRBP[Q%QnRaQnRDRLR^QkQ:Q}R7QzQORIQQPgQuQpRaS-S(RwR0QzR5RQRpRIR-QEP{R+R|QiQ8PvR#RXQ}QEQkRmRURdRSRXRaQ}RURGQXQzQEQ)QdQ[PxP_QVQkQVQuRBRBS-RrRGQ^QQRUSeRDOvOqQbRIQ3PqQkRdRXQbRZS(RzRdRUS(RGPxRBRXQ%Q.PnR0QBQOQiQ:R2RhRhQdQnRzRaQiR-S?RrP{PHQgRXQOPqP6Q^S?R-QuR2R5RBR:SWSAR~RaQ3QBQSQ8PRQ5QBQdQzQxQkQsRIR:S(R+QXQBQgR^SRRdPgQ[RGRUQLPYPvPCP;Q[QXQxR^RfRmR0S(RrRGSASRQxQ)P.PnQxQSQ+P}Q:QBQkR(R0Q[RrS9R2RNS*RDQ3QzQsP{P}QpR=QzQ5QbQxR?RGRkRhRkRXRURmRkR=QnQVQ0RQQdPxQgRXRNQGQxQpRGR7R:RUQVQiR#QiP6Q8QQQLQQQ)QJQ^Q:QdQnRZRLQbQ^PjQgSWSURGR2PEN0OeQ.SWRGQ:RkRLRIR#QbQ}QERDSURkQ8Q}RwQEPqQ>P3PbRhQ3OoQnRQR7QkQ>QkRfRGPgQESeR:Q.Q3P.P>PJQGR|R7Q5QsRkRQRdR^RmQsR7RaQOQ3R=S4Q0Q.QVQ5QJR+R0RQR+RZS/R:PVRdRaQ.QbRdR(P8PVP_Q8QSQnQGQ%QOQXR:R-QsR=S9RhP}P%Q^R2QiQ@PsQiRdP{PVPjQdR5RrRkRBQgRUR7Q^PxPqPsR(QnPePsQXR-PnP_Q}S?RBRpRURDQpQuRhSARSQQRBRfQbPRQVR=QSPbPHPsQJR=R7Q[QsRSQdQLRURUR#Q>Q@QkR(QsQQPnRIS2QbS*ScUVTWR+RSQsPqR-SaTbR-P%Q:R5PTPvQ3PHQsRfQSQGRzRQR(Q^S4T6R|Q)PnQOR+R0Q[QER0R^RZR5R?R5QxQbRaS7SNR2QGQVRhRQPxPjRaR~RBQQQSQOQQRrRkSwRmQXPlR(SKS-R(PjQ8QuP[Q5Q8QxQ@Q^SKRkR+R7RZR~RhR~RfR+QVQxR+QnOUP[QuQpRSQLPjRISeSaRhQ@R7R?RIPvP.RdRZQ+P[P}R2RSR0QXR(RDQ0QuSFRzRLRBRZSISIRNQEQ0QpQxQJQSR7QgQ^R-Q}R2R#RwQkP}Q^QVQGQ5Q@RBRmPOQBQQQ8PvQ%R7QSQOR?Q0RBRpRQQXQ:RaS(RkQbQ@QBQbQuQnQnQkRSRwS/RBQ}R5R5QXQiQnR^R^QdQ%Q.Q@QuQdPYPsRGS2R?RfSFRIP}SPTKR+PbP}QkR2RIQgPYPJQSQdP{Q8R=R~PeQ^RfR?RaQXQGQ8QkRfR7QxQ@Q:QzQ>PvQ3RGRpRaR=RQR~RwQgP.PORUQOPeQVQuR-RNQSQ8R0QzR-TvSNRNRQR|R^QLPTQ5Q5Q>Q+PnQJQVQnQnR7R5QsPMQ.RdSoR|QVPsQpR2Q+P6OWPqQnQVQ:RuSrSjPnN|ORRZU8SaQxQXRrRGQEP6O;POQ)R7RQRGSKS9RQQbQ+R7QzQ)QxSZS*QGQ3QnQLPMP3Q@SFRQRSQxQ}R7Q^QQRQQkQxQ}R?S2RhQ^QbRDR(PlP;PnR(T,SDQuR-RwR?QsQXQ@QBQ}S2S/R:Q5QiQSQ:PgQuR=QLQkR?R2RuS?R5PeR-SoSRQBPCQBR=QzPxQuR?Q)Q@QuSISPR0Q:R#S*RZQkRGR2QkQpP{Q:Q)Q>QQQEQGQXQdRNRXR#R#QLR2RfR|P;Q)R=SIRGP*P6QOR-QxQSQXQuRmR|RZSNRLQ:PvR-S(RBP{PvRUQ>P}QBQ0P8Q+RrSjS4Q5QkRaRSQBPnQ}RdQxQ)Q^RDR-Q.Q8QpRIRDQzQkRpR|RNR(RXRNQ5PgQOQxQVP}P{QEQ0PqPsQVS/SFR5T1RfSZQgQ%QQPYPYQ^PePvQXQ3RBS]RUQkQ:QJRQSoR5QXRhR5Q>QVQbQBPgPRPeS/R#OoP6R?RmR=R?R:QsQpRZR^QuPnQXR?QBQ.QJQuQgQSQ^QdRDR+QpRLSRRpQzRZR|S4RDPxP_PYQJQdQ3R+R5QLP{Q0RIR-QpQLQ[Q}R(RQRXR(Q3Q+Q%PqR-RpQLO{Q^RaRdQ:QgS?R2Q)QSS7SrRDP_Q.Q8QsPgPxRGRIQnQQRhR^R=QiQ8Q}RIQkQ^R:R?RNQkRLQkQpRhQEP[QJRmRmRkR0QgRQRDRDS/RXRIQiP{QiT%QOOcPVR(QLR+RSR(RhRNQ3QiQ+RXR~Q[P>QGR?QQPgPOQBP{PnQORSRkQ[QdRXR~S2RBRhSNR+RLQVP>QJQ)P}PTPRQ)QEQsSPRSQnQbQuRNQEPgPJQ%P}Q%QxQLP}PsQBR(R-Q8QdR:RNRUS2RGRLQSQJR0R?RhQ[QGQ+PYPbP[R|RwQ[R0R:QpQ%Q)RIR5QgQ>P,Q>R^RQQiPgP}RDRkR2R#QzQxR7R-Q>QkPnQGQzQ^QgQ>R:S9R(P[PjQuR-QxQdRBR7RSRSQkQSQ[Q8QER7QSPOPOQkQXQ%PlQiR2R2R2QnR#S(ScQzP8RZSPRBQ>Q%RpS(Q>PVRQRXSNR5QpRDS7SKQQPqQVS-PMNSP8R+RSPnOWR7S4QiQBSDRNT,TFQiR2SmRLQER^RQQbRLRkR0RfS;RLR5S(SwRUQ}RLQdQGRBRDQGQQQOQdQkQ8PYQnRzR0R#QzRdS4QEPCRrU)QkO{R5R-S?Q}R-R7R^S?RGR#S]S(QSQ[RNRaR0R+RzR=R(PeP>R#RaQ+PbQJR7Q^QLQbR7RdS/RpSrR-QLQnR(QQQ8R-R5QxQnQdQkQpRGQzR=R=RGS7S]RUQgR0R~QGQXQuQGQnR+QSQ[Q^PbP6R:S9R^QsPnQiR0Q8S7ScRzPgP3R+QxQxQ^PxQpRaR5Q:Q8R-RLRQRURURXQ0Q}RLQLQbQnPqQiQOPvOyQ:QbR=R+Q8Q>R:SNSmQ3P[PjQVQnPlO~PqRDR(Q5PbQ8QuQBQ:RIRBQxRmS(Q3QVRfQ^P{QJQ8PqQ%Q.Q3QXQ@QVR(QxR=RBRNR0QVQgQQQ0PRQEQdQGPCP}R7R(Q}QkR-Q[R#S*R+QLQgR(Q^PsPePbPCPCQ.QiQLQ@Q}RGQxP}PjQbRdRQPVOeQ^QiPRO9OtQVQOQ5Q5R#QkO~QuR~R2QGQ3R#R5Q}Q3O~Q)R0Q@QnQ+PVQgS7RBQ@QzQsRXRNQ[QkR?S/R0PTPgQ5Q[QSPjQGRNQXQ5QdRkR#RrS(QxQVPsQQQ%P}Q)Q^PvQ)QBQ}QuQ5RQR|R=Q+RGR^QVP{R0RGQbQEQSP[P{R(QnQER=R?RrRBRURURSR2Q>QxShS]QxQ+RfRQR2Q8Q>PsRNS-QzRrRLRdRdRdS/SPR2P1QBT*RSPOPvQnRGRuR0QkR:R5SRS?RaPsR=SIRwRdQ5QGR-RSR0QXQ%R?RdQdQXR|RpS-RLRuSDR^QJQ)QVR7RBQ:Q0R?R=R5R+RGRBRhRaR?RkRQQ3S/SNR~QuQSQxR0Q:QBR=Q}QgR-RDS2S*RIRDS-RZRuS7RXQSR5R2QiQ^QsQgQpRNR:RQR-R2QxR7T*SyRXQdQORIQVP}Q0Q:R+Q}QBQpRLR?QzQ^S*RDR?QiQ>S4R^R(QnPeQxR:QdPlPvQpR=QnR0Q^R2RDR^RrRZRDR:Q[Q^QuQdQ@P}Q3QiQ^PVPnR#RaR:QzR5StR:QVQkQSR#QOQ+Q.PHP[P{QsQ>QsQGR#QgQsQdQzRZRGQGPTQLRQQSOmP1Q+Q+P;PEQQQzQ[Q:QBRNR|RhQpQLQsR5QgQXQLQBPlQ%QnQdQkQ^PvQBQJQiQ}QiQkQdQkQQPnQ0Q0Q8Q%Q%PbPAQ+Q:PvPxQGR:QEQXQnQBRLRaQzR0QJPjQ%Q}QXPVRZQxP,QEQuPbQSR+RUQsQ:PnPRRBR?PCP;QiR^RNQxQzRLRmQ}QnR+RrR-R-R7R#R^RkQOPMPgQLQ:PbQOR+RIRIRDQ>QQR-QpRBQgPOQLQbPnPlPMOvQ>QuQuQsQ^QLQgQ[RSQOQkR7Q%Q8QSQ%QiQ8PnPxQGQ>QVQ[R+Q8QgR:RQQdRDS-RpRdQuQXRIRGQOQ@R+Q>QxQEQ8QgR#R+R5SFR(Q3RQSmRpRGQOQgQuR(P{PsQgQbRzSAR(PvR(RfRXS*RrQxRGS7RIR=Q^R:QOQ^QdPnQBQ[QOQpR7R2R?RZR(R=R~RkQXQxQQQ>R?QkPMPTQSR0QpRUR2S/SrRQQ}QLS(R#QXR7Q^RBRXPbPOQ8QGQ8Q8RUR|RmR|R:RaS/RuQbR?R=R:R:R7Q)PnQdQzR:RLR|ScRpQ}RrSFScSjRpQdQQRBR-Q8PqQ8QVQSQ>QGR+R(QSQXS/S/RzR=R|RIQgR-QzPxP*PeRDRLQXOyQ>Q@RXRuQOP}QbS7ShQdQJQ:Q+QbR2RGRNQnPlQ3R^R5Q}R#R|S2RpRfRZRpRfR7PsQgR-QgQLQEPqPeQSQOQXQ8PEQkRpQkQLRdS2R2PEPlRQRuPjP*Q@QXQkQxQiR0QxQBQ[QbS4S(QbP}P}P}P}PRPTQ}PqPAPjQGRmR5QJQxQOR7RXR7QSQuS*RUPEPOP{Q}PHPjP}Q}SIR0Q}QpPxQGQkS;RpQ:QgPMRuSDO{P[RXQxPsQSRDR-T1S(PMQVSRSyRrQuPqQkQVQnRDRuQ+P3QdRNQsQGPlR7SwQQPTQnTqRIPlQgQSP.QxR5P%P;PjP}RrS~PxORRDShQpQnQiQORGRaR?RXQ>Q.R+QdQQQuQdRfRGQpQ[R(QJQ[RaR~R(Q^RGRQOyPYQxPROyP_RIRmSPQuPvRXRkQSPeR-RkRDQVQEPeQ5P,Q0PbPYPbQXRpQkQXRIRzR+QXQxR-RGPqQVQ3Q5Q:QEQ[OtOqQEQ}R=Q8Q[R=SNRuP_R?QxPVQSQ@QnQkQLP%PYQJP}QBR^SyR2RZRaQgQBQ)Q%RGRzQdO;PnRZQOPVR(Q0QVQuRfRGRQRdR2R(RdSrQiP>QSR+PJP,PMPvR(QOQ)Q8R?RrQxPgQ[R-QsR7S/R+PeQ>R-RLQ[PxQ5QgR:Q)Q5QbS?R^R5S-RfQsQbQ)QdPxQXQuPeQ%PbPlPjQ^QBRGS{RLQEQ}Q5QiSPRfQ3P[Q:QdRkPeQsRdQzQkQ.R7RNR=RDR7RdRuS(RkQ[PnQ5Q}QuPgPOR5RDQXR0RLR~R^R(RhRZS;R5RQSISaS;PqPvQuRdQ>Q%R=R?QiQSR#QkQxS(ShRrQsQnR2Q>R:QEQsQsQuQsQ.R+Q^QBQSTgSaRDSISZRmR-RZS{RSS*S*RzRQQ%PHR0R2QGQkR-RDRzR|RURBSFRZR?QzQSQOQpQgPCP}R7Q}QSQQRQSURmRpRkRLR(R=S2RDPgQBQnQXQ+QSQ[RQS7RGR-R(RNRGQxQ+Q%S;R^PMP8P}QBQgP{P8RUSmS{QOQVQSPYPgQzScSeQkQgP}PHPqQ@R(RQR^Q%QzSIRLQBR2RaS;RXR(QgRhRXQbQ+Q3Q0Q0Q@Q>Q:QGR:R-RDRdRuRwQzRNRLRrQJQGQQRLQOQ@Q[PVPJQxR|R=R(R-R-RNR+R+QuS(RdR0POP}Q)R#QBP*PbQgQsQXPMQXR#R2RQQVQ[RNRSOtP,QGQzQ%PRQxRBQVR+QVR-RfQpQzQpRkR0QXQxQ.QGQ[Q.PRQ3RrRLPnPeQ3RSRSR=QsRXRuRkR0QQRDQ8PTPMQ:Q5QXQpQ@QOR5Q3QGQiS-R7R?RuRpR^R:R:QxQ}Q5Q.QpR5QkQsTCRaRSPsR#S(Q^RLTWScS-S(QbQJPgQ@PMPRPRQ+QkQSR7RuPeQ%S*SDRBQdRSRpRpSKS/QzQ3Q5Q)QQPgOyRuRURfRNQ@RIRrQxP{Q5S4SFQ%Q5R5Q[P>PRPnP{RmRmQpR7RXRUS(S(QbRDS?RIPvRkRrQ:P6ODQ+QXQ+RpRpR0QbRdRIPHQXRwS2QBPAPTRLRQP3OjRNRXQLP%QsS4R:QkR?RuRLR#R=RUQQQEPbQVR0PnPnQJRrS4QQQiRmR#Q:R?S?RaQiQ}RkRBQpPvPjQxR:P}PvQsRkQsR?QuQzRQRXR5RGQGQ}R:Q}QORBQ@PnQ+QxRLRIRIRGQiR:RXRGQdR-QkP}QJQSPeQBQgPTPAPlQiRLQOQ>SPSIPTNtQpTYQGP6PvRUS-Q:P8P1Q@RfQpQsR?QiR+QnRBRGSoT>QVOcRdR|Q:PxQ8PvRzRIO]PTSKT/QsO?QbTxTCQ%PARISARzQ8P1QXS9RNOeP{RuS(QVQ8R:S7R2Q3QgTCS-PsP*Q:RwQpOUPHPnQ3PbP6Q%RGRIRuQQP6R2SjRUPjQ:R2SoRSPRO]Q8RwQXPHQ}RQRBQ}RGRQRDQzQgQVR:R2QsR#QiQuQVQsR+RLR(R2R^RdQzR+S(RuRfQbPqPqR:QuQGQSQOQbQbQbQsQuQSPePOQER=RwRLS-RdR#QJQkRBQ0QsQLRpQuR5R=R2RhRpQ}R(RURDR(QiQxQiQuQkQLQ)PePbPVP{PqQ@QQRIRGQxQ}QzR#R?RUR:QpPqR+QkQ8Q:PsQLQuQ^RIR#RNR2Q>QiSRSKRBPTQ^RLQxP_PjR+QkQsRBQ@QiRaR5Q)QGRUS9S/R+R5RuR:Q+Q:RIQXPOP[QQR2QpQ8PxR?SZRQQ8S/RuQVQ[QSQOPgR-Q8P_Q^QiQpQnR:Q:QsSPRkR0RmRZQ^Q:RQQnQuQ:Q)QiR-R0R7R#RZS(SrRuS/RXQzQ@PlQzRfP{PVPnQ3R(RLQ>P{QsRfQdRIRXR:RhRzRkRSRQRDQsQgQ}QGQ[RURDQzR(RaR-R?RrRNR7R-QzRhRLQuQzQSQLPsQ8Q+Q8QiQiQiR:Q8Q+R7RfR:Q}R7RLRaSjRkQSQsR0Q>PCQ3Q}RDR5R0R?RUS(R^RGQnRdR7R-QxQ8QSQ}Q5Q%Q>QxRaRNRNR+R0RNR#RDRSR:RfRrR=R+QzQ[QgR#R5QOQ:S-R|RaR(QEQnS9SrR7QSQxQdR+R#PsP[Q+Q+Q.Q0QzQLQxQ^RhSNSAQOPqRQR7QdRfRBQ@QJQ@P{PgQ+PEP,Q8RdRkQgR5RZRQR+QBQ>U1SmQVPxQ+RXQ)P3PgQSQ>QSRUS7RuRrS*R0RQR|RhQ^R7RQP{PHP;Q:QpRXRmQuQEQVRLRDQpQbQkRBR0RGRzRkP}P[QGQQQSQ:PvQ8RDRBRIR:RUQnQEQgR2SZR2QgPsPRQGQQQnQ>Q0QzR0QdQnR0Q}R+R7RUQ.Q%Q@Q^QkPxQ[Q}R:R0Q@Q)QuR(R?RDQuR#QBRfSFR5Q%QgR#Q5Q:P6O_RITAQSO?OHRUS7S2R^RDQdQBQ@R=RwR2PeQ@RIQkPvQ[R^QLQ+QgR+RpRGQ+PjRLRZQQPAPeQ%QLQsQSPAPxPEPYRzRhR+Q%Q%RQRwQpQ:R+RdQLQiR?RUQGP[QdS/RZQiQSSeRfRaRURhRdPJQSQ0RZU3RhNpO/R^SZR7P>O{QXRdT4RaQ)Q0Q>RrS~S-PVOPQGRpS-Q8OvQkRpR:P}RXSeRNQsQzRuRdQLQbR0QGPlQiRhR+PbPTQQR^Q}QiRDRNRfQ:QbRhS-QXP[QOQOQBQVQ+QkQ.QzPjP{RZRSQBRNT8S*Q5Q[SjRaPlPjQQQxQpQkP}QbS(QgPgQdS-R-Q)QOQxRaRzR5QzR+P{P>Q8S2QuQOQ.RSRIQxP{S(T/QuQ}RmSNQnPYQgQgQEP[QVR5Q}QBOhQQR^R+Q}QGRBS2QgQBQdR-Q@PYP6QbQbPgPqQQRBR5QxQxRNRLQGS2TlQgPbRrR|RXQkPYQ@QJRLRpR5Q+QbQkRhRmQQQ5R2S9SRQsPnQ8QxRNQ)PjQ8P{QiR#RLQLQiQERDSZR+Q:QpRXS2RfQ@PRQ0R+QdQBQbQLQJQgQdR-SARURhR(P}QkRaQ^PYQGPxQ8Q5PnQOQ%Q8QdQdS2R0Q>QVRfQiRhS/Q8Q3QuRNR5QnQ5PgPjPxR^R~RUQ8R7StRhQLRdSRRmQnP%PjRBS2QXPMQ@QuQXQVQuQsQsRIRmRpR^R=R=RXRSQ^Q>QBQnQpQkR-RDRSQ@QGRBRQR7Q}RBRGQkQ3P}PYP_PHP}QBQ8PjPCP8QgQ.Q0R:QzQsR?R^S4R^QzRDQOQ[R-Q}TRRXRZRrRaRZQbR#RfRGRpSIS2QuPxQORpQuQ>PlPvQsR2RBQLQSRpR?R0RIRmRXQXQnR(Q}R(Q:PeQXR+QdR2QdR5RmQVR=RkR^R0Q^QOQOQnQ5Q@QkP*P*QEQzQ}QLRQRdRLQdP[R+QnQXR(RaRdRrO~OWOPQkRIQ8R#QpQ@RBRuR^QiRIRuRGRmRLQ)QSQ:Q.R+RrRIR0RIQpQbRLRfR=QnQzRaT/Q.R#ToQLOjPeRUQbRLRuQ8RQRfR|SDS7RrR-R7R(R~Q}P3RUS-RrP*PeR^TtQkP*QuRBS7RfQ@RuT1RaPVQGSDQbP3PnQ)QQR?PsQxQzRNSZRhRDQJQdQVQgQxR-R:S2RkQuQVQBQ>QnQdQpRfR-RuS-RfRhRXRkR0R=R+RZQ%PHQEQzQLQORGRkSFR^RBRBSIRZR5RSRkRhS*RpRfR7QGQiR7RzQSQ0R5RwQzQsR#R:S9RUR5RBSDP{PqQuQ5R(QpOUPMRdR(Q5PqQ[RrRhRGR0R-RNR0R0RLQsQdQ3R(R#Q>PvPqQkR(PeRDQ}QOQdR-S9RaQxQ@Q.R?RLQJP;PgQQQBQXQ^PHQLQLQgQiQgR:RaQpQxR:QxR-RGR#Q@R2QbQiQOQSQzR+QVR?R:R5R2QSPxQkQQPMPJQ@Q8P{QSQ%Q:Q5QVQxRNRXPgQ8RBRDQ>PxQ%Q:PlQ0PTORPvPlQLQ[Q:QuR(Q@R5QOQxQ@PTPCPJP{Q3P{PjOhP[QxQnPgPRQEQkR:RSRGR(QOQGQBPqP>PVPRPjQ0QiR-R0R?R0QuR?R7RZR7R#QgQ>Q@QLQVQLP}PjQJRSR0PxPvQ+QJR-R+R7Q[QxQBPgQpQOQ8PvPjRLQgPjQnR+R~RIQ}RZRBRIQgQgR(R#RXQEQgQBP>PnQiQEQBQ:QXQXQ}ShS7RQR7Q^RNRZRQQ0PsRwR:Q3Q>PgQXRaSrS9R7S2SURhRuRQS/S]RmPnPxRzS4PvRSQxSKS;QsR-R+SDS]R^R^RSRLSDRfR:R^RhQQQbQgQ>R:QkR-R:SZSWRuRBRuRIRmRuRLQ@QpR0QnPbPxQ^Q^QOQ@QnQLQgRQRrSDSRRpRSR2S(S/QxQEQbQOR=RQQ^Q5R(SASWRSSPS?S]RfRXS9RrRdRGRZRLRXR+QnQxQxQxR~THR^SARrRQS/QiQsRIR7QsQJQsQpQsQ5PgPnQ^R+QnR-R?R-Q}R-QbQnR+R7QzQ.Q[QSQdQ)Q>QuR5RBQXQnS7SDRuRZS(RwRQRuS/QuQXQkQBPqPJQdR-Q>Q)Q[R:R(R0RLRkRmR7Q^Q[RhR:P[PYQ5QLQXP}Q3P{Q3Q0QQR=RLRXRURBRhR-QiR-Q^PgOFPqQ+QpPnQ%QgRIQXQBQ.Q8QiQOQ3Q}R+PePvQXQdQ)Q%P}QgQxQVQ.Q[QnR#QnQsRaQ%QuQ^QLQBP,PMQBR=S4QQQ%QVQ^RXR-QXR(R7RuQ}Q)Q5RLQxP}Q.QLQ)Q@R(R2R2RNR#QgRLQzR7QSPeQ:QxRNQQPlQLQ)PsQ3QOQ@Q3R0RhRXQnQxR:RZS?P{Q3RBQ}Q^Q+P{PRQBQ3QQR:Q[Q}RpSKRkQOQbR?R-R0QuPYPlR-QxPnP.PvRUR-QiQXQ}RBRDQzR5RuRDR:QuR+QGP,PRRUSaR#Q>PeRLRrQGPTRpS7SZRfQxQBQVQiQ>P}Q.PePxQdR+QgQJQOQVQsRpQpQ5S*ShStPVP_QkR2RUPePeR5QgQ0Q3PxQSS{ShP{OcS;TTS/Q[P>QGRuS;Q8QVQuQuRzR7PxQSR?RBRLSaSjRBQxS7RmQbQuR0RUQsP>O~T,U^Q:O?QQS4RuS7RwRrSDRdQpR(R-R+QBP[Q+QgRLS7R0QLPHQ@SNSZS2Q8QpSPSAR+PHOjP_QQQLPlR2SPQ8Q3QuRzSAQbQkRNS4RZQuQ:QGQ5PgO~QOQJQJR5Q}RSR5QbQzRNRaR?QLRDSjRuQxQ0Q[PRQ%P_P_QER5Q8QpRNQuQuR5RNRLRGQVP}PqRDRNQ0PTQGQ[P{QdR=R7RLS(SIRaQgQJQES;RuQ8PCR:SRRzQJPTRSRSQVR7S2SURNR-R-QkQ5PMQsQQQ@QgQ+QpQOQ%Q5QgQpQpRXRLRwRXRUSRSaScQzPER:PbQ@PMQxRhPTP[RpR0Q5PxPjR2S7SPRaPgQ5QpRLQVP8PlP}PTQiQ[PsPTR=R~RGR0RIQXQbRBRrR^RUQpOeO~Q[PMNBP%R^QnQ:QsRzRSPjPbQnQ%P}R2S4QLQ3Q8POQLR7Q)P>QSS*UOS;R=R0R?S]QiQ[SPRIQ:Q}RmRGQ:QQPMRZS9QuQLPxRkS2RuRhQXRkS7R2QSPEP}QQQbQ.O~P[QzRuRzRSR0R?SZRrRSRQQuRwS4RUPxOjQ)S;R|PsOAQGR+RLRGR:RZQbS9QVP{RrSKQQQ>Q+PEOMPxQ+PTQ:Q8P[QxQ}R|ShQ[RaR:RkRUP{RhR5QVQkQ3QJQ[PlQ8QkR0RLRSRSR2RNRUR2R-SAQbP;OhQQR:QEPOP_R7RBP}Q8SPStR0POQnSPRpQBP>Q>Q}QkQ0Q8Q^QGQ3QbRZRkRGQ}R^S-S;RzR7QxQJPHPlQ:Q^PbP3PeQOQSQSQ^QJR~RuR#QxR:RuRNSPP{POQ3QnQBPYQJQkQxQQPVQsRkS/SZS2RkS]S2Q}PbPxQLQLQEQ>S?SDQbQJRZRUR2QxRDRaRpS?R|RSQzR-QOPYPlQnR=RLQLP{Q%QOR(QSQ^SPT6S2QdQLQkR7R+PsP;Q5QSQ}R:RXQ:PgR2R|S;TFSDS2S;SaQ[R+RwQsQOPbQOR:R:QpQdRmSKR-RLQnS-SyRmQdR+QuQkQ0P_Q5Q:QLPxQ@R~RaR5RSQ3SNT;RDQ)PlR|RfRLR-PqQXQxRhQpQ5QBQXRrQ+Q^SwT1R5PgRdS]RwQ.PeQiR(R2PeQ5R0PTQGRdQ^PlR-Q[RrRaQJR5RrRNQ[QLPnP>PCQJRZQiPER|S?QxR#QkRmSaRkQ@RLSFR~PsPEQkRGQVPjQ5RGS(RXQSRaSFR-QgQ@RkSaQkQBQBRhRhP_P1PbQxRfQSQuR+RNRdRNQsQ}QdQ8Q%QuR?QOPqORPgQLQ8Q[R5RQQxRBRIQzR^SFRUQVSRSWQOQ8QBR+QOR5Q:Q@SeQXQ5QGR^RhQpR5QgQ:Q8Q3Q:QdQ@Q+P%QgRGQEQ5QgS-StR-R7RZR:QsQzScS9R2Q^PxR#RfQiQXQ>R2R#QiQzQiR|RfQiQ:RQR:R#QkQ5Q.QdRaRDQ^QnQbQ>QpR7RZRQRdRfRkRDR#RUR+QbQ8Q.PsQ8P{QLRXPxPnQkR+Q8R#R#RDR^R7QJPTQ%R:R(Q[Q:PTQ0R(QpP{R2TxQgP_THTRR^PEP{SrSAS/Q0Q:RaQ3PjRNR2QEQLR0R#R7S?RGQ^R=RDQBQBQOQdQuQGP[PnQuQJPePlR0SoRdQpTMTMRZRuQnRLRzQuPHQERaQOPgR(QLQ^RLQiQXRSRaR=R-R?R#RIQgQ5QpQQPqPeQgRfQQQ}UCRQQzRGQ8RGR2QSQxRQRGQSPxQOP{Q%QLQ[QuPxQnRdRmRDQuRBS/S-QpQgRZRaQEP8PeRIQuQ%PRQVRZRXRBR#R:RLQORQRXQXQiRGR#P}Q+PxPMPsQ0Q5Q>QSQ@QOQpQ}R(RLRIQuQkQ}QuPbQ5QGRIQiQ0P{P>PvQ5R|S2QiRXT*R=R7QbQ+Q)R(S;QJQJR=QJPTQ}QkQ>QbRLRQQpRmQ}QnRGQQQGRGRkR-Q[QJPjR#RNQVPRQVQLRBRwQpR+RkRaRDQdQVQ8QdQ[QbQ5QnQXQOQOQSQXQ^RrShRDSZToRQQ3OtPJRLS2RLP_Q[RfQSP{QkS*RXR+Q0QJRQQuR^RpRzR0PbQnQxQQQBQ)OyP[R+SFRUR(RZRmRpR2Q@POQ.S2RdQ>P_QbR-S7RDQ:QOQdQJQ}RIQgQsRaRGR5QQQzRGR:P{QGQ^QSQEQGR(QxR2RGR(QiRDRkRIQuQ8QdPsP1QXQGPgQ%P6PlQxRNQOQ5QXQsQkQsR?Q}QzQ}R0POO{PEPMQgQOP{Q.QnQXQSS~RNQBQORQSKR-QXQSQ5Q^QJP{QGPxP[Q^R5RmRdRLR?S(S/Q[QXRpRLQVQQQiQ^Q@QpQsQgQ@PeQsRBR?RURNR7R?QdQsQpR?R=Q@QJQiQdR?QgPqPsQsRfRNR:RUS;SDR?RfSAS*R#Q}RDR=Q8R-RDQJPjPbQgQiQVQsQuS-RXPjQJRDSAP[P8PjRQSRQxQ[PgQGR5RBR-R^RIR|RDQsRXRZRBRkQgP}QSR2RZR+R-QXR0RLR0R-RaS(R|SARpQpRQSNRZQ+PTQsS7RwQEPgQ+QsRDR+QiQzRZR=RLR7RLR+QgQXQdQnP}R-QiRmR+Q^QOQdQbR5RGRrRdR|SKRdR-R7QuQSR#R=R-QxRDRNQxRDRLR(QLRZT%QVQESoU:RBP_P{QbR(RZQ^Q.Q^RdQQQ:Q[RdRmQSQ^RXS]S*QSQ)Q5Q@QLQbPxPxQXQ3R+R(QuTxS2PYR+PnPOR7QkQxQ+QGOPP6R+R:OmPMR=QbRXQ[R-RwRzR-R5S4RfQdQ%P}QEQiQ0P8PJQJQBQBStSARNR7R?QdQ:Q[RmRzQpQ%QgQzQdQiPxOjP1QkSASATAT;RXRQQuR0QsQ^QGQBR?R#RSQuPOPHQORdR?QSRdS]R~QuR7R(Q)Q%Q8QdQsQLPeQ8Q8Q.QEQXP}QLR-RwS(QnQ^RrQGPVQnRURBPsQ3RfR7Q@PMOvQbR-R2R|R^SDRBSISIQkOqOFPJRSRZQ8PlQ^QbQnQkQ@Q+Q[R?RkS/S-R=QQQ>PVPVP1Q.QxQpQSR:RhR0R-RSR5QuRZQ[R#QsR2R#PvP6R0RwR7P}Q[Q5Q8RXS2RXQiQBQiR5RdQXQ0R#RZQ^PAPYPxR:QgQsQbQsRkRhRSRLQbR#R:S*RZRuRUQ3OcPsQBQ.RQRLQ}SPSDR?QzR2RfR^RmRUR#RuRQQ:PTQ:QXQBQQQ0PlQ+R0R^S/SAQkQVRuSmR|Q>PsR#RmQbPbPYQ:R-R#QQR#R:Q:Q^S2SAQuRBRLR-R-SRRaQgQ0PvPMPjPvR2Q^Q%QQRBRIQnQ[RwRmRIRLQ:S(R(QuR(Q%QxPbPTRNS4R5Q%Q[SWR7QnSDSWR-Q)RDQsQxRaRDQ0P>QBRkSyS2R^R-QJRIRkRaRDQBQdRkRUQnR^R+QBQ.Q>Q[Q5QbQdQ^R7RhS(R2PsQJQsQiQ5P8PRQ5QzQ.PlR|R7QGQ[R?RDR:RpR(PsP}SRRNQ)QkR5PvP.PlQxSKQnQ:R(R+QpQsQdRuS(RNRpR^R(QgQ^P}Q0QsQXQ+QXQ@POQ%QVRIRaR(QnR^S2QxPvQSQgR-QJPbPvQGRIR#Q+Q8QxR^RQQLQzR2QxRDQdQ3QVQXQsQbR(QkR-QXQ3R(RfRQQ5Q>RUSUQnQ5QOR7QuQ@Q+PeQJPqPVS9S*Q5QkQVRLRZRhQbPvPxR0RSOYPbQbRURhQdQXQpR|S*QJQgQgSNSjQ}QVP{QVS/SmQkPAQ[RNRUR7QSQ@RLS/S/RXRDRhRXS2RBQbQQR=QEPTPYQLQVP_PgQ>Q^Q:PsQ}R^R(QVPgRSSPS-QJP,P}RGR#PxR:R7R-QXQBRIRZR#RhRzQ}RpTtSoRLP1Q3R(QLQ0Q)Q%R-R?QVQGQ>QpQ}Q[RIS-QLQ)S(R^Q8QORGQiQBQ}R7RLRBR0QsR2RNR=RNR=R+QdR-RDR5Q[QxQnQ^Q%Q:QdQSQ}SFSAScRmRdQGQOR0S?RmQzQORBRmP;P;Q3RNQXRaTFRNPHQnR7QnQnQ}RwQ^QGQXPEPeQ5Q.PjPOQ:R=RfQpQpRmR~RSQ3PnRLRhQJQ8Q[PvPxQ%QQQEQ8QXQ^RpRrRdR0RdRSRXRNR2Q^Q3Q^RQRaQLQgRpR7QJR(Q[RURzR~S2R7QxRrS]Q[Q0RDRdRBPjQXQ>QBSKQQQXRmRhRdP_PbR-SaR+OeOhR0RGRUR(Q8R|SRS*RrR~RwR?RIR(R2RDRUQsQxRQQEPYQxR?QnQ>QLR+R^RLQxR0R-R?RNRLQnR:QXQ8PsQ^QbQ.QSR(RQRhRQRNS2RzRDR:R|S;R|RNQ}Q0Q+QXQnQdQ^QQPRQOQnRZQBQSRUR=QsRIRXQpQpQQR(R5QQQkP_PeQXQbQLQLRBSPSKRXRkRfQ0QBRDRNS-Q^O;PvT%SDPbOAPeQbQ8P;PqQpQsQiQkQsRrSKR#QxQSRBRUP{POQ.Q}RGQiQgRhRBQbQdSUSKQQPTQdSRS2Q%P[QXQEQ8P1PgQJQXPYP[QJQXQ^QpR5QiR-Q^QSR0QnQLQ0QER2QpPsPCPbQ@RUS-RZQ)RDR0QuQQP}Q0Q:PlP[P_QJQ}QBQ)QxRkRXQ.PlRIR|RfQuP{P_QkQiPnPeQVQGQ5QSQzQzQSQ3Q%R-QiPqPxQzQdQdQ@Q:Q)PAOKOyQ8Q)PHQBQbQBR?R(R:R5Q.QGQ[RGQOP{Q8R:QxQiQ:QBQJR=RGQpR-RwS(RmRkRZQXPePCR(QQOtQ.QXQ3QpRUQSRBS2QzQiQSQLQgRLSFQuQBQkRrRGQ@PsQdRZRNQER5R^RkRdRhS/RXRSR+RaRDQ8QLQpQ3QsRBQSQ[R-R:R=QiQkR~S-RzR5R0QzRLRDRDP;PHQbQiRXR2R#RNRwR-PbRhQVOcQ^Q}RmSmRIQdPHR0QuQiQ[OqQ0SZSrRZQSR-R+RpRpS/S9S(SoR?OyQ.SZSAPgQVS;S-SRSARdQsS9SyRrRdRIRuRXQdQdR-RzQ}QQR0RpRrRGQdRpRGR2Q}R:RIRdQGQ3QuQGR:PlP[RwRzQpQ@QQSDSZRUR:RaRdQ}RDRhRrQxQOQ[RhR:QEQnQERNS9R:Q^QzQSQ8R?S2S7QzQxRkR7QGQdQkQLP}QdR(RrR|RfRwRLRQRwQsQiQER0S4R-QLQOQpR5QkQ>PsP}QVQQR+RrR(R(R7RQQkQpQgQ>QJR+QLPsQ+Q5QnQ:Q>QgRIRXQpQsRXQ[QERDRkQSPTPOPjRkR^Q+Q0QJQ>P}Q^QxRBSoRhQJQOQ%PlPjQ5Q5PTR0QgQXPbRrQ>Q.R(RBRBQGQ^S*RkQXQiQiQ8PsPVPsQkRIQOR#RGQgQ}QbQ[R0QXRDQ[QEPbP[Q3Q%O{P,PnQXQVQzQuQSR2R?R0QSQkQkQzRGQXPxQEQiQ5PRPeQ3QEQsQ@QkR~QGOyQgR2R?QBQBRuR:R(QbOtP3PePYQGQ:QnR:R+QuRhRaQJQ%Q.R(S2RNQ0Q8RaRaR+RLRLQLQGQOR-QsR(QSRNS/QnPsQBPxPRQ.QSPxQXR#Q8PxQ0PvQdSKRhQdRhRGR=R0R-QkQGQQQ}RGQgPCP,Q5RQR0Q5QpS*T]RrRzR5QuR(R(QiQ^QXQ%PqQ3QiR(QBQ@QbRZRwRhScR:Q8QgQkS4RQRGR:SIS9QnPARZS(QbQOQOSFRURdRSRIS2RZR2RBQ^QVQSQuR#Q[QGQSQdRdS;RURQRhSAS(RpRUR5QJQGQuQ}Q8PTP}Q.Q}RXRIQVQ^RDRSRzRIR5RURrQXQ0PsPYPRPeQQR+QuQiRfR5QiRQR^QpRZR=SrSNRGR?QnQ^PMP*Q%P3PHQkQVR:RSRSRfRQQ5Q+QsRhRXR2QBPRQ)QbR-Q%P6PRQSR=QpRUR?RUR=SWSARZQGQ0PeR7RBQ)PqQ[QSPqQ8Q5PYPjR2RZR2RaRSQiQ^RGRrPAOvRaT1R-OMO_QEQXQSQXRDSmSZRUS7R0Q0P_PgQOR7PsOyR=SRS9Q.OjRZS?S;S?R?RrRfR~S2R2QVQ8QnQgP8P.QiRZR-QLR(S4RZQbR#RURNQgRSRuQ+N~OvRLRzPMOFPTRrSUQnO_OtR:SUR0QBQ}SFSWQXOjPsRuRLPRPvR-QbRBQBQXRNQ}QkR+R7Q}QJR:QnQGP{QsR0R5Q+PRR:SAQgP{QQRrR~RwQQQ^RfSNR0P_QSSDR^Q@PVQbRLQVPEPlR-RURdRBQdRfRUQLQnQ>Q[RQQ[P6PgQORhR=P}P>QiSPRBPsQ0R?RXQ}R-QzSAPsPRQJQkRUPVOqQ@RXPeQ0S4S2QzPeRaT>RrRNPgQORaR7Q0Q@R?QdQ5P6P>Q[S7Q8RpRGRkRrQgRIPxQ5QSQ}QVP[PgQ8QdRrRpRXRmQSRzS7RXQLQJR-R#RBS/S2QbQ>PCQ0QsQ}PnPxQES*RdRkR-QkS?RzQdPlPlQGQ}QsPOPlQ^QXQ)PYQLR#R#R-RwRkQJQLR^R~QBPAPEQOQQQQQ.QQQ}QEQ:PnRGRLQuS2SwSaRGQBPVQVRQQ5QXQVPlQnQXQpQXQiQzR+RSS9RrRBR+R~R(P{PqPCPsQXQ^QgQgQkRGR(Q^R?RGSNSFR|RQQxQxQxQkQEPEP3Q5R0Q}Q0QnRXRmS4T1S?QGQXRXRwRNR-QiQ:Q3QXQ}Q:PMQ5R0RXRIQ^RZRZRDQuR0R0QkQpP}QpQbO_QBQnR?QnPvR+RDRpSPRwR7R0R5R+Q+QOQsQ8Q+Q0QBQuQbQbQ^R-RSRwRwRpRfRaR:RLQbQnQSQ5Q3PqQ8QEQSQJQ%Q)RQRuR?Q}S-SFR2RdSeRNRLQnQEQnQGQ5PJQJRwRLQ3P{SrS]RhR^S9SFSURhS?QGP1QpR^QnQBQQQdQ^R#R?QxR:RZRhS(S?S(QpQbR(RLRLR0QJQ3QGQLR:Q}QdQzR-R2R7R~RpRXRzRrQnQ@QSQ)R2R7PxP_RUQzQQR2S(R=R#R0S/RDR5Q8Q%QBQ^Q8QBR7RaQpQbQsR#Q:RLS]QQQER0R+RDR7R0Q3QSPbP1Q}PEPEQXRkQQRSRdQzQ%R5QGR~S*RfQXQ:PsQ+PbQEQ[QiRdS/RwQuQSR2RXQVRSSNRZR5QzQiRXS4PMO_QVR?PYP*PjQuRIRpRmRZR?RGR+RDRwRQQ.PeQ5QVQ0R2R+P[Q[RhQVPOQORLR:PRQ%S(RZP{Q+RBQkOtQ)Q3QLR7Q>Q^R=QkQ3QBRUS/S/R+RBR|RQQBPlQSQQQ>Q.PYPjQbS/QdQ)RIS-RZR:Q}QzQxQxR:R2Q.PxPePvQuQ5Q^R:SKS9R(Q[RzRmQxSeSUR0Q}R(P}PJPsPxQsR+Q@PvR?R+QdRIR0QLP}RBS*R5RLQSPxQuQLQ+Q5R?RDQnQEQbQxRURaS2R7QSR+RBS4Q@QOR:R=QbQQPbR-S2Q}QiQER2R^RmRBR-RQS2Q+Q8RdSeQbPlRIRfR0R+R=S/RSS/RkQiQkR^RSR?PRQBQxQ%QLP[P{Q%PxPVO_Q^S;QpQBQ[R2RfScQkQQQsQJOvPAQnRGQxPsPxQ0QVR5RIR5R0R2S?S]RhQ+PCRpSAR5P}PeQnQQR7Q.PvR+R^RaQ:QkQ}QXQ)S4SIS(Q>PYQEQgQbP6Q>Q^P{QnR?RSQSR7R7QpQnR=RpQdR2RZR2QGR(R-QQR:S4RNO-QET{TAR=QxRzQJQ.S;R^QgQ)Q5Q@R:RdPTPqQuPgQnS;QnQBRGR2Q3Q3R0QdR-QuR-QBRBR5P6PxR?QSQ:SaS-R~SFQ>R#QpQSPxQ.R=PEPsR#Q[R?RIQ%PvQ8QdQsQpRSRBRBRdQnQ:QXPjQGQ5QsR0R0QEQ)QgQgQgPgQxRZQXQzRSR:QJQ.R+QOQ+Q5QXP}QOR#PbPMQ5QpQSQ+R^QSR7RzRuS(QsQ8R2R7QxQ3QBRBRSR^QEPqRfRGR?RIQnSoQpQVQOQzRQPRPjQsQuPvPjQXQkPvPeQuS/RuRDQVRQS7R?QxQzRdR+Q:POQJRLQLQJQgR:R^QzP}S]ScQER-Q0Q8PsQ8PAPxQzPqQ+Q[Q>QQQdQ}R+QiRQSFRdR5R0RGRLPRPlQVQuQnR#QnQ[QnR:R0RUSPSFQsPbRZRuQkQ>QSQEQ:R7QdQ5P}QQQxQuRpQXS{S9QbQgQQR2RmQsQ^QSR7R-QXQiR#R2QpQ@QiRwRaQiQQRSS/R|RUQ>QGQiQuQBPbQXQnPqQVQzQzR5QuQkQQRBRZRXR-Q[QGQdQkPgP_QkRuRhQpQ[QzRuS9QiQ@R2RkRaRLRdS]QQQ>QQR?RGQ}QQR^RmR:QVQ3RSS;R^Q[QsS~SmRSQ)QJR+R+QuQ:PvQkRDRNRBSDS(RfRQSaSIR?Q[Q3QdRaR0PYPAQOQzQnQVQzQiQ5RBS2S]S?RDR?R0QsR(QOQEQQRNR0Q^Q:QOQxQzQOQnS9RfRXRIQ[QxRuRIQJQ5PgQ}Q%Q)QGQ%QbQ[QOR+R+RkRXR7QxQXQGQ>Q.PqQOR^QXPgQOPqQBRLRXS?S/Q^PvQ[RfQnQLQgQzRIR:R#QLP[PsQ@QnQ^RDRURdRZR?Q}R+R(RIQXQVQEQOQ.P{R-Q^Q5Q)QVQ}QSQ[R?RwR~R|RLRLR=QOPxQ%QdQkPnP8Q5RSQzPCPMRUSRRBPnU1S/QsS;RhP.N-P1S4RaQ[OFOyRBRkQnPsPYR5S/S?S7R=R(P{Q+RaR:QiQLPxQpQkQ^Q@QiQiR#RpRuR?R^RXRLQxR?RBQ)P6O]Q%QiQQQ[QEQ^R+R5QzQSQuR7QXP}RLSNSFQ%P%QbS(R|QxQ[RNS4RfQdRGRXR0Q@QdS?S~RSQ8P}RZR#QQPlP8RBQuQ)QiR|SDR0PORfSKS?Q[Q^RmRkQVPlQ5QsRdQLQQRrRLR~RQRQQnQOQBQ0Q}S;QzQ8P{QbRpQQP{PsQJQVQsRNRmR5QnR+R+QiQzRIRIQ^QJQsR(RhR?PTP>QVQuRSRUR#QnSFSDQ}PvR0R|RLRUP{OoQxRIScQ0PMQdRQRkQ^P_S4S~RQQxQkRDR0RURQQ%Q)QgQnQQPvRBRBPqP{R5RGR-QbRDSPQdQOQiQpQEQ3QGPbR7R+QSQ>QSQBQSQbRfRuR|S(RrRLQzQLQgRDQpR2QOQQQOQLQ0QBQ:P_QERBSFRBQ:R=QdOYQ0S9QQP6OYQsS*QuP[Q:R~QsQkRfRhRGS?S~R#RIRpQiQ.Q5Q+QOQuR(R(QuQiQsQ[S(R~RpQ}Q)R=SWR(PqQ3QSQiQkQ0P{R|S7QgQ:R-R2QgR+Q}QpRmRQQ+P%QGQ3Q:PVPqQQRBR(QdQ}R0Q}RaRpRSR+RDR|R^R2PgQJQnQpQbR+QxQSQxRZR-QBQzR2R0QJQdQkR0PnP%PjQ>Q)PYPxQXQSQSQSRwS?RdRBQxRXS;QLQ@RBR#QGQ)QLQXQuQ^Q:R0RIS/R|RzRuQsR2RBR7R:QiQ:Q[R=QVOyP,QVQuQ>P}QuRBRkRmRpRdR:R:R0RwRQQxQiQJQdQXQ@QVR0R5R2RGRQRIRLR7Q}RGRSR0QsQLPxQzQ}QzP;PsQJQLT,RrRXR7QpR:QOR#RdQVQpR(R|SZRQQ.PxR=QnPbPeQiQnQGQER0S4S9RBQ8Q.Q[Q5Q5QdQSQdPVQ%R=RBQkQOQkQzR:RkSUSIRUQkQnQJPRQ.QVP1QiRfQnQ@Q0R5RIQuR2RaRLR?SIRBQJQQQJPbQSQxRkQ@PbQ0RZRdRuR(SPRUR+RwRUQ}RpRkQ8PlQVRGQiQGQ.QdQzQnQuR+RSRDR-RdR|RIQsQ:QGR:R+QQQ%Q:PnQ>Q8Q8QQQbQ5R7RfRLQbQOQ^QgR0QGPvQ3RXR(QJQiQ0QESDR~QiQ.R=RmSPSWQOP}RGRBQ}Q3N~PqS2RuQVOeR5R0S?RSQuRdR?R7QEQEOKQLT1RSOyO_RXSZRaP}PlRXRXSUShQ3Q3R5Q8R7SoSNP{OjRpT8SjP{PCS9T>SeQ^PlQkRkRNQiQ%QkRwS9QGPYPvRZR-PlQ+QbQSQdR?QxR(RZRhR:R:Q8QsR7RrR?Q>QVR+S]QuRkQ8PlR7QnQQR(RZQVRGSPScQSQ>RBR=QBQLQ^PePnRNRIR?QVQGRNRkR=R=RGSIRLQ%QxRdR7Q.QuRBQQQsR|RDR+R~RLP{P}S?ScRzQSQ+QiRNR0P{P*PsPePqPCP{Q[QiQ8Q^R:RGQdQ.Q%QXQ[QpQnQ+Q.QSR?R+RGQiQQP{PjQBSDShRBQ3Q@R^RmQ0OoQ^RmQ%PxQ5R:QEPlQ0Q@QpQuQ[QgRSR0QJR=RNQ)P{Q}RIQJPMPVQ[QuQOPvR:RUR+Q)QVRUQgPMQ%Q+Q}Q^PePHQ[R:QQQbQnQ[QxR7QdQGQuQ@QxR(Q>P{P}PYPAPxQOQbQ^QEQ5R(QGQ0Q5QSQSQ:QnQ[PYPCQ)PxQ.PqP8PEPlQEQ.QXQkSPQXP{Q5Q)RSR7QiQsQkQuQ^QJQ@QdQJR(R+RzS/RZS;RrRfQGPOPbR(S;QXP>PbQxR7Q%PjQ^R-Q8Q5Q[RNRhQGPeR#RfQGP>PeQLQkP}P6P{RGR?QgQVRpR7QzQ^RmSZR+QXPqQQRdQ)OtPCQuR2R(R:R0SPSFS;R~RXRpS9R^QbP{QJQbQnQQPvQdRBRuRdRLRIRhSFS-R7S7S4R|RhRNRfS;QQPeRUSFR(QkQdRzScRNQ[R+RhQgQ@RURNRBQbQEQdR=QiQ5R5S(RwRXR7R~RwRIRURZR?RZRNQxRuQQQVQgQpR:R7Q}RGRaRSRBR~S;RGRLR~R|R5QkQzR:R(Q8RDR7R=R?RDRdRQR?RuRaRhRQRkRrR:Q>Q>RUQVQ@QdR0RIRhRNRBRXS;S/RGS(RhR^RURuRkR#QSP{PVQLQpQiQXQ>QgQEQxS/SUS7QxR:SeR^QxQXRQQkP{Q+R-RURBQsRDR+QQQbRhR5QVR(RQR:R(QSR?R:QGQXQ[QVQJQBQVR2RSR5RkS-R7QLR2RGQ%R=QLR0RwQVQ^PnO~RSRuQBQSQ}R#QOR5RmRDQ}QSQiQGQnQ[PCPjQ3QxPlPgQSQzR(R7R+QJQQRkRNQdQGPqQ+R#QgQ.O~POQBQVQGP{QGQgR+RaRkQEPRQ%R#QXPVPCQ:QVR7PROHP{R2QuPHQ5ShS4QgQ:Q^QnQJQ%Q)Q:Q0PsR-RQQsQ+Q@R=Q@PVPgQxR2RfR=R+Q}QiQ8Q+Q[Q@QuR0R#QzQEQ:Q@RDRrQkQ)QORNRpQ>Q+QLR7P{POPsQOPOQ8QxR-R+Q^QER5SPRaR#PqQdRIR+QgP%ORPYRBQsPRQER=RpQxQ^ScSDQxQBQpRzRuQdPqR(RGPxPARhQzQsRIR|QgP3OyS(T6S9R7Q>S7SNR7QEPbQVRfQ^QEQGR|R?Q)QiRXSAR(RXRXRXRdQiQgQkR0QXP,PvR#SAQOOWPxRZR~R5RIQsR2RUR~S-R2R5R^R=QBQXR#RQQbQEQGQgRLR-R(R:Q}R#RwS{R-RDPCP3PlQnSKQQNtOtQ^RDS(S/R0QGR?RhRZRZRkR-Q+Q0QdQbQ0QOQbQSQ5Q.RQSaR7R:R+S7SNQJPJQsR:R(P[OUPYS-T%PbO4P>S?SrQpR0T4TjRBQgQdRpR0PbPgRURrQGQOQsQ>Q3QzRBQxRZS7RNRhRhR^R7R7R:PxQOQVQ>R-RGRLQ%QuRUSmSAR5RLR-S*U[RaQGQ8PgQ%P{QXRDP[PMQ^R~R~QJR+S;S(R+QdRGRuS*R#P[PlQSR7QpRLQnP3PYRISPRSRQQzQzR?RNRQR5Q:Q@Q%QVRIQxQ)PsQGR^RQRNRXR#RQRIS4RNQ+Q5T;RaQ>P_P>Q>QsQ8Q[Q.PYQJR7ShS2RmRIR(T1S{R(PsQJR0Q@P,QSQzR+R:R(RURfSNRQR5S4QiQiSASURIQ0PeQLRSQzPjP}RIQQRBRuRBQ^QuR:RZQkRaPnPnQLR(Q3P}Q0Q@PnPxQdRSRrRhR^Q:QXRGS;S?PsQbQ%QXPxP.Q.R-Q5P_QpQ)QJSeR^QpR(QzQOQLR5QxPgPTRIRGP_PbQ)QSRQRmQER+S(S2R:SNSFRNRNRBQ[QSQ%PxP}QGQEP_Q3R7RDR:QdQ@RdS4RURQRdRGQ)QnQ^Q@Q5QQP[OePRQbRdQkQ.QiSUS?RaRQRGRDR-PlPsQ}R-P[PgQdQgR0R#QOQ%Q^R#R(QbRrRXRLRBQVQnQuQdPqPTPEP[RdQsQpR+QORBP_Q}RQRpRaQxQnQ3RhQXO;OYQ3RBQSQ+P{Q)PxQORSSKS;RNQER7QpR(R^QuPVPYQgRNQ}Q5PqQuSDRaRURkRpRhR+R=Q>QkRGQbPePnQ@QEPVP_QnQ^P}QpRIRQRSR7QzQnR-QuQQQVPsQ5Q@QJPRQLQVP{Q3R#QnRaQ8RwR?RQSDQ3PsQgR(R2QQQ@QbQuQzQnQQR0RDRXS(S9RXQdR#R~RmR-PVQpR0QSQBQdR5QbQkQ^R=RuRBR+R+QkQxRQRNQLPJPjR#RUQ}QsR5RGRdRQRZRURpSrR^QbR#QOPjQkRXP>PCQ)PYQpT4S/QiRGQdQ%QiSFT]S9R~Q^Q)QdRQQsO{QsRrQiQ8Q^RBQxQSQzQsRIRXRZQxR=R-RLRQPvQ@QuRDQnQ:QBQiR-Q^QkS;RNPOQ8T4S~QnPbQXR^RXQGPYQBRNR(QQQOR2RURURaQpR+RfRDQJQzR~QiPvQ.QOQ[PTQ5RGRZS7Q[Q%RNRaT;RzR=R=P_PnQzRDQVPjQxQzQ[QnP{QOQOQQRzRfS;S(RUR^Q[PsQiQnQ}QEQ0QSQ^PvQgRGRZRmRmRkRXRaR2QEQ^R:R?Q3PvQ.R-R2P1PnRDRBQEPlQnRNRSQkQ@RGRzR?QJPsQ@QiQSQJPAQ.RDRBR-QuR(RfR:QSQ)RUT,RaS/Q}RuQbP[QBQ:Q}R5Q)PbQOR+RDS7S4QzQgQ%PjQ%P[P}Q%QLPeQ+R2QQQkRSR?R-PbQGSeUzSPP>QpR(PsQEQuRSR#PAPxQ[Q3PHQ.RBQVQkQzRBSAS2QOPJPMQ8R#R7P}P>QOR#QbQ@RUS-S;QiQiT%S]QxQ3QpR#R:QSQbQEQSQ3Q8R#RQPsRDRQRSR(PxQdRXR(S7RIQGQEPlQiR:R7QXQGR(QdQnRdQ>QLSASeS2RaQdR:R|QkQ)PsQnQ3O~QdR~QsPYQ.R=RzPARSRBQBR-QxQ^RhR7OyOqQBR(Q>QdPqQBRwR~S(QnQ.RrSFRXRGRaR#QSQSQJQ:QBQ8Q0PqQOR=R5RDRNQVQXRdRzQuQ^R?Q[Q[Q}RzQ^PHQ.QVQ:Q3Q8RrS;Q}QQQxS9RLPsQGR7RXQiPYP{QGQuQuQgR:RURUQdQSRNRNR5R5RLQxQgR2PvPAP}Q[R:R(QxQ.Q8R=R(QpQgR-RDRNQxQsQzQzPYP.PbQLR(QLR=QsRrRZQzQ[SIT8Q^PVRQR=QGQkRGQ.PnR5QXO{PCP}Q8Q>RDS-SIT8RLQJRfRwQgR-R-Q3Q^R(R=QuR2RGQ@QbQxR7RGR?R2RzRURBQsR(Q0QSQxQdQJQ>R7QERXR=O_PvRQSPPvO(Q3S4THQsQ+P[Q:QiPTPsQLR:Q}QBQ+Q3QzS*R2QVQbS4S;R(QSQ}R:QiQVP}QBQkQOQ^PvRkR2RQR2QuR:QQQER-RSR+QOQ3QpQVR#QBQkQnQpQsRBRhRDQOQ:RfRGQ3PYR-RQQnQ3PgQ+QJQSQXQ.QsRLRZR~R^QnQJQ>PqQbQiQdQuQkQSPRPeQ3Q0PqPsQuS*QxR7S4S]QiQ)QVQxRZQOQ[QgQpRdQdPRPJR-R#Q@QBRBRfRaRSR7QzQdQ}Q5QGRLQxQ0Q}TCR(QQR5R-QbQ8QzSmQVQdRXR#QiPvPxRuSIRZPqR0RUQnQGQSQpQuQ^RdS4RSQnPgQpS(R7Q3PeQLR0RQRdR^S?RrRNQxR#RpR?QiQ)R~SAQ:OjQ0QzPnQ>QGQ^R5RpRBSmRrRUR5Q0QSRDS{RuQbPsR+R(QGQOP}S;SIRIQ5Q}SIRQRaRUS-RmRLS/RfR=R2QuQsQOQkQ%QXQsR+RrS4S-RNRLR(QpR-R?QBR5RrQnQVQ0QOPqQdQ^QGRpR^R(R-R|RZRzRUQ>QVR=QpRDRLQOPsQdR5QJQQQSRBS*S9RXQ)QzRXQGPvRfRLQsQ0QEQ.QpQOP,PYPqQLSIU5TARmRXQkQpRIRNR2QVRIRzQuQ5PePeQOQEQbQiR^S4S2RQR#RDRdQgPqQ:QSQJQ.Q0R+QJQ>Q5Q5Q}R0QbQzR~T*ScQgQ>QEPjPvQbPjPYPnPjP[Q8QbQ^Q3R:R~RGQgQ:Q>QuRNQ@PvQSRQPJP_R~QsPHO{PjRSQ^Q^RBSIS{RXR^S?R?QuQ3PlPsQ@Q%Q@QiR7QbRZRkR+R2RQR0RuRaQxQ>PlQ)PvQ>P_PHP{P>PTR5RrRuQbQ>Q}QuR(QbQ:R0Q+PMQ8R#Q)O{QER2QgQ^QJQQQpSDS-RGR5Q[Q@R2R~RBQ)Q.R:QpPvPAPnQ>PHQQSKT4RDPbQgRkQkPjQgQbR?QXP_Q[QGQuPEOyQzR^S-RSRXS*RSQXQSQsRpQdP.POQgRzR7P{Q.R?RrQkPvR=RdR+RBR^RZR0QEPRQ+RuR0PYOtPjQ:PYPqP{QJQ5QER2S-RNQ5QGRuSIRuRUR-QGQLRDQuQ%PeR+RNQzRBRLR:RGQER7S{RfQEQVQQQER#PqQ:SKRUPxPYR#S?RmR+PeQuS7S?R2R7RZQiQ3Q@QiR?RuRSRZQxR?PsQ5QERZRfQ:R5SKSKR2P6Q8RUQVP%P*RZScQ^PAQLRuRZR#R7S-R^R:R^SNRmQ>Q>Q)POQiQLP_Q+RXRmRBQnQ8R2RwRLQSQ>Q:RmR+QJQzQ8R#Q3P,PeRpRwRDQ}QpRuSARzR+R?R-RDQzRkSAQpPgPJQsS;R(PTQ8S?RaPbPnRBR~Q0PER=RmR(P[P_QEQbQXQnR-R7QOQkQXR=QpQSR+RBRNR7R-P}PgQERkR:Q3PYQVQsQkQpQzRdR^R7R+QVQSRaR#Q.QOQ}Q+PsQSR-RIQOQgRLR:RQQSQkR7Q.QEQkS7QpQ>Q:R#RXQ^P_P}QkR5QSQ+QzRLRSRXQsQ[QgRdQdPvQ5QuQsPxPxQsR#QxQ^R5RkR2R0QuR2QxPYPEQkS-PxN|PCRfSKR=PgPERGS-Q[QBR:RfRQQkQ3R0RpQ)OqPsRkRhQxQdRDR0R+QSQbRUR?RZS*RwRDRzTvR2PjQxR0Q@PxQOR=Q}QLQERBR^RZR7R5RmSmQdPCRQR^QdP_QJQiRSR(QVQbR:RIQ%PgQdT4SPR2R-RGRmR5Q:PgPeQ@QQQ:Q>QLRLQBQ@QsQbRkRXRNSASAQuQbQkQ.QEPeQ)SFS(RNQsQ0Q.Q8R0SKRmO9Q5SUSyQnQ5R(PeQ8Q^PEPRRfQ}P}QEQuR5RSR+R#QpRSRmRXR(QXQ%QiRGQ:PjR+RDR7RSR0R2S2R=RhRGRGR(Q)O{QBR?QzPCPTPlQ>R(Q:PbR=ScRpQSQiRSRaRuPlP{QQRNQ[P_P}QSR7R-QVQ[RUQsQdQVQsT4RhQXR5QLQ3PEPTQ>R5Q>PgR=RuRBRNRGR#RpRfR5R^RuRaQ[PvQ^RBQxPvPjQ^RLRBR^R~RuRNR-RNS(SeRpQBQVS(P}POQQPgPjRNRdQuR~S9R2QxRaRGQLQSRhR?Q[QJPjQsRNQnPJR0S{S{RSRLRwSrRaPVPlSWTbQuQ.R-SNRZPVO{QnR|RhPsR-S9RUShRBQER0SDRIQXQpR7QzQsQuQXRXRNP{QsRIS(R0P}RuSFR|SDQzRfR2QpQXQGQBQ[QsQnQsR7RLRGQ}POQzS9THQVO~Q:R:SRRGQSPHQ%RhRUQiPnQ:Q[RURXRaS9S*RNRIRBR=QuRQR7P}Q3R(PgOcQ0Q^QOPsPEQVRDScRZRdSPR-QQQ>RGQVQVPqPVQEQ.P}QgS7RrQXP>QnSKSoSIQuQ[QxRSQVPlP_QSQ:PRQSQuQxQ@Q8QsQ}R-R~RmQ}R=R?QpQXQVQpQ^QbQ)Q0Q5QQQdQ.QLQ+QEQ^R+QkQ5QQQ^QzQpQ3Q:Q@Q[QkPsPqQ}RQR?Q>P{Q[RdR+QOR(QuPqPlQ.Q8PsPeQ3P}PlR0R~R:Q[PnQSQdQ%PeQ0RQQpP%P1QJQbQ0PlQ)PePxRGRQQLPEQ%QBQQQ%P_PqPxQ5QOP}PePxPqPlQ+R2Q}PvPqQ}S/RwQ5QJR(QzQ:P_Q5QLQBPjPlQGQnQxRwQXRGRuRrQOQ+QLR#R#Q%P>QBQXP_PvQLQzR=R2RQRGR(RIRDRGR0R7R^RBQ>PqQ^R+RBQnR(R?RZQsQXRNSDS7R7R2R=R-R|R|Q>Q:RUR:Q@Q}Q}QSR-PxR~TbS4QER5ScSKQuQ0QpS-QxQBPjR~TOQpO~NaPlR=S-R+Q8RfR|RGQ}R7RDSmRGQSRhQ+PjRURBRNR+RGR:S?U,RLQzRrR:R2R(QkR#QkQGQpRBR:R+R5RIQkR-R:R7RzRXR^R7RQR|RBR(R5RIR:R-QgQiRQR^RaRLRXRfRaR:R=R5R+R7RZQuQ8QGQLQbQ5Q}RNR=R0RDS?S(QbRkSKSARpR5RBRzSKR0QiRDRIQ@Q>QsRLRLRBS-S?R|RkSRS4Q[QERSR+Q8QJQdQbQ:Q.PjQ5QGQ^Q}Q3RpR~S?S-QGQ^R0QdRBQuQLP{Q5R7Q^PlQ:RIRSR7RQRhRUR0QuQSQ>QSQ5Q.Q^QSQOPgPqQXR-QzQbQpQuRLR^R?R2QLP>QXR-QLQ%PqQ^Q>P8P;Q@R0RSQOQLSZRzRdQXR0RBPRP>QJQ5QEPMPTP}Q}QzR~RIQdR(RhRhRGR2Q@QbQLQGQbQ[Q)PJQQR7Q^Q3Q8Q0QQQ^QbQOQzRGRISFRXQ8PMPgPOP{Q)QXQJQ^QiQdQGQ@R=Q}Q>R(R~R-Q%PnQ5Q.Q:POP6Q5R7QsQsQpQXRUR0Q@QsR(RNRGR0RDR:QXQgQ8PvQJRQP[P{QsQ^QpQXQXS/R5Q0RdRBQ^PxPePnQJQ3PqP}QgR^RLRLR=RDRLQgP}RLR^RuR0RDRUQ}QdPvQ@QSQ)PgQ^RuRuR-QpR5R(Q[QzR2QxQnQBR+R(Q^QEOvOhPlQdQxQxQuR7R(RkS/RQQiQGQsQ[RaSKQ}Q8QgR#Q[PCQBQ@R#S(R?R:RdS/S9R2PvQ.QzQ3P}R2R-Q:QbRXQbQOQgQuS7ScStSURUQQR?SFQEPnR(S7RIQ%Q5R#QzQ[QERdRdR0R2SISeSPRQQ0Q8QsQxQuR7RBR0QBQ}Q)Q.QnQ.QxRhRXQkQgS2SNQVQ^R2R-QGQgQ^QGQgRGR|T,SKRIRpRrR=Q>QSR7SNS9QEP3PVP}QGQpQXQnQiQVQ^RXQzQiS(SKRzR:PAQ:QQQ0Q8Q%QuR7R?RdQ@QnR2SIRwR(RNRZRkR0QBQVP{Q8RGQuQ+PeQLQXRXRQQiQ5R(S(RwRdR(QEP}RBRmQdQBRzQ%OqQ}SPP;NSR=TKRrQBQ}PvQiSAPnQQRdQOPJPJPYQ[R~PMO]Q^T/RIP{RGSPRBRISKS]R?RfRSPjOURLT8R#P_PjRfRmQSR-RUR-R#SWRmQ^PlQiQbQ%QOPbO{P_RSQQP_PEPjQiR|R~SASARuR2QGRuT*RUQ.PMQQR^RhRURBQ3POPERGSmRNQOQdSFS4Q[Q0O~QQQ+P>PgPqQsQJPRRfRBRLRQR?QxR+R+R7RpRuRUQ8PnP_RIQuPMPvRIRZR=Q@QuRIRkRDQxS2S]RQPMOFP%QJQpPAQ>QkQuQxRDSUR~QJQuRBRUR-PeQpRmRrQ3PCQ:PnQ3QLQ8Q0QzRDSPQVQdR=S?RwQ[QQR?QzQnRIQ0OePCQBQ0QnQdR5RIRBR+RkRXQ@R0RrS*R:QQRUQzRQPOQnRZQ)PRPjQkS2R0S7RzQbQ%R(SRR|Q[P>PVR#QbPgQ3Q:QkR7RDQbQ}R|R#R5R?RSQsPOP.PeQ)QGPvQ)Q%Q3RNRfR+QSRLSDRaS-SFQzQ:QOQOQBQLQpQ8Q)QBQ}QbQ8QGRdRuRdRSRZR7QQQVRwRDRZPVP6QVPYQ8P}QnRdR+RQSUSPSwSKRzS?QuQLQVPgP{Q@QOPgPeQ%QXQXQVQnRrRkR+Q5R?SURZQzPvQQPlQ+Q@PlQGRQRfRfQnQkRkSFS9RBRpS-RzQiQzRuQiPTPxRaR2Q[P{P}RdRUQ.QOT*TqRmQJS;RrRSQQS-QzP,QBQ}R2RBQpQnQzR:R:QuQpRQRLS?RBQOR0Q^Q@QgQiQLQLQSR(QzRaR^QpR2RGToSFR(QpQEPlQSQ5Q.QdRQR(QJQ:Q}RdR0R=S]S-RfRBQkQ^RfSIR?PvOtQ+Q}QpQzQJQEQiQpRhS7R~T>T}TjQGQxR^QdRXR7RhQdPCQpRIR7S2QLQ0RkS7RkRQRhS(QVR-QnQ+Q^R+RBQVPxQzQnQ}Q@RmRpQ@Q}S~SAQnQuR^QzQdQ3P%PsQ}QXQ%QnRBRBRZQnRwRSQkP{R(RwR+PJOcPgQ8Q5Q:QkQ)PqPjQ0RDRLR2QXR?Q+P_QERkQJQpQnO{PCR:R5QLQ[QOQsQ[QzQBQ}Q^Q[R5QVR:R|QuPxQ%PAPePgQJR(Q>Q5TKR+P{R|QbNIP8SZS]SmS;QXQSRDR5QOQGP}Q3R=S;QkQ@Q8R5RQR5QkQ3QXQ3Q%QSQOQnR0QgQSQkR2R+R(QxQgQ}R5RNR(RLQ}QxQ:Q%Q}R#QsQ3PjQVR0QbQnR+QVQ[SAScRDPnR?T;R=PbOvQ)RBQkPlPgQVRkQGR(S7RpQdQdRISKQdQ[QOQuRLQJQ@P_QSRQR=QGQJR0S;Q0Q%ScU5QnPlP>QBR#R+RDQ}QVPxPnQgQpQpQJQBQQRZRfQpRhScQnQGQkQpQkR2RfR7QuQXQVQpR7QxQiPxRNSIS]S4QSQ0QzR7POPVQERuQzPqPeQLRGRdRhRXS(R~RpQES7R-QEQpQ3QOQLQnR-R(QiRQRQS7S7QsRQQiQuSDRfR(QgRdR#Q@PeP[QkQLO{OjQdQnQJQpR?R0QdR+QXQsRIR^R#QSPlQGQ}QOPHP>Q^RdRLQVQdR-T/StR~R5Q>RQQ^Q%RkR=QzQOQ3PsPHPvQ%QSR?Q[RLSIRBQ>R-RaR#PTPRQ@QnPsQJR-RNRXR7PjQ:R|R|R:QiRfS7S;QLQ5R#R0QXQ%QVQzQXPsQVR^R=QdR7RUR#R:RGRkQuQ[PHPeR-RLQXQ)Q8QzRXQsQ3QVR#R7QzQQRIQJQzRwR#P[Q:QLQ3P%Q:QGQ)R7RURmRfQJR+T>RhQzQ+PjQnPYP_PgP{PMQQQiQJPvQBPRQGRNPlPsSmSWQuRQP}QQQdRpQQQiR+QORIQ^QiQbR?RuRZQzR~R|RBRIR:RNQJPJPvQ%Q>QOPxQxR2RaRNR^RhRfS-RhQnRIQnQ[RLQzQ8PgQXR5R5Q5PVQLRSR(RfS7RUQOQOR:SAQ}P}Q@Q>QsQkQdQdQxR0QxRIQxQkR(RkSAS(R5Q0Q3PlQ}P{Q8Q:QJQLQLQOQdQEQ%QEQpR=RSR#RGSAR7Q5P}Q+Q>P}Q+R5RfR0QJQXQpQzR(QnRpRLR0R?SRRaPqP_QnR7QiPxQbSWRdQLQ:RLS/S*RdRaRuS;QxRZR#P[PbQ>S-RLPMQ>QuQzQsR+QxR#R#R2QgS-S/R-QsR#Q^S7Q}PsPYPRPYQgRwQ[PxR7S9RuR-RIQVQdRaQSQkSZRZPYO_RIS(RIQ%QBSFRrQuQuRDRUQXQSR0SPU%PjN4O4RpS/P}Q3Q[SUS?RNR#S*R|R5R-Q}PgR2SoR~Q3Q5R:QuQBPvQ:Q@R2R7QVQbR^QsRXSWRdQxQ5QSR#SrRXQpRUR?RSR:Q^QiQ}R?R2QiRuRQQgR:R-QbQdQpQxPYPOP{QnR0QVP}QxRkR0R+QJQbR?QEPgPlQpR5Q0POPbQbR+Q8Q8QiQdQOR7QzQnQSS2SyQnO~PAR:QbPeQkRLR|QiRGS;RXQ:Q}QiQbQEPOQVS?S(Q8PJR7S-PsPvP{QuRGQpQGR=T*T6QpRrSjS-RDR2QGR=R|R:R2R2Q^QOS4R7QLQiQkQLQiR7QVR-R#QVPqQdQxQSQQQpR-Q.QERhRZQ@Q+Q@QBPMP;RdRkQJP8POQ:QXR-Q5O~PvP}Q0PVPbR=SAQzQQQSR+RBR2Q^Q:QOQEP}P;PYQiQuQLP1Q:RLRUQOS/UESWPnRuRzSNQLNfOqQuRuQbPlQ.R:SoR+QQQVRmS*QVPEQJRfRDQ+P_QpQVPHPCQpQ>PYQ)Q@Q@R#PlPnRSRrQ0PRR(RNRrQLP;QSS?R^Q@Q}Q}Q[QxR0RNRuS9RSPeQBQ^R-RNQpPMQ)S-S*QXPAQnQSQBQ[Q^RQSKR5POQ3RLQdPvOqQBRpQSPqRSRuQOPvRpS4QpR#RkSwR|QQQpS4R?Q3Q5QLR+Q}QVQ5Q5QxQJR#RBRGRIR5QxR-RDRBR(QnQBPOPgQSQxQ.QpQ}R0R5RLRQR=R5RaS7RNQbQsQ%PeQ.Q^Q}Q^QGPxQzSDR+QuRQQbOqR=T1RQQ>Q0RmQdOyP}RGR-PsQVS2QkR2QpRIRmRzRLR=R^R=Q}R?QxPVQJQnR(R#QbRIR-R5Q}QdR:R=RXRkQbQxR5QgQ%Q)QXQOQ.PvQ+QpRBQ@QER^RrR-QBQnQbQgQ[QgRDR=Q)Q+QLQ3P[Q@QnR?RhRBQkRuS;Q^Q8QxR+QBPVPnQ[Q[QSQsR-QXR5QdQLR7S9TKSrQpQxR?QVRDR#QiQ>QBPJP[Q@QLR2QXR+RkRQR7RXRdRUR?Q5R(RkPOP>Q:Q)PgQOQuR2QXRBR|R2QbR(RIR^S-RaRpQnPnP}Q}R7QuQ>Q0RXRQQLPjQ3R?S7SPRIR2RdR:QLPEPeQJQsQXP_QiR^RNQ>Q@R?QBPlSFS9S*QSR+RXQ[QdQ.PRQ8QdQpQuQzQuR+S7RZQ}R?RaS*RmRUR^R+Q)QJR^QQOtP_RQRpR2Q^QbQnRXRLQsQsR:'),
    b = read('PsQsS/RuR:QuSUT/S*PEP%QpR+P,OHQ%RGQkQ.QbRZR^Q[QLQ[Q[QQQkR+RzR5QnQnQ^Q%QLPsQGR7R=R(Q}RLRdSIR|R^S4R~S(RdQ5QXQsQkQSP{QXQJPjQBS;R=QSQuRLRdRQRfSaRSP}QgRDS/RZR:P{P*NKPxT,T6P>NfR7TORhO]PlT,SrQ3PASUT,QbOPQOS*S(PYPOQnRZRZR#SWS{RQP[QkR|RuQnQuR(QnPRQ+R+Q[QBQ3Q}RNR?QiR2QiR+R^RUPTP3R0RQQnQLQpRQRdRXRhQiRXQxR(RIS7SFR5QiQ)R:RdRaQOSURfQOR?RrS4QnQ0PAS*UzS;NhNXRZUJRfPYNaOmS/S]S4QdR-QuQ0T*S7P8POQuSKSIR#Q:QGQ%Q0RGRuP{ORPgT/T{R:O{QGSaT4R(PvQXRXS7R#Q0R+QxR2RZS(QbQGRmSUT,S7RaR?RwRzR2Q}P_QuS/T%P;O*Q.RSRaQzQEQ^RST*S-RmSyTCRpQXOeQ:UCS-Q:PxRUShQgPTP8SISrQkRSTASWQ8QXSPSeQiQLQXQxS(RQQ8Q+R^RuQgQ>Q:QpS4SrR-PqRwRrQ:PgPgPnQ:QVQxQbR5R+QJQBR?RLQxQpRBR^RURZQJQ@R#QzQBQ+Q}RSQpQBP{QBRQQgRfRBR:RURkR=QJQ3RwR^P.PbP{RNSjPeP,POS~RdQ5Q.S?SRQ^PvRmToRfNpO/R:RQP8O6OtS/RkPYQ:RfSRRDQpRQSRS7QzQdRDQ}PxQiQ[QGPgPHQJQxQiPjQQRBRNQXPnQ:QLRrSZPbP%OhP}R#Q5Q.PlQ)Q>Q:RdR2QSQzS4RdRaRdRBQOQbQJQVR:RwR-PlPCOPP_SIRrP8PjTeTvQxP3P;RLRGO/P,SaR=OFNZQ^SUQ}PHQ5S;TYS*R5RIR~RdPxPgPbP{P6OtPVQGQ>P8PgQQQ:QLQBR2SNS9R:RNRSQzQ^P}P{P[PePOQgR=QxP{QgRZRhQpQgSUSDR-Q0PvQsQiPvO]P1QdQuQBQLRNS-S/R^S/O9PlU5U>QzNUQ8T}S9MiNNQ^SRQOPVSWTAR#R2QORmS*Q%P3Q>S7S(Q)QiR(QLPVPOR5R5QnQuQ[QzS?S(R^RNQsR5R+QkR?Q}QnQJQOR-QxQXQSR:RfRwSPRdRNSPSmRZR7QuQVPlQxR0Q3QuR=R-P{Q0Q^QgQsS;T,SmS7R~RSQJN|OoScT4PRNrQ@T6RfOHO9QuT_R+PJTlUgRSPgQ:RXQuPbPYRZRmPxPqRmR:QdPxQ[S9SoR^R|SmSrS2QQPeQQRIR2QEPCQ8QxRSRGQxRGR~S~SRRkRwScShRNQ[QgR7RSQpQJQ}R:R^QgQORhR0Q>QLRpTFS{RpR=RaSFR?QQQ:Q0OjOjS?VuRUO1QsT;SKPePvS{UdRQQ%T1UJRLO-P>RpR5PVP3RXTASNQSQnSoSUQzQ8R#S;RpQiQBR(RZQpPAPHPlR+R|RNQ8QLRGS*SrS9RDR?SrS]QuQ[R7QkQ^Q.POQ3R?RXRIRGSNRSQ0Q@R=RdR-QsRhR5Q:QkQ}Q0P8QBQgRDP*PVULUuQOOFR(TFQzQ+QBQdS7ShQ0RBTgS2OtOhSASZSoQdQ^S4SDR?S9R~PeOYQOScR=PCPTRLSKQgPvQxRuRuRZR+RXSDR|QsPbQ%S{SZPlPqR7RdQQPjQXRZRrR=R-R=R:RrS(Q[OhQ3RGPqQ0QEQnRfQ5PjQ.PlPxSKT4SZQzOHQ)V+U[P*MnPYSyR~PvPnQ>Q:P8R(T,R#PvQ.S*R~QSPJQGSFRmQLPbQnRIQdP3PYQiR2QOQ5RZSKRkS~R5Q8RISjRGOoPxQgR-RQSIQBP}RrRGQzQbRIRaS9RmSmR?QQQuQ+Q+RDR^P.Q.RGSFRdQ^P{QbT1S(QJQ0QpS(T>Q}PANtQdT;R?NyOvToTMQ+OKQVTKQzOWQxSrSwQ%OPQ[S?QpPlPbR~SNQnQdQuS?SWQbQ+P;Q:S2R^Q8O~P{RzSKR?O~Q%R^RLR0R:RDRGQ}Q8PYSATqR(P%P3R:RuRQPOO{RdS;RaQSQSRUS]RNQ3QxS{RkPjQsRhR2QVQzSNSjQdMkP6WDW9ORMpRaVXRaOoP_QiR?PgPJT>T}QVNKP>UCTAQ)P>R2UiU,QgR-R|S9P}PlRDRkQ[QGP}R+RwR+Q3Q[RSRIRZR5R^S?SPRmRIQgQiQiQJR?RBQXPYPVQ.RZQ)Q:R~SIRGPHQQTvS4PgPeRaT;RUQ0OjQ+RzR2QERrR7RDPJQ)V0SZP;PsT]T6Q5O?OoS(S*OvP;RDQgP_QiS9R#P{RkT]TvQXNKP*ToTxQ[OUP6PxQpPqOyQ>QkQBQXQpRGR-QEQQQkR:Q>Q@QuR?P}PCOUQkQxP_QQRpQpQ>QnS2TTT*Q@PMR^S;Q5O?P6Q}PMPgPbPVQVQgQdQER+SeR|PeNKQBV.TOO1MNR7U3QuMQOHR|RSRQP%QsSAQSOFQST*RdOYOYRzTCRXPRP6PnQGQ:QEQ)PqP_PqP_Q^RpQuP%PCR#S7RBP.O{Q@QbP{Q)PbR5S?R5QLRkS-RBRUQ>Q.RIS7R:PePTQ5QdQ.Q.P{QQPlPqP_RNSjSAQbQpR^RLQ@QuQ:P8N4PsUnTxO;OAS-U>S?P.Q@SwRdQnRITOR~O{OWQ^R^RDOmOHQ3SWSKQbR7RdQdQ%QEQiQpQsQ+PxQzRBPTPAQJQ8PsQVRpS]SPRSRXR=RBQnQXR0R-QQP{R2RGQbR+R~RNQBQ:RwR|R#QQQdRaS2SyQiPVOoQBSyS*P;OyS7TWO;O*PqStU%QpPMSNU:RdOcO]S(T*QiP*QuUxT;PRPgRdSmRBQJSDTbSRQBQkRdS9Q@P8PqR-RZP{PYQuRzS7RGQSR#S4RzQLR(SURpR0RLRZR~RuQkQxRzSDS-RrSNSURuR=RGS7SZSNRzRDRNRaR5QBQGQdRBRpRNRaRmRdSwTtSRQdOKQJTtT,QpO~RhTeS2Q@OtRGS~RQS-SySWRLR2R|S*SZQSR?StSRQnPgQnRrR0R#Q:Q%R5RZQiQ[QgR~R^R5RkR(Q[R7R5QSPvQ>QkQdR+R7QgRDS4RIR-RpS?RGQ[R?R=RSRfRpP{OPPvRIR~QzO~QiS2T6RZR2S4SASeQGPnS*PjODS/TvQuNaOvSNSwQnPeR?SPS7QLSKTvSIO6OHQkS4RLOFP_QuQbRSRaRwR7R7SmS4RNQxR#RkQiQLS*SDP}O(PjR~RIQQP1QuS?RUQiRmSIQzQiRXRSRfRmQJP{R5Q}PTPxQgQbQdQpRhR#Q}QXR+SKPsQ8PqR(RDQEQVQ+PsPxO9PeR=R|P1NyTvTvQ^NfOWRQT*R^OvQ0RSR5PHPnQkPqP[QGRURpQxR(R|RIQ3QQRaQdPRQ%QOR=PjPRQ3RZRLPgP[R-RfRXRIRaRaR2RLRNQpPYQ)Q>QiQiQ^PqQ5QLQgQ%Q[RUQzPqRzSZPlPVRBRBQdQ5Q>Q)RIRUQVQbRmRSP_QbQBT6U3S(ORP}TAT/O{N9PjRkPYOUQpS]QXO~QxS/RaOcQ%U)THR+R0Q+PjQ^Q.PsP{PxQ3Q0QSR2QBQsR+QzR+QOQJQ[R-RfQGPVP>QiQzP*P8Q>Q[QQQpQzRaRrR(QQQgS2RzQiPHQ:S9S7P_OqQ0QiQnP}Q3R?RmQuP1RISwRZPRMVQ+VBToO;N7R:S]PANDQET/RdPAR0U3T4Q8QBS4T1Q}OmP*RkRpP.POQ}RUPeOYO]RfShR-Q3R2S4RBQJQiQdQpQ:QuRZR|RNQLQSRLR|R0R#RwS(RmRaR5R=S/RIQ)Q8Q>R2R+Q.PbQ%QbQuP}QSR5R+Q:Q@RpShS7QSQ3R(RQOPNGT*W?ShNwRaVaVIQdN4Q%T*R(PlRXU)S-PAOFS/SDP.OvQLSWRXPqQGS(T*RBQERaRfR=RSQxRIQuQBQGR?RkPlPsRZSARQR+QuQuQ>RmT>SRQ+PMR~ScSNQdP,R(TbTbR#QiRzSWRwRmRaSwT]QnOFQ.ScU1T4Q5Q0RQSIS-QEO*QGTbTHP_PeS~T8RfPVPsTqSROoOyTqU%P_NGQgTKRhP_PjR=SNS9RwSaT8SPPsR-RmRURIPnPlR2SARUQ3RhSFQSQpRkSWRrRISoT]QxQ.QbRDQsQ8QXR(RDRSSAS]RIQxS?S?RfRBRDR7RXRfR+QSQ[QkQ5Q+Q@QgQ}Q^RdRpPxR5TKT8SoP}QOR=RwQxP[QXPlPqRZTTTWR+Q8RBSjR0POPeRdT4SZR0Q^Q[QxQ3O~P%PHQBQsR=S7S7R|R:R-S;S~RhPVO]QxS~ScQVPgQnRkRBQ8Q[R=R(R=S4T/S?QsQ[QuRDQiQLQnQdQzQ%Q[Q)P1Q%R?RfR^R7RzTASwQ[OULORzWfTYN4MEShUsR2NwNhR-SePnQ3TTUQR7O{QVRBQzORP%QERuP{PHRfSAQbPxPqQVQgP{QnT8S]P}PeS;R~P1OMO{Q>QbRSR:RSS7R?PgPqRrR0Q)Q}S(RQR#R=QJP}Q)P.PJPgR5R=S;RuRIR+QgQVR0S]QQOHQ^U@S~QgO{N7OAR|V2RQN7OWTlUYR0O?P8RkRNQkRdS9RZQGQ>S-R|P8ORR(T/SrQ[P}S4TCRLOPPeSwT/PvQpRdSAR7PJPHQ>R0QXQGS(T6RwQ[R2S~SNPlQQR|SDQ}Q:QnQXQ>PqP{R-RQQ}RSRSRhRLR^R#QiR?QnQ8QORXRDQ.PqR#S?S*QbP,PTSNVQTMOmPsTWTRR5O6R?SjR+Q+QJSwR|O]OAR#SRRIP{RhSyT%R-P{S?S7PYOMP3Q[SUQkPeQBRuRhR:QXR:S2SNRpRXRkR0QsQJQ[R-QsPvPVR(RpR=QiQBQdQzRQRDR(S;SoRLR+Q^QuQuQiQ8Q+QORIQsQkQdRkRXR7S(SIPgN+QgVGTFO6OPSKTTQ+N2QLS/QVP8R7T4RIPqP}SFT8SwOHNkR7SPRQQ5QXR#R-Q:P,R#RUQgR:RwR|S2S2QJQEQ[Q8PqP;Q+RZRkQXQbQQQ^QgR=QnQXRfSwRrR2RNR^RrQbQVP_P.PYRNRNQ>QgRZR7QXQgRzS-S(R2QnTASoQuO*M|S4UQPeM7OcTKT%PjPTS/THR0Q)R~U.R~PAQ:S2RZPYNfPMSUSRQ[QBRZS/RSQ^Q0Q>RURpQxRDSrRaOoOtQQRLQ)P%OtRhSjR=QdQJRDQxQ:SAU)SKQBPvR#Q:QnQuPqP*QuR-Q5QGRBS(S/S]QxR=R+QSR(QuR:RDQ@QiRBPHO*PqSaSrQ0OhQzTOS/P.OeRmTqRhP;QnS9Q>P>PvQiTAQQPHS*SaRmQSPePsQnRwSFRXQ0POQ^S;SNQJPJQ8SjSmQ)P;QpT]SwRLRmRdR7P_PHS/S2Q0PVQLRzRGPgQLQpRzSKQzQiR+RpRzQgQER0RIQsP[Q5S(SNQxQdQxSKS2QkP,QzU:S(OFMITgWNQkMuNkSyT]PvPvRmT6S-OvQOScRGQ>PnRmS?QsPCQ^S*RIP;P>P{QnQnQ[QVQzSRRdQ@Q>RkSUQ0Q@R^S(Q}PgQbSRR7P}PxR7S4S-RaR(RSS/S;Q[Q+QsRLR7QsP{QbQdPTQ)Q3QdR+RUS2RhTOU3THRNQ[PqPsQ@RaTOPgO6Q.T6TCPRP8RZSKR=Q%RQTHS{QkQdR(R5QLPxPqRBR0QGPxQGR=Q0PeQGRmQgR-R2R|RrQXQSQzQpPgP}PxR#QgQSQOR#R0QgQsR2RdR7Q>QiS4RUQdQ0QLQ3Q5Q)PsQgQGPsQ+R?R2R+RuSeRLQbR2ShSRR(QuRpR=PJN|PgU.S9O/O_T1TeR5OvQOTvT1QgRDTAS7PHOPQERzR?OYO4QER0Q5PJR=SIR(QiQkR+RSQJQuR|RzOtOmRdQkQ5PeQ^RzRmR(R#RdRSRQRLRLR5RBQxQgR0QsPjQ@PxQ.Q@QSQ[R+RZRfR^S(QxQxSDRrR-QOP[Q3Q%PgQpRhR+QpOjPsV@VkQpO(PnTlScPYO1Q3RmQQQ+RZSNQbP3QQR^RBQuPxQsSUS;RIR:S7RNQOQbQbQdQXPOOqQSRmR^PsPxRfS;R#R5RNRzSNRQR#RXR#PsPRRuStQuQ+QxSFSFRIR+Q^Q0RBSDR(Q0PqPHR0TMSIQ)R-RBPMQBQ}RUS?ToTRRdOmPJU5W9QxM7O;U}ShOvO1Q^T*Q[PsRmU>RwO?PTT,U%RpOtPYR?P{OyQzT1R5PjPvR#T;S(P>Q%SjU>R0PHRQSyS(PvPeRhRuQdPEPqS7SPQbQERNS7RaRmSNSISRRpRBRDQsQ3P{Q@Q^Q[PgPxQBQ%PVR2RzQsPRRZT6RURDRXQgP{PARwSjPsNrPlT>S4PMQ5S9SeRUR-T/TtRuOjQxULSjP{QER+QsQSPnPTQSR#P{PnR0RkR=QxR-RNRZR?Q%QdRGQLP>S4SZQnPMPgQ)QxRhR+QzRQS4SAR~QxQ[QQQxQ8PCP*PbR?QbQ^QEQxQiPgPCQgShRuR:SPShS(RLQ8Q^QOORM7P}WfTWNBO*S]U,QnODPeS~SrQpRZStRQOMOqR0RpP{N~PqRpRzQ)PAQpRzQGP.PlR~SrR+PsQSQuQ[PgPMQ3R7R=R#R#RBSZS/QzQJQdQQQgQGQJPnQ>R-PxOcP_QuQzQ+QBRXRQRaQJQ@R=R-QbQVRXR(Q5QBQXRDR0R2Q}S(NBOtUlUsQBMuQ.TlSRPeN|QsT4QGOtQdS4R+NXOyRQSIRZQ8RQRwR=RaRfRpR5PeQ)QQRSQOO{Q@RZR+Q[Q)Q>RhSDRDPHQ8R?QOQdQsQ)QiRrPEPYQ}RNR2QGQbPjQOSZRXQLQ}RfQ[P{PlQSR=R(Q@Q3PJQSR+RXR^R7RGScShPsP8S9T{R:PAQxS?S;P,PCT4TMR?PqRXU,SKQ%Q:RXS]QLODPHRURBN]O6QXT*R^P6O_Q+SIRLQ8QXS(T/SrRZSKSWRrR5P}QgR:Q+QQR+QxR+QgQdRaS]RuRdR5S2SPR^R5QSQkR0Q3O~Q)RBQ@QJR?S/R~RNRzSRSrS?QzS(TAS4QOPOQER=PgOqP8R~SDQ>Q@QuRUR-Q@QzU8ULRdPvRuR+PjPVPAQ^QEPqS-T6RzR-R7R5Q@RIShS;RkQ^R?RfRNQGPsPHQLRmR(Q@RGS*RfSjSUR|RSRNQ}S/R|QiPxQ0QSQXPvPjQERDS2RwRZQxQbQQS*S4R~QXR=S7QnQQRIRpQsPVNIOvVXVaOUNaTtVaRmN|OtSKSrRGPxS4TOQdP>OmR-RBPePERkT6SRQER(ShSAQ8O{Q@RdRIQ5PnR(S-R(QpQgR(QgRUS4RBQLRrT1S/PYO~QkS4QXOvS;S9QJQ0RUSFRzS-RuS2SaR5R#SUS4QgQ%Q3QkSFShR2PCR2SrR~QpPlP_THTtRzPbQpTlR=P.PRR=QpP1POR5SUSUQ@PVQ8S*R~R=PbR?TjTKQuPbQnRNQQP*PTR=RBQSQ@R(Q}Q^QGQVRSQxQpRfSaSrQdP[Q.QgQSPsQOQ[QpQBPsPnQpR-QVQiR0S4RUQdR(RwR(Q>QLQ:QSQQQXQ}ScSDQ^Q%RrTeU8RSOjNyRNV7RuOqP{RdRdRBPxR?SARXQLRmUnU)OhO(SDTCQVP;P*P_QnR5Q%QdRfPHO{R~TKS9Q:QJR2SaRGPRPERLQ}PAOvR-R7Q@Q%QLRXRZRNR=QpQ.QdPnRQU,R:NhO~RDQ@OyO?Q)ToTFPvPlQ>RuT*QxOjU8T{PAM|S/VGScNGLdP1VSTbNkP,T}U[RBQbRfTYRkPRR(U,R5O_PlTlUTPnO/PqRQStPvNkQJUzToOHOWRpTASRQBPVR2RGR7QOQOQSR-S(RhR~RLRaRGS;QdQpRUR-PlPqQpRwQnQ%PgQgRuR=QkRDRNR-R7R-R|RkQ%PEQGSeR5Q5PnRDU%RwOvNIPOTKSoOmOhT{X?Q%MEP;TMSFP1Q[U5T>OqO/QuSjQ@OyQ3SjScRGP{RXT,QnPHPlRIR?PJOPQkR+QGPEPjR:RNQ[QVRXS/R:QdR5QdR0RURIQEPxQ>R-RURIQXQsPjO{PvQ:S(UORQQ:RXR0RQPJPjQ5PYQnPbR-RhR5S-RrPqO;RhU.SwP8NBShUxRGOUOeRwRdQ+PARQS]PbO4QLRfRXPAPlPsRLR2ORQdRhR~PJOvR(QOQ%QXR-RGR^QbQ0QkR#P}R?R|R(Q)P{QdRBP}NwP3RhR:PxPxQERpRZQSQER+RBQgQ0PYQBQzQEQbQOR(PCQ0QkR#Q3QVR7RzRwRzR-QpM=N~T/ShO9LlODUOSROAO/RdTeR^Q5RaU.S-OmPCRNQsOhNUQ%R0R(POP8RUS/QGQ^S-SNRQR7R2QsQiPjPOQ)QEPvPeQ%RIRIR-Q@RDRmQgQ+QzSIRuR=RIRkR-QEQ:QiPsP,PvR+R-R-Q}Q+R(RGRQR7RdRpQ3PjQiQXR-QdQ^QpO~N~S(U>S*OjP{T_U:Q5OKQSTFSDQ3PARIR^P,O]QpQ}PCP8RLT]T1P{QES2SFRzS(PsPxQpQ0Q+QJR?QnQ+RhRXRQQXQ5S(T,SUQuQzSaSPR-QsR+QLQuR-QpRISZRaPxQuSDScRZR0R|R|SIRQRwRdR:QuPHPnQxS;RdRmU:THR0OqPYUHWDS*N0Q5W(U1P.OHR2SRRGOyQ3SZS{QSPbSPUVS?QGRpT,S4RNQzRXS9RIQVQzRaR+R+RhSIS7RaQsQORGS;StS4R5RDRrQ^Q.R+RLPbPYRNSwS]R=QQR|TxR~QdQkRdSARhRaRkQzSmS-Q0Q.RBRGRBP{PVQES(TOT/QpPvNcR:StSPPVOmSATFRSOvP*RuSNQpQzT;U.R7PCQsTASoQBP8R^S7QBOeP{R:QLQ@R#RUR5RpQxR^S(S4R^QLRSR-QSQVQxR?QSQOQiR5RBQpQ.RfSaSWQxQ3QiR~RXQ@Q.QLR(QEQ}S?R#OcO4P;S(SUShQpPqQ}T6S9PnR(RaR?OmODPeSwS2OHOYS-U,RGP8PMR|S?PqQdSwS(N|POT4R~OtNmPTSrSRPqO4QgSwQdP;Q@RBR:PVPqRXQ}P{O{Q%RGS2QQPvRBS(QiQLQER#SPRSN~PHU@THOhMSR-TxRNO1NGQ8RhS;Q3P1R7T{RIP6QBS-S2RSQVQ[RZR:QSQEQnQSPEOhRBTqRuOcQ8T4R0NaPeStR:OvPCR-R^PnOjPAQgQQPVPYR#ShSZQ8QBR~RmP{Q+QdRDQ.QBQgQ@QXP%P3QSRGR7RwRDQdQiRNRwRfQ[OMPRRpS2RIQ3QSRSRUS*PeO4Q+RpTASIPON4QpTtRSO~P8QSQsQVQ+Q0QgQsR-RdQuQ)P>SKU,SUP%OASwU,Q8MkO~RzRUPjPASFSUPvO4PeSPR^P.P[RQSAQ)OyQ0R#QXPJQ5R:S;Q)P[QQRmRGQBQOR:SZSaR(QXQxQSPxQ@QXQkQiQdQ.QpQnQ:R(R:RLQsPnPsRBS(Q0OWP1PxR0QpOmP>QxSARUQsRrS;RSRaRrT%S-PnOFPqV+T*NIMnQJSjP[OvQLT,T8Q.QXT,RuOjP1SFRZP3N~P,SDSWPJOcR+ShRaQ}R:RkR~RkR+SyRmPCQ8SFS4PMPTQxQVPYQSSDS-QzRfS4RkR=Q@Q%RzT/RNPMQ^R:QxR#Q:Q:R2RrRmPRPjRfRrQzS?RmQgSmRkPCQkT4SAPJODQ^SUTKQuO1T_V+TOPsPCR~TeR^QJS*SrQgOoR:RfR#P*OtR-UTS]P{RGS;QxRNT%TYRBQ8Q}RXRQR(OPP8S7S;Q:QGR:SFSRSWS?SPSoR~RmR=R-QOQJQkQkQJQ0QkQgQ5Q@R^RpRkS*S7R|RNS/S7R7Q>QBQsR+QdR?RrRfQSRdQORLT]SrPqQzTWV)T4Q[PvQsRNQ.QGR~RIP,Q>RmSDR:P8QJS9RdPlS9TqRNOvP8RdR^P>P,QgRfS*R:Q:S*RmPvQ:RwS]R:QVQ:R=S7RfQ%PCQxRaQbQuQkQVSPT,SIRLQuR5RNRdQ3PqRDRLRXR5Q)P%OjRmRrSUS2RmS/TAR|PVO9PnTWSIO_O9SjU@R#NcO;R:QpOHQGV#T{Q5OFQdT*S7Q.OjPxS*R2P}Q:R-Q@PCQdQpPjQ%RLS9RwR5R(S2SeRpPVPbR(R=QOR=RXQLQSRfR5QxRrQxS9T4R5Q[S/RIPRQ5RSRpQ@POQORNRdR0PvP1QOSaTYQnOyRUVET;R7R:PAM|R:U@R7N+O1S4ToR-OHP>R=RLRhTHTWQkOHR+TFRSNpN-Q[SNRzP{PCR0RrR+R+R5QSR#Q@R?SNQgP1PgS/S7QdQJQLRhR+PlR7P_P[T/ULQVO?RGS~SRQ>PTQ%QsRLQ0Q@RwRGQ>QpQpR-QpQGQxRhS;QuPMQdS*RGPCQLS?R#NwPAT%U}QuN?Q>TRS4Q.PHRfRhQBQ0S9SRP>O*PxSaQ@OhQ)SAT;RSQERDTWSeQ^QgRDRaQnQQQLQ:Q5Q+Q0QnR:R:QLR#RuRpRUR2QsSoSFQpQ@PxRDRLQ^QiR5RLQLPsQ+Q+QiR-RzRGQiR^RXRBP}QVQgQ@QdQVQbRIRdR#RwRGMNOmV)VNP*MVQ0TtS2O?O;QLS/Q}P8R:RuQpPsQ+S7RSQSQ@RaRdQzPRQGR^R^P[OMPOQSQ.PnQSR2RBQLQQPvQgR-Q:Q}QVQnQSQ@QgQzR5PqP%R(RQQVP}QkSAS4Q:P}R+R^Q[Q5Q[QEQGPMPCPvQOQ%PbQ+QXRLRrRIR0RQRBRzOcQ5UsVIQQM0PRT*RzO{OPQ:RLR?Q^RIS?RfPbQ8RQRBPAOtPsQxPbQ8Q^Q[QLQEQgRkR2R=RNSUS7QsQ@Q@RQQ}Q^PMPqQ@R-RdQ5QGRzSKRQQbQXS*S4R5R=RwR-P>O1P,P{QgPxR#RZRLQiQEQzQ%QxSDRaRIRpRXQQQXR-QxP.NBPCSDSPOoNKQxTvS-PMPTSaSWQLQXTCSNPENaP>RZRIPnPJRuTWRhPvQzS/RZQ[R2ShSyRDQ)QJRpR|Q5Q+QXQQQLQ}QiQbRQRkR(Q}RfRzR5R=RSRSQuRIRQR?R?Q>QXR7R?R+RQSPS/RGS*RdRXRDR#R(R:R+RhQ^PxRXSRR|QXP8OqT{W#RkOyQVU)T,POOqQ}SoQJOPR-SZQ[OHQ%S2S*QbQ5S4SFS2RfRXScSPR5QsR#QgQ[QXR#QdQnR5Q8R2RaRaRLRaRIR^RQRuRIR-R-R-QbQ%Q>Q5QJQgRDRzSRR-QuR:S*RQR:RpSIRuR-Q5PxQzRkPlP[QJRrS]StT*SyRXQ[PCR|U1RpPHPOSATMQnP%P{SZRkPjQSRZS-QbQ@S9SZQOPHR0S{S9QxPqQ[QzQ:PAQiRrRNQ^RfSZS*S(S4ScSjRLQLQSR|RrQJQGQ^QpQbQ>PHQ[SWSaRNQsRURwRpR(QkQ}QiQ:QGQ^Q3QBQ8QSR?R0QsRISDSKRGS9ScRrR=QsQnOmR-TORhOANUR?T8QXNZQVScRuQBQGTHTxQQP*QiT1RDO;ORQLRfQdPVQ+RLRXQnQ)RpS4RDRNS?RrRGRIR7Q3PvQdQSQ3P{QBQiQdQkR5RpRhQQQxRIR5QsQ[Q}Q@Q.Q3PqPlORQdT;S2QQPsQER|S;RBQVQQSDS;QQPHPqR(RBQ%NmPvT>SaQ0P;RhU)RBPOP_RfRNQkR+RuS(Q.P>RLS2Q>O9P_T4SARUQSRhT8R^Q)P*QbT>RfPsQOSFR=R-QbPJR#RXR0QORZS4RXPRR0SoShQkP,P[RDT%R5PjQ[RBRIRNQsQ}R+S9RIR+RDS(QSQBS*RpRdQVPxRfQORhQxQkQkQ@Q%QxR7R(QOR?R~R^QSOcQ3RGQVO{Q^S]R(P3PTQpRNQ8Q)RhTOSoRBQLR-QkQ0Q3QdQuQgQ8RdRmRrQ5PnQuQnRwSZR2Q3R0R-S/RSRdRDQiQkQER+QSR5RfR=P_P*S;S(QgSDSPQgQuR-Q[QkQ3PlQ:R-RrR2RaRQR:SWS(SPQsQ:QdS*VrQLOFQ>S7S/PxOcQ5SPRQPYR=StRrQ+Q>RwSAR(R(R7SrS?P>P>PvQLQ>PAPvQdR+RXRIRaQXQuR0Q}S*RZQBR5QzQ.PAQ0Q+PnQ@Q@PqRfS/RNRkRzRQPxQ@RpRXRLP*P1R#R=P1NmP{RdR:QnQnRGQiR=R+RQSURhRuR?PlNfPjT}RpN?NBRfS?Q.OWQnTCS]QEQJSoS9PxPOQ)QGQ%P%Q5QLQpPYP,SDS9PEQQRQRXRkRSQzQBPqQ5R=Q^PVOeO~Q0R2Q@PjR-R5QkRIQzQXQnRkRSR+QVQLQ+QJQ8PlP_QOQ8QVQ}QBQkS(SZRzQdQ0R2S7RXQJQ:Q^RmSUQgOUNkPvUES7NkRNU[TRP;N~QdSDQEOcQ%T8SZO1NmQdSZQiQ%P{ScTxRhQVSaU[TCQ@Q.RIRGR^QBPjQER:R-P>P3R(R0QSRNR5RfRUQQQJQQQiPxQQQSQVQQPsRfRBRBS4SeRZRQS/SoSNScQ@QsS7RaQXPVQSQBQ8R0RfR|RhRIRBQ)QQTRU>QuO*RQSeP8NpPgSrQkNyP.T%U.RmNtQ@U8ShQBPOSUT4S(R2QpSDS(P;OjR0RhR^QQPCQiS?RwR(QuR^RUQiSAT8SIP_PjQzRrRaPlPeR2RmRURhS?SARpR=RmSeRmR(RSRhQgQJQdQ}QXR2R5QJQnR~S2RURaRUSwTCRUPjQiSWT8QEN?P%RzQ^O;OHS(T]QpP[SjUbRDPEPnS(RfQEQzSjShPgP3RuSPQkP%Q%RdR~R5QSRNSNS9QnQzQzR7QGP3PbR?RIPHP8QuR~QxQbQiR:R-RXSDSKS2RLQ^RaRXQ0Q0RDS*R(QGQVRIT]RNPnQ}RSSRS*RBQkPvQXQxScOWOUT8UQQgNNPgTKT4QBPHRITAPnOjRzS]RpQ^P%P[Q.O]NrQzTWS~QpRBRdR=Q}R2R0Q:Q8QXQnQSQ0Q.Q8Q}PxP>QnRuS;R~RUQsR#TbSWOHP*S/RUP}RISIRzQEO?P8R5RGQQS(T;SaQLQ+S/T>RXP.OhRaT/P3OUQVSDS2Q8P1PeQiTlRBO-Q>VSWPPAPOPxRLR#Q)QOQsQ[QBQgRrSFPsP>QVRkR7QOQkS/RUPxPVQ>SwSWQ8PTQQR0RdR2PjQ:R5RXRXR?QxR7QgQuRDRGR=QGPTQ@RNPHOjQ8R~RhP[P;QkT/RGPsRSRNQbQnQpQkQkQ0Q)QXRUR|R2QiQ}ScSmP{ORRfUCS9O9N4RzT]Q^O]O4S*QiOHPRRZSIQ:O{QVR|R(Q5R2TRToPEOcR+S9Q.OAQBS2R#QuQiRQRXQEPqQ[R5QiOoPRQdR:RhP{QQR5QSQSQSQ>QVQsRrRaRwRXQxQ%QSPgPRPYR-R+POQ.Q:QzQ+QJRXRwRhQnQuRfRpRQRdQJQ+O9R?TKRSMpMwRhTTRdOoQSRQRUQ@PvTCT{PONZQGR=PJPRQ)Q^SeS4Q)RSS{SURGQgQuPvRGS~QSQXRBRSQBRBQzP>Q%R7RaQbQLR#QuQxR-RNRQShR-OtQuSWScQ}Q5PVPlQ.QbQpRLSRS(SIRXRZRNRfRQQLP1PYRDS/S7QbOROeS~V^RXNXQLUiTMPYO-QuT*Q[N~Q[S~RfOYP%R2R0QSQ3QkQkS(SRSNSUSySZRzRpR+RrSmS-Q0Q[S2S7QkQ%Q%QJRIRIR|S(RSR^R:QSQ}QnR#S2SyQ3O-QXRSQbPgQ>R^QnRrQ.QXRwSrSZR#QiRXSDR~Q+QgQbQpR5RaPMNSNfRQViS]NkO?R|U,QxOeP>RuR5P[QpS9Q}O_PlR5QbR5P[QxRaSFSjS]RDQ}S-QpPbPRQXRaPEPeRBQXQiQBQ^Q^QiQuSRS]RXR7QnQsR|RBQ0P>PRQESAS-Q8PRQ5RDRQRNQ^QnRkR-Q^QzRZRUQ5Q+P}Q.RBQOPTQbSISIT1RSPROWQETFS-OhOWQzRZQ[NwOWRGQXQ^R-S7QbP;QGRBRhR#Q[QbQdQVQQQbQ}Q[Q^Q^QnQXQiQQQxRhRwQbPOPHQkRDQkQXQ)Q8Q)QSQVQQQ[Q^RGRIRBR|RkRSRhRmRGQSQ5R2RBQXPAPJQXQ^Q%P[PsQgR|R7Q5RURwR-P,QgS;PTOPNKS(U8Q}OHPVT;TeR5PxRITHS;PvR0T*SKPnP,R2R^Q0Q+Q8RLSUR5QEQdS*RwR0R(S(RdRUR5Q[RuR-R#QGR-RIQxQsRQSKS2QdQVR2S4RzR7R5QzRdSwRwPvP%P6TMSFOWO_RXSNS4S/R+RwTCSWQiQ}SNRdQGQ+RmS/S?PvOKOcS9UnSUP,P_TjTjR#OUQST,R|OHO{TRUJPqNpQxT4RuQ>QpTCTbRQQnSASDS4R0QGQ^RdRrQuPnRwS;QEQ+R2S/ShRaQbQzS9SmS*RXRLR-PqQ.Q}SARSQJQkRNQsQnRuRuQuRQS9S4S4S-P}R5RQQbQSR-S?R^QSRIRkS{S4Q0PYP8T,W(ScO4Q>SAT%Q%OWQGQzP_Q@RhS]QzPgR5TATRQbPqR=SoT6R=QQR:RURQQ8Q:QsR:R|RaR?RLRBQkRGRdRaR5QpQ>QJQ.O/O~R#S7R#PsQBRrRdR(R:RhS2R+QzR+RzS2Q[PbQgQpQuPbQsRLRXRuRDS4RDRBS/RURpRSQEOyQ)RuS-PHP}Q^SFPxOPQ0RrSjRLR+ShS~QbPsRBRUQ8PYP{RzRSPeOAPgQuQ0PHQ:R=RZRaRISDQnQJR+RNQVPbQJQbQVQzR7PTRDRaQxQkR0QbR+RURuRZQLQBR2R^QdP_OyQ3R:QiPnP{QgRUQdQSR^R#RGQ.R2Q}RzR0Q^P_O?QkRIS7PqOWQuT8RNPTP1RkT1RkQ%RUTCRfPlPTRBQGPgOqQBRaRzQkR7SDSARaQ3QGS;TgRLPAQJR=R7Q8Q+QGPMP1P[QBRmRkQgRBSARGRDQ:PvQ[R?Q^P1P;Q:QEPRPVPqRXSDRIR5QzQnP}QEQsRwQpQBQVR?QzQ@Q5PYPjRaPHN2QbW2SRMzOoT6TKPYORQgS?Q0NwQ>TjS~OYOvT1UnRdO9O{S]TAS(QLQXQkQ3Q0PRQXQ+OYOcQpRdQ5PqR5QVQ@QsQpR0RDRmR^QBPHPqQ>R2QJPCPnRIS?RfRIR(RDRzScRUQuR2R0QuRURdQxP>Q:RQQiQBQGR5S4S]RaQpR+P.NhSDUxRLLxMiT{UQQSNPN~S*SDQQS7StR7PqQkSyRQP_O]OqR2SeSDQ:Q3R=RBQ^QVQzRNRBRfR5R2QXR7R(QbQ%PvR:R:QxQ)P}QBRZQiQVQ}R^RSSRS4RBR5SNT;S-PvOmQsT_TjQbOMPgRSRaQ%P.R:T>RwQxPvRUS2S7RZRUO{PnT1T4Q)OhS*SeSZRIQpRfR7S*TWTWPCOvS2U)R^POPnQsSKS*PxQORpRUS(RNSRSaRfRXSFSRQ}Q>QBQxRGQpPTPMR0S2R-Q3QgS/SDRZQ.RUS7RDQzQ>QiQxSmSRPqPbQzRhQ:PsS(SKR=RwRmRuScS7QsQ}RNR(QkRpSRQkPVPlQVUJR-OPQnT1SeQ@PjRwTHRzPjRQSjS2QuRBSFRBQsQsQXRUS2RZR+RSSFS?RdQSQkRZRmQ[QnR?R?Q}Q%Q8QLPRS4T8R~S~RBQ)QkSUSAQ.PYPARDRDP}QgRXS(QXQgR=RBRkRDRfQiR(R:RQR0Q[QuQuQSPRPERdRrRIRzRGPJMnPnV)T*O~PvT/StPvODPORDQQPJR|T]QiORQ5T%R|P{OqR0S;RaQiR?QxP,O~PqRdR=PjPgRDR~R5QnRfR=R:QxQ[QVR(RZR0QOPqPTQSR#Q.QdS/S2QbQ>R5SFRrQ%P{RSR~QGPgQ:RDRXPnPqQJQBQiRpRBRSS~StR-Q}SoSZP3MXRkWfSFL[LiT*T4P%M5ORSKShRXRzT]S-Q%PvRBSmRNO6P;StT>Q)O]QnRUQkQpQkRrS(RmRzR~SAR?Q%PlQ%Q5P[PxQ+P}R(QzQ8Q)QGQbQEQkRkRpRSR:R7QgR:QgQ0Q@QEQzPvQJRGQpQ>QOQsShSPSDR:R:S-R+Q^RaS~PvPVO(RNVQSANcNUSaU8R5P%QpSaSAQ3R#SNSKPnOhQbS4RUPCPCR^SZRQQkRhS(R7Q[QER(RGQ}QLQSRQQgPjPEQ@QbQGQ)QBRNS7RrRLQpR=SDRkQkPnQ}R~SDQGPvQ}RUR|QuQ>QERDRLRBRNS?R^QVR0R?R5QuQ@POQ^QVRGRBPsP[PeQzV@S{OyPJS(U[R^P1PJRURzPlQ[R~SRQ0P1PlSNRuQSQQSARSR0QJRrT,ScQkO?Q0S(R(P.P*PeRIS/R=P*PHRQS(RQR5QgQ+QsRQRDQ+Q@Q:QbQbQ}Q}Q^QVR7RXQiQ[Q[R#RhRuR0PbPsR5R:Q+PYP[Q0QXR:R(QLRIQsQgP{OPQgV+T8ORO/RfSAPjO1P>S4R-O{Q8TlSNOePRTKU@QdPlQQS;T6QGP{QdR0QuQ@QVQLQiP}QVRkQ}Q:Q0QdQVRIQgPgQ.R0QLQbQkQ3QEQ[R0RkRSS/R^RzSAQdRBS7QdQ:P}QsOeP*RXSIQLOjPTRdRSR+Q>QxRIQsQxQzRkQxOPP;R~SWPVOmQQSoRLOcOWRDT*RaR+SUSrRmOMP}RQQ}PlOHQnT_S9R0Q+R^T,RUQLRSSmS4QLQ3R#T>StPHO?P[P}R(R#QuQsR-RfQXQsRhSeR7P;PvTYU5Q.NwRLT%S(P}PTR(RpS?QxR7SrTMR=QQQsR(RwQuQLQzR2RfRpR#OyOKP6SZS4OKQSTjU>R-ODPxSKSIQ@RNTMR|OFP%Q[RGRIQ5P{QxSZR:P{PxSIU5S~O~P8RBS/R0QJPgPsQQQEQdRBQ:QSRrSAS*R~ScS7RDR-Q}Q^R(R#RdRNR+PYQ>QdQ^Q.R0RDQsRSSASARrR+RLR(R~QzPvQGRBRfQ}QuR?QbQ%O(QLUbTAP1NBRXVLR-NcO_SRRSOhP%RST;Q3O{RXT4R+QGR7SmStRUQEQER=RXQGPqQ+QOQdQBQXR+QiPYQGR0R:RSRrRURQR2R(RGQXQ3PnP}Q[RGQsRmScRrQiRQStSIRaR?R^RNR#QJQOR?QbQ)QBQkR?RIR=RrRaR(QXRXRkPxNPS/UqRrNpMEQgSjR+NcNXS2TKQbQJS9T1RBQXRmSWS(PgQXS(SAR+OyQ3RdQsPOPYQkRfR+R7R2RwRkQzQdQJQkR7R0PnQERaR+PjQ.QiQkR-RBRDR=SAS?RIQOR?R=QsPCPOPxR+QXP,PjQQR2RGQuR:RmRrRpRwRXRzR=QVRZQXP%MsP[U^RINDO*SNTqRQP>R#T>RZPgRGT_ShP;P,QSRdQdP>PVQ[Q[QzQdSFS2QJQGRISPSDQOR0RXQsR(QxR7QJPMQ8R?QnQxQzRSS(S?S?RUR?R?SASURGP[OyQBR^R?QOP}QzRfRwQxPvQxR-RZS4RrQSP{Q+Q:QGR?PRQ8R|SAQ)NpQkV0SIP[PeShTjR(Q%QnRpQJOmR?T6RXO{PHRkStR7QdR(TFSZQbQzRQSWRSQVQbQ[QbQgQ0PxQuRBQ5PvR~SAR?QJRQSwSPRNQkR?QiQ@RNSNQgQ8Q5RUR^RpR+QdR0S9RuRBS-S9RkRQRGQ}QGQ:QkRNRkQOQ+Q>RBRrS-PbO~Q8SwULQ}OFR^ToRfPgOyR=SDQ@Q)RUSUQ:O]Q8T1S~QQQ@RwT4S;PjP3QgR+QdQ@R7QsPsQ:QJQ5Q^R2Q[QQQ}RhQQR+R7QOPYQ)QXRhS7P8P3R5SPR-R2R:RLS*S-R7R+RhRUR?S*R2P[PTP3PsR2QzPgPbQ+QbRNQXRBSFScQONBQ)U>TAO]LqPbTWR|NfNNRUS4PAOKS?T;S;Q+Q:SoSDQ%P*QsRdPsOqPeR-RNPgPnQnRDQgQQRNR(RBQGPjQORIQkQGQ)QGR5Q@Q8Q0R+RNRBQQRXSZSFQnRGRrR5QsQOPHP6R#Q}P3O1PlQiQdQJPMPeR+RhRSQOQXRXRGRkQQQEMQOhT>S(OjMpPnUTTjQSPsRpU.R5OeR0TWS-OeNPRURrPEOeQ@RhR:OoOmSAT8QpOhQ}RzR:Q8POQSR5QJOcPMQnQJP_PxR7S2RuQnQVRpR-RpR5P[QSR2Q@QORZR+QzQGPnQiR^RaQgR0RmS(QGR^R#Q^QJQJQJQsP}QBQpRZQzPAP3QJTTU)QQOWRQT}S-P}Q%RBR~RIQ5RrSKQgP}QLS-T%R(Q8RmTeT6RwR:S7S9P{P_QGR2R:P{Q3RLR~Q^QnS-S;R5QsRBStSUQbQ)RIRwR5QOPnR0R5RaQ)PqRIS4R5QLRURmRmR(RLRXR?QkQGQ8Q)PgQ)PxQiQzQXRaR^SWStQ5PjP>S7U8QsNrQ^TMSAN2NZRBTCRdPqT%UlSmPjRBTASRQdRISWS?PgQ%RGS4PTNZPHRGSWR=Q:RQS9R2QiRLRZStS]QdQ:Q[Q[QVQQQEPsQ8QSQ}R+R:SaSKSRS?R~RfQSQ5RIRaRNQJQSQsR+Q[P[QLRIRQRZS-S4S9R?R=S/TARSOMN(PRV+SNNPO1SATARIP_RhT}S?P6QiV.UQPjNUPsSRS;PgO]Q0SFR7PRPeRmRuQ)Q+T]UTR^P_Q@SwT;QQO6PHRNQuQ)QER2RpRQRDRzRzRBRmR2R:S-RZQBQSQSPVP,Q:QVQBPeQpRXR?R5QdQ[RXSKTeS~S4SIR+QsR:QsPjQVQ0O]RXU3R~OHPlTjTCR0QbQpQuR:RwRuRaRGQEPsR5S*Q}R+R7R0RaTKTWSURmPRQbSZRfP,O~RmS;S;Q)OHQ3RIR5QBRaSeSjS7QpRNR~T*RLOqP{R|SmRIQEPMQ@QxQSP6QkRBQ[RQRzSZSoQ>PvQxRQRhQ^Q%PAPnQ>Q}RaQ0PMQ)Q3QiTFQVPJOoS*TKS/PYO]Q>SUQBQbRNR?QGO9PjS/RNPqQ)S-TtRfPJO~RSShQgO;PTR5RfQSRLRGQsPVPgQ.SjScQ+P*PYSWSDRLPgPMR(S4RBQiR0RuRGRXRzR2Q8RZSFP{O{Q+Q}QSQJQ>R#QVQxS/R5QGQgS2SKS4QEQOSyTWP>R|ULR(M|N|SwS;OtO~PMR5RkQbR2RwR7P8OqRQRdPOP>QsQ}R:RhQ5PnR(R5O-PMT,ShQ%Q>S-S(RmP6N]Q)S2SAPJOeRmSoRQQ%QGQLR0RSR2RLR~StR2PYQVRkRmQnQ>QXRfSZR=QsQiR^RIQGPeRGRUPvPnQOR~SrQuPsOhRBV7SRP1PbT8U1R0PTQsT_SPQ:Q}TvSePTOyQ}SRPVO{PnRQRXQLPsQ^SIR~R0R?RQQpQiQxRkRuQSPVPYR+Q}PbPeQiRmR=R2RSRpRzRLQzQuQkR+QLQkRXRaQ:PvRIQpP{QiRaR2R7QkR=S2R~RGQpR+R|RhQzR^S]RfPlOMP[S7S?PCOHS(VLTKODOHSeU^R0Q5SKTMQnORP8T>R(O/O*RfTtRDQ)QBS*SNRIR2QnR:Q[PRQ[SwS*Q.PsR(QbQxRBQiR:RSS(R|QnQdQJPqQdQpR+QiP;PqR-RwPvPnR-RXRGRaQER:RzRNR(O{Q:R?QzQ>P_Q@R#Q8QnRLR7Q[N-PMV|TOO4ODR~T/QdNmOtRmRQO~PgS/RfPlQVR=RrQXOvQGR|T/R:Q:RSRLQ3O_PAQ)PqPOO~PnQiQiR2RNRLR?QnRpRdR=RBR(P{PORUS9QpP[PgRXSNSAR(QQRGS-RLQgQ+QXQuQXQ^QkQiQ:OcO?QuQiR-RdRNRQRLS?RQRBQ%ORPTT/T1ODMGP;SoSKPbPqR2S9QGPgS2T4QsO]Q%S*SKQ>P*P8R+QOPbQ)SDS*QpQLRXS*R2PlR-S-QgQ3Q+QsQ}QEPVPeQgQnRXS;ScR~SIS(RXR?QnRaRfRIRzS;QkQ)R+RrR7QQQ@QkRLRIRBR-RBQ}RaRdRBR5RIQiRQShQgO{NGQ%UqSPOPPCTWUHRGPbR(TWS?PbQVU1S*NSORSWT1P3MsPlS~ULRfPTRwU8T/QSQLRpSIR0P[QbQ}RLRaRLQsPxQpR?RkRZR~S9SrRkR^RmRLR?R#Q^QgR^SmR2PqR5S9T/RrQnS-R~R~Q^S?SWRBR5R+RBQSQdRaQzQbRpS4S7NrOWV5V|RNO1PjUqU^QGNyQgTTRBQ.S]T{R=P;QETHSwPYOoRBT4S{Q)R:SyQxQ+P>R+RuQEPCQ^R+R:P}Q.R5SIRpQ8RdS2SARDQ0Q^S?R^QXQXQbRBRDRhSKRGRSR|S;S/R5QJQzQsQSPeQzQSQ>PjPlQ8R2QJQzQ^R=R|ScRSNSOPRNT6S(OtO/S7T>Q}O;OhR^S?Q:QXT>T}R0POR=TbS]OUOWS4TYQpOjPRQuRDPHQ0SeQsOWPHSITeS4PYP.Q@SIQJP*P{QbQSR#RQQJQ.PCPsSWS~R^Q5Q)SDSUQ5PgQ^R7Q.Q3Q8QgR#QuPRP;QnQuQGQQQ@S/R|QgR+RBS-P.O(O]QbUdQVNNPbRmS9PAPVRpS-QxP}SIT_RDO4P*RGS-PCO4PYR7RDPRQ+RkRwQuQgQQR:RNQnQJPvQ:R-R7QEPsPgQGQ:QnQnR2S(RZQXQnRpS*QiQ%QEQgR7R5Q8PTQ5PRQ%Q+Q.QQQVR-QiQSPvRQR=Q>R+QbQsQQR2RBR2R5PEMQQVU)TRP,NNQkTMSAOvOhRhTKRdP}QGRpQ>O{PlQLQBPTQ:R0R-Q@PjQzS*R=QSQuR0Q)PeQ5PsPYPjP8PnQpQXQ:Q^RaRfRSRwRIQ}Q5R:QzQSQsQdQQR7QiQVQEQ:R+R#R(QxR#QJQSR^R:PvPJQ3Q[P}P,P>R=RZP}P%Q^SFRBP%NpPbUlRQOWQXVXUzO9M+Q[TMS*OeP}T/S(P{QJRuS]R2QOR?StS9PMP.QuRdPvPVQsQ^QEQJQsRhRkQSQdS-S;QxPCQSR=RNQ[QLPgQbRkRIQSRDRQR|QkQ[R7R~S4S4R5Q+R#Q}Q>PEP,QpRNQ[QkQiQuR#QkR:RwS4RwSUSZS?PMPVS-T1Q+NaPxS(TlPqO_RZStR(Q>RmUiTCQ3O]RGSUQ5P*PvRLR#Q3PER(RNP[QgS-SIRIR-S(SFR?RZRkR?R+Q^PsQOS*R:QpR|S;SDRkR-SwTKQ[Q^T1U>S]Q:PgRfT;R:OMP6RSSRP{PVRDS2R=R7R?S7T_RwQ}RpT%S4PYODPRQbT,S{PjQ0S4T1S{R~R(QiRmS]S4THTAQ%ORPqSeQsO1PYS4ScRLQORUSARmQ>QzS;R(R5RDS?R(POP3Q8S(S9QOORPsSFRdQ+QXSAT/S9RZRGR~RBQQQnQpQuQiQ:QpRGR=R-QuR7S-TeR+P;RkSNRdQ5QOQkR7R-Q3Q5R|R(RZOoR:UnSrO_NcRBU:S;O]P_SKSyQiPlR#S?RBP;PjS-R|QJR0SeSWR:P>QgU>TvPJNpQ5SeRUOANDQOSWR-PnQuRfRaQ[QER(SDR-P6P{SIRrPnPOP{RZSKQOOqPTRZT;S7QEQpSZSrR(PbQGR#Q+OtR:QOQxRGR=P[P*Q.S?SmRfP6OcSKUuP8M+QgT]S*O;NmQQS-R-P;QpTARwOvQESPS/PnPxSASAQ[PjQ0RLRZQbQBPxQEQGPqQER7Q[Q>QXRrR|QbR+RZR^PTPJQpRpRLQ}P}R:Q^RkS9MaM#SoVIRGP.Q0S(R-QzQkQ5QXQXQ0Q:S9RwQEP1QXRpSNQdRXS2S(S{N]QES{SwO4M3RdV2S]OePHR^RmQgPvS?TOSRQ:QJS(QSP3P3QbS]R-OAPAS7SKQ:PTRdRDQBQkSKSZQxP{RSRDQXPOPvQkQsR+QnRmS;RmRrR?Q+Q3R5SAQ^PxQJQ^R+PnP[P;R+RGPlQ+R0RUQgQOR5RhR0RSRfRpRwQkQJRaQdPVOeO/TjRUOMP.SyT_RSP6Q)TbT4QbQXT/SNP_PRQ@RNQiP3Q%RGRSQSQzR^S-RpQkQOR#S(QbQQRURIQQP_PqQiR:QbQ%QnRIRGRSRXRuR~R2QsR#QLQ:R=Q}QiPlOhQ%Q8QxQsR=RaRLRSRZQnR#QzQ[PxQ)S*R?OyQER:QLQQP;Q0PlQsSIRLQVRSSySPQOOMOUQzRIPRQ:SFRmOeP}S4TFRLQ0R+SISIQXQ>QLRdQpP>OqP{P[PHQGQkPlQQRfRwRaQzQ+PsR|QpPvQzQiP}Q@Q8Q:QiRDRBRmRfRfR^RLQ[R5QnQxSASFR(QnP,OeQiS-PMO4Q>SWS7QSRNR~T>S{Q}OvO?S2VGR(NUOWSISRPCODQLT8RkO{QETvS(P,QETTT4PsOjQSRQRQPVPlRBRdPsPvR(RNRaQ8QnRhQ[RkQnQ^RGR2QuR?R=RaQpQ8RGS*SURIQJRXS-QzR0RZS*R(QgQ@RmRhQOPYQVQbQSQ}QdQiR+RLRLR+RwSDS7QBRrS?T6S/O{NDS(ULR:OjPCT/U,QQP>R~THS?Q3SjU)SjPnPMRfRLQ[OeQ%RfRSQ0Q@S?T,RGPeQ^SmR~R7S*RzS/RQQnQOQgP}QBQ.R+RrR=RuS7S2S?S-RUQuQVQsQdR5RQRdQVQ8RBQkP_PxR(R:R=RBQJQ^RzSwRmQuQLR-R7RzS*RdQzQ%PHO?R=TRRpP_Q+StTvR?O_P[RmRzPjQsRpSKP{OoQuSeQgO_P8SFTFR:QdR~RpQQQnS?R2Q:Q8QnRURrQiPbQpRZS4R|QpPjRaStRXQ+PvRURIRDQ)Q.R|RDQnQ>QdRNRdRXQzR+QpR5S/R-PqP1QSQpQ3Q@QOR7R7QsQuR|RSSARUQsP.QXV.S4PCOYS/T,R7P%P;QQR-QEQ[RzR+PxPqS*R#PnQEQxRIQxQLPCQ}S*Q)P.P%R0S*R=R#P{R0SARIQ5Q>QdR5RNQ}Q>Q>R2Q0QnQbQLQEQkS-RmR(QkRDRuRpQsR#R+R+QnS;RQQEP,OmP}Q:PAQ.RaRpR:QpR=R0RzS4RIP>PHPOSKSWQ%O4QdS2QxPjPqRSRSPqQ:T4T6P6NKQ@SeR:O]P.SKR0P*QJR-RIQBPJR2S2RwRSSASyR5R0RUR+QOPlPHPTQpQdR+Q>QXS4RURIQ}PAQ8RkRXQiQnQbQ8Q[P{Q:Q3Q3Q5QEQdQ3QzRSQ3QnQnQgRpRuR:R:Q^PlR+R5Q3OPP*TRTbQ%OUQkTYS2Q3P;R~ULS*Q>T>T_PeNDO;R^RpQ+P1QgR2R-Q5QiQpRUR2R-RIQiQuQ.R#S?QnQEQiQnR=QsQkRIR5QzRIR|R+RGRzRzQpRfRSR#PCPEPnQbR-QpQEPxQgR#R5RNS(RrRaR0QORNS7PgP.QdRzRDPgQ>RSR-ORP_SoVwRNP_QzU%THQ+OePVRrSDQER:SNR-QEPsRdRQQSQ3R^SeScS;R^RuQQQEP{P[P>Q%PgPVQzR:QxQdQGQ[R|R^QgRDSNShS9RUR=RZQOPeQ)RBR7RXRIR7R2SZSPR0QuRrSWR^RNQ[QBQGPHO1O]P_QGQ@QsRaR?R^RhSmRuPgNwR0VaT*OyP1RfS4Q+OUPVR5R#Q0R|T4SDP}QnRzRzR:Q:Q)R0RwQVQnQ:PqPsQ.POP.Q@QgRNRfRGR0RwSeS4RaRGR-R|RdQOQQRBR2PROyPsR+QbQ8QnS*S2RIS(RzR|Q3PnQ%Q[QpQ8P1O~QBRZQsPOPlS(T6RGRuSKTFRmRXQpPYRIT{R+OPOUSRSUOWN2PCSoR5OvRDUgShO-O;SFS?Q5NcNtR0S(QXPeRUSZRIQ5RZS]RZQJQiRURGQzQiQxQ@PHPAQ0QJQ:R=R5RXR+RSRrRSQpRGRZR|R+QQQ@Q[QgQuR?QLQuRZSAQxQJQEQ3QLQbQuRkRmR5QsPgQ>QxRkQ}OhN9R-T{S/P%PgT*SmS;Q>QkSjSDQLRQStRUQBPnQQQ0PqQiS(R:R(QXRDS2R~R^QiRwR2QsRLR:Q3RXRdQ8PvRLSKRaRDQ8R(ShTOR-PbP{Q.QkSDS2PsOqQgSNS?QxQGR0SZTORXPjQ^RZQzPjS]SWQ@OcRBScT1QiP*QpSZUzQsO1PeS;UQR-NGQ+TWTgPlOKQ:RkQVQgRXRpQiP.R2T*SAPvQ8S-SNR|RwQdQkRkR?RLQLPRPxRLRNR5QQQnRdQXQ5QSRNQ}RNS2R^QQQiRGQpR:QOPlQ8RBRhQVR2RzRrS4RSQzR7R|R|P{PxQbR^QnRdQBQES(RhR7QSRIT]T1SFQ+LxQ)W+V)NZL[PnT4S/P1O;R|TqQOPHRuV+S9PJRzU@SNP{P8S2S2P3OeQ}SRQ@OjPeRIQiQGQLQuSKS(S4RDR-QLQbP{PlQ)R0R+Q>Q>Q[R0RhR:Q[QXQ@RrSoS?Q)QORZRBQVP>PVQJRfQkPqRLS-R:QnR5RLR|R^RGQQRGSZQgPAPvPHRURZPROKRSSUR-PnQ:RrQ0O?PvS{TvPgOAQdRkPqODP[QnQGQ:SrTvS*QGQpRUR|S-R0PJR-RfS-RUQ)PMR^RdQ5OcQ}THTRRXRhT,T8R7P;QJShR~PjP[RGSKQENcO~RLSUPxP%QnS~S{RkQnR+S*RmR2Q@O/P>R|SZQgOmP>NBQ3UnSKO?OqTTVNR#O;R=QiPMPeRaSwQ+N~OqRBS?Q8P1QSRzS?Q:QsShSFQJPVQuRNQLP8P{R2QLPTPxQ)Q[QVRuQVPvRBRfR^RNRdRpR:PHP}QSQ[R+R~RDQOQxR-RhR^RrS(R|RuRhQdQLQ>QQQiQsQnPxQbR=RIQuRSS]T{QiP%R^V)U)NyMsS9U3QBM|OPS4SUPgOqRuTKQVO9QVTMS(PsPAR^SUSFPjO~Q3QiPvPHQ8R-R#QJQVR?R=R#Q5Q8R^RNPxP*P{RpRIP_P.R=RXR2QbQiR|RNQdQuRfSNQJP.R|T/QBNkOvRISmQQO{PESFU8R2PlRNTASoQ%QkShSaP3N=T8U%PJO(R+TKQ8PRQkSRR-P8R+TgU>ShQGQ^QzRLR5Q)P[Q%R|SZRDQpQkSUSURURwS4SmSDRXR:RpRQQBQ:QLQBP{Q@QpR+R+QgR:R-RfT>RwQ)QSR?R0QQRNR^Q@QsP[PRPsRIRQQkRhSIR:RQRzRIRSSNS(RzS~SWQ3OcQ.T,S7O/OeTlU^RXOvPxRXS;Q0R-T*SPP[Q3RaR|Q0PRQ%QiS-Q+PnQuSDS2RmQuRmRXQuQSQdRaR?Q}PjPvR5R+Q+QkRURDRDQSR#S9T8S*QLQOQGQJQ%QQQ^Q8Q>QgQLQ^R?R5Q%RNR|QEPJQzS]R=R-QpQsQ@R=QOQkRUPjOvO-R|UlR-ORQLSjT>PnPRQ0RLR-PeR2R|Q[OyQVStSAQ:PxRzTARDPbQdSPR-PEQ@R2QgQ@R(R0Q}QBQSQiQ>QdRLQEQ:QSRDQsQ0Q>QXR(QiQ3P_QEQSRBRXQ[QXQ>R+QxQiQXQ0Q.QBQJPsP{Q8PVQ:Q%QbRuRLR:QdR+SySZQXP*Q%S2T8Q.O;Q)S2RdPMOhRBRpR5PeR0TKRwPAPRQpS2QSP8QzQ}PgQ0PxQdQ+PMQ3R:QsR+R7RURuRmQ[PRQLR^R5RXR0Q[QxR#QpP{P}R+R0R5S4S(RXRNR-R5R2RSR5QnR0R5RDR:Q%QLQSQ}RXR7R:RLRhR|SDSWR0Q3Q^SIShQ3MiP*UsU1PCOcR-TeT4P}R#TMRSQ+SDTeQbPRPRQ[RXRaOUP_SKRfPvQ@RURSS9SFRkRaS*RNRaSIRdQ8QEQsQ[P}QdR+R?RrRpRZRhS-RNR5RzRpR(QOR5QgPVP3Q5R#R2QxQBPMR#QkRhS/SZS9RIRNRdR(RdR|Q^R(S2S/Q}PbQ>PbS?VfShOqQBT8U8R+POQ[SKRLQORkTHRhO{P}SNRuPePASFSwS(R7QkRpR|RGQJR5RrQ[QgRBRkRUR7Q^RrQxRURrR~R^S(S9S*RSRrR^S-P{PgQ.R#RQR+QbQ>R#S(RXRLR^QQRURQRmRXRDR?RGQ:QBPsRIRGQJQ[QORmShRhP_POSwWaSAO/OWS9QgOFP,Q@R:RLPHRSU:S-O(P%SNT6QbP}QGRaRuPsPvRSQsP{QVRSQOQdR=RNRrRXQkQpQpQ%R?RGP{QSS;T*PnP3QXR0R0P3P%QERGQkQORLRpQGPbQgSFRkQOQ0QsRuRZQEQLQbQ5QgRSR-RLRkScRDS2T_OFNPR5SjShOmP1RBS9R#NrP*S(SWQ+PxSUT*OvOqR:RSPeO-P[RkS2QsP_R7ScQgPgPeR2RGQsQERURkRIRfRwP}OmQGQSR7R0R#Q+Q5RSQkQ.Q+R#QkQ8QJQpRSR~S2QBQ%RNRUQ[Q@QgQ>QVSWSUQ0PJQ[QnRzS/PYO]PeSKShP}OAM3OPT8R-O/OWS?SIQbPVPlR=RLQxQ}SUS7PHO{QSRfQuOqPOR:RuQOQuR5Q>Q8Q>QER-S(QsOmPTRpRNPROHPCSPR~QGQ+R^RpQzQpS]SFQpPvQVRSRBR(Q.PsQBQGPjORP_R2RkR-PlQ0RfS;SRR=Q:O]PjT,S4P6PMSDRpSUPxO1O?Q^UiTOO(OKS/UOQuNPO{SFRUP>QXShRhOtOWQVR7QnR7Q+R+SPS?RkR#QdPqPjPsQ0PgQJQJQdRIQnQ)QXRdS4QVPHQnRdR7Q@QQQVQgP}QSQ[QSQiRZR2R?S~TeRfQnRkQXRhRwSeRXQQQJPlPxPJOyQuS(S9QgQdRdS?TMRaO{PsSySyOoNPQnT*RwOoP8RQS(QSP[RmSWR=Q5RITWSaR:QiRfTMS-QpR-R?RUQpPnQ3RuRuR(QkRrRpRXS2SUS?RDQ8Q3QsSFS9RaQsQJQnQpRhS9RdRmR-R~TCTCR2PlP>QdS-RNRaR#QiS(S*QLQ3QzR^S]S{SDRzS4SrR|RXPvN9R#TxRaOhOUSNT_RwQOQdS/S(QuRUTASZQgPCRSS(QEOoOyR-S-Q@PHQ@SPSRQ^QgR7RDR0R^S9RdQ:P{Q^SDRwQ3PAQ8RSRkR+QxQXQuRkShSWRIQOS(UlT,P[P8P}Q@QOQOQ%Q^RURwR:R-RpR5RQR~SIS4S(RSQGQBRSS{Q[NZN]RIV^SrO4PMTYUVR+Q+RUT,R|Q%RfSDQsPlPsQsRdQ+O4PbScS~RSQkRuS~T]RSP3QVSURuQXQ}RZR7PCQ%RfRXP}P>RpU,SyRGQzQbQsR5RdR7Q>P_Q%RSQEOcO;Q5RuR(QSQuS4RQQ[PsPEQSPjQERLQuQsPROUR:S(RXQ8QdO~PCSyS~O{OPSIU@SPPMOYPTQBR0QuR7Q}QLQkQuQOP{Q+QzRBRwSIRNQ)Q3R7Q[Q5O_QGRNQOQ0QgS*S?QgQ5R2R?QLQbS9SDQgQJR5QVP_QOQEQ.QJQdR7RfQxRNRuRrR~QuQBQkR#RQQpQEQiRBRzQGP>OoQzSURdQQShTeQ+O{OKQ>SeRfORPCSNTlR0PeO{RLSKPnQuU.ULQ^OeR~TKSAOUNXQxT4R?OYPORNRhQ%OcQ^S2R-P[R-SWR^PqPjS-SZQBOAPeSAS2QgPvQ5RURpQsQXQ5S(SWS-RGQxQ}PlQ%RXQnQ)P>Q.RSRSQbP}QnRrSAQgQ8PxRdQ.RhTqTOQOO-Q.QQT8R-N(O]RpTCRaODP,S9T*R-Q}T6S9P8PMR?T%Q%NrP8S2SNQEQER-R:R=Q^R#R|RUQgQgRwQ[PHPnQdQzQGPlQJR:RkRLQ@QuR^RfR^RdRDQiQnRkRaQXP}QBPYPOPVQxR-QQQnRmR^Q%PeR0TTSPQQP{P[RDR~R+Q>QuPsPVOhQ^TbRpOmO{R^TCRUOvPlS(R7P3PsRhRkP[PxQQQnQpQ0QLSRSURXQnQdQzQ^PTQXQdQ>OyQ5R?R-QzQ3Q3Q}RXQ}QdS*RrPxQVRZQBPOQSQOQBPVQ5Q3QOQxQnRGRDQuRQRUQ^QxR0QVQuOjOyRIQxQ8QQRDS9QdRGSPS;RkP[P1QGV.V.PHMnP_SwS-P;NtQ3S9QuP[RLSrRuPMQ8SRS]Q+P[RIQ}Q8R(S2R=Q:P{RGRQR?R0PqRBRzR(QXQ[RBR-R5P1P_R|RzQiPbQJQOQ0QuR7RXS(RXRhSFS9R-QSRGRIQdR5QiR=R2RGQuR-R?R=Q}QkRaRIRNRmSWRrS*S/QuP*P.TOUEPCMkPOT;SKPJOjQxSISZR5SyT{S9Q:PYSWTMR2OvQkRhRaR=R(QGRBRQRDQSRLRrSNS~RZQuQ[R-QdQ^QdPsPbQiRdQbQEQkRXRaRkR?R^S9SjR|RNRfRLRzR-QEQgR+QVQ3Q^Q^Q[RmRhQuRNRIS2SARBR2QzQxRuRfQ[PVNXRDU1SDOmP>S]UHRfOyPjSRT/S-RzS?R^Q3Q.QzQkP8POQGSIR|RDR0RdS7S;QxQ0QdRXQxQ>Q@Q[Q}Q@PeQLR#QQQ>RXRGRmS4S7RZR:R+RNRhRaQzP}QGQ8QgQJQBQ^QsQkQbRNSjSPQuR#R~RLR+RuQpQpPgQXRSQzQ.QsS2R5NSP[TRTvPbNmRNUdSoOoO*QdS-Q8PMRZStRzPVQ+S*S-QnPqRBSjSeR5QuR:RDPeP8QXRNQ+PlQJRNR:QLPsQSRBQbQLR2SKRkQnQEQXR-Q[PYP,QGRSRZQOQ^RNS7RZQ:P1QsR7R(R^S*R|QpQ%Q:QQQXQLPsPlQnR?RzR7S?SeRSOjO_TgV|R2N#OtSrSUP8O*QXSNQnPCR7TMSIPePxSUT;Q}PAR2RwQsPlPbR:RNQxQ3PYQ%RhR+RXS/SFR~QsR-RLRXR0Q)PnR=R-P_PxQ>QdRDR+R-R-RXRrS;R^R~SAT/RNQgQnR5R-QxPJP.Q@QQQ}Q}RBRIR0SPS(RBRQRuS*QGPeODPVRaPnNUO4SISNR0PCP.QpSFRBSISKRLPqQkS(QsOyQ%QpRBR=Q8Q.QkS/R#PjQ^RNR-QsRmQ@PnRpPlO_TeSZO-NZR+RuRBQXPMRdRfR~Q%R(S*RzR5Q.RIT%QpPgP{Q[QnQsQGPxRwTbR7O_Q[R~S(R?RaQVQpS~RQT6TjQ)MuKYS{W+R:N~OtU)UdRDPAP%RNTWS;P%P_QzR+Q^Q}S/RhQEQiRZS2S7QOR|RXR(QbQbQzRBQnQXPlQ@Q.Q.QJQQQGQ>RQRLRhR?RZR?RNS4R^RZQkQsQ^QBQ8RNQiQ%QbRDRpS-R2P{QBSaTRRZR-RrQzQ[RhR-PEQ.PnRdRmR?QBO_Q>U.UbQ8OyQzUOTKPgO-R?RuP_OmR#S7QuOvPjRkR?Q>Q0RST;S]QGPjRLSyQdO]OeQ8R^R5Q[PHQkQVQ.QiSWS/RQQuR:RDRDRkR2Q>PvQ.Q%QGQbR(QgR5R:S?SDRDQkQbRdS2RdPYPAQSRLQsPOOqP8R5RBRBQbRdS?TTSDTlP%Q@UVS{OMLlQ)TxRNNaNGQpSyQ:PlSFU,SKQpR^RrQ}PVPsR7RUQgPqQ5Q@QOQ[PqQ)R#RXRuRIRaRmR~RSQbQ5QXQEPeQ+Q@PxPTQ>QiR(Q3Q5Q0R^S]RDR-RZR+R-S4S4Q5PHPTR7R|Q@RXQzQnRQP{PxRdRNRUS7RwS4S/QpORNcPER~S]PgOYRLSrSUPVP*Q[SDRhR?S(SWRpP>QXRBQLOHPnRmRmR(Q^R0RaS/R0R+RwSWRdRSR7QiQbQGQ>OmPOQdQzQ5QpSeSyQ}RGSWStSZRLQ^RDTKRhQuRQQOP_QpR5QiQzRzT1R~SeS9R?S4S*RQRXS{RUNmO1PsShSIQ3P1N~RUU:TFQGOjRwUYS/PCQnScRUPCPsS-S{QbO6PsSDS-QGPYQxSDRZR?RXRuR|R(Q%PjQkRQRDQgQ3Q%QSQVQSQJQpR7SAS~SeR?QGQiR7RNQzQbP[QLS*R|Q[Q+R+R^S(S]S*RdRaRUR5SPRfPqPnQ[R0R(PbQzR7R-QXQ:SZT/SAR5RQTgTvPxO~SRUQS(O4OcSZU:R5PVS/TqRDQ%QpRuR2QGQOScSKQ0PxS(RrPMOWOoR0S]S?R-R~U%RdQQR|R~R2R|SyQiPEQpS;R:P;P[QBS/Q}Q.QXRzSmRDQ3QOSjT*RGP8PnRdR:PsP_QsQ[QVR?R=QdSKS;R2RXS(T6RuQdQgPjQ%SDRGP8OUR~SoPqNtQJS9SmQ:Q+SUSAQSPeQOR7Q@P3RIT;SrQ8PERST8R|PgP8RmToRuP_RaSmPlO4QdR|Q>OvP3QVR2QSP1QnRzRwQ@OjQLS4RdQVQkSWR-P,P{RSRGPAP6QkQzQuR+RpS]R^R5R|SDRNRSRrQXQ>RIRrSFQsNkPHT;RpORNpQJRITFRwQ>R?R2P_T6TgRDNcO-RrRzP{NyPTStS]PYPVRXSaQiPvQpRDQpQ0Q8QbRrR+PCO~QSR?PYP,QxQ@PRQVScR?PsQERrT*RuQ^QJRLQxQ.Q0QpQ[QEQ^RwR~RLQgP}PxQ:QQQnQiQnQJP_PqRGRuRSRSSFQbP*R=U^SwN|N0ULUuQbM#N|RrS{QVO~SATOQiOKQJToSmQLQ8RDTtRzO{PHQ}PvPYPOQ8R(R2QBQ3R=RfR+R#PqP[R-QxQgR2RZR0P{Q8Q5RDR#PjPjQiRLRQRLQOQ%S-RpPnQpRmR(P>QJQnR^RUQBP.R(RuRZRLPxQ^RkT}T>PRN=Q>V)U)PVMVPEU1SKO4OjS9ShRXR0S2TKRdOtQ0SDRkPgPJR^SmQGP.QnSDQzOYQ%S7S;QnO~RzUYTCPHO{S-ShRrQ8QVR=QuRdQ[QnRDS/S-RzSRT8T6RIQiR^QXPRPTP[RzRpQdP}PqQVQxQ+Q5QbR^RZQ)R+S;S9RXR-RNQnQzT1S{O;MkQEU1S?O9OySaUQS?QiRpT_RrPbPMSPRpOYNKP}TTSFPMPCRXSIRGQQQXRuT%R7R-S2SFR:QOQkR#R0R-QOQ3R^R0Q^QsR+R:QzRfR|R0R+SASNRUP_Q.QpRUQOQ%QbP[QbRUR^QiR7RDR+QuShU@SrQ+PEQuShRIPgN0PYU:SwOvNKQEUCTHP*OPRhSAR2PgS4T1R+OoPjR-QgPAOKQiS/SRQnQuR7RfQzQbQOQ^Q3Q0Q3R0QgP_PqQ>R5QLPlQER~SZRkRBQdQ^QxRrQpQEQiR?QxR5QgQ@PxR(Q}QzS(SNR?RkSeRdR-PjQ3QxQ:Q.Q@Q>QQR0R5RaRrQEP,Q)SUV#R(OtPVShSUOeOPPMRQQpP8QsTFRIOtPRR(S/P[P1RLS]SDQ%PsQpR#QVOqQ%R:Q^QER:S{RBPjQ.RLRpR=QLQdRISIRBQGP{Q+Q.P[Q.Q8RrRQR+RXSNR?QSQGQSR+QsPlPlRURIPjP>QzRDRQR5QJRZSKShR-R5RfSoRwQ8NhQgV+S?O/OMS9T;P}O6P_SeS;Q3SUV0R~N~OyT4UCQ>M|P;THT/QXOtRuSjQzQ8S(SRRmQ@QiQxRkQOPjQETeS4ODO]PvRhSPR7PqPORZTKSmR=RdSoSFRQQnQ>RLTbQBPeQkR|T/R|R?PsQpT4SPR0R#RdRDQdR:R~RUSZR:Q%PMQgTbR~OAO4T4U[RdN]OtSyTWQ@P>SZTYR:PRR:TjRBPOQ%SPTCQnPgRdT1T%R7QsRZSrSDRNR2R2R5R2RhQgPRP{QLScSKRQR:RwSrR?QJQuRdRaQpQnR^SURLPePvRZS7R~QiRXSARaR+SeS;RhRIQEQiRdQzPbQxSPSZQ)Q@OvPTUHUTR=N?Q)UVS?PTPvR?SFQ@PjRZSNRQOUP8RaQ}P;OvR#SaRuQVR-T;RwP,OyQiRaQxPbQ%R2S*QiR-QsQnR-QgQORIRwRXR2QnRSRQQOR(RDRkR=RNRZRLRaRhR2S2SjRQRDS-Q5Q0RNRQQJPCO~PnQQQ>QSR0R-RdR7RQQJN~Q+T_T>P}O1PxS;QxOKO9R(RmQ.Q>T>TFR#PAQ>R^R5Q+Q)SaS2P[OjQgS?Q:OPOhRZRfQLQxQsQdRGR#PAQOQsQkQgRUQ8P>QGQsQGQiQ^QERDRzSWRXRQQXQLQnSZQzP_P6Q.QVR5Q>P_PYPAQXQXRDR(S7S2QEQJQsRSS4QbMGN~TlUOP8MNP3T%S7O]OKQpS9R:R5SrSrR(PgQLQxQ)Q+P3PsS2QEOqPEQuQ[Q[QORkS4RdQEQkR#QSPsQ)Q5P{PjPAQLQJQQQ0QSRQRBR~SoQuQ[RURwRXSIQsP3OjPlQpQdPJOhPjQxRSQ}Q[R0S?S2RzSAS*R#P_PbQ@PJQbPAN#QuVpUYO?M0R(UYShPxQ+SPSIPxP[S;S~Q+NBPbQdQJP_OMQXSNRuQ:QBT/T8QpP6QgS;S/Q>PEQ%R?QLPTPqQuQdQgQGRSSWRNR+QSRIQdSNRkQ)O~PeQiQkPEPnQLRQQzP.QpRwS;QnQdSISFQxQ:PJPqQuR0QsPsRIR?QdQOQbP1PgT*TxR0P[RGU)RDNfPlS?S(PjP}SASrQ}Q+QBR^S;QdPsQgS-SWRNR2R0RNQuQ:QsQEQOR2R~RZRIQ+QSR5QnQkQbRmS*S2RQQ^Q>QVRSR+R^R~QbQpSaTCRuR^RrRSRIR=SIRkS9R5Q[RZQxQ5PCP{RLRfR:RkS4QnTFStRzQkO-RLToS{PCOAS?T]RLN|OKR|SwQuQgSjSeRGRUSjT/PxP3QkS?SFQEOqQERXR=PsP{QzRmQsQ+RNTgS~PeOqS4U,RrP>P3RkS;QkQ+RSSmSDQiR?SoS;R2R#S;RzR7Q^R5RGRBQ5RrR7R5Q^P{QpQkRfRkQXR~RmR#R2SjSFRrRaQgOAQ8U^RuOKPRSjTHR?PnR0SKRwQ}RNSFSNQgPTRSSNR#OyOYQbShRNPlPjS4S{QuPqQsSmSoRpQORGSPRIQOQnQpQ[Q5QJQgRURhR7Q^QuS7RhQxQOP_Q[RpR-Q%P{QSRXQdQnS?QpQkPlQkT/RZR-SZSDP{Q@R?S]QiPYQOQzQgOUQJS{S~PjNyRQULS]PgNpQ@RdQdQ@RfRZPCOoQnRZQbPbQbSjRpS]SrOcN9S]VBQBN=ORRUSmRUP%OoR:SDQ^Q3RuQzQJR~T/RrQ[P_QOR:QLQOPEQgQ[RNR7Q+QGQ}RaRDRXRIQzR+QnR:SAQkPnP[Q@Q:QJPsQJR(PxPvSFQQPAP3SDTRR~Q.PORuShPsOYPvRBR+Q0R^SrRaPqP}ScT,QGOAP1SrTRP{OmR#S-R+PEPRQGR-QdPqQER#RIQQRSS2Q}PlPYR0RkQJPVP_RQRmQ>PqRmSmS9R+RGRwR?QSQBR#R2R(QiQXQ8PjQ3Q[QpP}P}QOQzRfQpQbS4S;RrS*QdPxOMQ%SPRDOPNURrT}R-NkN=QuTlQzPVSPU,R?Q:R7SNQSOtPjR-RSPeOFQORZRQP.PARZSrR+QpRdS(RZQbQ0QzQOQVQ>QGQ+QBRZRmRIRLRrR0R~THS4QgR^ScR2PJR+RZPxPEP8QnR0Q[PxPAR?S4R#R7S*S;QuQuSIS7RzRGQ:OjNIQbTvScOcO?ShUsSaPbPsSySWQGQ0S4SWQ+NPPYRLQ3NmN|R(SeRaQBRQSeS4QQR+S2R|R#QGQSQbR0QdQ+QEQxQ}Q^Q:RQRGQ.QJRzS{RZPYQSS-R5PbQ%RdQJQ8P}QiRrP}P[Q:RuR?R0R?RLQkPvQXQzRGP{PgR7RmR?QgR0QpO;Q^UTT/OjNwRaUERSOHN|R|S~QOO{RIT8R^P3Q@SmRfQxQ0RpTvS*PMPxT>TbQSP;Q[RQQLQ0PgP}RNQnQxRBS-S;QuQzRIRQRuP}PTR+RNQJQ+R2RUR-R7Q}RGQ[QkS7R~R0R+RkRQRDQxQEQ:QsR7QiQ@Q5QbRUQuR-TKTvSIRzO?PgUOUHPxN0RSU3R7OAOcR^S7QSQiSASKQzQ)RST,R^OUOqSATbS2PbP8Q:S4RZPjP,R+SRT,SrS;R=QXQsR5RBRDR5R0Q[QXRDRIS9RDQXQXRuSPQkR=RfSaS(QsQQR=QzQbQ+R7R+Q3QQQbQXQ@Q+R5S-RURkSPRDR=SKSrSZPYOoPxSeT,P3ORR?S~RmQXOyQxToS(P{RDTqRzPVPxRrRXPxP;R7S(PsQ:R2RIQbP{R7SNS?RDQ@RQSKRIQiQiQzQ[QxQzQBQ>RUR?R7RmR0RURGRaRQS*R~QXPnQGQiQbQpQ@Q+Q[R:QxQ>QgS7RfRSS(SrS;RGQQQSR2QgPsQdS7PEMGR?W9T;OUOjRzU)QzNcOYRfScP}ORRdSUPlO/Q+S;RSPEPnRNTFR|Q)R=T,SZQiPqSaTMR2Q+Q)QLR2QbQzR2QgQBR#SAR|RaR0Q^QxRzR-PnPYQQQkR#QnQ}P}Q%RkRNR(Q>Q3PCT}S]O4S9TRQGPVQ8RQT6RXOtQdT]SPQbRZPqP,QXSoShPMQ3RZS-SFP3PAQ5QVPEP}T6RhOeR#S-S]RGQkQzRZS]Q8PbR^S7R5PeP1Q)QQPnPVQgS2RdQ5QnRmRaQQQsS?S*R+PAP}SFS(Q:O]PvQnR=R?R0RkRSS7RkQXQBRQR0PlR7RDR0PVPlR5PvP.Q3QEQ@RQRXQdRdSoRrQnP,OcSKUdQJMnNtT6RzO4OvR2R|QpQ%S4TqRuQ%QkSWRBPsQ8R0QsQ8POQ>R0QLR2R=QVR7RmR?RXS4RXQsRwRDP[PYQ>QbRIQbQ3QLQdR5R+QuQ[R5S~TFR|RURLRfR^R2QGPxQ%PMQJQnQnQ%PHR(RXRDQ}R-R~R|QVRZSPRQPnOHOMP%SwTFNfNcRfU>S7PePHRNT/RzQ5S*U8RuNwOyRkR(OyOyQVRSS(SARBR-RaRLQuRSS]RXQ:QQPvQQS2R(OYOoR2RXQ}R0RaQxR=RwT;S*Q+R-SDSNQ[PMPqR5RuP[O~Q3Q}R#QkRSQ^QzSARwSFRZRNQpQgRIR7RDQ)Q>RBRkQBN0QVU.TxPVN|RXVST%P*PlS(S4QgQJR^S7QJO*P[RpR+Q+QnS9ScRpRLRZRZRLQuR+R0QXQpPsQ8RGQ^Q+QEQQQxRURIS/S9SIS/SaS~SFQGP;R7S(PYP6QxR|QbPjQ)Q3R0QuQzR:S7S(RDR(R7QzQ%Q8QJQgQgQLQQRGS7SNTRRhQ5RSV+T,NtMiS7TqR?OFO]QbQgQSQnRdS?PsP*RZTKSyPCQ3SPS]RLOvPYQSQxQiPvQ>QiQ@QnRBR5RNRkSDRZR(RBRBQnQzQpQ)PbQ0Q>Q5PqPvR5R:R|R|RuSARSSWSWS?RUP3P;QdR:QiPgQ:Q^RSQJP6R7SoRmRpR^S9T6R|QSO9PESZS7OoP1QOSZRwP8P,QzSFQ^QXSZSARUQ:Q>RGQ^QJQ^SNRrQ5PbQ)R2R7QLQnR^SUSeRXRaRfPsPvQzQ%PJQuRLRDRdR7R2R#RURwQuRUSFRSQnRURdR-QsQ+QLR+QEQ0Q%Q5RaRSRhQkQ0SDQ}Q[RmS{R~OcRNSoSwQ+PeRaP[PqScR^P8PvSFT,S9QuR7S2ScQXQGSDRhPYQ0QxRkQLPlQERLRBQ5Q8R^RLPgQ}R=QXR^R:PRPsQzR^Q}QJQ+QgR^R#QgRZRhRaRhR|SPR~QzPVR2SPR=PjQ5RBR+Q5PqQpRUR|RmRwSNQJR=T>T%RQPeP}R+S2RdPTP[S2TKRIPgOPR^T{RrPbQQU)TbQgP[Q[S(R5OKPeRaRdPVO_Q0R~RhP{Q8RkTlSFQbPvS4SaR5POPJPRQSR5PHPxR^S]RIQbQGR+SZSIQOQQS/RNQ>PRQnQXQ5P_QGRkRGQEQ0S4T>R^P>QVTYT/Q+Q+QiQdR0QdPeQ+P{QJR^S2RBR5R5TbSyQBNKQzUuSrNrOhSyStOUNDPARdSUQOQETqSZP}P>R:RIQ%Q[R0Q[R+QOQ+QuPjOyP>QGR2QgQGQLSKRpQ@Q[QER(QzQkQLRSR?PgP%QdRkQLP_Q>R(RNQ%R~TjTxQ[PjRISNRDPCP%R0SNQsPRPbQxRIQ:QORGRwR0R:S{RwQJR:QgQpP8NyRZTTQJNkQ+T>SjQ3QEQLShS4QxRuSyRzQXQ5RZR-Q.PTQ}RUQsR=QgR~S-QBQ8R7S/R(RrQpPMP[R=RuR?PsOWPlRBRBQ%QGR5RURLRhRSRmR=QXRUS-RwQEPCP_Q0Q>Q.PnQ%R0S(Q[POQSR7RhR=QsR=S/Q)Q5PvQkQ}R2Q8P}PEPVT]RrOcPMSPSAP[OcPeRLRdPvQ@RmRZPRPVPTQLPqPxR0RaRNRDR?RQRGQOPxQ>QsR5QGRaS;Q}Q+PjQ5QbRpRaQ5S-T%R~RGRIRXQQODPTRaR^Q^PTQVS4QbPYP}S9S(QkP>RDR=Q3QJOUR=QdPnQxQgRLQiRdR7QLS]SDRDOePTUHVLQsN]Q.S4Q}OjPHQXR(QXQ.S2RkPEO6QLSWRpOPO;SNU^SrP3OtQ}SRRIPxOvQJSISeRwRUSeS/QBRQT1R^P;Q:TMS*ORO1QBSoRUPVOUPsSyQxQLRNS/SIRBRaS{RhPTPsRmT,RBPlPYRmS;RaQ[R(S(S4SaS]SeRwQ+PxTRUuQbNUPTSARkPEOYQgSPRBQLS(T%RdQXQXQJQ>Q+RGRzQ}QJQ8R(RrR2QLQsRSSPRrQuS*RuRfRBR?QXR?RLQ.R:RXR?Q8QgRGR?QiR5R?RfR~QgR0RfSFT1S7QQQzQ.QSQkP{P>QbQzRDRIR0S]SyQQPjS9TgSyRDR:R+P,RfTRSWP%NyRmTOR(OPNkQnS~R:R5SwT,Q@Q:RkRSP_PvPeQ:QkQdR+QpQ>P{R(RaR2QuR=S9S?QkR+R2QxQLQ:PlP{RQRZQLQ8QxS(R~Q}QiQJQSQ^QzRkR5QOQ@PVPePEP8PqQLQSQ>RDRNRDQXQBRNS4RwQ5QbQVQuQBQ>Q>Q:O-QsTHSZQ3P[R~S]S/QEQ>QbQnPbQ)RBQ%OoP3RGR:PeP>RIRuRfQ5QSQxQ8Q.Q>Q[PxPAPqQ:PnP6Q.Q8QGRwSAS7QuQ^RZR0R0Q}QkQpPnPbQ[QxQ0PJP_RZRkPsP.R~THRdQ:Q@RZRGR-PVP_Q^RDQpQpQuQXQEQzRmQuQxRURUO*QQU1T/OeN|QLRIQLNpN7PAS7R(QXS]ScRSQ@QpSDRUQuPvQdS/RNQXPYQ+QOPOQ.RNRkQxS*S4RSQzQ>R#SFS/QuQ@R(R=RXR#Q0QnRDQnR(R~RZRDRaS9SPS(RmSwR|SIQgP;Q[QsQGQ8QGQ+P_QiR^RwT%S*RLQuS?RpRfQQPEOFO~TFSINUO~SUT/QEP3QnTHT*R(QuTtT/Q0PJRDQdPxRdQOQERuRkQGRpR|Q^RUStS(QdQzRwSFSaRSQ.QSR+RQR7R+QsR:RuRLRdRhS2R~R0RXTRS~Q^PqQGS*QSN~R#QzR7Q^RzS(RSQxQ[RUT%S-Q:R#S{R2Q3P%Q8ShT/R5NIP;UxV[RBO1PCU%TRRdQERDRQPjPsSDSrQpPJP8QsQnP6P,PnRhS2S*RkS*SNR-QgQ+R0R:RXRLR+R(R2QXQSR-R5Q+QkRLS;S2SKS]RQQ0O_PbRIRIP{QXRuRkRXQQQ@SIS;QLQ:RhSZRUQ%QdQ[QbQbR(R-RXRNQLR0R^S4S7PTPsR+S{U:Q[O;R#S~QLOjP6QsRkQOP{SITbQVO]R+T>T%R#PvR#SeSKR2QSP}QdQsQdQEQSRSR(PsQBR5Q+OjQJS4SUQEQXR^R=Q5PVR?RQQQPjPMQ:RdQSQ>QpRZR0QzQnQuQ8P[QJSPR+O-P3QOQOPYQXR7R#R-Q+PTRQSeR+Q%QSP,RSW4SaMkN|T1TAQGO{Q)S*RzRDR7RaRLP.Q3RDR=QLPgPxPvQ>Q:P[QzP}Q>PgQ+PvQsRzRIRpRrR5QiQ%PCRzR+Q8Q:R-R0QQR0QsQ8R5RQR+RhRGRGRdRXQsP_Q)R-QLPVPqQOQ@P{Q+Q[R(PsQsR?QOShT{R#O?QgS]PJP3PER2VGS(NUN0S*U)PVNaQ0SUScP[OoRGScR5PlP[RBQVP;Q8QuQ5Q^R#QuQuS/RzQ3R(RuRdRNRSS*R(QdPnQ%Q5QXQ8PjQOR+R|RXQQQpRST1RfQ>R+RZQOQ8PlRSR2RDQBPJQuRIQJQ.Q3QiRQQpS/S(RaRLQgR#QVR=Q+R0R?Q3OjPJRwS;QSP[RpTTS7PER-SeS;PeP{RzS2Q>NyPYS4R0OcP[QsS;SZSWT1S9RDQ@Q5R7S?QXP{PgQLR=QXPxQ8R#RDRdS7SeRdQxQxRdR=QBQLP}Q^RSR-QuQsQ:QbR?RhRdS2SUSyS4QxQQRuR~PgQ+R?R+QOR5S9TFSrRLS;RBR7Q^PRR|TARLOoQ>T,R(P6OqPRQ:RURfRwRzQxPlR(THTjQEPCS4RQQ3P[Q>R5PlQ[QdQzRfQxP}R7ScTbR~PsQ>R:S9RQQ>QbR+RLRLQxR-RXRaQEQ>S-S7RfRhRLS-TgRhQ>RZU:SFQuQ[QnR0Q%PHQ3RSRDQsRBS;S9QxQpS4S4RBNmQLUYUJPHM0PYTOScPYOKS*U3RkP}S9U:S]Q3Q%QnSIQuOhP>QVRhRURBQ)PJP}RISARGQ5Q:Q}S9SySWR2QLQ:Q5QsQ}RNRZR:RGRSR7RNRhRwRpSaS;S2S7Q}Q.Q[RLQiP3Q8R?PeQSQJQkR7RfS4RmRwSyRuR7QQQ[QpRaQuPEOUP6RuRhPROqRDSRRZR5S~ShR7QGRDT/RdO]NSPRR=QSPjQ>R=RLQOQbS?SjR|QpQ[R7RLQzQ+PnQpRGQ8QbR:R+QkQgRZRXRdR7R(R0RfRIQzQ8PRQ:Q3P}QEQSR7QzQkR2QVQ0PnR7RwS4R=QXRGS/R(Q>R#QpQ[RXQ.RQS4R+Q)OcQ[SwSIP%NpRwTWQ^O6O;RZStPHPOSFShOyOPR#RBQzQdQLQdRdRaR^R?Q^Q5PsR:PJOoP*RBT_SDPlOyRBSeQ0PsRGSyRGP8PRSWTgQEN~P%R5SaR7PgPnR|SaRuRNQBQJQiRQRGQuQ[Q%Q@QJQdQ%Q.SNSPS-RDQOR+S/ScRzO;NrRkUuRrMsOFU1UEO~MXPJT,S]Q@Q:RpRhR=RBP}QEPjPbQXR|RwQVO]PgRkR~Q.OjQSRLRDS4RmS4RDQBRhS?SAQ^P%PjRuS7QxP.QgRdSFRDPTQOS9RuQzQXR?RSQSQ%QnQ%PgPqQJQ+R5QXPvQQRXR:QGRfU:T6S?RrSrRUPsOMQ8ShR?OcOhS/SFQ.O4Q5RwS9QdQ^T6TCR0PYRrS/RBQ@QEQVR0R(QgR(Q}RBQgQXQxR:RaS2S;R0QbQpQbR#RIQgP[QLQzQsR2SaRGMdODTYT>Q@O?Q8S]RXO4P%QVR5QQP[QxQzQ%QsRhS2R-Q}QxQ}SUQnQER+R~QSRXS/PxQ@P;P}U:SrNaPsTxS;P*OyQ:RhQ.O_QGSeS7O~OKQXRwQuPsRLR(Q+RhRIR?RSR+QgQSR7Q}PsQ5R?QXQLR#QSR:RBR^RZRGRBRwRQRfRZQXRNR?QGQ+R+R|R-Q[RQRpQ}Q5QiR|R|RSRSR-Q)RaR(PgPJPlQ[RGQJPqPRS/SmSKR^QLOhQ[UlS~PHP;T1SyRLP_Q@R~QXQJRIS2QBPlR-T6ScQsQ@R7SWQuRaRuP{Q%R5R5RNQnPsP>QzRzRZR#RBQgRGS7RLQgQuR5QxRGR#PVPRRURdQpR#R5S9ShRuRfSPS-RNRhRISyRIQkQiRIRfQ:PeR?RrS7S;RZRUR^RwSAS~R=P_P*R~TgQ^OmO~SPSWPxO;QLS/SPR:RQTOT/Q5Q%S*S?QXPePvQJRwR7Q)Q>RGRrRpQpQiRmS-RzR:SPRXRZR5Q[PgP{QkRIQuQXRBRdR^R0RpS4SAS2R~SARrR^RhR#Q[R2QsQVQ3R7R0QgQpQ[R7R7RNRLS7SNShR|R^RSRuQkP}OMOFP*SRSrOvO~RzTHS4QBQ:SaS;PjQXS9R(PRPTR-R?PgPbPxR0RpR#QsSARpR^RdR~S-RdS;RDR(QEQxQiQ>Q@Q[QEQSQxQLR7RQRBQbRdS?RXQ:RXRmQuQOQxR?Q}R=Q3PvS*RmR^T%SrS*RrRNS9SKR5QpQER#Q+OoPVR(S?Q@O;N+Q[VIT/O1OHRhT{RZO]QBSZR=P,PVRXQzP3OoQzR0P[O{QST%S7QEQpRXSIRpQxQXQ@Q[QJRDQgPbP}RBR+QJQgRGR7QJRNRXQdQSRBRLR(QJPOPgR0RBP6PMRQS{QkQ5POQzRNRdRdRLPlQ5R7QJQ0QLQxPgQsR7QkQSQiR^RaQ)NZPVSRSWNpPMT,TCQ>NcP6QiRIR:RQRfRDQLQ)Q)QER2QsR2RXR-QkQ[QBQgQOP_OoPsQnRhQzQXQ}RmRLQxR+Q[R-PgQQR^R#PTP>QJR~R(QSQ8Q0RmS9R~QXP{Q}QzQ8QXRGQ)PHQ5QzR(OvOUQgRkR?R5RZR=S2RkR=P{PbR^QgP[OoRpSKPOO/QQSRQ:OYQ)SKTCQzP.S(T]S9PbQ)Q+QER#Q3QSRQRDQLQ8R=RzR-Q)Q^TjRpP3S*TbQVOMP{QsRhQ[PnQGR?R|RLR(QdR5QsQVRGSUTRS2QXR-SAR(Q5QSR7QxQGQbR?RUShRBQSQQRNRhRwRwQzQ3QgQdQ}R5P_PEO]QxT]RuOtOPS?UQS/P*PgSjTTQbR0T]SmQuPYQJR:QVP8Q0RZRaRhRXR(S;SoRwScRuR5Q[R+RmRLP[OmP}QxQ^P_PYR0RwRkR-QxSDT,RwQnRLS(S2R?QQQBR0R+PxQ5QXQ}R+QxRUSARkS/RSS*RGQBR0S]RwT4S(Q[RBQ^Q%PqN7QkUnU,QBNwQXSeRGP3O~R#RdQ.PeRhSRQ%NtR(RwQbRIQQQxR=QGPnS(TxQpNKPHSNRwPeO?P,R+SKQgQ%R-SDS9R#RSRBQzRZR^R+QQP{QSQzQVQ^QsQgQxR-RXRLQzQdQBSKSFRpR5PgP1QkSNQVP.PTPvQpRmQ}Q5RXT/TYQsPYOvS4TlQ:NDNZR~TFQ@OcP[T,RpQXSZT>SWPvPxT*UTRUOmOqRZT8QLP6POQpRSQ^QBQsRXRNQnQ}S2RmPgP*Q^RIQ8P_P6Q)RdRZQkQdS(S*R7R#RmRhRLR(RkS9R7PYPbQ}RDQ)P[QVRfRaR#QORDR-S(RuTCS7RfR+R0RSRaQES/OFPVT8SIO_NNR(TeT/R#PnRUTYRDQdRrRwO_OAR:S(RBQVQ)R2RpP}OAPgS*S-RLQkR=SjSRQgPnP{PAPjR+SURXQXQ8R-SDRdQXR(RDRaS9Q0R=ULToQ8OtR:RzRNR#P>P}QnRLQsQBRLQ[R?SPS/R:RuRXRmR0QzQnQJQkRDR-P%MzPvV[TYO4O4SrVBSUP;QsTORLP}QbS2QgPjR?R|RSQ0PlP{RwRzQuPnRBS9StRpQuR=R5QLQLQnQBQQQERDRDRhR=QVQ[RzSyStQkR5SoRGQ)PJRBR5PVPvPVQLRLQkPbRZRfQGR0S;RZR-Q5R+RuR(P{PxSNT,Q^OcRXU3T6PvPCQBTjUlPsMuQBU>SjN0M|QkSeQ}O9Q0ShQsPHQ8StSwQGP6R5SyRkP;PHS(RpQQP3Q+QbQQQnRUQSPvS9S;R^QSQuR-R:QVQkR-RIQ@PvR#RuQgPqQ>RSS2R#QkRZRrQpQ[RURfR?QnQ^Q%QOPlQXQXQ%PTQbQ^R(R-QXQSR5S7QdO{QVScS;P3NUPnSwSKOvOvRrSZPvR0ScTtSZPlP}QnR=Q3PCQ>QdQdQpQEQJQOQORXQ}QxR-R-RQRmRUR:R0R?QuR7QxR(QOP1PxQ[R^RaRrS/RDPgR#TWRrQ[PlPqRLRUQ8PHQ)Q5POQSQSQ%QQRpR-QJRSS~RhRNRIRZRXR~Q}');
  const ridge = [[0.0, [24, 14, 35, 68, 30, 35, 43, 65, 72, 21, 18, 35, 13, 36, 37, 24, 37, 28, 23, 39, 24, 21, 13, 19, 13, 53, 36, 29, 38, 20, 15, 24, 21, 26, 30, 15, 17, 23, 11, 27, 35, 14, 28, 12, 25, 26, 20, 25, 17, 21, 14, 29, 18, 13, 22, 30, 25, 31, 13, 31, 21, 21, 33, 13, 24, 38, 27, 18, 27, 30, 29, 22, 19, 31, 9, 25, 9, 26, 15, 25, 23, 24, 16, 15, 19, 26, 20, 29, 26, 15, 9, 21, 29, 19, 17, 23, 16, 22, 13, 22, 20, 25, 28, 23, 26, 12, 17, 14, 22, 23, 22, 20, 18, 15, 17, 27, 15, 22, 29, 24, 19, 15, 24, 16, 25, 16, 29, 29, 23, 42, 34, 14, 19, 16, 32, 22, 25, 20, 27, 19, 21, 15, 10, 22, 21, 19, 22, 12, 16, 21, 18, 19, 18, 13, 14, 20, 24, 27, 15, 18, 17, 13, 10, 23, 12, 15, 25, 7, 17, 15, 22, 35, 26, 22, 10, 22, 24, 20, 20, 15, 8, 22, 36, 22, 11, 21, 16, 16, 14, 18, 23, 16, 18, 13, 19, 17, 19, 24, 20, 24]], [0.5, [14, 21, 22, 73, 44, 26, 19, 56, 73, 23, 46, 28, 28, 28, 46, 24, 20, 16, 52, 42, 22, 63, 27, 37, 39, 33, 40, 36, 37, 43, 31, 24, 31, 25, 12, 24, 28, 50, 37, 22, 27, 39, 26, 24, 36, 22, 26, 18, 17, 27, 37, 16, 24, 30, 22, 21, 25, 15, 19, 25, 23, 13, 20, 27, 28, 28, 27, 41, 34, 11, 26, 31, 22, 30, 41, 24, 25, 27, 26, 37, 22, 39, 22, 26, 11, 9, 15, 23, 31, 22, 27, 19, 23, 13, 20, 17, 29, 22, 48, 22, 30, 24, 10, 32, 21, 14, 20, 26, 13, 21, 19, 17, 29, 15, 14, 25, 13, 32, 37, 21, 31, 28, 24, 27, 17, 24, 25, 36, 16, 25, 14, 25, 18, 21, 36, 17, 12, 17, 18, 28, 18, 17, 36, 26, 37, 18, 35, 32, 22, 28, 30, 16, 20, 29, 30, 30, 23, 31, 18, 16, 14, 18, 13, 22, 20, 20, 16, 9, 17, 25, 5, 13, 10, 11, 12, 13, 19, 10, 27, 18, 21, 33, 27, 32, 20, 22, 21, 22, 29, 13, 27, 10, 9, 21, 14, 14, 30, 31, 9, 20]], [1.0, [11, 34, 26, 22, 16, 60, 38, 29, 45, 28, 34, 56, 16, 22, 45, 29, 34, 17, 49, 8, 39, 25, 20, 27, 16, 31, 43, 14, 30, 45, 18, 34, 20, 24, 12, 33, 21, 25, 35, 18, 29, 14, 42, 21, 39, 25, 25, 24, 26, 26, 11, 33, 13, 37, 28, 31, 12, 32, 34, 27, 19, 24, 25, 38, 19, 36, 31, 11, 10, 29, 29, 30, 13, 13, 36, 10, 21, 20, 24, 19, 33, 26, 13, 26, 32, 42, 25, 10, 38, 32, 28, 23, 17, 22, 17, 18, 17, 21, 27, 28, 31, 33, 23, 28, 16, 15, 25, 32, 21, 33, 21, 24, 21, 39, 23, 14, 16, 6, 18, 23, 10, 15, 30, 21, 25, 27, 44, 21, 16, 18, 24, 13, 27, 33, 17, 19, 21, 22, 15, 15, 27, 42, 12, 22, 28, 24, 15, 23, 32, 23, 24, 23, 20, 17, 28, 18, 24, 14, 17, 19, 22, 20, 13, 25, 19, 21, 16, 30, 32, 21, 25, 18, 21, 17, 23, 15, 12, 9, 20, 6, 25, 18, 23, 22, 24, 20, 16, 14, 17, 15, 21, 18, 20, 20, 19, 17, 12, 15, 11, 18]], [1.5, [37, 41, 19, 53, 20, 41, 45, 11, 58, 39, 29, 21, 23, 43, 43, 41, 43, 35, 57, 36, 33, 42, 32, 73, 46, 25, 28, 19, 28, 27, 21, 27, 49, 45, 24, 40, 27, 26, 29, 34, 24, 19, 22, 20, 26, 30, 30, 20, 22, 23, 29, 31, 16, 22, 29, 43, 30, 24, 10, 16, 32, 41, 16, 19, 35, 24, 18, 22, 37, 29, 24, 32, 22, 12, 19, 23, 19, 31, 22, 18, 17, 15, 21, 24, 32, 15, 22, 20, 21, 33, 22, 20, 14, 12, 8, 26, 28, 31, 29, 30, 21, 20, 31, 37, 26, 8, 22, 39, 45, 15, 11, 18, 23, 17, 19, 29, 17, 32, 35, 33, 34, 35, 36, 8, 14, 22, 20, 29, 13, 28, 22, 22, 13, 14, 19, 21, 30, 13, 28, 15, 31, 21, 29, 18, 21, 10, 13, 17, 28, 16, 17, 15, 18, 15, 30, 15, 22, 37, 11, 9, 16, 25, 27, 14, 17, 24, 25, 17, 16, 21, 29, 34, 16, 24, 20, 18, 21, 22, 34, 27, 21, 24, 16, 26, 15, 25, 22, 30, 25, 19, 16, 21, 25, 30, 11, 17, 25, 20, 15, 10]], [2.0, [23, 22, 21, 39, 45, 42, 32, 36, 77, 20, 22, 20, 24, 19, 25, 16, 44, 29, 31, 31, 31, 33, 47, 14, 28, 48, 26, 27, 19, 33, 32, 21, 16, 27, 34, 20, 25, 21, 28, 32, 20, 41, 17, 21, 40, 17, 26, 39, 16, 24, 35, 30, 30, 25, 18, 22, 17, 24, 13, 29, 48, 23, 12, 19, 18, 20, 37, 40, 19, 9, 21, 25, 33, 18, 26, 14, 18, 22, 17, 33, 23, 13, 34, 36, 28, 25, 25, 24, 20, 20, 24, 14, 13, 9, 13, 17, 17, 21, 22, 19, 17, 33, 35, 33, 19, 29, 20, 36, 38, 26, 40, 19, 19, 31, 39, 14, 11, 20, 35, 24, 30, 29, 33, 15, 21, 18, 34, 34, 33, 21, 23, 25, 29, 32, 17, 12, 28, 20, 22, 16, 19, 31, 25, 31, 10, 19, 16, 33, 17, 11, 10, 16, 21, 11, 13, 17, 12, 19, 20, 22, 23, 27, 16, 14, 20, 25, 24, 19, 18, 27, 12, 15, 23, 29, 9, 11, 19, 20, 9, 20, 20, 27, 17, 20, 17, 23, 21, 21, 19, 34, 19, 23, 18, 20, 21, 11, 17, 23, 23, 23]], [2.5, [20, 16, 11, 52, 26, 17, 13, 78, 63, 22, 16, 28, 41, 25, 6, 20, 40, 31, 46, 37, 23, 34, 24, 24, 26, 20, 37, 26, 30, 9, 12, 17, 25, 18, 27, 26, 43, 21, 32, 18, 39, 28, 33, 39, 34, 41, 15, 13, 13, 45, 31, 21, 47, 12, 34, 42, 12, 12, 23, 23, 25, 21, 26, 42, 12, 28, 39, 38, 17, 25, 32, 28, 34, 15, 19, 32, 18, 31, 48, 35, 32, 21, 8, 28, 16, 35, 22, 17, 16, 17, 22, 32, 36, 17, 23, 9, 13, 12, 14, 31, 21, 17, 24, 34, 18, 15, 15, 33, 22, 15, 40, 17, 24, 18, 18, 21, 11, 19, 34, 23, 33, 13, 28, 24, 13, 22, 29, 39, 30, 38, 40, 31, 12, 25, 27, 21, 18, 30, 21, 18, 21, 17, 24, 27, 22, 12, 34, 14, 19, 20, 20, 17, 14, 22, 17, 26, 31, 21, 11, 26, 12, 15, 15, 16, 15, 22, 11, 12, 22, 16, 10, 17, 20, 12, 12, 25, 12, 36, 25, 27, 11, 14, 23, 19, 7, 17, 33, 25, 12, 11, 15, 17, 18, 14, 19, 27, 20, 14, 11, 23]], [3.0, [28, 33, 53, 76, 31, 33, 32, 65, 45, 20, 19, 35, 34, 48, 65, 35, 35, 31, 17, 31, 39, 42, 27, 38, 25, 35, 36, 28, 20, 34, 29, 12, 22, 26, 22, 18, 21, 40, 31, 23, 27, 30, 40, 37, 30, 27, 31, 12, 21, 24, 19, 22, 15, 33, 20, 32, 23, 25, 29, 19, 20, 31, 22, 37, 19, 15, 18, 19, 30, 20, 14, 18, 27, 15, 24, 34, 47, 15, 25, 45, 9, 23, 31, 47, 20, 14, 24, 16, 15, 36, 11, 18, 25, 32, 9, 20, 36, 27, 30, 12, 19, 31, 27, 26, 26, 23, 14, 20, 15, 35, 26, 19, 22, 28, 25, 15, 18, 19, 40, 20, 21, 19, 20, 19, 26, 24, 39, 31, 25, 34, 25, 36, 31, 24, 38, 28, 21, 15, 18, 25, 14, 30, 29, 23, 21, 30, 29, 26, 19, 22, 16, 26, 38, 17, 31, 24, 25, 22, 25, 17, 26, 22, 31, 24, 29, 24, 25, 23, 23, 19, 16, 15, 11, 22, 22, 21, 32, 28, 14, 21, 12, 24, 17, 23, 10, 20, 17, 9, 24, 18, 30, 22, 15, 15, 18, 27, 11, 22, 20, 26]], [3.5, [10, 41, 32, 49, 22, 40, 38, 42, 77, 36, 47, 18, 36, 35, 42, 21, 26, 26, 40, 37, 25, 16, 13, 41, 16, 37, 22, 20, 55, 21, 25, 30, 13, 18, 23, 29, 27, 20, 37, 27, 33, 35, 33, 30, 29, 15, 30, 31, 25, 28, 22, 23, 30, 17, 28, 17, 21, 20, 13, 18, 31, 34, 41, 34, 26, 22, 31, 55, 29, 37, 28, 33, 40, 17, 52, 27, 16, 11, 8, 34, 36, 22, 38, 35, 42, 18, 30, 16, 22, 39, 25, 20, 25, 16, 23, 28, 28, 15, 20, 23, 25, 20, 10, 14, 27, 17, 21, 24, 28, 28, 14, 16, 28, 10, 17, 26, 23, 17, 26, 21, 21, 13, 15, 19, 28, 19, 26, 19, 20, 18, 17, 37, 8, 9, 18, 21, 22, 14, 16, 11, 19, 16, 21, 14, 25, 15, 25, 19, 17, 29, 20, 23, 29, 23, 17, 17, 17, 26, 13, 11, 35, 20, 15, 15, 23, 18, 20, 18, 8, 30, 22, 12, 12, 28, 14, 27, 14, 14, 18, 21, 20, 11, 20, 21, 13, 36, 19, 20, 13, 18, 15, 18, 25, 20, 19, 13, 12, 29, 31, 25]], [3.694, [40, 27, 34, 58, 30, 44, 29, 28, 65, 39, 28, 17, 16, 16, 34, 21, 63, 31, 20, 27, 52, 14, 20, 35, 22, 41, 53, 28, 38, 26, 26, 28, 36, 46, 40, 38, 27, 30, 64, 27, 39, 28, 52, 27, 30, 40, 33, 29, 30, 27, 29, 17, 12, 22, 32, 31, 25, 46, 69, 121, 25, 28, 39, 30, 16, 18, 38, 23, 34, 26, 30, 34, 13, 38, 32, 35, 28, 19, 23, 31, 28, 20, 35, 37, 34, 32, 22, 9, 21, 15, 16, 31, 29, 20, 43, 21, 10, 17, 6, 26, 23, 37, 31, 34, 20, 16, 30, 18, 14, 31, 21, 24, 26, 20, 24, 30, 16, 55, 82, 22, 18, 20, 33, 24, 16, 18, 31, 31, 25, 28, 25, 34, 33, 26, 12, 25, 19, 18, 35, 22, 17, 17, 28, 32, 34, 34, 12, 23, 27, 18, 23, 21, 17, 11, 25, 27, 13, 23, 30, 27, 25, 17, 21, 28, 15, 13, 21, 17, 18, 19, 19, 26, 14, 12, 20, 23, 35, 56, 23, 7, 11, 27, 14, 19, 20, 10, 20, 18, 13, 15, 26, 24, 18, 15, 11, 18, 19, 25, 24, 25]], [4.0, [39, 18, 27, 33, 28, 57, 47, 39, 42, 63, 46, 39, 46, 38, 44, 29, 35, 22, 35, 53, 52, 51, 19, 34, 39, 22, 41, 45, 33, 29, 28, 21, 20, 45, 20, 21, 33, 17, 44, 28, 14, 13, 35, 21, 28, 31, 31, 28, 21, 28, 16, 19, 22, 21, 28, 22, 27, 23, 170, 305, 24, 31, 41, 22, 49, 47, 53, 21, 25, 32, 36, 37, 19, 17, 32, 23, 23, 13, 25, 22, 37, 43, 46, 28, 28, 40, 42, 31, 44, 37, 40, 28, 30, 33, 26, 16, 18, 29, 27, 28, 37, 27, 37, 30, 15, 15, 15, 10, 29, 56, 32, 33, 29, 21, 19, 16, 21, 111, 187, 28, 32, 18, 25, 19, 22, 20, 21, 25, 21, 29, 30, 23, 18, 17, 15, 29, 10, 46, 40, 20, 23, 25, 16, 25, 20, 24, 17, 13, 28, 25, 13, 21, 22, 37, 29, 36, 17, 19, 16, 28, 30, 25, 20, 20, 23, 25, 16, 17, 27, 24, 9, 17, 16, 11, 8, 32, 59, 93, 22, 12, 10, 25, 20, 11, 24, 19, 28, 19, 28, 20, 17, 20, 17, 28, 26, 17, 19, 33, 11, 25]], [4.5, [45, 57, 34, 31, 45, 23, 24, 55, 48, 24, 34, 51, 22, 22, 85, 49, 44, 54, 64, 29, 34, 34, 30, 77, 54, 47, 32, 33, 27, 31, 27, 44, 50, 28, 25, 30, 51, 51, 37, 36, 47, 40, 27, 36, 37, 35, 15, 37, 38, 51, 28, 39, 14, 59, 43, 29, 42, 61, 271, 541, 20, 44, 39, 13, 29, 13, 29, 47, 27, 39, 31, 20, 19, 28, 27, 34, 17, 19, 29, 24, 35, 45, 33, 18, 28, 32, 28, 33, 33, 41, 24, 18, 24, 34, 28, 35, 47, 36, 10, 19, 44, 32, 52, 32, 38, 33, 17, 14, 23, 21, 25, 25, 34, 40, 21, 32, 24, 119, 305, 36, 37, 18, 46, 30, 28, 18, 17, 24, 23, 28, 29, 40, 31, 27, 31, 37, 29, 25, 27, 36, 42, 20, 21, 30, 25, 37, 41, 30, 43, 15, 15, 33, 22, 25, 25, 37, 23, 31, 33, 12, 25, 27, 25, 25, 26, 30, 15, 15, 20, 26, 16, 24, 18, 26, 15, 34, 80, 200, 33, 41, 40, 14, 25, 33, 30, 22, 16, 33, 32, 26, 26, 17, 24, 12, 36, 21, 20, 18, 33, 25]], [5.0, [28, 43, 38, 44, 49, 28, 57, 36, 64, 38, 43, 67, 25, 37, 131, 70, 42, 59, 72, 32, 28, 30, 26, 40, 34, 79, 62, 35, 32, 52, 34, 43, 39, 18, 26, 21, 31, 18, 13, 25, 75, 21, 16, 27, 113, 49, 36, 26, 55, 24, 62, 45, 50, 35, 44, 44, 35, 56, 659, 1399, 50, 36, 54, 67, 26, 27, 53, 32, 40, 33, 45, 21, 30, 77, 72, 33, 20, 46, 24, 20, 31, 35, 41, 21, 46, 36, 11, 26, 22, 19, 28, 33, 27, 21, 20, 19, 34, 22, 18, 52, 16, 23, 21, 31, 11, 37, 32, 50, 20, 36, 40, 38, 18, 19, 45, 32, 80, 376, 802, 87, 74, 45, 39, 33, 17, 34, 11, 13, 34, 53, 26, 29, 24, 19, 12, 19, 27, 27, 19, 22, 33, 60, 26, 31, 29, 27, 21, 36, 28, 28, 23, 31, 29, 30, 39, 29, 23, 40, 32, 21, 55, 39, 21, 17, 14, 8, 23, 18, 56, 30, 22, 29, 26, 46, 31, 92, 212, 462, 53, 44, 38, 29, 32, 11, 23, 20, 14, 15, 39, 32, 15, 33, 32, 39, 17, 21, 20, 25, 23, 24]], [5.5, [25, 42, 31, 68, 21, 20, 30, 19, 70, 33, 43, 57, 34, 40, 44, 39, 27, 39, 45, 31, 40, 31, 16, 17, 28, 52, 22, 37, 14, 64, 44, 36, 23, 43, 40, 16, 12, 25, 48, 24, 50, 20, 45, 30, 54, 33, 34, 34, 29, 44, 29, 34, 21, 25, 25, 39, 13, 33, 176, 346, 18, 16, 27, 34, 31, 29, 21, 37, 31, 19, 39, 18, 20, 50, 52, 16, 31, 27, 37, 36, 28, 28, 24, 16, 15, 23, 25, 15, 35, 44, 38, 20, 44, 32, 22, 21, 29, 21, 26, 15, 23, 33, 39, 34, 19, 34, 27, 35, 27, 54, 25, 35, 23, 29, 29, 37, 17, 60, 201, 23, 32, 25, 55, 25, 14, 8, 22, 30, 26, 20, 32, 44, 12, 23, 27, 27, 23, 27, 31, 24, 27, 16, 23, 29, 36, 30, 15, 16, 32, 23, 27, 30, 22, 27, 13, 15, 39, 27, 35, 19, 44, 20, 26, 21, 20, 38, 25, 27, 20, 25, 22, 20, 21, 26, 29, 20, 50, 106, 49, 22, 29, 16, 26, 26, 20, 20, 21, 15, 15, 36, 44, 33, 24, 26, 20, 12, 18, 15, 31, 18]], [6.0, [46, 20, 31, 96, 49, 42, 60, 53, 90, 56, 48, 69, 46, 49, 42, 43, 48, 37, 20, 32, 55, 34, 29, 47, 56, 25, 42, 40, 51, 61, 38, 31, 51, 57, 48, 50, 83, 53, 36, 48, 92, 55, 54, 23, 31, 35, 35, 44, 49, 42, 43, 35, 15, 36, 51, 32, 25, 61, 656, 1348, 51, 51, 41, 42, 45, 42, 29, 53, 44, 40, 57, 30, 21, 33, 31, 51, 39, 48, 52, 37, 33, 59, 42, 30, 24, 40, 39, 30, 30, 32, 45, 50, 61, 41, 45, 40, 56, 44, 45, 74, 44, 37, 42, 35, 49, 55, 32, 35, 40, 29, 21, 23, 33, 44, 46, 42, 82, 331, 733, 60, 44, 33, 35, 39, 23, 38, 46, 21, 19, 29, 40, 21, 24, 32, 31, 29, 41, 44, 14, 29, 35, 21, 39, 34, 21, 26, 17, 26, 34, 34, 33, 20, 26, 20, 32, 35, 29, 42, 38, 31, 37, 30, 22, 39, 33, 12, 35, 24, 16, 25, 17, 24, 35, 30, 45, 76, 213, 440, 47, 51, 30, 23, 33, 25, 41, 16, 33, 21, 28, 18, 17, 14, 27, 31, 43, 29, 24, 31, 20, 32]], [6.5, [47, 37, 25, 47, 37, 49, 48, 58, 49, 30, 39, 33, 53, 42, 53, 30, 75, 31, 52, 61, 44, 32, 50, 39, 21, 76, 37, 67, 53, 86, 45, 59, 49, 49, 71, 33, 43, 59, 40, 57, 66, 46, 58, 26, 41, 52, 32, 40, 28, 32, 37, 31, 21, 30, 21, 38, 45, 65, 748, 1513, 73, 80, 39, 59, 52, 29, 27, 47, 35, 45, 61, 42, 21, 73, 53, 40, 45, 51, 69, 35, 44, 37, 27, 16, 37, 29, 38, 29, 53, 44, 29, 31, 38, 36, 27, 45, 40, 28, 43, 47, 25, 42, 37, 33, 32, 35, 37, 29, 39, 16, 20, 32, 53, 33, 40, 35, 76, 377, 760, 86, 75, 60, 44, 28, 26, 54, 40, 31, 48, 18, 48, 27, 64, 56, 25, 15, 52, 55, 53, 31, 34, 46, 21, 42, 32, 42, 27, 30, 24, 35, 39, 24, 35, 32, 23, 32, 29, 24, 36, 36, 78, 31, 33, 32, 25, 30, 39, 28, 29, 41, 34, 18, 32, 21, 21, 54, 175, 356, 60, 52, 35, 40, 31, 28, 21, 36, 27, 40, 25, 28, 38, 43, 36, 33, 29, 21, 40, 20, 16, 29]], [6.806, [115, 124, 130, 89, 66, 122, 65, 125, 87, 67, 58, 127, 90, 94, 489, 335, 136, 131, 407, 107, 101, 55, 162, 82, 94, 171, 109, 145, 106, 230, 90, 67, 40, 172, 99, 86, 56, 64, 68, 70, 343, 92, 45, 77, 467, 63, 72, 180, 331, 102, 96, 163, 72, 93, 92, 74, 82, 52, 258, 1330, 71, 115, 85, 56, 90, 69, 252, 112, 77, 90, 171, 54, 127, 244, 410, 55, 27, 82, 95, 77, 63, 32, 62, 52, 89, 117, 106, 63, 146, 95, 98, 78, 94, 87, 40, 46, 144, 111, 132, 153, 64, 85, 104, 210, 90, 145, 68, 180, 46, 112, 151, 63, 77, 58, 106, 101, 160, 68, 1492, 104, 122, 75, 46, 48, 58, 98, 97, 93, 78, 103, 62, 143, 109, 323, 54, 33, 66, 105, 62, 72, 56, 34, 64, 68, 136, 80, 73, 90, 85, 104, 103, 72, 55, 51, 38, 60, 55, 82, 105, 223, 27, 64, 288, 155, 104, 81, 126, 72, 76, 83, 116, 51, 73, 118, 140, 172, 82, 1304, 100, 208, 91, 80, 121, 127, 107, 63, 90, 52, 133, 74, 65, 85, 254, 44, 68, 95, 166, 60, 54, 75]]].map(([day, l]) => ({ day, a: l.map(v => v / 1e4) }));
  const line = [31, 34, 16, 27, 23, 22, 26, 37, 32, 16, 36, 21, 25, 15, 15, 33, 13, 28, 24, 35, 39, 15, 25, 49, 34, 57, 20, 37, 25, 22, 44, 25, 41, 18, 31, 21, 16, 18, 36, 36, 33, 20, 33, 48, 21, 27, 14, 14, 22, 25, 41, 27, 34, 29, 33, 24, 20, 22, 22, 25, 23, 23, 21, 26, 27, 26, 22, 53, 14, 31, 23, 24, 19, 19, 33, 19, 46, 46, 26, 33, 35, 39, 28, 24, 18, 32, 31, 30, 48, 151, 190, 211, 234, 262, 244, 301, 305, 297, 285, 313, 310, 370, 408, 373, 420, 400, 414, 459, 541, 580, 552, 574, 530, 551, 558, 535, 587, 1455, 1475, 1472, 1399, 1387, 1345, 1130, 1007, 998, 775, 582, 498, 410, 392, 313, 346, 365, 433, 482, 473, 583, 1039, 1220, 1315, 1414, 1470, 1338, 1348, 1153, 1264, 1038, 1122, 656, 528, 1430, 1370, 1294, 1038, 948, 1513, 753, 726, 1903, 1033, 1406, 3073, 1560].map((v, i) => [i / 24, v / 1e4]);
  // 16 rollers of 0.331 in on a circle of 2.815 in, contact angle 15.17 degrees
  const turn = 2000 / 60, g = 0.331 / 2.815 * Math.cos(15.17 * Math.PI / 180), parts = { shaft: turn, cage: turn / 2 * (1 - g), roller: turn * 2.815 / 0.331 / 2 * (1 - g * g), pit: turn * 2.815 / 0.331 * (1 - g * g), outer: 8 * turn * (1 - g), inner: 8 * turn * (1 + g) };
  return { fs: 20480, get day0() { return a(); }, get day5() { return b(); }, ridge, line, parts, turn, alarm: { line: 532, size: 532 } };
})();

/* Ground vibration test of an F-16: a shaker pushes under the right wing, sensors measure the answer. Used by the section on spectra. Needs nothing.
   Data: J. P. Noel and M. Schoukens, F-16 Aircraft Benchmark Based on Ground Vibration Test Data, 4TU.ResearchData, doi:10.4121/12954911, license CC BY-SA 4.0. This file keeps that license.
   Changed: means of eight periods of the seven tests with a sum of waves from 2 to 15 Hz, rounded, spectra of them. Written by tools/make-f16.py.
     F16.force            RMS force of the seven tests in N
     F16.f(i)             frequency in Hz of the line i of F16.H, from 2.00 to 14.99 Hz, 400 / 8192 Hz apart
     F16.H(l)             response function of the test l = 0 ... 6: [[real, imaginary], ...] in m/s² per N, acceleration of the wing beside the mount of the payload, divided by the force
     F16.tip(l)           [frequency, amplitude in m/s²] of the payload at the wing tip, the largest of each group of five lines, 0 to 60 Hz
     F16.inside, F16.beyond     RMS acceleration of the payload in m/s² below and above 15.3 Hz
     F16.record(l)        { force, tip } of the first 2 s of a period, every second reading, for l = 0 and 6 */
const F16 = (() => {
  const A = '#%()*+,-./0123456789:;=>?@ABCDEFGHIJKLMNOPQRSTUVWXYZ[]^_abcdefghijklmnopqrstuvwxyz{|}~', K = A.length, H = K * K >> 1, read = (s, d) => Array.from({ length: s.length / 2 }, (_, i) => (A.indexOf(s[2 * i]) * K + A.indexOf(s[2 * i + 1]) - H) * d), kept = {}, once = (k, g) => kept[k] || (kept[k] = g());
  const re = ['R6R0R,R)R#Q}Q{QyQxQvQsQrQpQnQlQiQeQdQ_Q[QZQVQSQNQEQ>Q0PxPXP@QNS4RxRXRCR.QvQbQSQRQ~RhR{RqRiRXRRRLRDR>R8R3R/R*Q~QyQsQnQgQ^QTQFQ-PePHQ)SvSTS/RjRYRNRHR8R1R-Q}QyQvQpQeQbQbQUQRQOQAQ7Q-PsPlPVPCO8O}RLQwQWPyPjP3OoO-NdM[L.K5FK;;SCeY^:[JY*WOVVV?UVU1TrTaTJTAT?S{SnShS_SUSIS?S9S.R~RrRgRYRLR;R(QgQLP~PEOJNzO:U=X{X=WGVUV,UhUFU2U#TnTbTXTRTKTCT@T8T5T/T+T(T#S|SxSwSuSsSqSoSmSkSjSiSiSgSfSeScSbSbS_SaS^S^S]S[S[SZS[SZS[SXSYS[S[S[S^SYS]S_S]S[SYS_SWSNSESGSFSHSJSISLSJSKSLSKSLSLSLSLSLSLSMSNSMSNSNSNSOSOSOSOSQSQSQSPSRSRSRSSSTSTSSSUSWSUSUSYSWSXS]SXS]S^S[SbS_Sd', 'R3R.R+R(Q~Q|QzQxQwQuQsQqQoQmQkQjQfQeQcQ_Q[QXQRQLQBQ8Q)PnPPPGR7S0RjRNR:R%QnQZQUQkRPRpRtRjRaRQRLRGRAR;R4R/R,R%Q{QwQpQjQdQXQOQ@P{PWPtRlS^S>RuR[RSRERBR1R,R*QxQtQqQnQdQYQ]QTQMQLQ8Q0Q)PkPaPIOwObQ^R+QcQ5PaP[OxOYNZN4M*JeJkF:EN]m^pZxZ%X3W;V>U|UMTvTcTVTET8T4SySlSbS[SPSES;S6S+R|RpReRURGR7Q}Q]QGP|PHOJOXQ6UdX7WpW1VHU|UdU?U*TwTgT^TUTPTHT@T@T5T2T-T)S~S~SzSxSvSsSqSpSnSkSjSiSiShSfSeSdSbSbSaSaS_S^S^S]S[S[SZS[SZSZSXSYS[SZS[S_SYSYSZSYSYSXSZSRSLSHSISGSISKSISKSJSKSKSKSLSLSLSLSMSLSLSNSMSNSNSNSOSOSPSOSQSQSRSPSSSRSSSSSSSTSSSVSVSUSUSYSWS[S_SYS^S[S^SbSaSd', 'R0R,R)R#Q}Q{QyQwQvQuQrQpQpQnQlQkQiQfQdQ_QYQVQOQIQ>Q2PzPcPHPiRcS%R_RFR3QyQhQZQeR6RhRkRjRbRWRLRFRCR;R8R1R,R)Q|QxQtQlQfQ]QRQGQ1PjPXQXSkSMS)RfRSRLRCR;R/R%R%QwQrQkQjQ]QXQUQOQGQHQ,Q,PxPYPHP:OgPYQaQeQ@PzPUP7O]O@M}MQKTIWI:F}]V^/[SYCXBW:V]UpUYU:TnTXTLT>T1T*SsSeSZSTSKSCS6S.R~RvRiRZRMR:R*QoQJQ)PYP%O.PjU^W^WSW(VVU{U_UIU/TwTkT_TUTOTITAT;T9T1T.T*T)S|S{SxSwSsSrSpSpSmSjSiShShShSeSeScSaSbSaS_S^S]S^S[S[SZSZS[SZSZSYSZS[SYSZS^SYSXSXSYSYSVSWSPSISJSHSFSISJSJSKSKSKSLSKSLSMSMSMSNSMSMSMSNSOSNSOSOSOSPSPSRSRSQSRSSSRSSSTSTSUSTSVSWSVSTSWSZS^S^S]S_S^S_ScSbSf', 'R/R)R(Q~Q}QzQwQwQvQsQrQqQrQoQmQjQiQfQbQ]QWQRQMQGQ8Q(PpPZPJQ[RpRmRPR:R+QrQeQkR-RYRiRdR[RVRNRERER@R@R7R/R+Q~QwQrQqQhQiQUQLQ=Q)PiP|RGSZS.RiRZRHR8R6R:QuR#QsQoQcQRQsQBQmQMQFPbQdQ0P^Q@P;OtP~Q2QcQ@QSPzPZPQP1OCPoOeO8L>L.P9T8Y~Y@W2V{V3VKUWTzTnU3TAT7T3S|SyT*SbSYSPSKSCSBS3S*RwRtR]RIRDR;QwQpQUPPO~POP(SJUtW2VHUhV2U@UKU7TiTcTiTHTJTVT7T:T-T:S}T.T%S{SuStS|SxSlSuSqSpScShSiSeSeSiSfSfS_SaSaSbS^S^SZS]SZSXS[S]SZSYSZSYSXSZSXSXSZSWSUSUSUS[SPSLSLSFSGSFSGSGSGSISKSJSISKSKSMSNSLSLSNSLSNSNSNSOSOSNSPSOSQSQSPSQSQSSSSSSSTSUSVSWSWSWSVSXSZSZSZS_S_S]SaSbSbSfScSh', 'R.R(R%Q}Q}QyQxQwQvQtQsQqQrQoQlQkQhQfQcQ[QUQQQLQEQ6Q#PmPXPUQ~RoRgRIR6R(QmQiQwR@RbRhR_RURTRKR>RDR>R?R6R+R(Q{QwQpQqQbQfQSQIQ6P{PhQ3RdSNS)RbRSRGR6R2R8QuQ~QsQmQiQOQkQ:QcQPQHPbQZQ+PaQ7P)P6Q5QJQRQ2Q@Q)PBPFP5NxQ4OkO;LiLfR-V_YDXFVlVyU|U~U=ThTaU/T8T;T5SvSvT(S[SUSOSFSCS?S2S(RuRoRXRER@R3QuQvQBPUO{PgPsT(UgW?V*U[UzU:UCU,T^TZTcT?T>TUT5T.T-T5SsT*SzSwSvSoS}SySkStSpSlSaSiSkSeSdSfSfSeS_SaSbS_S^S]SZSZSZSYS[S[SZSXSZSZSXSZSWSWSXSWSTSUSUSZSNSISFSISFSHSFSFSGSFSKSKSHSJSKSLSNSLSMSNSKSNSMSNSOSOSNSPSOSQSQSPSQSQSSSSSSSTSTSVSWSWSWSWSZS[S[SZS_S]S]S_ScSdSeSdSi', 'R-R(R#Q|Q|QyQwQvQvQtQsQrQrQpQkQiQgQeQcQZQUQPQIQDQ3P|PjPWPhR?RlRaRDR3Q}QkQnR*RNReRfRZRQRQRHR;R@R;R:R5R)R#Q{QuQlQpQ]QeQOQFQ/PwPiQKRvSDRwRZRMRCR8R7R6R%R%QuQmQjQOQdQ8Q^QJQBPjQWQ#PdQ%P+PWQCQ[QSQ/Q1P|P@P8P3O/P{OfNqM^N%SBWSXVWhVfV}UwUkU5TkTUT{T1TDT8SqSoS~SXSRSOSESAS=S0R}RuRiRVRCR5R*QrQuQ@P_P/Q)QdTMUfW/V#UZUiU2U:TxTXTOTYT:T7TLT:T)T,T3SxS}S|SxStSoSzSxSkStSpSkSbShSjScScSeScSdSaS_ScS_S]S[SYSZSZSYS[S[SZSXSYSXSXSZSXSVSWSVSUSTSVSYSMSISESJSDSISGSHSFSFSJSJSHSKSKSKSNSKSMSMSKSNSMSNSOSOSNSPSOSPSRSPSQSQSRSSSSSSSTSWSWSXSXSWSZS[S[S[S_S]S]S_SdSfSfSeSi', 'R,R%R#Q|Q{QyQvQwQvQtQsQsQqQpQkQiQgQdQcQXQTQPQFQDQ1PyPfPXQ#RLRiRZR@R0QyQjQtR8RVReRcRWRORLRGR8R=R9R9R4R#Q~QzQsQkQpQZQeQKQCQ-PvPkQ[RyS:RlRORFR=R1R5R/Q}QyQpQgQmQDQTQ.QSQ:QKPgQPQ/PTP}P9Q+QdQeQTQ+PsPwP=P*P7O>PUP2OAOBP9TjWbWIVtVCVUUTUCTrTlT>ToS|TCT3SlSjS|SUSOSMSBS@S9S-RzRvRfRVRAR6R0QrQpQLPtPaQTR^TgUnVhUvUMUTTvU-TtTNTETPT6T)THT3SzT#T0SvSuSySvSpSmSySvSkSrSmSiS_SfSiScSbSbSdScS_S^SdSaS[SYSYSXS[SYSZS[SYSXSXSWSWSZSXSVSWSUSUSPSUSTSKSCSCSKSCSISGSISFSGSISISGSKSKSKSNSKSMSMSJSNSMSOSOSPSNSOSOSPSQSPSQSQSSSTSTSSSTSWSWSXSXSXS[S]SZS]S_S[S]S_SfSeSgSeSk'],
    im = ['R1R-R+R+R)R)R)R(R(R(R(R(R(R(R)R)R(R+R+R-R/R3R2R3R3R6R=RHRdSNU+SsRpRPRCR@RCRMReS5SeSIRzRZRIRBR;R6R5R1R1R/R0R/R/R/R0R0R1R3R5R:RCRbS^UpT@ReRHR?R0R,R-R)R+R%R*R+R,R-R%R+R/R(Q}R.R#R,R3R)R.R=RUR]T^TPSARWRERUR,R[RcRiR6R~TsWEaBsD[]UCSkSBS,R_RCR@RPRDR2R6R=R3R-R-R3R2R0R3R3R7R6R2R5R7R9R?R>RJRPRWRjS@S~UnZc[sW5TUS[RyR[RERGR:R4R7R4R2R-R/R-R+R,R,R+R)R+R)R)R(R)R*R)R)R(R(R(R(R%R(R(R(R%R(R(R(R%R#R%R(R%R%R#R%R%R#R#Q~R%R(Q}Q~R#Q{QyQxQyQyQuQtQlQkQrQuQyQzQ{Q|Q|Q}Q~Q|Q~Q~Q~Q}R#R#Q~Q~Q}Q}Q~Q~Q~Q~Q~Q~Q~Q~Q}Q~Q~Q~Q~Q~Q~Q~R#Q}Q~Q~Q|Q}Q}Q|R%Q}Q|QzQ}Q|Q}Q|Q~', 'R0R,R+R*R)R)R)R)R)R)R)R)R)R+R+R,R-R,R-R,R-R.R.R0R4R6R=RMRsSwTqSMRfRNRCRARIRYRwSJSWS)ReRORBR@R9R5R3R1R1R0R0R.R0R.R0R1R1R3R4R>RJS)T5UgSbRQRHR@R,R,R+R,R,R%R+R,R-R*R*R)R0R%R)R3R)R5R5R/R2RIRcSfT9S%RvRRRIRdR6RpRpRzR(T,W#]>t0dMVaTqSPS/S?R]RNRIRPRJR1R6R?R2R3R2R5R2R4R6R3R7R7R3R8R:R9RBRARPRURbRsScTDVE[-YmV8T4S^RzR]RIRLR:R1R:R3R3R.R2R.R.R,R+R,R)R+R)R(R(R*R+R*R)R(R)R(R)R%R(R(R%R%R(R(R(R%R%R(R(R%R%R%R(R%R#R#R#R%R%Q}Q}Q|Q{QyQvQyQxQuQrQnQnQtQuQyQyQzQ|Q|Q}Q~Q|Q~Q~Q~Q}Q~Q~Q~Q~Q}Q~Q~Q~Q~R#Q~Q~Q~Q~Q}Q~R#Q}Q~Q}Q~Q~R#Q~Q}Q}Q}Q}Q|Q~R%Q{R#Q|Q}Q|Q|Q|Q~', 'R.R,R+R*R)R)R)R)R)R)R*R*R+R+R,R+R-R-R,R+R,R-R.R0R5R8RARXS3TMTFS3RaRORFRFRURoS5SMS8RhRTRHR=R>R7R5R2R2R1R1R/R0R1R/R2R2R2R5R4RGR_S^TeTJS)RHRDR>R,R,R(R,R,R)R,R)R,R+R-R,R+R*R.R0R,R0R4R5R9RSS3T?SQRiR^RRRNRbRVRjS%SHRyUcZ*eRnF[#TiT5RJRoRrRaRTRIRHRHR:R6R?R/R6R6R4R1R5R7R3R8R9R4R9R=RARFRHRURaRwSETIV/XZZ-W1T_SPS.RkRSRBRER4R1R5R3R1R.R0R/R-R,R-R,R+R*R)R)R)R*R*R*R)R)R(R)R)R(R(R(R%R%R(R)R(R(R%R%R(R%R%R%R(R#R#Q~R#R#R#Q~Q{QzQzQyQvQxQwQtQqQqQoQtQuQzQzQzQ|Q|Q}Q~Q|Q}Q~Q~Q}R#Q~Q~Q~Q~Q~Q~Q~Q~R#Q~Q~R#Q}Q}Q}R#Q|Q~Q}Q~Q~Q~R#Q}Q}Q~Q~Q{Q}Q|QyR#Q{Q~Q{Q|Q|Q|', 'R-R+R*R+R,R*R*R*R*R+R+R,R+R,R*R*R*R-R*R+R+R.R/R2R5R;RIRiScT]SiRvR_RPRMRLRgS+SCS4RrRPRGRAR5R8R8R3R7R4R/R2R,R.R4R5R2R5R2R=RARUR|S}TISQRoR;RNRKR5R/R6R3RER6R2QyR=R@REROR8RgR/Q]RKR9RhSES=RrSAS5S,RSRJR^RnR9SMS8TwSQVYYGXIao[JXgT{U>RjS=S;S%RUR5R^R]RER=RKR/RAR4R9R5R9R>R:R7R9R8R5RCRIR6R_RnR}R|SRU(X#WdW;U,T%S.S,RzRVQ{RLRHR=RCRGR8R=RIR8R/R=R8R3R/R1R,R(R(R:R*R-R,R+R+R,R*Q|R-R#R(R#R%R)R*R)R(R)R*R%R(R%R%Q~Q~Q~Q}Q}Q{Q}QzQvQxQzQtQwQwQsQqQtQpQxQuQzQwQ}R#Q|Q~R#Q}R#Q}Q~Q~Q~Q}Q~Q~Q~Q}Q}Q}Q~Q}Q~Q}R#Q|Q}Q|R#QzQ}Q|Q{Q}Q|Q}QzQ{Q~Q}Q{Q{QzQ{Q{QzQxQwQxQ|Qw', 'R,R+R*R+R-R+R+R+R*R,R-R*R*R+R*R*R*R-R)R+R+R.R/R2R8R>RNRtSzTTSTRoRYRRRQRTRmS2S?S#RiRHRDR?R3R8R9R1R5R1R0R2R,R3R2R3R6R7R0R?RER^S,T/T1S;RdR9RGRIR3R1R3R7RFR1R6QyR:RERGRMRBRlR1QpRXRFS*SSSlR}S1RyS)RTRORpR~R[SMS3ULT#WdZ[Ws^FXoWHTmU%RlS=S%RsRQR3R^RWRBRERKR2RER8R8R6R9R=R:R8R8R>R6RBRQR=RfRpR}SKSjU[XSWEVMTQSaRyS%S*RYR2RIRHRFR8RJR:R3RHR:R2R6R;R3R,R5R.R*R,R4R+R,R0R+R,R*R)Q|R-R%R)Q~R%R)R)R*R%R)R*R%R)R%R%Q~Q~Q~Q|Q}QzQ|QzQtQxQyQtQvQxQrQoQvQpQxQvQ}QwQ}R#Q}R#R#Q~R#Q~R%Q~Q}Q~Q~Q~Q~Q}Q}Q}R#Q}Q~Q|Q~Q|Q}Q}Q~QzQ}Q|Q{Q}Q{Q}QyQ}Q}Q|Q{QzQyQ{QyQzQuQxQwQ|Qw', 'R,R*R*R+R,R+R+R+R+R,R-R*R*R+R*R+R*R,R)R+R+R/R/R4R;RARUS(T3TCSDRhRVRSRSR^RtS5S3RsRaRCRBR=R3R8R7R1R4R/R0R1R.R3R1R3R6R7R4RCRHRhS:T9SuS,R_R6R?RBR5R1R6R9RFR2R9Q~R?RGRARHRKRiR+R(RVROS7SES{S>S4RwR~RVRYRqS3R|SIS2U|T}Xc[LXd]0WMVUTHTjRlS2R~RgRSR;RXRRRCRFRMR5RGR7R7R7R9R;R=R:R8R@R6RBRRRBRjR{S=SeT4UkXPW-UvT?SNS-RwS)RYR6RFRBRIR7RJR?R6RFR8R5R3R;R0R*R4R-R+R.R0R*R,R/R*R.R*R)Q}R-R(R)Q~R(R)R)R*R#R)R)R%R(R%R%Q~Q~Q~Q|Q|QyQ{QyQsQwQxQsQvQvQoQmQtQoQxQyQ~QyQ}Q~Q~R#R%Q}R#Q~R#R#Q~Q~Q~Q~Q~Q~Q}Q}R#Q|Q~Q|Q}Q|Q|Q}Q~QzQ}Q|Q|Q}Q|Q|QyQ|Q|Q|QzQyQ{Q|QxQ{QuQyQvQ|Qw', 'R,R*R*R+R,R+R+R+R,R,R,R)R*R*R*R+R)R-R)R*R,R0R0R5R>RCR]S6T@T/S6RdRURURVRfRyS2S)RlRWR>RAR>R2R9R7R1R1R1R1R.R0R3R1R0R8R8R5RDRORqSCT2SWRuR[R2R8R9R>R4R9RCRIR1R6Q|R?RPR;RHRVRjR#R;RiRoSTSWT6SJS-RzR~RZRlS3SSS5SSS;VZVMYK[2WRYnVJUWT>TIRkS.RtR^RMRARMRORCRERKR5RHR5R7R9R8R;R>R;R9RBR7RERTRFRlRxSVSxTBUrWkV^U3S{SCS;RxS-R]R8RJR=RQR4RJRBR6RBR;R5R0R?R3R.R4R0R,R/R0R,R*R0R+R/R*R+Q~R.R)R)R#R%R*R(R+R%R*R+R%R(R#R%R#Q~R#Q|Q{QxQxQyQrQxQvQrQtQsQmQlQtQoQzQ|Q|QzQ~Q~Q~Q~R#Q}R#Q~R#R%Q~Q~R#Q~Q~Q~Q}Q}R#Q|Q~Q|Q}Q{Q|Q}Q}QyQ}Q|Q|Q|QzQzQzQ|QzQyQyQxQzQzQxQyQsQzQtQzQu'],
    tips = ['2_4/4Y3a2O2.3A3#=79C;t>Z@>CkE5BWCi@f=9>gD:F-?i=S@7BfF8E_FeLtMQGRERD1B}A;EXIaGdEdDtDFD%CjCVCFC=C2C1C/C-BTBXBTBSBNBOBNBNBSBTBT1b3G2l5?6p;K8g7/343e2N1#1f1Y0k/]/h1F2f06.}1.08/a1]2]2J3p2P2P1b/K/o/^/|4?1A1~0X1g0U3S2=3n3h1u0Y/e/6/6.e0,/6/u.M/D/j0p/E/*/7.F/|131Q1F1)1#0A270%-i.M.B/50|2^1]1]/S/o/;0j0f1V0;0i1~142{404]5t3u372L.c1v1B1L2%1G1}282,3g0L2W231:0P060{07/M1[1C2I2R2a1I0r0C/M.?.o-}.K.X,1,C+z.--;/I-f/-0g.v/C.>/S42/R.m.i.z-6030_0g.(-v.o/g/U/X.K-n.P.x,R-:,;-G-N.G-(+B,4-,-U,D,]-O+j)h,c,8,e,2*K+y*~', '2l3u58462D271}4[>y=#?K@dBiFSGYEEF*BX?(ASFrHWAM?~BnEBH+EhIJN|MmIYGcFHE6CQH2KLIsGuG4F^F@F*ErEbEWENENEEE@DsDsDqDoDkDmDkDkDpDoDq4g6R4w8^;0?G;g9M6w6U692~5a5*4r3/215#4m454h4B334F425Y6R6x5u4b2z4A3e3c446~4h696Q5l7l6*797>4a3~3q1@3w4@2]4F3B2E2{4/444K2t3)49445a6}6P7u5c6h4^4+1k1w0y2?3Z3s4Q2z3i2#3@3N3_362y5U4V4y5o696k5G4Y7#5t4P3D4I332}2k4S4f3L4O2|3#4,3-2a2J192>3F2p2f3D4|382:2p1y0U0H1#0g/+/U/e.D/a/|0/0U0T16.q1X2%1z3;375j3:2@2H3P1~3V1G1x2?3*3.2#1o2+0v.v0:112M0Y1=/K0+/3-g/J/L/E/+.a.Z//-A-b/~.Y.M,~/?.k//', '3:4~4B2p2)2f2m78?_>_@XB+DCHBHiFwG+CO?cCCHcI@B4AyDUG1I;GmK^P{N,JSHqGYFNDPJgLnJgI,HJGyGZGHG5F|FwFnFnFeF]F5F:F9F3F5F2F3F1F3F4F66A7C7J:V?I@k=6;?9U8Y8N8*8P8|8(8j8D6l7K7R7#6H9>718N7s8^9:7b9R8W9n9{9=9A9r8V9O7b8S8X9^9;9=9=8G6[7Q8b7]8s8*9;84868v7=9y7/877#939,7}8s:s9e7_8r7_8n848c9p8P9#8h818z617I9+7I9P9C:%:D9C:_:{9J8=9P81758[6{8-6w7B5V6Y5f6T5u836|8r7+7A6{909z:0:y:R;*;E8c;59[9(9+7:9)848u9P8|9K9Y9*9y7|:19{7z8{7.828y8.8d8+8b8q7}9;9.8l9^9>:=9X8W908}8s9>7g9l8O8b7n8K7j83768U8f8N93838z9?9*9b7m9S8j8^8H798(', '2D3n2W3;3=4O4S8p@T@SB2CuFAJ=IoHLH+DYAVEbJ1IzBiE8H-IuJII^MdP7MeKOJ,I:HYF5M8MOL0J_J(IeIPI5I4HqHkHnHWHSH9GzGzHCGxGlGzG{H)GtG~H)?G@e?5?4?xAFBTAMArA:BpCnCYC.AHBaBDBvCZBRD1D6DeDyE_E@DHDiEkE{D[E?CiEDEEDGEcDEDqD[D~D(D]BsDyE0D7B^BCA4C1ByBrDVD}CbC0C/CwD,CrCwA[C0CbBWChBnC;D*CID3CQCWBYC-CgD(C|CZBiBbC0E4DiF0BrFAEqCKAeBmB}Bn@SA+B#ApAj?dBFB9A*BqD4CKC2BSBNASA)AIARCpD3DCC,ApCMEVDOCwDLE)E>C2C/DyCqD{DMCoDVESC~DvD]DTCnBxCcCzCSCjD*C@F5EQE,DLFVD:DlETDYD5C3D%CxDDCHCkCTB^CtBNA}CEC0@xAzC(C4BFCoC;@qB-AjA4AuB1DSCL', '4N4@4Q3D0)3:6S9_@fA;BiDWG(JrJ*H{HGDqBGFUJTJ/CJExHhJoK,J@NPPQN7L%J_IbI%FhM~MeLUK4JLJ9J9I^IUIKI.IMI+I.HgHYH^H~HSHRHcHLHXHZHZHVARBFAq@CATAiB|AsAhB*BoC]CRCDBUC|A_D.D=D_E+D(E_EaF]FPD]EQFmE=CsElCdF)FNE8F#DsE@EXE8DoE7CsEFFCEYDEDOC3D-BnD]DgEyCrD4D:EEEdD)E2C{BSCHCkD;CBD*DMCHE,D*DHC|CtDlE:DZDWE8C8DiD7ErE^DSEOE@DABwD+D>C6@xB^AmC6B=@YBsC+AhClDnCUD)BYCXBHB~BdC_DXF*D|E2DHFND)ETE,DnE;FuDLC{EAEUEtD2DEEvE9DRE6E-DxDwD?DoEWCUCwCGE/F0G2DNF6GfDxDyFRDzE@EODVDsE8D}CjE(BfCiDLDQE/CxBoA5D.D,DYC]CcBRC9D0CuCxD1E,E@', '3f435K342]3z6>:?@uAlCCE4GbK=J8IIHZE0C7G?JvJ8CxFQI.K;KNK#O/PsNaLAK?IzIMG^NNN,LpKTJuJSJZJ.J#J#IVIvIKIVI)I2I4IJH|HwI(HwI#I)I*H~B3B:Ar@NBGBICcAXA}BuDZCzD@D0BUDSB-D[DVE*EvEUETErFXG3DiF1GBE)E2G)D8ExErEgF%F5EDEBCeD~DrD|DfF^E:E.E6C/DBBpDSDcFsD)DuDqDaE}E+EdCrCPCcBxDxE0EFDqDWDiDrEsEpCJDyF:F=F(EmC?DpE|F=FNE5F+E*ESDLE5D~C|B(CGAvCWDIBRCVD(CPD[E.CaD/BuE/DmCSCWDEDND{EJF,DfF*DoEeETFHFEGKEWE(F6E}F,D^ENFkE,GEF4DdD4E2FCEkF(D=EYF%FtG(HCEGG(GPFAFMGEE5E[FdEzE*E,D@F6DUDUEjE>DfEVEbC6BnE4C+DND-E*E.EaD?DhFJDFDFEK', '434/4_3u2P3j6R:f@}B4CqEdH9KRJCIdHkEGCtGsK6J?DmGII]KbKlKhOVPfNbLUKVJ:IpH4NSN@M)KpK:JkJ{JOJKJcJ/JIImIjIHI_IIImIFIBIcIGIHITIOINC0B?B;C1CgD,EdDJDcCSD_DzDmDdBUD.D|E~E2EuGKFgFBDiG;H8DtF#GMDDFRHVDuFrF]ECGQG3G(EpD1FHFXE?EiFzEkDbEnDGEdE#EnEkFZEwF%EdE?G.F+FCE@DQE2E>F2FZD{FDF+FICzGiGVE}EQGUFFG^F_DhExFXFLFXEuFpE[E{DZFKEHD;B{D;CzD]ERCIE3DCBfE0DcEPD1C/DZEbD=D~ExETDnE6F+EVF(EOG]EpERFFGnFBEYEqFSDiFxEAFyEKEgF|FKFAFNFIF@EdEgFiG?GaGnHrF:GAH#G1FuGyDyGbF%FUF,FqEAFjE_G(E}E=EPEJF2FDB#G=D6FNDlFvD*FUE3E?F(E@EiEr'],
    part = { 0: ['R>QYPuPAOxOjOrP6PfQAQvRNRxS;SOS_SnS~T:TYU%UPUxVBV[VhVeVTV7UgU2TOSeRoQpPiOZNJM>L@KUK-J~KAK|LtMxO#O{PaQ+Q5Q)PiPKP9P>PZQ9R2S;THUMVCVyW9W8V}VYV.UYU0TbT4SZRyR1Q5P3O6NGMqMdN#NhOmQ(R>SAS|T3SsS5R:Q;PPP.P7PqQyS@T_UhVDV?UOS}R(OtMmL1K1JyKVLsNePkRkTKUXV1V+URT^S_ReQ}QWQNQ[QwR@R_RsR{R|RzRwRzS.SDSZSnStShSAR]QiPlOrO/NeNdO*OjPeQfR]S?S^S[S=RcR)QOQ.Q(Q@QsR[SKT5TiU#T{T^T-SJReR-QXQ5PrPWP9OiO0NHMZLqL=L%L5LmMrO?P{RbT9USVGVhV_V5UNT[SnS6RoRcRjS#S?SNSNS=RnR1QBPOOeO-NfN_NuOHP/P~QzRuShTOU*ULU^UdU^UNU:U%ToT_TSTNTKTFT;T*ShS;RYQmPvOzN~N3MPL}LcL[LfLxM5MPMiM{N2NDNYNwOEO{PfQXRQSKT@U*U^V,VDVOVOVIV=V(UeU;TaSsRxQtPmOkNyNLNDNdOPPaR,STTqUrVKVKUuTuSVR)PWOCNNN#N#NJO0O{PnQVR/RIRMRDR2QxQjQkQyR;RdS7SgT3TNT[TXTBSuSCRaQwQ2PMOqOJO6O:OYP6Q)R-S8T?U5UnV+UuUATIS=R(PrOwO@O+O8OgPQQER5RsSASKS8RjR-Q=PHOXNqN7MfMGM6M0M7MNMuNOO9P1Q0R0S)SqTLTmTyTx', 'R;RQRdRwS5SRSrT:T^T{U3U;U3TuTKSpS2RMQhQ-PRP(OeOPOGOHOQOeP#PHPnQ=QgR2RORdRiRfRUR=QvQUQ9P}PoPgPfPlPuQ(Q0Q;QJQbR#RSS2SyTnUeVQW0WPWSW6VPUIT0RcQ:OnNXMSLjL8K}KzL6LbMINFOQPmR9SfU2VEW;WjWoWGVQU7SeR3PhOWNkNBNCNcO9OqPHPnQ+Q,PxPcPUPYPwQSRGSOTeUwVxWYWqWdW/V/TnSJQ~P_ORNTMvM3MfN%M|NGNoOePUQpRPSzTWUcV:VKVFUaU,T.S+Q_PSOGNRN#M^M@M?MGMaM}NFNsOcPdQoS6TYV/WNXfYTZ%Y|YLXTW0UPSeQxP2N[M9L4KFJvJeJrKAL(M+NGOyQgSVUBVzX@Y6Y]YPXpWhV:TPRcPzOLN8MGLtLkL}MMN,NnOYPIQ4QvRZS:SmT@ThU.UAUJUAU/TfT4SQRfQuQ%P6OMNqNFN4N2NKNyO]PRQPRSSRTQU>UvV7VFV=U~UPToT%S0R0Q.P%N{M|M3LTL0K}L5LgM[NmP7QiSDTsV?WLXBXnX}XjX5W:V,TbS.QPOuNDL}KxK;K%K=K~M7NlP^RTTIV+WDX0XHX+W;U~TQRuQBOxNpN*M_MXMqNBN{OcPLQ4QrRQS2SiT>TjU4UPUaU_UNU,TSSjRwQzP{O~O/NCMhMAM3M:M[N;O3P@QXRvT6UGVDW)WJWLW1VXUoTvSyR}R0QHPgP0OZO-N[N1MhMHM2M*M6MUN3N~P)Q:RTSpU,V3W*WgX2X:X%WPVaUWT=RnQAOoNQ'], 6: ['O9LSJ7HbH2H[J.L6NeQ@S[UVW#X+XoYRZC[M]t_YbRdFewg,gZgQfkeLcVa=]XYPU|R*McI,DO?p:x7v6(5b6g9.=SASEUI0KfM/MILgKMJ+I:ICJaMDQ)UXZF_odVg5h]hyhAf}eKcZaw_7]@Z0WHT#P,KnGcD4Al@}A|D_HjM_RTVdYHZ>Y=V[S-OFLIJzKSN0RMWl^2cKeae6aoYiQiHs@K8h4^3i6);2CFKVSQZA_~cAcAaC]0XNU#REPsPVQ?RYT.UIV>VbVUV;V)V*VTWCXBY5YOXyWKTpQPMjJ=GNEyExGLJ@N#QxUJWwY#X[VuT>QJNoM)LZMHOPROUdXi[0]L]U[VYfWLU.RzQ8OtNrMqLOJ]H.E#A_>J:u9Z9x=+@~FMLtSZYj_qd@eqecc|a=]6Y>V}U^U?UmVnWuXaXcWjUqS+OdL4HvFADeD@E/G(IuMEQ1TwXI[D^caBb7bQb>aa_p^y^-]F[q[O[5ZyZJYYX=VBSjPbM5IVF(Bw@N>m=z=w>Q?V@kA}C*CuDVE0EoFpHAJDLyP#SBVfYv]__ubOcQd)d6d)cab~a{_K]:YGUqQlMUIRF9D2C^DvGxLJQsWX]kbhdxe#b|^.WwR0LOGgDIBpC%DgGWJ|NGQ?SCTHTQSsRpQkQ%PoQ@RMT1V0X3Yz[>[z[v[.YYWOTvR+O1LDIyH1G4G6HCJWMjQaUsYx^Ca^bRam^UY}UWPsLQI(FxFIGNIuM>Q,TgWeYZZ7YPWWTfQ?MYIzF]CjAM?e>U=}>)>m@>BSEPI*M%Q.TzX;Zk]G^.^0]k', 'KeLkNGQ.^EU(Tf]-]qcyd:gohAbEa|_=]NXdSFM)FZLOOcIfGRGZDcD_DCF6HDLHN9U5bREgTyV/SrXJX;[>YmXXVYV/V5U:NhIOAm?pNED0FpOFDvImMqRVXc^>cDf3j8k6t5[saOZoXqWsRAM}H=C?Bz@b=m;E>@>fCTG|M*P:UQ[LdJZC_O]x[vZ)VnT{RnQLRHS(U)ToTxR~RDN{K1GQ@-F8H8CZFuJRR+dUY:XF[4ada3^obz_SY)UYR5R[PGG]LGRWMbM;N6G|M0HTL1MCNQP:S(S^V:X9a#P_QKVnRFU2S-UnWtURSpQ+PRM@I^D/8{J>FmAmLUHWM3QqUc]NbSe,c]e|ghg.b_[?YVW[U5O|IyGLEfC9@u?d@(B/F2JyOWSl]cb4Y_aBd-b]^2ZVXTSbO7KuJMJ[J)GOLqJdM9N6NoOKPrQsRHRHSqUdV~WUYv[uVFVVW4VAU|SeRxPeNGMtKrJnG|D1PeJjK?KpLSNaN~QKSGTgU;UeW>XEZJ[;]fY5[e[jY{W^V(TtPcLJI[HdFcCHF=I0IPKVL7OkRNU6X_YZ[{]a^r_.^@ZRX2TuQwMfIHF4DnD,DVFCH|LPP#SNW?Yv[+ZlYpX>UbRpPLO6N)MnMzO.PjR8SQTUU6U?UNU1TASLS/S#S.SIT#TQTPTFTMT9S@R)PrOhNPM*L4KtL)LAM#N8OwQxStUcW3X4XXX/VjTSQxO-LJJ8HuHWI5JnM8P9SIVAXmZ[[O[(Y[W[UHS2PqNZLsKsKXKsL]MdO8Q5SPU~X:Z,[G]2]5[GYcWBTWQ^'] }, unit = { 0: [0.05, 0.001], 6: [0.1, 0.002] };
  return { force: [12.4, 24.6, 36.8, 61.4, 73.6, 85.7, 97.7], f: i => (41 + i) * 400 / 8192,
    H: l => once('H' + l, () => { const a = read(re[l], 1e-4), b = read(im[l], 1e-4); return a.map((v, i) => [v, b[i]]); }),
    tip: l => once('t' + l, () => read(tips[l], 1.5).map((v, i) => [(5 * i + 3) * 400 / 8192, 10 ** (v / 1000)])),
    inside: [0.359, 0.641, 0.95, 1.149, 1.293, 1.461, 1.539], beyond: [0.0029, 0.0057, 0.0164, 0.2785, 0.377, 0.4894, 0.5657],
    record: l => once('r' + l, () => ({ force: read(part[l][0], unit[l][0]), tip: read(part[l][1], unit[l][1]) })) };
})();

/* Drawing figures as SVG text. Needs no page, so the build draws every figure once (no script needed to read the page or to
   print it) and the browser draws it again when a value changes.
   Colors are names of the tokens in style.css. Points are [x, y] in units of the viewBox, y down.
   FIG.add(name, { w, h, label, specs, draw }) registers a figure: specs = its controls, draw(S) = the SVG text for the values S.
     a slider is { k, label, unit, min, max, step, v, dec }
   Scales: a field of colors has a colorKey with at least three labels, a set of arrows an arrowKey, a closed loop heads; the comments at
   these functions say how. A curve that is cut at the limit of its frame can show an arrowhead with its farthest value (say in frame().curve);
   never draw it as a flat line along the limit. Of a red and an orange curve in one frame the red one is DASHED, unless its name stands beside it.
   Only line, polyline, polygon, path, circle, rect and text are used: export.js redraws these on a canvas for the PDF. */
const FIG = (() => {
  const list = {}, { hypot, min, max, abs, ceil } = Math;
  const f = (x, d = 2) => (!isFinite(x) ? '—' : (abs(x) < 0.5 * 10 ** -d ? 0 : x).toFixed(d).replace('-', '−'));
  const n1 = v => String(+(+v).toFixed(1)), xy = p => n1(p[0]) + ',' + n1(p[1]);
  const range = (a, b, s) => { const o = []; for (let v = ceil(a / s - 1e-9) * s; v <= b + 1e-9; v += s) o.push(abs(v) < 1e-9 ? 0 : +v.toFixed(6)); return o; };
  const line = (a, b, c, w = 1.6, dash = '') => `<line x1="${n1(a[0])}" y1="${n1(a[1])}" x2="${n1(b[0])}" y2="${n1(b[1])}" style="stroke:var(--${c})" stroke-width="${w}"${dash && ` stroke-dasharray="${dash}"`}/>`;
  const poly = (pts, c, w = 1.6, dash = '') => `<polyline points="${pts.map(xy).join(' ')}" fill="none" style="stroke:var(--${c})" stroke-width="${w}" stroke-linejoin="round"${dash && ` stroke-dasharray="${dash}"`}/>`;
  const area = (pts, fill, stroke, w = 2) => `<polygon points="${pts.map(xy).join(' ')}" style="fill:var(--${fill});stroke:${stroke ? `var(--${stroke})` : 'none'}" stroke-width="${w}" stroke-linejoin="round"/>`;
  // text: cls = flab (label), axlab (axis), tick (number); at = start, middle or end; halo keeps it readable over lines
  const text = (p, s, { cls = 'flab', at = 'start', c = '', halo = false, turn = false } = {}) =>
    `<text ${turn ? `transform="translate(${n1(p[0])} ${n1(p[1])}) rotate(-90)"` : `x="${n1(p[0])}" y="${n1(p[1])}"`} class="${cls}${halo ? ' halo' : ''}" text-anchor="${at}"${c && ` style="fill:var(--${c === 'mach' ? 'muted' : c})"`}>${s}</text>`;      // gray lines are lighter than gray words may be
  const dot = (p, c, r = 5, open) => `<circle cx="${n1(p[0])}" cy="${n1(p[1])}" r="${r}" style="${open ? `fill:var(--paper);stroke:var(--${c})` : `fill:var(--${c});stroke:none`}" stroke-width="1.8"/>`;
  const ring = (p, r, c, w = 1.6) => `<circle cx="${n1(p[0])}" cy="${n1(p[1])}" r="${n1(r)}" style="fill:none;stroke:var(--${c})" stroke-width="${w}"/>`;
  function arrow(a, b, c, w = 1.8, size = 0) {
    const L = hypot(b[0] - a[0], b[1] - a[1]); if (L < 1) return '';
    const h = min(0.6 * L, size || 5 + 2.6 * w), u = [(b[0] - a[0]) / L, (b[1] - a[1]) / L], e = [b[0] - 0.8 * h * u[0], b[1] - 0.8 * h * u[1]], s = 0.4 * h;
    return line(a, e, c, w) + area([b, [b[0] - h * u[0] - s * u[1], b[1] - h * u[1] + s * u[0]], [b[0] - h * u[0] + s * u[1], b[1] - h * u[1] - s * u[0]]], c);
  }
  // a key for the colors of a field, from low to high: a bar with its upper left corner at p; labels = [[i, text], ...] above it, i counts the borders
  // between the colors from 0 (i + 0.5 is the middle of color i); the title, quantity and unit, stands to its left. A color is a token or a CSS color
  const colorKey = (p, colors, labels, { w = 100, h = 7, title = '' } = {}) => { const d = w / colors.length; return colors.map((c, i) => `<rect x="${n1(p[0] + i * d)}" y="${n1(p[1])}" width="${n1(d + 0.2)}" height="${h}" style="fill:${/[(]/.test(c) ? c : `var(--${c})`};stroke:none"/>`).join('')
    + `<rect x="${n1(p[0])}" y="${n1(p[1])}" width="${n1(w)}" height="${h}" style="fill:none;stroke:var(--mach)" stroke-width="0.8"/>` + labels.map(([i, s]) => text([p[0] + i * d, p[1] - 4], s, { cls: 'tick', at: 'middle' })).join('') + (title && text([p[0] - 6, p[1] + h], title, { cls: 'axlab', at: 'end' })); };
  // the key of NU.field with the limit lim (colors = NU.tones()), its right end above the corner p of the field; without lim the numbers are shares of the largest value
  const fieldKey = (p, colors, lim = 1, title = '', w = 100) => { const s = f(0.9 * lim, lim === 1 ? 1 : 2); return colorKey([p[0] - w, p[1] - 9], colors, [[1, '−' + s], [5.5, '0'], [10, s]], { w, h: 6, title }); };
  const arrowKey = (p, L, s, c, w = 1.8, size = 0) => arrow(p, [p[0] + L, p[1]], c, w, size) + text([p[0] + L + 7, p[1] + 4], s, { cls: 'axlab', c, halo: true });      // an arrow as long as s says
  // heads that show the direction of a closed loop through the points l, at these parts of its length
  const heads = (l, c, at = [0.2, 0.7], size = 15) => { const d = [0]; l.forEach((q, i) => { if (i) d.push(d[i - 1] + hypot(q[0] - l[i - 1][0], q[1] - l[i - 1][1])); }); const all = d[d.length - 1];
    return all < 40 ? '' : at.map(k => { const i = max(1, d.findIndex(x => x >= k * all)), j = max(0, d.findIndex(x => x >= d[i] - size) - 1), b = l[i], a = l[j], L = hypot(b[0] - a[0], b[1] - a[1]) || 1, u = [(b[0] - a[0]) / L, (b[1] - a[1]) / L], g = 0.42 * size; return area([[b[0] + 2 * u[0], b[1] + 2 * u[1]], [b[0] - size * u[0] - g * u[1], b[1] - size * u[1] + g * u[0]], [b[0] - size * u[0] + g * u[1], b[1] - size * u[1] - g * u[0]]], c); }).join(''); };
  // an arrowhead at the point p of the limit of a frame, for a curve that goes on beyond it, with a text beside it (side 1 right, -1 left)
  const beyond = (p, up, s, c, side = 1) => { const k = up ? 1 : -1; return area([[p[0], p[1] + k], [p[0] - 5, p[1] + 12 * k], [p[0] + 5, p[1] + 12 * k]], c) + (s ? text([p[0] + 9 * side, p[1] + (up ? 14 : -6)], s, { cls: 'tick', c, halo: true, at: side < 0 ? 'end' : 'start' }) : ''); };
  const DASHED = '10 3 2 3';
  // axes with a grid: { x0, y0, w, h, xmin, xmax, ymin, ymax, xt, yt, fx, fy, xlab, ylab, dx }; returns X, Y and the SVG text
  function frame(o) {
    const X = v => o.x0 + (v - o.xmin) / (o.xmax - o.xmin) * o.w, Y = v => o.y0 + o.h - (v - o.ymin) / (o.ymax - o.ymin) * o.h; let s = '';
    o.xt.forEach(v => { s += line([X(v), o.y0], [X(v), o.y0 + o.h], 'line', 1) + text([X(v), o.y0 + o.h + 17], o.fx ? o.fx(v) : v, { cls: 'tick', at: 'middle' }); });
    o.yt.forEach(v => { s += line([o.x0, Y(v)], [o.x0 + o.w, Y(v)], 'line', 1) + text([o.x0 - 7, Y(v) + 4], o.fy ? o.fy(v) : v, { cls: 'tick', at: 'end' }); });
    s += `<rect x="${o.x0}" y="${o.y0}" width="${o.w}" height="${o.h}" style="fill:none;stroke:var(--muted)" stroke-width="1"/>`;
    if (o.xlab) s += text([o.x0 + o.w / 2, o.y0 + o.h + 35], o.xlab, { cls: 'axlab', at: 'middle' });
    if (o.ylab) s += text([o.x0 - (o.dx || 36), o.y0 + o.h / 2], o.ylab, { cls: 'axlab', at: 'middle', turn: true });
    if (o.ymin < 0 && o.ymax > 0) s += line([o.x0, Y(0)], [o.x0 + o.w, Y(0)], 'mach', 1.2);
    // a curve through values [x, y], cut off at the limits of the plot; say(y) = the text at an arrowhead where it leaves them, for the farthest value y on that side
    const curve = (l, c, w = 2.4, dash = '', say = null) => {
      const { ymin: lo, ymax: hi } = o, out = q => !(q[1] <= hi && q[1] >= lo); let part = [], r = '';
      const go = () => { if (part.length > 1) r += poly(part, c, w, dash); part = []; };
      const edge = (a, b) => { const y = b[1] > hi ? hi : lo, t = isFinite(b[1]) ? (y - a[1]) / (b[1] - a[1]) : 1; return [X(a[0] + t * (b[0] - a[0])), Y(y)]; };
      l.forEach((q, i) => { const p = l[i - 1]; if (!out(q)) { if (p && out(p)) part.push(edge(q, p)); part.push([X(q[0]), Y(q[1])]); } else { if (p && !out(p)) part.push(edge(p, q)); go(); } }); go();
      if (say) [1, -1].forEach(k => { const far = q => (k > 0 ? q[1] > hi : q[1] < lo), i = l.findIndex((q, i) => far(q) !== (i > 0 && far(l[i - 1])) && i > 0); if (i < 1) return; const a = far(l[i]) ? l[i - 1] : l[i], b = far(l[i]) ? l[i] : l[i - 1], y = l.filter(far).reduce((m, q) => (k * q[1] > k * m ? q[1] : m), k > 0 ? hi : lo), p = edge(a, b); r += beyond(p, k > 0, say(y), c, p[0] > o.x0 + 0.6 * o.w ? -1 : 1); });
      return r;
    };
    return { X, Y, svg: s, curve };
  }
  // rows of values: [[name, value, color], ...] from (x, y) down, the value ends at x + w
  const rows = (x, y, w, l, step = 24) => l.map(([name, v, c], i) => text([x, y + i * step], name, { cls: 'rowq' }) + text([x + w, y + i * step], v, { cls: 'rowa', at: 'end', c }) + line([x, y + i * step + 7], [x + w, y + i * step + 7], 'line', 1)).join('');
  const initial = name => Object.fromEntries((list[name].specs || []).map(s => [s.k, s.v]));
  return { list, add: (name, o) => { list[name] = o; }, initial, svg: (name, S) => list[name].draw({ ...initial(name), ...S }), f, range, line, poly, area, text, dot, ring, arrow, colorKey, fieldKey, arrowKey, heads, beyond, DASHED, frame, rows, max };
})();

/* Figures of the section on Fourier analysis and spectra. Uses fig.js (FIG), numerics.js (NU), spectra.js (SPEC) and vibration.js (VIB: two measured records of a bearing and the spectra of a whole week) and f16.js (F16: a ground vibration test).
   The bearing and the F-16 are measured, the signals on the pages before it are made up. */
(() => {
  const { f, line, area, poly, text, dot, frame, add } = FIG, { sin, cos, PI, sqrt, max, min, abs, round, floor, ceil, log10, exp } = Math, L = (a, b, n = 200) => Array.from({ length: n + 1 }, (_, i) => a + (b - a) * i / n), hold = g => { let v = null; return () => v || (v = g()); }, mid = { at: 'middle' }, FS = VIB.fs;
  // a spectrum with many lines, drawn with the largest line of each group
  const thin = (a, lo, hi, n, k = 1) => { const m = max(1, ceil((hi - lo) / n)), l = []; for (let i = lo; i < hi; i += m) { const j = SPEC.peak(a, i, min(hi, i + m) - 1); l.push([j * k, a[j]]); } return l; };
  const stem = (F, l, c, w = 3) => l.map(([x, y]) => line([F.X(x), F.Y(0)], [F.X(x), F.Y(y)], c, w)).join(''), name = (p, s, c) => text(p, s, { c, halo: true });
  const A0 = hold(() => SPEC.amp(VIB.day0)), A5 = hold(() => SPEC.amp(VIB.day5)), env = x => SPEC.envelope(x, FS, 3000, 6000), E0 = hold(() => SPEC.amp(env(VIB.day0))), E5 = hold(() => SPEC.amp(env(VIB.day5)));

  /* ---------- the idea: two records ---------- */
  add('two', { w: 704, h: 386, label: 'Two records of the vibration of one bearing, a healthy one and one with a damaged outer race. Above, 50 milliseconds of each: both look like noise. Below, their amplitude spectra up to 6000 hertz: both have a line at 1009 hertz, and only the damaged one has a group of high lines around 4500 hertz.', draw() {
    const T = ['on the first day', 'after 4.9 days'], C = ['exp', 'accent'];
    return [VIB.day0, VIB.day5].map((x, i) => { const F = frame({ x0: 56 + 340 * i, y0: 34, w: 290, h: 110, xmin: 0, xmax: 50, ymin: -0.5, ymax: 0.5, xt: [0, 25, 50], yt: [-0.4, 0, 0.4], fy: v => f(v, 1), xlab: 'time, ms' }), G = frame({ x0: 56 + 340 * i, y0: 224, w: 290, h: 118, xmin: 0, xmax: 6, ymin: 0, ymax: 45, xt: [0, 2, 4, 6], yt: [0, 20, 40], xlab: 'frequency, kHz' }), a = (i ? A5 : A0)();
      return text([56 + 340 * i, 18], `vibration in V, ${T[i]}`, { cls: 'state' }) + F.svg + F.curve(L(0, 1024, 512).map(n => [n / FS * 1000, x[n]]), C[i], 1.2) + text([56 + 340 * i, 208], 'amplitude, mV', { cls: 'state' }) + G.svg + G.curve(thin(a, 2, 6000, 330).map(([k, y]) => [k / 1000, 1000 * y]), C[i], 1.6); }).join(''); } });

  /* ---------- a sum of waves ---------- */
  const W3 = [[1, 1], [3, 0.5], [7, 0.25]];
  add('sum', { w: 704, h: 250, label: 'Three sine waves with 1, 3 and 7 periods in the record and the amplitudes 1, 0.5 and 0.25. Their sum is one irregular curve. Its spectrum has three lines, at 1, 3 and 7, with just these heights.', draw() {
    const s = W3.map(([k, a], i) => { const F = frame({ x0: 30, y0: 34 + 62 * i, w: 170, h: 48, xmin: 0, xmax: 1, ymin: -1.2, ymax: 1.2, xt: [], yt: [] }); return F.svg + F.curve(L(0, 1, 140).map(t => [t, a * sin(2 * PI * k * t)]), 'exp', 2); }).join('');
    const G = frame({ x0: 254, y0: 34, w: 190, h: 172, xmin: 0, xmax: 1, ymin: -1.8, ymax: 1.8, xt: [0, 0.5, 1], yt: [-1, 0, 1], xlab: 'time, s' }), H = frame({ x0: 500, y0: 34, w: 180, h: 172, xmin: 0, xmax: 8, ymin: 0, ymax: 1.2, xt: [1, 3, 5, 7], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'frequency, Hz' });
    return text([30, 18], 'three waves', { cls: 'state' }) + text([254, 18], 'their sum', { cls: 'state' }) + text([500, 18], 'the spectrum of the sum', { cls: 'state' }) + s + text([115, 232], '1, 3 and 7 periods', mid) + G.svg + G.curve(L(0, 1, 260).map(t => [t, W3.reduce((q, [k, a]) => q + a * sin(2 * PI * k * t), 0)]), 'accent', 2.4) + H.svg + stem(H, W3, 'accent', 5); } });
  add('match', { w: 704, h: 210, label: 'Five samples per half period of a wave are multiplied by a wave of the same frequency: all products are positive and add up. Multiplied by a wave of another frequency the products cancel.', draw() {
    const N = 24, x = n => cos(2 * PI * 2 * n / N);
    return [2, 3].map((k, i) => { const F = frame({ x0: 40 + 350 * i, y0: 34, w: 290, h: 130, xmin: -0.5, xmax: N - 0.5, ymin: -1.15, ymax: 1.15, xt: [0, 6, 12, 18], yt: [-1, 0, 1], xlab: 'sample n' }), p = L(0, N - 1, N - 1).map(n => [n, x(n) * cos(2 * PI * k * n / N)]);
      return text([40 + 350 * i, 18], i ? 'with a wave of 3 periods: the sum is 0' : 'with the wave of 2 periods: the sum is N/2', { cls: 'state' }) + F.svg + F.curve(L(0, N - 1, 180).map(n => [n, x(n)]), 'mach', 1.4) + p.map(([n, y]) => line([F.X(n), F.Y(0)], [F.X(n), F.Y(y)], y >= 0 ? 'accent' : 'exp', 5)).join(''); }).join(''); } });

  /* ---------- resolution ---------- */
  const near = (T, win) => { const fs = 2048, N = round(fs * T); return { T, a: SPEC.amp(Float64Array.from({ length: N }, (_, n) => sin(2 * PI * VIB.turn * 7 * n / fs) + 0.8 * sin(2 * PI * VIB.parts.outer * n / fs + 1)), win) }; };
  add('apart', { w: 704, h: 232, label: 'Two waves of 233.3 and 236.4 hertz. With a record of 0.25 seconds the spectrum has one broad hump. With one second it has two separate peaks.', draw() {
    return [0.25, 1].map((T, i) => { const { a } = near(T, 'Hann'), F = frame({ x0: 46 + 340 * i, y0: 34, w: 290, h: 148, xmin: 215, xmax: 255, ymin: 0, ymax: 1.1, xt: [220, 230, 240, 250], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'frequency, Hz' }), l = Array.from(a, (y, k) => [k / T, y]).filter(q => q[0] >= 215 && q[0] <= 255);
      return text([46 + 340 * i, 18], i ? 'record of 1 s: lines 1 Hz apart' : 'record of 0.25 s: lines 4 Hz apart', { cls: 'state' }) + F.svg + [7 * VIB.turn, VIB.parts.outer].map(x => line([F.X(x), F.Y(0)], [F.X(x), F.Y(1.1)], 'mach', 1.4, '5 4')).join('') + F.curve(l, 'accent', 2) + l.map(q => dot([F.X(q[0]), F.Y(q[1])], 'accent', 3.6)).join(''); }).join(''); } });

  /* ---------- aliasing ---------- */
  add('alias', { w: 704, h: 246, label: 'Left: a wave of 9 hertz sampled 10 times a second. The samples also lie on a wave of 1 hertz. Right: the frequency that is seen against the true frequency, a zigzag between 0 and half the sampling frequency.', draw() {
    const F = frame({ x0: 40, y0: 34, w: 320, h: 160, xmin: 0, xmax: 1, ymin: -1.2, ymax: 1.2, xt: [0, 0.5, 1], yt: [-1, 0, 1], xlab: 'time, s' }), G = frame({ x0: 440, y0: 34, w: 240, h: 160, xmin: 0, xmax: 2.5, ymin: 0, ymax: 0.6, xt: [0, 0.5, 1, 1.5, 2, 2.5], yt: [0, 0.5], fx: v => f(v, 1), fy: v => f(v, 1), xlab: 'true frequency / sampling frequency' });
    return text([40, 18], '9 Hz, sampled 10 times a second', { cls: 'state' }) + text([440, 18], 'frequency that is seen / sampling frequency', { cls: 'state' }) + F.svg + F.curve(L(0, 1, 500).map(t => [t, cos(18 * PI * t)]), 'mach', 1.4) + F.curve(L(0, 1).map(t => [t, cos(2 * PI * t)]), 'accent', 2.8) + L(0, 1, 10).map(t => dot([F.X(t), F.Y(cos(18 * PI * t))], 'ink', 4.5)).join('') + G.svg + G.curve(L(0, 2.5, 250).map(x => [x, SPEC.alias(x, 1)]), 'accent', 2.8) + dot([G.X(0.9), G.Y(0.1)], 'ink', 5) + name([G.X(0.9) - 46, G.Y(0.1) + 5], '9 Hz', 'ink'); } });
  // every eighth reading of the damaged bearing, without and with a filter before it
  const slow = hold(() => { const x = VIB.day5, low = SPEC.band(x, FS, 0, 1279), take = z => Float64Array.from({ length: z.length / 8 }, (_, i) => z[8 * i]); return { raw: SPEC.amp(take(x)), good: SPEC.amp(take(low)), rms: z => sqrt(z.reduce((s, v) => s + v * v, 0) / z.length), xr: take(x), xg: take(low) }; });
  add('fold', { w: 704, h: 250, label: 'Spectra of the damaged bearing up to 1280 hertz from every eighth reading. Without a filter there are high lines at 409, 630 and 645 hertz that do not exist in the vibration. With a filter before the readings are thrown away only the line at 1009 hertz and small ones remain.', draw() {
    return [slow().raw, slow().good].map((a, i) => { const F = frame({ x0: 46 + 340 * i, y0: 34, w: 290, h: 166, xmin: 0, xmax: 1280, ymin: 0, ymax: 45, xt: [0, 400, 800, 1200], yt: [0, 20, 40], xlab: 'frequency, Hz' });
      return text([46 + 340 * i, 18], i ? 'filter first, amplitude in mV' : 'every 8th reading, amplitude in mV', { cls: 'state' }) + F.svg + F.curve(thin(a, 2, 1280, 420).map(([k, y]) => [k, 1000 * y]), i ? 'exp' : 'accent', 1.6) + (i ? '' : [409, 630].map(k => name([F.X(k), F.Y(1000 * a[k]) - 8], k === 630 ? '630, 645' : k, 'comp').replace('text-anchor="start"', 'text-anchor="middle"')).join('')) + text([F.X(1009) - 6, F.Y(41)], '1009', { at: 'end', halo: true }); }).join(''); } });

  /* ---------- leakage ---------- */
  const fit = (k, win, N = 256) => SPEC.amp(Float64Array.from({ length: N }, (_, n) => sin(2 * PI * k * n / N) + 0.01 * sin(2 * PI * 40 * n / N)), win), db = v => 20 * log10(max(v, 1e-5));
  add('leak', { w: 704, h: 262, label: 'Amplitudes in decibels of a large wave and a wave a hundred times smaller at 40 periods. If the large wave has exactly 20 periods, both lines are sharp. With 20.5 periods and no window the large wave spreads over all frequencies and hides the small one. With the Hann window it stays within a few lines and the small one is visible.', draw() {
    const l = [[20, 'none', '20 periods'], [20.5, 'none', '20.5 periods'], [20.5, 'Hann', '20.5 periods, Hann window']];
    return l.map(([k, w, t], i) => { const F = frame({ x0: 46 + 226 * i, y0: 34, w: 190, h: 176, xmin: 0, xmax: 64, ymin: -100, ymax: 10, xt: [0, 20, 40, 60], yt: [-80, -40, 0], fy: v => f(v, 0), xlab: 'periods in the record' }), a = fit(k, w); return text([46 + 226 * i, 18], t, { cls: 'state' }) + F.svg + F.curve(Array.from(a.slice(1, 65), (y, j) => [j + 1, db(y)]), ['mach', 'comp', 'accent'][i], 2) + name([F.X(40), F.Y(-40) - 12], 'small wave', 'ink').replace('text-anchor="start"', 'text-anchor="middle"'); }).join(''); } });

  /* ---------- noise ---------- */
  const quiet = hold(() => { const N = NU.normal(5), n = 8192, fs = 1024, x = Float64Array.from({ length: n }, (_, i) => 0.2 * sin(2 * PI * 100 * i / fs) + N()); return { fs, x, short: x.slice(0, 512), n }; });
  add('noise', { w: 704, h: 246, label: 'Left: 0.25 seconds of a signal that is only noise to the eye. Middle: its spectrum from half a second, still noise. Right: from 8 seconds, a clear line at 100 hertz with the height 0.2.', draw() {
    const { x, short, fs } = quiet(), F = frame({ x0: 40, y0: 34, w: 180, h: 160, xmin: 0, xmax: 0.25, ymin: -4, ymax: 4, xt: [0, 0.1, 0.2], yt: [-3, 0, 3], xlab: 'time, s' });
    return text([40, 18], 'the signal', { cls: 'state' }) + F.svg + F.curve(L(0, 255, 255).map(i => [i / fs, x[i]]), 'mach', 1.2) + [short, x].map((z, i) => { const G = frame({ x0: 272 + 224 * i, y0: 34, w: 186, h: 160, xmin: 0, xmax: 250, ymin: 0, ymax: 0.3, xt: [0, 100, 200], yt: [0, 0.1, 0.2, 0.3], fy: v => f(v, 1), xlab: 'frequency, Hz' }), a = SPEC.amp(z), T = z.length / fs; return text([272 + 224 * i, 18], i ? 'amplitudes from 8 s' : 'amplitudes from 0.5 s', { cls: 'state' }) + G.svg + G.curve(thin(a, 1, floor(250 * T), 400, 1 / T), i ? 'accent' : 'exp', 1.6); }).join(''); } });

  /* ---------- the bearing ---------- */
  const zoom = hold(() => { const x = SPEC.band(VIB.day5, FS, 3000, 6000), e = env(VIB.day5); return { x, e }; });
  add('ring', { w: 704, h: 262, label: 'The vibration between 3000 and 6000 hertz of the damaged bearing during 30 milliseconds: short bursts that ring and fade, one about every 4.2 milliseconds. Their envelope is a slow curve over the bursts.', draw() {
    const { x, e } = zoom(), a = 3700, F = frame({ x0: 56, y0: 34, w: 620, h: 176, xmin: 0, xmax: 30, ymin: -0.45, ymax: 0.45, xt: [0, 5, 10, 15, 20, 25, 30], yt: [-0.4, -0.2, 0, 0.2, 0.4], fy: v => f(v, 1), xlab: 'time, ms' }), n = 614, l = z => L(0, n, n).map(i => [i / FS * 1000, z[a + i]]);
    return text([56, 18], 'vibration from 3000 to 6000 Hz in V, day 4.9, and its envelope', { cls: 'state' }) + F.svg + F.curve(l(x), 'mach', 1.2) + F.curve(l(e), 'accent', 2.6); } });
  const PART = [['shaft', 'shaft'], ['cage', 'cage'], ['roller', 'roller'], ['outer', 'outer'], ['inner', 'inner']];
  add('envelope', { w: 704, h: 290, label: 'Spectrum of the envelope up to 800 hertz. On the first day it is low everywhere. After 4.9 days it has high lines at 236, 472 and 708 hertz, once, twice and three times the calculated frequency of the outer race.', draw() {
    const F = frame({ x0: 56, y0: 48, w: 620, h: 186, xmin: 0, xmax: 800, ymin: 0, ymax: 75, xt: [0, 100, 200, 300, 400, 500, 600, 700, 800], yt: [0, 20, 40, 60], xlab: 'frequency, Hz' }), P = VIB.parts, mark = (x, s, c, d = '5 4') => line([F.X(x), F.Y(0)], [F.X(x), F.Y(75)], c, 1.3, d) + text([F.X(x), 42], s, { cls: 'tick', at: 'middle', c });
    return text([56, 18], 'spectrum of the envelope, mV', { cls: 'state' }) + F.svg + mark(P.pit, 'roller', 'mach') + mark(P.outer, 'outer', 'comp') + mark(P.inner, 'inner', 'mach') + mark(2 * P.outer, '2 × outer', 'comp') + mark(3 * P.outer, '3 × outer', 'comp') + F.curve(thin(E5(), 5, 800, 800).map(([k, y]) => [k, 1000 * y]), 'accent', 2) + F.curve(thin(E0(), 5, 800, 800).map(([k, y]) => [k, 1000 * y]), 'exp', 1.6) + text([F.X(790), 76], 'orange: after 4.9 days', { at: 'end', c: 'accent', halo: true }) + text([F.X(790), 96], 'blue: first day', { at: 'end', c: 'exp', halo: true }); } });
  add('week', { w: 704, h: 398, label: 'Left: envelope spectra of the bearing on 13 days and half days, one above the other. From day 3.7 on a line at 236 hertz and its multiples stand out. Right: the height of this line over the time, near zero until day 3.7 and then up to 300 millivolts.', draw() {
    const l = VIB.ridge.filter(r => [0, 1, 2, 3, 3.5, 4, 4.5, 5, 5.5, 6, 6.5].some(d => abs(d - r.day) < 0.01) || abs(r.day - 3.694) < 0.01), X = k => 56 + k / 800 * 330, base = i => 356 - 25.5 * i, k = 0.27; let s = text([56, 18], 'envelope spectra, days from bottom to top', { cls: 'state' });
    [0, 236, 472, 708].forEach(x => { s += line([X(x), 40], [X(x), 356], x ? 'comp' : 'line', 1, x ? '4 4' : '') + text([X(x), 374], x, { cls: 'tick', at: 'middle' }); }); s += text([221, 392], 'frequency, Hz', { cls: 'axlab', at: 'middle' });
    for (let i = l.length - 1; i >= 0; i--) { const y = base(i), p = l[i].a.map((v, j) => [X(4 * j + 2), y - min(44, 1000 * v * k)]).slice(1); s += area([[p[0][0], y], ...p, [p[p.length - 1][0], y]], 'paper', null) + poly(p, l[i].day < 3.6 ? 'exp' : 'accent', 1.5) + text([48, y], f(l[i].day, 1), { cls: 'tick', at: 'end' }); }
    const G = frame({ x0: 462, y0: 34, w: 218, h: 322, xmin: 0, xmax: 7, ymin: 0, ymax: 320, xt: [0, 1, 2, 3, 4, 5, 6, 7], yt: [0, 100, 200, 300], xlab: 'time, days' }); return s + text([462, 18], 'the line at 236 Hz, mV', { cls: 'state' }) + G.svg + G.curve(VIB.line.map(([t, v]) => [t, 1000 * v]), 'accent', 2); } });

  /* ---------- the F-16 ---------- */
  const H16 = l => F16.H(l).map((z, i) => [F16.f(i), Math.hypot(...z)]), lg = l => l.map(([x, y]) => [x, log10(max(y, 1e-9))]), ten = v => ({ '-4': '0.0001', '-3': '0.001', '-2': '0.01', '-1': '0.1', 0: '1' }[v] || `1e${f(v, 0)}`), hill = (l, a, b) => H16(l).filter(q => q[0] >= a && q[0] <= b).reduce((p, q) => (q[1] > p[1] ? q : p));
  add('wing', { w: 704, h: 370, label: 'Above, two seconds of the force of the shaker in newtons and of the acceleration of the load at the wing tip. Both look irregular. Below, the response function of the wing from 2 to 15 hertz on a logarithmic scale. It has hills at 3.5, 5.2, 7.3 and 9.2 hertz, and the one at 7.3 hertz is the highest.', draw() {
    const r = F16.record(0), t = z => z.map((v, i) => [i / 200, v]), F = frame({ x0: 56, y0: 34, w: 290, h: 84, xmin: 0, xmax: 2, ymin: -50, ymax: 50, xt: [0, 1, 2], yt: [-40, 0, 40], xlab: 'time, s' }), A = frame({ x0: 396, y0: 34, w: 290, h: 84, xmin: 0, xmax: 2, ymin: -1, ymax: 1, xt: [0, 1, 2], yt: [-0.8, 0, 0.8], fy: v => f(v, 1), xlab: 'time, s' }), G = frame({ x0: 56, y0: 198, w: 630, h: 128, xmin: 2, xmax: 15, ymin: -3.6, ymax: 0, xt: [2, 4, 6, 8, 10, 12, 14], yt: [-3, -2, -1, 0], fy: ten, xlab: 'frequency, Hz' }), at = ([x, y], s) => text([G.X(x), G.Y(log10(y)) - 8], s, { at: 'middle', halo: true, c: 'ink' });
    return text([56, 18], 'force, N', { cls: 'state' }) + F.svg + F.curve(t(r.force), 'exp', 1.8) + text([396, 18], 'acceleration at the wing tip, m/s²', { cls: 'state' }) + A.svg + A.curve(t(r.tip), 'accent', 1.8) + text([56, 182], 'response function |H| of the wing, m/s² per N', { cls: 'state' }) + G.svg + G.curve(lg(H16(0)), 'accent', 2) + at(hill(0, 3, 4), '3.5') + at(hill(0, 4.8, 5.6), '5.2 bending') + at(hill(0, 7, 7.6), '7.3 twist') + at(hill(0, 8.8, 9.6), '9.2'); } });
  add('harder', { w: 704, h: 282, label: 'Left: the response function near the twist of the wing, for the weakest force in gray and for the chosen one in orange. With more force the hill gets lower and moves to lower frequencies. Right: the spectrum of the load at the wing tip up to 60 hertz. Above 15 hertz the shaker does nothing. With a weak force there is almost no vibration there, with a strong one a hundred times more.', specs: [{ k: 'l', label: 'RMS force', unit: 'N', min: 1, max: 7, step: 1, v: 7, dec: 0, show: v => f(F16.force[v - 1], 1) }], draw(S) {
    const l = S.l - 1, F = frame({ x0: 56, y0: 34, w: 250, h: 190, xmin: 6.8, xmax: 7.8, ymin: 0, ymax: 0.32, xt: [6.8, 7, 7.2, 7.4, 7.6, 7.8], yt: [0, 0.1, 0.2, 0.3], fx: v => f(v, 1), fy: v => f(v, 1), xlab: 'frequency, Hz' }), G = frame({ x0: 376, y0: 34, w: 310, h: 190, xmin: 0, xmax: 60, ymin: -5, ymax: 0.3, xt: [0, 15, 30, 45, 60], yt: [-4, -3, -2, -1, 0], fy: ten, xlab: 'frequency, Hz' }), cut = q => H16(q).filter(z => z[0] >= 6.8 && z[0] <= 7.8), far = q => lg(F16.tip(q)).filter(z => z[0] < 60);
    return text([56, 18], '|H| near the twist, m/s² per N', { cls: 'state' }) + F.svg + F.curve(cut(0), 'mach', 2) + F.curve(cut(l), 'accent', 2.4) + cut(l).map(q => dot([F.X(q[0]), F.Y(q[1])], 'accent', 3)).join('') + text([376, 18], 'load at the wing tip, amplitude in m/s²', { cls: 'state' }) + area([[G.X(15), G.Y(-5)], [G.X(60), G.Y(-5)], [G.X(60), G.Y(0.3)], [G.X(15), G.Y(0.3)]], 'line', null) + G.svg + G.curve(far(0), 'mach', 1.5) + G.curve(far(l), 'accent', 1.7) + name([G.X(17), 52], 'no force here', 'ink')
      + text([356, 278], `gray: ${f(F16.force[0], 1)} N, orange: ${f(F16.force[l], 1)} N, above 15 Hz ${f(F16.beyond[l], l < 3 ? 3 : 2)} m/s² RMS`, { at: 'middle' }); } });

  /* ---------- live ---------- */
  add('live', { w: 704, h: 340, label: 'A signal of two waves with noise, its samples, and its amplitude spectrum.', specs: [{ k: 'a', label: 'Wave 1', unit: 'Hz', min: 5, max: 200, step: 1, v: 40, dec: 0 }, { k: 'b', label: 'Wave 2', unit: 'Hz', min: 5, max: 200, step: 0.5, v: 52, dec: 1 }, { k: 's', label: 'Sampling', unit: 'Hz', min: 50, max: 500, step: 10, v: 250, dec: 0 }, { k: 'T', label: 'Record', unit: 's', min: 0.1, max: 4, step: 0.1, v: 1, dec: 1 }, { k: 'n', label: 'Noise', unit: '', min: 0, max: 3, step: 0.1, v: 0, dec: 1 }, { k: 'h', label: 'Window', unit: '', min: 0, max: 1, step: 1, v: 1, show: v => (v ? 'Hann' : 'none') }], draw(S) {
    const N = round(S.s * S.T), R = NU.normal(3), g = t => sin(2 * PI * S.a * t) + 0.5 * sin(2 * PI * S.b * t + 1), x = Float64Array.from({ length: N }, (_, n) => g(n / S.s) + S.n * R()), a = SPEC.amp(x, S.h ? 'Hann' : 'none'), D = 0.1, up = 2 + 2 * S.n, F = frame({ x0: 46, y0: 34, w: 630, h: 88, xmin: 0, xmax: D * 1000, ymin: -up, ymax: up, xt: [0, 25, 50, 75, 100], yt: [-round(up / 1.5), 0, round(up / 1.5)], xlab: 'time, ms (the first 100 ms)' }), G = frame({ x0: 46, y0: 190, w: 630, h: 104, xmin: 0, xmax: 250, ymin: 0, ymax: 1.3, xt: [0, 50, 100, 150, 200, 250], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'frequency, Hz' }), l = Array.from(a, (y, k) => [k / S.T, y]).filter(q => q[0] <= 250), h = S.s / 2;
    return text([46, 18], 'the signal and its samples', { cls: 'state' }) + F.svg + (S.n ? '' : F.curve(L(0, D, 500).map(t => [1000 * t, g(t)]), 'mach', 1.4)) + F.curve(Array.from(x.slice(0, floor(D * S.s) + 1), (y, n) => [1000 * n / S.s, y]), 'exp', 1.2) + Array.from(x.slice(0, floor(D * S.s) + 1), (y, n) => dot([F.X(1000 * n / S.s), F.Y(max(-up, min(up, y)))], 'exp', 3)).join('') + text([46, 174], `amplitudes: ${a.length} lines, ${f(1 / S.T, 2)} Hz apart, up to ${f(h, 0)} Hz`, { cls: 'state' }) + G.svg + area([[G.X(h), G.Y(0)], [G.X(250), G.Y(0)], [G.X(250), G.Y(1.3)], [G.X(h), G.Y(1.3)]], 'line', null) + G.curve(l, 'accent', 2) + (l.length < 130 ? l.map(q => dot([G.X(q[0]), G.Y(min(1.3, q[1]))], 'accent', 2.6)).join('') : '') + [S.a, S.b].map(x => (x <= 250 ? line([G.X(x), G.Y(1.3)], [G.X(x), G.Y(1.18)], 'comp', 3) : '')).join('') + (S.a > h || S.b > h ? text([680, 174], 'above half the sampling frequency: alias', { at: 'end', c: 'comp' }) : ''); } });

  /* ---------- extension: averaging ---------- */
  const WK = hold(() => [[20480], [2048], [256]].map(([M]) => SPEC.psd(VIB.day5, FS, { M })));
  add('welch', { w: 704, h: 246, label: 'Power spectral density of the damaged bearing from 0 to 10 kilohertz on a logarithmic scale. One block of one second is very rough. 19 blocks of a tenth of a second give a clear curve with peaks. 159 blocks of 12.5 milliseconds give a smooth curve in which the peaks are washed out.', draw() {
    return WK().map((q, i) => { const F = frame({ x0: 46 + 226 * i, y0: 34, w: 190, h: 162, xmin: 0, xmax: 10, ymin: -10, ymax: -3, xt: [0, 5, 10], yt: [-10, -8, -6, -4], fy: v => (i ? '' : `1e${f(v, 0)}`), xlab: 'frequency, kHz' }), n = q.S.length, m = max(1, round(n / 500)), l = []; for (let k = 2; k < n; k += m) l.push([q.f[k] / 1000, log10(q.S[k])]); return text([46 + 226 * i, 18], `${q.K} block${q.K > 1 ? 's' : ''}, ${f(FS / [20480, 2048, 256][i], 0)} Hz apart`, { cls: 'state' }) + F.svg + F.curve(l.filter(q => q[0] <= 10), ['mach', 'accent', 'exp'][i], 1.4); }).join(''); } });

  FIG.fs = { L, A0, A5, E0, E5, env, slow, near, fit, quiet, zoom, WK, thin, FS, hill };
})();

/* From "ml-to-genai" by Sabit Ekin, https://github.com/sabit-ekin/ml-to-genai (js/ink-shapes.js), unchanged below this notice.
   Copyright (c) Sabit Ekin. MIT License; the full text is in THIRD-PARTY.md. */
/* Shapes for the pen (js/ink.js): recognize a hand-drawn line, arc, straight or curved arrow, square, rectangle, triangle, four-sided figure,
   circle or ellipse, and resize or move the clean version. Pure geometry: no page, no drawing.
   Tested by `node tools/test_ink_shapes.js`.
   A shape is one of
     { k: 'line',  a, b }            two end points
     { k: 'arrow', a, b, h }         the head is at b; h = length of its two short lines
     { k: 'arc',   a, b, s, h? }     part of a circle from a to b; s = its height over the chord a-b, divided by the chord
                                     (the sign is the side); with h a curved arrow
     { k: 'rect' | 'ellipse', c, r: [half width, half height], t: angle }
     { k: 'poly',  p: [points], t? } 3 or 4 corners; t = how far it was turned since it was drawn
   in any unit of length: scale() changes the unit. */
(function (root) {
  'use strict';
  const { abs, atan2, cos, hypot, max, min, PI, sin } = Math;
  const dist = (a, b) => hypot(a[0] - b[0], a[1] - b[1]);
  const mean = v => v.reduce((s, x) => s + x, 0) / v.length;
  const deg = d => d * PI / 180;
  const rot = (p, t) => [p[0] * cos(t) - p[1] * sin(t), p[0] * sin(t) + p[1] * cos(t)];
  const bounds = p => { const x = p.map(q => q[0]), y = p.map(q => q[1]); return [min(...x), min(...y), max(...x), max(...y)]; };
  function segDist(q, a, b) {
    const dx = b[0] - a[0], dy = b[1] - a[1], l2 = dx * dx + dy * dy;
    const t = l2 ? max(0, min(1, ((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / l2)) : 0;
    return hypot(q[0] - a[0] - t * dx, q[1] - a[1] - t * dy);
  }
  const pathLen = p => { let s = 0; for (let i = 1; i < p.length; i++) s += dist(p[i - 1], p[i]); return s; };
  function resample(p, n) {   // n points at equal distances along the stroke
    const step = pathLen(p) / (n - 1), out = [p[0]];
    let need = step, a = p[0];
    for (let i = 1; i < p.length;) {
      const d = dist(a, p[i]);
      if (d >= need && d > 0) { a = [a[0] + (p[i][0] - a[0]) * need / d, a[1] + (p[i][1] - a[1]) * need / d]; out.push(a); need = step; }
      else { need -= d; a = p[i]; i++; }
    }
    while (out.length < n) out.push(p[p.length - 1]);
    return out.slice(0, n);
  }

  /* ---------- lines and arrows ---------- */
  // Level b with a when the line is within `tol` degrees of horizontal or vertical.
  function level(a, b, tol) {
    const dx = abs(b[0] - a[0]), dy = abs(b[1] - a[1]), t = Math.tan(deg(tol));
    return dy < dx * t ? [b[0], a[1]] : dx < dy * t ? [a[0], b[1]] : b;
  }
  const bend = (p, a, b) => max(...p.map(q => segDist(q, a, b))) / (dist(a, b) || 1);
  function asLine(p) {
    const a = p[0], b = p[p.length - 1], d = dist(a, b);
    return d > 0 && pathLen(p) < 1.15 * d && bend(p, a, b) < 0.075 ? { k: 'line', a, b: level(a, b, 5) } : null;
  }
  // The arc from a to b as n points; s as above (0 = straight).
  function curve(a, b, s, n) {
    const d = dist(a, b) || 1e-9, u = [(b[0] - a[0]) / d, (b[1] - a[1]) / d], m = [(a[0] + b[0]) / 2, (a[1] + b[1]) / 2];
    if (abs(s) < 1e-4) return [a, b];
    const S = abs(s) * d, r = (d * d / 4 + S * S) / (2 * S), phi = 2 * Math.atan(2 * abs(s)), side = Math.sign(s);
    return Array.from({ length: n }, (_, i) => {
      if (!i) return a;
      if (i === n - 1) return b;
      const t = -phi + 2 * phi * i / (n - 1), x = r * sin(t), y = side * (S - r + r * cos(t));
      return [m[0] + u[0] * x - u[1] * y, m[1] + u[1] * x + u[0] * y];
    });
  }
  const toPath = (q, o) => { let v = Infinity; for (let i = 1; i < o.length; i++) v = min(v, segDist(q, o[i - 1], o[i])); return v; };
  function asArc(p) {
    p = resample(p, 48);
    const a = p[0], b = p[47], d = dist(a, b), len = pathLen(p);
    if (d < 0.12 * len) return null;
    const u = [(b[0] - a[0]) / d, (b[1] - a[1]) / d];
    let s0 = 0;
    for (const q of p) { const v = ((q[1] - a[1]) * u[0] - (q[0] - a[0]) * u[1]) / d; if (abs(v) > abs(s0)) s0 = v; }
    if (abs(s0) < 0.06) return null;
    let best = null;
    for (let f = 0.76; f <= 1.13; f += 0.04) {
      const o = curve(a, b, s0 * f, 25), e = p.map(q => toPath(q, o)), err = mean(e);
      if (!best || err < best.err) best = { err, far: max(...e), s: s0 * f, len: pathLen(o) };
    }
    const [x0, y0, x1, y1] = bounds(p), size = hypot(x1 - x0, y1 - y0);
    if (best.err > 0.035 * size || best.far > 0.1 * size || len > 1.15 * best.len) return null;
    return { k: 'arc', a, b: level(a, b, 5), s: best.s };
  }
  // What an arrow head can be added to: a line or an arc drawn by hand.
  const stem = p => (p.length < 3 ? null : asLine(resample(p, 72)) || asArc(p));
  // Unit direction in which the shape arrives at b.
  function arrive(s, back) {
    const o = s.s ? curve(s.a, s.b, s.s, 49) : [s.a, s.b];
    let i = o.length - 2; while (i > 0 && dist(o[i], s.b) < back) i--;
    const d = dist(o[i], s.b) || 1;
    return [(s.b[0] - o[i][0]) / d, (s.b[1] - o[i][1]) / d];
  }
  const flip = s => Object.assign({}, s, { a: s.b, b: s.a }, s.s ? { s: -s.s } : {});
  // One stroke: an arc, a sharp turn, then the head drawn around its end.
  function asCurvedArrow(p) {
    const n = 120, k = 3;
    p = resample(p, n);
    for (let i = Math.round(n * 0.45); i < n - k; i++) {
      const v = [p[i][0] - p[i - k][0], p[i][1] - p[i - k][1]], w = [p[i + k][0] - p[i][0], p[i + k][1] - p[i][1]];
      if (v[0] * w[0] + v[1] * w[1] > -0.1 * hypot(...v) * hypot(...w)) continue;
      // the sharpest point of this turn
      let t = i, c = 2;
      for (let j = i; j < min(i + 2 * k, n - k); j++) {
        const x = [p[j][0] - p[j - k][0], p[j][1] - p[j - k][1]], y = [p[j + k][0] - p[j][0], p[j + k][1] - p[j][1]];
        const q = (x[0] * y[0] + x[1] * y[1]) / (hypot(...x) * hypot(...y) || 1);
        if (q < c) { c = q; t = j; }
      }
      // a shaky hand rounds the tip: look for it a little before and after too
      for (const j of [t, t - 1, t + 1, t - 2, t + 2, t - 4, t + 4, t - 7, t - 10]) {
        const arc = j < n - k && asArc(p.slice(0, j + 1));
        if (!arc) continue;
        const L = pathLen(p.slice(0, j + 1)), h = headAt(p.slice(j + 1), p[j], arrive(arc, 0.12 * L), L, 0.12);
        if (h) return Object.assign(arc, { h });
      }
      return null;
    }
    return null;
  }
  // The length of the head's short lines when q (points) is a head at tip for a shaft of length L arriving along u, or 0.
  function headAt(pts, tip, u, L, even = 0.25) {
    let left = 0, right = 0, back = 0, reach = 0;
    for (const q of pts) {
      const v = [q[0] - tip[0], q[1] - tip[1]], along = v[0] * u[0] + v[1] * u[1], side = v[0] * u[1] - v[1] * u[0];
      if (along > 0.14 * L || hypot(...v) > 0.62 * L) return 0;
      left = max(left, side); right = max(right, -side); back = max(back, -along); reach = max(reach, hypot(...v));
    }
    const big = max(left, right), small = min(left, right);
    // a short line on both sides of the shaft (one side only is a "1" or a tick)
    if (big < 0.03 * L || back < 0.03 * L || big < 3 || small < even * big) return 0;
    if (small < 0.25 * big && reach > 0.35 * L) return 0;   // uneven and long: the tail of a "y"
    return min(reach, 0.4 * L);
  }
  // One stroke: a straight shaft, then the head drawn around its end.
  function asArrow(p) {
    const a = p[0], d = p.map(q => dist(a, q)), far = max(...d), n = p.length;
    let i = d.findIndex((v, j) => v > 0.88 * far && v >= max(...d.slice(j, j + 5)));
    if (i < n * 0.3 || i > n - 4) return null;
    const tip = p[i], L = d[i];
    if (bend(p.slice(0, i + 1), a, tip) > 0.08) return null;
    const h = headAt(p.slice(i + 1), tip, [(tip[0] - a[0]) / L, (tip[1] - a[1]) / L], L);
    return h ? { k: 'arrow', a, b: level(a, tip, 5), h } : null;
  }
  // Two strokes: a "v" whose point sits on the end of a line or an arc drawn just before.
  function arrowHead(p, line) {
    if (p.length < 3 || !line) return null;
    p = resample(p, 32);
    const L = pathLen(line.s ? curve(line.a, line.b, line.s, 25) : [line.a, line.b]), chord = [p[0], p[31]];
    let i = 0, best = 0;
    p.forEach((q, j) => { const v = segDist(q, ...chord); if (v > best) { best = v; i = j; } });
    if (i < 6 || i > 25 || pathLen(p) > 1.5 * L || bend(p.slice(0, i + 1), p[0], p[i]) > 0.2 || bend(p.slice(i), p[i], p[31]) > 0.2) return null;
    const h = (dist(p[0], p[i]) + dist(p[31], p[i])) / 2, near = max(0.6 * h, 0.12 * L);
    const s = dist(p[i], line.b) <= dist(p[i], line.a) ? line : flip(line);
    if (dist(p[i], s.b) > near) return null;
    // both short lines point back along the shaft
    const u = arrive(s, h);
    if (chord.some(q => (q[0] - p[i][0]) * u[0] + (q[1] - p[i][1]) * u[1] > -0.2 * h)) return null;
    return Object.assign({}, s, { k: s.s ? 'arc' : 'arrow', h: min(h, 0.4 * L) });
  }

  /* ---------- closed shapes ---------- */
  const polyErr = (p, c) => mean(p.map(q => min(...c.map((v, i) => segDist(q, v, c[(i + 1) % c.length])))));
  function boxFit(p, kind, t) {   // the box at angle t around the points, and how far the points are from its outline
    const q = p.map(v => rot(v, -t)), [x0, y0, x1, y1] = bounds(q);
    const r = [(x1 - x0) / 2, (y1 - y0) / 2], m = [(x0 + x1) / 2, (y0 + y1) / 2];
    if (min(...r) <= 0) return { err: Infinity };
    const err = kind === 'rect' ? polyErr(q, [[x0, y0], [x1, y0], [x1, y1], [x0, y1]])
      : mean(q.map(v => { const X = v[0] - m[0], Y = v[1] - m[1], f = hypot(X / r[0], Y / r[1]) || 1e-9; return abs(1 - 1 / f) * hypot(X, Y); }));
    return { err, k: kind, c: rot(m, t), r, t };
  }
  function bestBox(p, kind, size) {
    const flat = boxFit(p, kind, 0);
    let best = flat;
    for (let d = -42; d <= 45; d += 3) { const f = boxFit(p, kind, deg(d)); if (f.err < best.err) best = f; }
    // upright unless the tilt is clear
    const f = abs(best.t) <= deg(9) || flat.err < best.err * 1.25 + 0.004 * size ? flat : best;
    const [w, h] = f.r;
    if (max(w, h) / min(w, h) < 1.17) { f.r = [(w + h) / 2, (w + h) / 2]; if (kind === 'ellipse') f.t = 0; }   // a square, a circle
    return f;
  }
  const area = (a, b, c) => abs((b[0] - a[0]) * (c[1] - a[1]) - (b[1] - a[1]) * (c[0] - a[0])) / 2;
  // The largest triangle and the largest four-sided figure with corners on the stroke.
  function inscribed(p) {
    const n = p.length;
    let tri = null, A3 = 0, quad = null, A4 = 0;
    for (let i = 0; i < n; i++) for (let k = i + 1; k < n; k++) {
      let one = 0, a1 = 0, two = 0, a2 = 0;
      for (let j = i + 1; j < k; j++) { const s = area(p[i], p[j], p[k]); if (s > a1) { a1 = s; one = j; } }
      for (let j = k + 1; j < n + i; j++) { const s = area(p[i], p[j % n], p[k]); if (s > a2) { a2 = s; two = j % n; } }
      if (a1 > A3) { A3 = a1; tri = [p[i], p[one], p[k]]; }
      if (a1 && a2 && a1 + a2 > A4) { A4 = a1 + a2; quad = [p[i], p[one], p[k], p[two]]; }
    }
    return { tri, quad };
  }
  function tidyTri(c) {   // a level base, then an upright side or a centered top
    c = c.map(q => q.slice());
    for (let i = 0; i < 3; i++) {
      const a = c[i], b = c[(i + 1) % 3], t = c[(i + 2) % 3], w = abs(a[0] - b[0]);
      if (abs(a[1] - b[1]) > w * Math.tan(deg(9))) continue;
      a[1] = b[1] = (a[1] + b[1]) / 2;
      const m = (a[0] + b[0]) / 2, H = abs(t[1] - a[1]);
      if (abs(t[0] - m) < 0.12 * w) t[0] = m;
      else [a, b].forEach(q => { if (abs(t[0] - q[0]) < H * Math.tan(deg(8))) t[0] = q[0]; });
      return c;
    }
    for (let i = 0; i < 3; i++) {   // no level side: an upright one
      const a = c[i], b = c[(i + 1) % 3], t = c[(i + 2) % 3], h = abs(a[1] - b[1]);
      if (abs(a[0] - b[0]) > h * Math.tan(deg(9))) continue;
      a[0] = b[0] = (a[0] + b[0]) / 2;
      const m = (a[1] + b[1]) / 2;
      if (abs(t[1] - m) < 0.12 * h) t[1] = m;
      return c;
    }
    return c;
  }
  function tidyQuad(c) {
    c = c.map(q => q.slice());
    const flat = (a, b) => abs(a[1] - b[1]) < abs(a[0] - b[0]) * Math.tan(deg(11)), up = (a, b) => abs(a[0] - b[0]) < abs(a[1] - b[1]) * Math.tan(deg(11));
    const [p, q, r, s] = c;
    if ((flat(p, r) && up(q, s)) || (up(p, r) && flat(q, s))) {   // a diamond: its diagonals are level and upright
      const [x0, y0, x1, y1] = bounds(c), X = (x0 + x1) / 2, Y = (y0 + y1) / 2;
      return [[X, y0], [x1, Y], [X, y1], [x0, Y]];
    }
    for (let i = 0; i < 4; i++) {
      const a = c[i], b = c[(i + 1) % 4];
      if (abs(a[1] - b[1]) < abs(a[0] - b[0]) * Math.tan(deg(8))) a[1] = b[1] = (a[1] + b[1]) / 2;
      else if (abs(a[0] - b[0]) < abs(a[1] - b[1]) * Math.tan(deg(8))) a[0] = b[0] = (a[0] + b[0]) / 2;
    }
    return c;
  }
  function asClosed(p, size) {
    // where the end meets the start: drop what overshoots
    const n = p.length, k = Math.round(n * 0.2);
    let i0 = 0, j0 = n - 1, gap = Infinity;
    for (let i = 0; i < k; i++) for (let j = n - k; j < n; j++) { const d = dist(p[i], p[j]) + 0.002 * size * (i + n - 1 - j); if (d < gap) { gap = d; i0 = i; j0 = j; } }
    if (gap > 0.17 * pathLen(p)) return null;
    const rest = p.slice(0, i0).concat(p.slice(j0 + 1));
    p = resample(p.slice(i0, j0 + 1), 48);
    const { tri, quad } = inscribed(p);
    const all = [bestBox(p, 'ellipse', size), bestBox(p, 'rect', size)];
    if (tri) all.push({ k: 'poly', p: tri, err: polyErr(p, tri) });
    if (quad) all.push({ k: 'poly', p: quad, err: polyErr(p, quad) * 1.9 + 0.008 * size });   // the most flexible shape has to fit clearly better
    all.sort((a, b) => a.err - b.err);
    let best = all[0];
    if (best.err > 0.05 * size) return null;
    // what was dropped has to retrace the outline or stay short: the stem of a b, d or P does not
    const o = path(best);
    if (rest.some(q => min(...o.slice(1).map((v, i) => segDist(q, o[i], v))) > 0.12 * size)) return null;
    // and no part of the outline may be missing from the stroke: a "d" has no top left corner
    if (resample(o, 40).some(q => min(...p.map((v, i) => segDist(q, v, p[(i + 1) % p.length]))) > 0.115 * size)) return null;
    if (best.k === 'rect' && abs(best.t) > deg(36) && quad) best = { k: 'poly', p: quad };
    if (best.k === 'poly') return { k: 'poly', p: best.p.length === 3 ? tidyTri(best.p) : tidyQuad(best.p) };
    return { k: best.k, c: best.c, r: best.r, t: best.t };
  }

  // The shape a stroke was meant to be, or null. pts in px; before: the line drawn just before (for a separate arrow head).
  function recognize(pts, opts) {
    const o = opts || {};
    pts = pts.map(q => [q[0], q[1]]);
    if (pts.length < 3) return null;
    const [x0, y0, x1, y1] = bounds(pts), size = hypot(x1 - x0, y1 - y0);
    const head = !o.lineOnly && size >= 6 && arrowHead(pts, o.before);
    if (head) return Object.assign(head, { joined: true });
    if (size < 24) return null;
    const p = resample(pts, 72), line = asLine(p);
    if (line || o.lineOnly) return line;
    const back = pts.slice().reverse();
    return asClosed(p, size) || asArrow(p) || asArrow(p.slice().reverse()) || asArc(pts) || asCurvedArrow(pts) || asCurvedArrow(back);
  }

  /* ---------- a shape as points, and its handles ---------- */
  const corner = (s, sx, sy) => { const v = rot([sx * s.r[0], sy * s.r[1]], s.t); return [s.c[0] + v[0], s.c[1] + v[1]]; };
  function path(s) {
    if (s.a) {
      const o = s.s ? curve(s.a, s.b, s.s, 49) : [s.a, s.b];
      if (!s.h) return o;
      const h = min(s.h, 0.45 * pathLen(o)), u = arrive(s, 0.7 * h), t = atan2(-u[1], -u[0]);
      const barb = d => [s.b[0] + h * cos(t + d), s.b[1] + h * sin(t + d)];
      return o.concat([barb(deg(28)), s.b, barb(deg(-28))]);
    }
    if (s.k === 'poly') return s.p.concat([s.p[0]]);
    if (s.k === 'rect') return [[-1, -1], [1, -1], [1, 1], [-1, 1], [-1, -1]].map(q => corner(s, ...q));
    return Array.from({ length: 65 }, (_, i) => corner(s, cos(i * PI / 32), sin(i * PI / 32)));
  }
  // The box that the handles of a closed shape sit on.
  function frame(s) {
    if (s.k !== 'poly') return s;
    const t = s.t || 0, [x0, y0, x1, y1] = bounds(s.p.map(q => rot(q, -t)));
    return { c: rot([(x0 + x1) / 2, (y0 + y1) / 2], t), r: [(x1 - x0) / 2, (y1 - y0) / 2], t };
  }
  const round = s => s.k === 'ellipse' && abs(s.r[0] - s.r[1]) < 1e-3 * s.r[0];   // a circle looks the same however it is turned
  // Handles as { id, x, y }: the ends or the four corners resize, 'bend' curves a line or arrow, 'move' (off px away from
  // the shape) moves it, 'turn' (off px from a corner) turns it; the ends of a line, arc or arrow turn it already.
  // room = [left, top, right, bottom] of the page: 'move' and 'turn' go where they can be reached.
  function handles(s, off, room) {
    const at = (id, q) => ({ id, x: q[0], y: q[1] }), R = room || [-Infinity, 0, Infinity, Infinity];
    const first = list => list.find(q => q[0] >= R[0] + 10 && q[1] >= R[1] + 10 && q[0] <= R[2] - 10 && q[1] <= R[3] - 10) || list[0];
    if (s.a) {
      const d = dist(s.a, s.b) || 1, N = [-(s.b[1] - s.a[1]) / d, (s.b[0] - s.a[0]) / d], h = (s.s || 0) * d;
      const top = [(s.a[0] + s.b[0]) / 2 + N[0] * h, (s.a[1] + s.b[1]) / 2 + N[1] * h];
      let side = s.s ? Math.sign(s.s) : N[1] > 0 ? -1 : 1;   // outside the curve; above a straight line
      if (top[1] + N[1] * side * off < 10) side = -side;
      const out = [at('a', s.a), at('b', s.b), at('move', [top[0] + N[0] * side * off, top[1] + N[1] * side * off])];
      if (max(d, abs(h)) >= 44) out.push(at('bend', top));
      return out;
    }
    const f = frame(s), out = (x, y) => { const v = rot([x, y], f.t); return [f.c[0] + v[0], f.c[1] + v[1]]; }, [w, h] = f.r, e = off * Math.SQRT1_2;
    const list = [[-1, -1], [1, -1], [1, 1], [-1, 1]].map((q, i) => at(i, corner(f, ...q)));
    list.push(at('move', first([out(0, -h - off), out(0, h + off), out(w + off, 0), out(-w - off, 0)])));
    if (!round(s)) list.push(at('turn', first([[1, -1], [-1, -1], [1, 1], [-1, 1]].map(([x, y]) => out(x * (w + e), y * (h + e))))));
    return list;
  }
  const each = (s, fn) => Object.assign({}, s, s.a ? { a: fn(s.a), b: fn(s.b) } : s.p ? { p: s.p.map(fn) } : { c: fn(s.c) });
  const shift = (s, dx, dy) => each(s, q => [q[0] + dx, q[1] + dy]);
  function scale(s, f, about) {
    const [x, y] = about || [0, 0], o = each(s, q => [x + (q[0] - x) * f, y + (q[1] - y) * f]);
    if (s.r) o.r = [s.r[0] * f, s.r[1] * f];
    if (s.h) o.h = s.h * f;
    return o;
  }
  const center = s => (s.a ? [(s.a[0] + s.b[0]) / 2, (s.a[1] + s.b[1]) / 2] : frame(s).c);
  // Any shape turned by a around any point; turn() below is the one for the hand, around the middle and settling on 45 degrees.
  function rotate(s, a, c) {
    const o = each(s, q => { const v = rot([q[0] - c[0], q[1] - c[1]], a); return [c[0] + v[0], c[1] + v[1]]; });
    if (!s.a && !round(s) && a) o.t = atan2(sin((s.t || 0) + a), cos((s.t || 0) + a));
    return o;
  }
  // The angle at c from p to q, between -180 and 180 degrees.
  function angle(c, p, q) {
    const a = atan2(q[1] - c[1], q[0] - c[0]) - atan2(p[1] - c[1], p[0] - c[0]);
    return atan2(sin(a), cos(a));
  }
  // A closed shape turned by a around its middle. It settles on upright and on every 45 degrees.
  function turn(s, a) {
    if (s.a || round(s)) return s;
    const c = center(s), t0 = s.t || 0, step = PI / 4, near = Math.round((t0 + a) / step) * step;
    if (abs(t0 + a - near) < deg(3)) a = near - t0;
    const o = Object.assign({}, s, { t: atan2(sin(t0 + a), cos(t0 + a)) });
    if (s.p) o.p = s.p.map(q => { const v = rot([q[0] - c[0], q[1] - c[1]], a); return [c[0] + v[0], c[1] + v[1]]; });
    return o;
  }
  // A closed shape while the pen that drew it is still down and moves from p to q: away from the middle or toward it
  // resizes, around the middle turns. A little of either is taken for a slip of the hand. least = shortest lever.
  function pull(s, p, q, least) {
    const c = center(s), a = angle(c, p, q), f = max(0.15, dist(q, c) / max(dist(p, c), least));
    const o = abs(f - 1) < 0.05 ? s : scale(s, f, c);
    return abs(a) < deg(8) ? o : turn(o, a);
  }
  // The shape after its handle `id` was dragged to q. The opposite end or corner stays where it is; least = smallest side.
  function drag(s, id, q, least) {
    if (id === 'a') return Object.assign({}, s, { a: level(s.b, q, 2.5) });
    if (id === 'b') return Object.assign({}, s, { b: level(s.a, q, 2.5) });
    if (id === 'bend') {   // straight again when it is nearly straight
      const d = dist(s.a, s.b) || 1, m = [(s.a[0] + s.b[0]) / 2, (s.a[1] + s.b[1]) / 2];
      const v = max(-3, min(3, ((q[1] - m[1]) * (s.b[0] - s.a[0]) - (q[0] - m[0]) * (s.b[1] - s.a[1])) / (d * d)));
      const o = { k: abs(v) < 0.04 ? (s.h ? 'arrow' : 'line') : 'arc', a: s.a, b: s.b };
      if (s.h) o.h = s.h;
      if (o.k === 'arc') o.s = v;
      return o;
    }
    const f = frame(s), sx = id === 0 || id === 3 ? -1 : 1, sy = id < 2 ? -1 : 1, O = corner(f, -sx, -sy);
    const v = rot([q[0] - O[0], q[1] - O[1]], -f.t);
    let w = max(least, v[0] * sx), h = max(least, v[1] * sy);
    const kx = w / (2 * f.r[0] || 1), ky = h / (2 * f.r[1] || 1);
    if (s.k === 'poly' ? abs(kx / ky - 1) < 0.07 : abs(w / h - 1) < 0.07) {   // keep a square square, and a triangle's proportions
      if (s.k === 'poly') { const g = (kx + ky) / 2; w = g * 2 * f.r[0]; h = g * 2 * f.r[1]; } else w = h = (w + h) / 2;
    }
    const mid = rot([sx * w / 2, sy * h / 2], f.t), c = [O[0] + mid[0], O[1] + mid[1]];
    if (s.k !== 'poly') return Object.assign({}, s, { c, r: [w / 2, h / 2] });
    const gx = w / (2 * f.r[0] || 1), gy = h / (2 * f.r[1] || 1);
    return Object.assign({}, s, { p: s.p.map(p => { const u = rot([p[0] - O[0], p[1] - O[1]], -f.t), v = rot([u[0] * gx, u[1] * gy], f.t); return [O[0] + v[0], O[1] + v[1]]; }) });
  }

  /* ---------- a shape dragged out from a to b with the shapes tool ---------- */
  // o: { h: length of an arrow's short lines, least: smallest side, even: Shift is down (equal sides, or a line at a multiple of 45 degrees) }
  function make(kind, a, b, o) {
    const { h = 0, least = 1, even } = o || {}, dx = b[0] - a[0], dy = b[1] - a[1];
    if (kind === 'line' || kind === 'arrow' || kind === 'curve') {
      const t = Math.round(atan2(dy, dx) / (PI / 4)) * PI / 4, d = dx * cos(t) + dy * sin(t);
      const s = { k: kind === 'curve' ? 'arc' : kind, a, b: even ? [a[0] + d * cos(t), a[1] + d * sin(t)] : kind === 'curve' ? b : level(a, b, 2.5) };
      if (kind === 'curve') s.s = -0.25;   // over the top from left to right, underneath on the way back
      if (kind !== 'line') s.h = h;
      return s;
    }
    let w = max(least, abs(dx)), v = max(least, abs(dy));
    if (even || kind === 'square' || kind === 'circle') w = v = max(w, v);
    else if ((kind === 'rect' || kind === 'ellipse') && abs(w / v - 1) < 0.07) w = v = (w + v) / 2;
    const x = a[0] + (dx < 0 ? -w : w), y0 = dy < 0 ? a[1] - v : a[1], y1 = y0 + v, X = (a[0] + x) / 2, Y = (y0 + y1) / 2;
    if (kind === 'triangle') return { k: 'poly', p: [[X, y0], [x, y1], [a[0], y1]] };
    if (kind === 'right') return { k: 'poly', p: [[a[0], y0], [x, y1], [a[0], y1]] };   // the right angle on the side where the drag began
    if (kind === 'diamond') return { k: 'poly', p: [[X, y0], [x, Y], [X, y1], [a[0], Y]] };
    return { k: kind === 'ellipse' || kind === 'circle' ? 'ellipse' : 'rect', c: [X, Y], r: [w / 2, v / 2], t: 0 };
  }

  root.InkShapes = { recognize, make, stem, path, frame, handles, drag, shift, scale, center, angle, rotate, turn, pull, level, resample };
})(typeof window !== 'undefined' ? window : globalThis);

/* Writing on pages. A page is any element of fixed size (816 x 1056 or 1600 x 900 units) that reader.js scales. What is written on it
   is kept in the page's own units, so it stays in place at every zoom, and export.js lays it over the same page of the PDF.

   A mark: { i: id, t: 'pen' | 'pc' (pencil) | 'hl' | 'tx' (text), c: color name, w: width or size of the text,
             p: [[x, y, pressure?], ...], s: 1 for a clean shape, d: 'dash' | 'dot', x: the words of a text,
             f: 1 for a closed shape that is tinted inside, g: the name of its group (marks with the same one are picked together),
             b: the block of the page nearest to its middle, y: where the top of that block was }
   Marks that insert.js makes have one point, their top left corner, a size e: [width, height] in units of their own and a scale k:
     t: 'eq'   an equation: x = its LaTeX, m = [{ d, c?, w? }], its outlines in ems, so that it can be drawn without MathJax
     t: 'im'   a picture: x = a data address
     t: 'fig'  an aerodynamics figure: id and v = which one and its values (aero.js), h = how far its axes reach, o = where its origin is,
               m = [{ p, c, w, d?, f?, n? } | { q, x, y, s, c }], its lines (n = never dashed) and words; l = { c?, w?, d? }, what the reader changed
   These and texts can be turned: a = the angle around the point.
   It belongs to the page that holds its middle. In the continuous notes it can reach into the page above or below: that page shows
   its part of it.
   When the text above a block changes, or another browser breaks its lines elsewhere, the mark moves with its block.

   ribbon() and samples() come from Slide Writer (github.com/kursatkara/slide-writer), after js/ink.js of ml-to-genai by Sabit Ekin; so do
   the rules for the hand and the Pencil on an iPad. MIT License, see THIRD-PARTY.md. */
const Ink = (() => {
  const { hypot, min, max, ceil, round, abs } = Math, NS = 'http://www.w3.org/2000/svg';
  const INKS = ['black', 'gray', 'blue', 'teal', 'green', 'red', 'orange', 'brown', 'purple', 'pink'], COLORS = { pen: INKS, pc: INKS, shape: INKS, tx: INKS, hl: ['yellow', 'green', 'blue', 'pink', 'orange', 'purple'], laser: ['red', 'green'], eq: INKS, fig: INKS, im: ['black'] };
  const LINES = [1, 1.6, 2.6, 4.2, 6.5], WIDTHS = { pen: LINES, pc: [1.4, 2.2, 3.4, 5.5, 9], shape: LINES, hl: [8, 12, 19, 28, 40], tx: [14, 17, 21, 27, 36], eraser: [4, 8, 14, 22, 34], fig: LINES }; WIDTHS.eq = WIDTHS.tx;
  const KINDS = ['line', 'arrow', 'curve', 'rect', 'square', 'ellipse', 'circle', 'triangle', 'right', 'diamond'], TYPES = ['pen', 'pc', 'hl', 'tx', 'eq', 'im', 'fig'], BOXED = { tx: 1, eq: 1, im: 1, fig: 1 }, OPEN = ['line', 'arrow', 'curve'];      // OPEN: shapes without an inside
  // how each tool is set; pencil = an Apple Pencil or another stylus was used, finger = a finger may write all the same
  const LOOK = { pen: { c: 'blue', w: 2, d: '' }, pc: { c: 'gray', w: 2 }, hl: { c: 'yellow', w: 2 }, shape: { k: 'arrow', c: 'blue', w: 2, d: '', f: false }, tx: { c: 'blue', w: 2 }, eraser: { m: 'whole', w: 2 }, laser: { c: 'red' } };
  const pages = new Map(), state = { tool: null, ...JSON.parse(JSON.stringify(LOOK)), pencil: false, finger: false, flow: false, sel: null, spot: null };
  let undo = [], redo = [], onChange = () => {}, active = null, penT = -1e9, laser = [];
  const css = n => getComputedStyle(document.documentElement).getPropertyValue(n).trim(), token = m => `--${m.t === 'hl' ? 'hl' : 'pen'}-${m.c}`;

  /* ---------- what is kept on the device: a record for each page, in IndexedDB ---------- */
  const DB = 'mae5020', ROOM = 'mae5020-pending:';
  let base = null, prefix = '', dirty = new Set(), timer = 0, asked = false;
  const open = () => base || (base = new Promise((ok, no) => { const r = indexedDB.open(DB, 1); r.onupgradeneeded = () => r.result.createObjectStore('ink'); r.onsuccess = () => ok(r.result); r.onerror = () => no(r.error); }));
  const wait = r => new Promise((ok, no) => { r.onsuccess = () => ok(r.result); r.onerror = () => no(r.error); });
  const chan = typeof BroadcastChannel === 'undefined' ? null : new BroadcastChannel('mae5020');
  const gone = new Map();              // pages that the reader removed: their marks are still to be written, and come back with the page
  const extras = {};                   // other things to keep with the section, such as the values of its figures: { key: value }
  const merges = {};                   // { key: (kept, mine) => both }: how the work of two open tabs of a section comes together, for what is not a page
  const both = (k, a, b) => (merges[k] ? merges[k](a, b) : b), OWN = '~' + Math.random().toString(36).slice(2, 10);
  // What pages have left in localStorage as they closed: [name, text]. For what comes together entry by entry each tab has a name of its own, since two tabs that close at the same moment would overwrite each other.
  const left = k => { const n = ROOM + prefix + k; try { return Object.keys(localStorage).filter(q => q === n || q.startsWith(n + '~')).map(q => [q, localStorage.getItem(q)]); } catch (e) { return []; } };
  const pending = (k, l = left(k)) => l.reduce((a, [, s]) => { try { return both(k, a, JSON.parse(s)); } catch (e) { return a; } }, null);
  const valueOf = k => (k.startsWith('+') ? extras[k] : { t: Date.now(), marks: (pages.get(k) || gone.get(k) || { marks: [] }).marks });
  function keep(k) { dirty.add(k); clearTimeout(timer); timer = setTimeout(flush, 300); }
  async function flush() {
    const l = [...dirty]; if (!l.length) return; dirty.clear(); clearTimeout(timer);
    try {
      const v = l.map(k => [k, valueOf(k)]), took = [], t = (await open()).transaction('ink', 'readwrite'), s = t.objectStore('ink');
      // read and written in one transaction, so that nothing another tab has kept in the meantime is lost
      v.forEach(([k, x]) => { if (!merges[k]) { s.put(x, prefix + k); return; } const g = s.get(prefix + k); g.onsuccess = () => { const q = left(k), y = both(k, q.length ? both(k, g.result, pending(k, q)) : g.result, x); took.push(...q); s.put(y, prefix + k); if (!dirty.has(k)) extras[k] = y; }; });
      await new Promise((ok, no) => { t.oncomplete = ok; t.onabort = t.onerror = () => no(t.error); });
      try { took.forEach(([q, s]) => { if (localStorage.getItem(q) === s) localStorage.removeItem(q); }); l.forEach(k => { if (!dirty.has(k)) localStorage.removeItem(ROOM + prefix + k + (merges[k] ? OWN : '')); }); } catch (e) { /* none */ } if (chan) chan.postMessage({ prefix, keys: l });
      if (!asked && navigator.storage && navigator.storage.persist) { asked = true; navigator.storage.persist().catch(() => {}); }
    } catch (e) { l.forEach(k => dirty.add(k)); onChange('full'); }
  }
  // A page that is closing may not finish a write to the database. What is still open goes to localStorage at once.
  function leave() { hush(); dirty.forEach(k => { try { localStorage.setItem(ROOM + prefix + k + (merges[k] ? OWN : ''), JSON.stringify(valueOf(k))); } catch (e) { /* no room: the write below may still arrive */ } }); flush(); }
  addEventListener('pagehide', leave); document.addEventListener('visibilitychange', () => { if (document.hidden) leave(); });
  async function read(k) {
    let v = null; try { v = await wait((await open()).transaction('ink').objectStore('ink').get(prefix + k)); } catch (e) { /* no database */ }
    try { const q = merges[k] ? pending(k) : JSON.parse(localStorage.getItem(ROOM + prefix + k) || 'null'); if (q && merges[k]) { v = both(k, v, q); extras[k] = v; keep(k); } else if (q && (!v || !(v.t > q.t))) { v = q; keep(k); } } catch (e) { /* none */ }
    return v;
  }
  if (chan) chan.onmessage = async e => { if (e.data.prefix !== prefix) return; for (const k of e.data.keys) { if (merges[k]) { extras[k] = both(k, await read(k), extras[k]); onChange('extra', k); continue; } const P = pages.get(k); if (P && !dirty.has(k) && !(active && active.P === P) && !(held && held.has(P))) { const v = await read(k); if (v) { P.marks = clean(v.marks); settle(P); draw(P); } } } onChange(); };
  const num = x => (typeof x === 'number' && isFinite(x) && abs(x) < 1e5 ? x : 0);
  const list = (l, most) => (Array.isArray(l) ? l.slice(0, most) : []), within = (x, lo, hi, or) => (typeof x === 'number' && isFinite(x) ? min(hi, max(lo, x)) : or), DASHES = ['dash', 'dot'];
  // what an equation, a picture or a figure holds beside its place; null when it is damaged
  function inside(m) {
    if (!Array.isArray(m.e) || m.e.length !== 2 || !m.e.every(v => num(v) > 0)) return null; const o = { k: within(m.k, 1e-3, 1e3, 1), e: m.e.slice() };
    if (m.t === 'im') return /^data:image\/(png|jpeg);base64,[A-Za-z0-9+/]+=*$/.test(m.x) ? { ...o, x: m.x } : null;
    if (m.t === 'eq') { const l = list(m.m, 400).filter(q => q && typeof q.d === 'string' && /^M[MLCZ\d\s.-]*$/.test(q.d)).map(q => ({ d: q.d, ...(/^#[0-9a-f]{6}$/i.test(q.c) ? { c: q.c } : {}), ...(q.w ? { w: within(q.w, 0, 1, 0.04) } : {}) })); return l.length && typeof m.x === 'string' ? { ...o, x: m.x.slice(0, 5000), m: l } : null; }
    const c = q => (INKS.includes(q.c) || q.c === 'rule' ? q.c : 'black'), l = list(m.m, 4000).filter(q => q && (typeof q.q === 'string' || (Array.isArray(q.p) && q.p.length > 1 && q.p.every(v => Array.isArray(v) && v.length === 2)))).map(q => (typeof q.q === 'string' ? { q: q.q.slice(0, 300), x: num(q.x), y: num(q.y), s: within(q.s, 1, 400, 30), c: c(q) } : { p: q.p.map(v => v.map(num)), c: c(q), w: within(q.w, 0.1, 100, 4), ...(DASHES.includes(q.d) ? { d: q.d } : {}), ...(q.f ? { f: 1 } : {}), ...(q.n ? { n: 1 } : {}) }));
    const v = {}; Object.entries(m.v && typeof m.v === 'object' ? m.v : {}).slice(0, 40).forEach(([k, x]) => { if (['number', 'boolean'].includes(typeof x)) v[k] = x; else if (typeof x === 'string') v[k] = x.slice(0, 200); }); const L = m.l || {}, look = { ...(INKS.includes(L.c) ? { c: L.c } : {}), ...(L.w > 0 ? { w: within(L.w, 0.1, 100, 3) } : {}), ...(L.d === '' || DASHES.includes(L.d) ? { d: L.d } : {}) };
    return l.length && /^[a-z]{1,20}$/.test(m.id) ? { ...o, id: m.id, v, h: list(m.h, 9).map(num), o: [0, 1].map(i => num((m.o || [])[i])), m: l, ...(Object.keys(look).length ? { l: look } : {}) } : null;
  }
  // marks from storage or from a file, with everything in them checked
  const clean = l => (Array.isArray(l) ? l : []).filter(m => m && TYPES.includes(m.t) && Array.isArray(m.p) && m.p.length && m.p.every(q => Array.isArray(q) && q.length > 1) && (m.t !== 'tx' || (typeof m.x === 'string' && m.x.trim()))).map(m => {
    const more = m.t !== 'tx' && BOXED[m.t] ? inside(m) : {}; if (!more) return null;
    return { i: String(m.i || id()).slice(0, 24), t: m.t, c: COLORS[m.t].includes(m.c) ? m.c : COLORS[m.t][0], w: min(120, max(0.5, num(m.w))), p: (BOXED[m.t] ? m.p.slice(0, 1) : m.p).map(q => q.slice(0, 3).map(num)), ...(m.s ? { s: 1 } : {}), ...(m.s && m.f ? { f: 1 } : {}), ...(DASHES.includes(m.d) ? { d: m.d } : {}), ...(m.t === 'tx' ? { x: m.x.slice(0, 2000) } : {}), ...more, ...(BOXED[m.t] && num(m.a) ? { a: num(m.a) } : {}), ...(m.g ? { g: String(m.g).slice(0, 24) } : {}), ...(m.b ? { b: String(m.b).slice(0, 24), y: num(m.y) } : {}) };
  }).filter(Boolean);
  const id = () => Date.now().toString(36) + Math.random().toString(36).slice(2, 7);

  /* ---------- the outline of a mark, as the d of a path ---------- */
  const r2 = x => +x.toFixed(2), half = (a, b) => a.map((v, i) => (v + (b[i] == null ? v : b[i])) / 2);
  function samples(p) {                // points along the smooth line through the middles between the points
    if (p.length < 3) return p; const out = [p[0]]; let at = p[0]; const n = p.length;
    for (let i = 1; i < n; i++) {
      const c = p[i], end = i === n - 1 ? c : half(c, p[i + 1]), k = max(1, ceil(hypot(end[0] - at[0], end[1] - at[1]) / 3));
      for (let j = 1; j <= k; j++) { const t = j / k, u = 1 - t; out.push(end.map((e, d) => { const a = at[d] == null ? e : at[d]; return i === n - 1 ? a + (e - a) * t : u * u * a + 2 * u * t * (c[d] == null ? e : c[d]) + t * t * e; })); }
      at = end;
    }
    return out;
  }
  function ribbon(S, rad) {            // a band along the line, which stops at a turn too tight for it and starts again, with a disc between
    const d = [], N = S.length, k = 0.5522847;
    const disc = ([x, y], r) => d.push('M', x + r, y, 'C', x + r, y - k * r, x + k * r, y - r, x, y - r, 'C', x - k * r, y - r, x - r, y - k * r, x - r, y, 'C', x - r, y + k * r, x - k * r, y + r, x, y + r, 'C', x + k * r, y + r, x + r, y + k * r, x + r, y, 'Z');
    let A = [], B = [], t = [1, 0];
    const stop = () => { if (A.length > 1) { [...A, ...B.reverse()].forEach((q, i) => d.push(i ? 'L' : 'M', q[0], q[1])); d.push('Z'); } A = []; B = []; };
    const unit = (a, b) => { const x = b[0] - a[0], y = b[1] - a[1], l = hypot(x, y); return l ? [x / l, y / l] : null; };
    const side = (s, u, r) => { A.push([s[0] - u[1] * r, s[1] + u[0] * r]); B.push([s[0] + u[1] * r, s[1] - u[0] * r]); };
    disc(S[0], rad(S[0]));
    for (let i = 0; i < N; i++) {
      const s = S[i], q = rad(s); t = unit(S[max(0, i - 1)], S[min(N - 1, i + 1)]) || t;
      if (A.length) {
        const o = S[i - 1], u = unit(o, s); if (!u) continue;
        const a = [s[0] - t[1] * q, s[1] + t[0] * q], b = [s[0] + t[1] * q, s[1] - t[0] * q], pa = A[A.length - 1], pb = B[B.length - 1];
        if ((a[0] - pa[0]) * u[0] + (a[1] - pa[1]) * u[1] < 0 || (b[0] - pb[0]) * u[0] + (b[1] - pb[1]) * u[1] < 0) { stop(); disc(o, rad(o)); disc(s, q); side(o, u, rad(o)); side(s, u, q); stop(); }
      }
      side(s, t, q);
    }
    stop(); if (N > 1) disc(S[N - 1], rad(S[N - 1])); return d;
  }
  const rad = m => q => m.w * (m.t === 'pc' && q[2] != null ? 0.3 + 0.35 * q[2] : m.s || q[2] == null ? 0.5 : 0.24 + 0.62 * q[2]);
  const dashOf = (d, w) => (d === 'dot' ? [0.01, r2(w * 2.3)] : [r2(w * 3 + 3), r2(w * 2.4 + 2)]), polyline = p => p.map((q, i) => (i ? 'L' : 'M') + r2(q[0]) + ' ' + r2(q[1])).join(' ');
  // { d, fill } for the pen, { d, w, dash?, tint? } for a line of even width: the highlighter, clean shapes, and dashed or dotted lines; tint = the inside too
  function outline(m, dy = 0) {
    const p = dy ? m.p.map(q => [q[0], q[1] + dy, ...q.slice(2)]) : m.p, join = l => l.map(v => (typeof v === 'number' ? r2(v) : v)).join(' ');
    if (m.t === 'hl' || m.s || m.d) { const S = m.s ? p : samples(p), l = S.length > 1 ? S : [S[0], [S[0][0] + 0.1, S[0][1]]]; return { d: join(l.flatMap((q, i) => [i ? 'L' : 'M', q[0], q[1]])), w: m.w, ...(m.d ? { dash: dashOf(m.d, m.w) } : {}), ...(m.f ? { tint: true } : {}) }; }
    return { d: join(ribbon(samples(p), rad(m))), fill: true };
  }
  const OPACITY = { pc: 0.62 }, TINT = 0.15;
  /* a text: its lines, its size on the page, and how far below the top of a line the letters stand */
  const LEAD = 1.25, pen2d = document.createElement('canvas').getContext('2d');
  function words(m) {
    pen2d.font = `${m.w}px ${css('--f-body')}`; const l = m.x.split('\n'), M = pen2d.measureText('x'), up = M.fontBoundingBoxAscent || m.w, down = M.fontBoundingBoxDescent || m.w * 0.3;
    return { l, w: max(...l.map(t => pen2d.measureText(t).width)), h: l.length * m.w * LEAD, base: (m.w * LEAD - up - down) / 2 + up };
  }
  /* equations, pictures, figures and texts: a box with its top left corner at a point, turned around it by the angle a */
  const sizeOf = m => { if (m.t !== 'tx') return [m.e[0] * m.k, m.e[1] * m.k]; const t = words(m); return [t.w, t.h]; };
  const outOf = (m, x, y) => { const c = Math.cos(m.a || 0), s = Math.sin(m.a || 0); return [m.p[0][0] + x * c - y * s, m.p[0][1] + x * s + y * c]; };      // from the box to the page, and back
  const into = (m, [x, y]) => { const c = Math.cos(m.a || 0), s = Math.sin(m.a || 0), X = x - m.p[0][0], Y = y - m.p[0][1]; return [X * c + Y * s, Y * c - X * s]; };
  const corners = m => { const [w, h] = sizeOf(m); return [[0, 0], [w, 0], [w, h], [0, h]].map(q => outOf(m, ...q)); };
  // the lines { d, c, w, dash?, tint? } and the words { q, x, y (of the line they stand on), s, c } of a figure, in its own units, as the reader wants them
  const inFigure = m => m.m.map(q => { const l = m.l || {}, c = q.c === 'rule' ? 'rule' : l.c || q.c; if (q.q != null) return { ...q, y: q.y + 0.97 * q.s, c }; const w = l.w && q.c !== 'rule' ? l.w / m.k : q.w, d = q.n || q.c === 'rule' ? q.d : l.d != null ? l.d : q.d; return { d: polyline(q.p), c, w, ...(d ? { dash: dashOf(d, w) } : {}), ...(q.f ? { tint: true } : {}) }; });
  const ink = c => (c === 'rule' ? '--rule' : '--pen-' + c);
  const closed = m => { const a = m.p[0], b = m.p[m.p.length - 1]; return m.t === 'pen' && !!m.s && m.p.length > 3 && hypot(a[0] - b[0], a[1] - b[1]) < 0.1; };
  const boxes = new WeakMap();
  function boxOf(m) {                  // [x0, y0, x1, y1]
    let b = boxes.get(m); if (b) return b;
    if (BOXED[m.t]) { const q = corners(m), X = q.map(v => v[0]), Y = q.map(v => v[1]); b = [min(...X), min(...Y), max(...X), max(...Y)]; } else { const r = m.w / 2; b = [1e9, 1e9, -1e9, -1e9]; for (const [x, y] of m.p) { b[0] = min(b[0], x - r); b[1] = min(b[1], y - r); b[2] = max(b[2], x + r); b[3] = max(b[3], y + r); } }
    boxes.set(m, b); return b;
  }
  const made = new WeakMap();          // the element of a mark; a mark never changes, it is replaced
  const node = (n, o, style, text) => { const e = document.createElementNS(NS, n); for (const k in o) e.setAttribute(k, o[k]); if (style) e.setAttribute('style', style); if (text != null) e.textContent = text; return e; };
  const stroke = (c, w, dash) => `fill:none;stroke:${c};stroke-width:${w};stroke-linecap:round;stroke-linejoin:round${dash ? `;stroke-dasharray:${dash.join(' ')}` : ''}`, tinted = (c, o) => (o.tint ? `;fill:${c};fill-opacity:${TINT}` : '');
  const turned = m => (m.a ? `rotate(${r2(m.a * 180 / Math.PI)} ${m.p[0][0]} ${m.p[0][1]})` : '');
  function element(m) {
    let e = made.get(m); if (e) return e; const c = `var(${token(m)})`;
    if (m.t === 'tx') {
      e = node('text', m.a ? { transform: turned(m) } : {}, `fill:${c};font:${m.w}px var(--f-body);white-space:pre`); const t = words(m); t.l.forEach((x, i) => e.append(node('tspan', { x: m.p[0][0], y: r2(m.p[0][1] + t.base + i * m.w * LEAD) }, '', x)));
    } else if (BOXED[m.t]) {
      e = node('g', { transform: `${turned(m)} translate(${m.p[0][0]} ${m.p[0][1]}) scale(${m.k})`.trim() });
      if (m.t === 'im') e.append(node('image', { href: m.x, width: m.e[0], height: m.e[1], preserveAspectRatio: 'none' }));
      else if (m.t === 'eq') m.m.forEach(q => e.append(node('path', { d: q.d }, q.w ? stroke(q.c || c, q.w) : `fill:${q.c || c}`)));
      else inFigure(m).forEach(q => { const k = `var(${ink(q.c)})`; e.append(q.q != null ? node('text', { x: q.x, y: q.y }, `fill:${k};font:${q.s}px var(--f-body);white-space:pre`, q.q) : node('path', { d: q.d }, stroke(k, q.w, q.dash) + tinted(k, q))); });
    } else { const o = outline(m); e = node('path', { d: o.d }, (o.fill ? `fill:${c}` : stroke(c, o.w, o.dash) + tinted(c, o)) + (OPACITY[m.t] ? `;opacity:${OPACITY[m.t]}` : '')); }
    e.dataset.i = m.i; made.set(m, e); return e;
  }
  /* In the continuous notes a page also shows the parts of its neighbors' marks that reach into it. */
  const tall = P => P.el.offsetHeight, offset = (P, Q) => (P === Q ? 0 : (P.el.getBoundingClientRect().top - Q.el.getBoundingClientRect().top) / scaleOf(Q));      // of page P below page Q
  const beside = P => (state.flow ? [P.prev, P.next].filter(Boolean) : []), reaches = (Q, P) => { const h = tall(Q); return Q.marks.filter(m => (Q === P.prev ? boxOf(m)[3] > h : boxOf(m)[1] < 0)); };
  function show(P) {
    const l = P.marks.map(m => [m, element(m)]); P.guests = new Set();
    for (const Q of beside(P)) { const g = reaches(Q, P); if (g.length) { const dy = r2(offset(Q, P)); P.guests.add(Q); for (const m of g) { const e = element(m).cloneNode(true); e.setAttribute('transform', `translate(0 ${dy}) ${e.getAttribute('transform') || ''}`.trim()); l.push([m, e]); } } }
    const layer = m => (m.t === 'im' ? 'pic' : m.t === 'hl' ? 'hl' : 'pen'); for (const k of ['pic', 'hl', 'pen']) P[k].replaceChildren(...l.filter(q => layer(q[0]) === k).map(q => q[1]));      // pictures lie under the highlighter
  }
  function draw(P) { show(P); for (const Q of beside(P)) if ((Q.guests && Q.guests.has(P)) || reaches(P, Q).length) show(Q); }

  /* ---------- blocks: what a mark is tied to ---------- */
  const scaleOf = P => P.el.getBoundingClientRect().width / P.w;
  const topOf = (P, b) => (b.getBoundingClientRect().top - P.el.getBoundingClientRect().top) / scaleOf(P);
  // the block under the point or nearest to it; of two that hold it, the inner one
  function blockAt(P, [x, y]) {
    const z = scaleOf(P), o = P.el.getBoundingClientRect(), X = o.left + x * z, Y = o.top + y * z; let best = null, far = 1e9;
    P.el.querySelectorAll('[data-b]').forEach(b => { const r = b.getBoundingClientRect(), d = hypot(max(r.left - X, X - r.right, 0), max(r.top - Y, Y - r.bottom, 0)); if (d <= far) { far = d; best = b; } }); return best;
  }
  function settle(P) {                 // moves the marks whose block has moved
    if (!P.el.getClientRects().length) return; const tops = {};
    P.marks = P.marks.map(m => {
      if (!m.b) return m; if (!(m.b in tops)) { const b = P.el.querySelector(`[data-b="${CSS.escape(m.b)}"]`); tops[m.b] = b ? r2(topOf(P, b)) : null; }
      const y = tops[m.b], dy = y == null ? 0 : y - m.y; return abs(dy) < 0.5 ? m : { ...m, y, p: m.p.map(q => [q[0], r2(q[1] + dy), ...q.slice(2)]) };
    });
  }

  // the page that holds the height y of page P, and how far it is below P
  function pageAt(P, y) { let Q = P, dy = 0; if (state.flow) { while (Q.next && y - dy > tall(Q)) { Q = Q.next; dy = offset(Q, P); } while (Q.prev && y - dy < 0) { Q = Q.prev; dy = offset(Q, P); } } return [Q, dy]; }
  const shifted = (m, dx, dy) => (dx || dy ? { ...m, p: m.p.map(q => [r2(q[0] + dx), r2(q[1] + dy), ...q.slice(2)]) } : m);
  // [page, mark]: a mark drawn on P, on the page and tied to the block that hold its middle
  function home(P, m) { const q = boxOf(m), [Q, dy] = pageAt(P, (q[1] + q[3]) / 2), n = { ...shifted(m, 0, -dy) }, b = blockAt(Q, [(q[0] + q[2]) / 2, (q[1] + q[3]) / 2 - dy]); if (b) { n.b = b.dataset.b; n.y = r2(topOf(Q, b)); } else { delete n.b; delete n.y; } return [Q, n]; }

  /* ---------- changes ---------- */
  function set(list, now) { list.forEach(([k, l]) => { const P = pages.get(k); if (!P) return; P.marks = l; draw(P); keep(k); }); frameSel(); if (now) onChange('page', list[0] && list[0][0]); else onChange(); }
  /* A change that goes on, such as a slider of a figure: held = the marks of its pages before it. It is one step for undo, which ends with settled(). */
  let held = null;
  function hush() { if (held) { const w = held; held = null; commit(w); } }
  function replace(i, make) { for (const P of pages.values()) { const m = P.marks.find(q => q.i === i); if (!m) continue; held = held || new Map(); if (!held.has(P)) held.set(P, P.marks); P.marks = P.marks.map(q => (q === m ? { ...make(m), i } : q)); draw(P); frameSel(); return; } }
  function change(list) { hush(); undo.push(list.map(([k]) => [k, pages.get(k).marks])); if (undo.length > 200) undo.shift(); redo = []; set(list); }
  const there = l => l.some(([k]) => pages.has(k));      // a removed page takes no part in undo and redo
  function step(from, to) { hush(); let l; do l = from.pop(); while (l && !there(l)); if (!l) return; l = l.filter(([k]) => pages.has(k)); to.push(l.map(([k]) => [k, pages.get(k).marks])); set(l, true); }

  /* ---------- the stroke being drawn, on one canvas over the window ---------- */
  let cv = null, cx = null, frame = 0;
  // How the canvas lies on the window is measured, not assumed: in Safari on the iPad 100vh is more than innerHeight while its bars show, and
  // a bitmap of innerHeight stretched over 100vh puts the stroke below the tip of the pen. Returns pixels per CSS px, and the corner.
  function canvas() {
    if (!cv) { cv = document.createElement('canvas'); cv.id = 'live'; cv.setAttribute('aria-hidden', 'true'); document.body.append(cv); cx = cv.getContext('2d'); }
    const r = cv.getBoundingClientRect(), k = min(2, devicePixelRatio || 1), w = max(1, round(r.width * k)), h = max(1, round(r.height * k)); if (cv.width !== w || cv.height !== h) { cv.width = w; cv.height = h; }
    return { kx: r.width ? w / r.width : k, ky: r.height ? h / r.height : k, x: r.left, y: r.top };
  }
  const soon = () => { if (!frame) frame = requestAnimationFrame(paint); };
  function paint() {
    frame = 0; const { kx, ky, x, y } = canvas(); cx.setTransform(1, 0, 0, 1, 0, 0); cx.clearRect(0, 0, cv.width, cv.height); cx.lineCap = cx.lineJoin = 'round';
    if (active && active.m) {
      const { P, m } = active, r = P.el.getBoundingClientRect(), s = r.width / P.w; cx.setTransform(kx * s, 0, 0, ky * s, kx * (r.left - x), ky * (r.top - y)); cx.save(); if (!state.flow || !P.flows) { cx.beginPath(); cx.rect(0, 0, P.w, P.h); cx.clip(); }
      const o = outline(m), path = new Path2D(o.d); cx.fillStyle = cx.strokeStyle = css(token(m)); if (o.tint) { cx.globalAlpha = TINT; cx.fill(path); } cx.globalAlpha = m.t === 'hl' ? 0.45 : OPACITY[m.t] || 1; if (o.fill) cx.fill(path); else { cx.lineWidth = o.w; cx.setLineDash(o.dash || []); cx.stroke(path); } cx.restore();
    }
    if (active && active.loop) { const r = active.P.el.getBoundingClientRect(), s = r.width / active.P.w; cx.setTransform(kx * s, 0, 0, ky * s, kx * (r.left - x), ky * (r.top - y)); cx.strokeStyle = css('--accent'); cx.lineWidth = 1.6 / s; cx.setLineDash([6 / s, 5 / s]); cx.beginPath(); active.loop.forEach((q, i) => (i ? cx.lineTo(...q) : cx.moveTo(...q))); cx.stroke(); cx.setLineDash([]); }
    const now = performance.now(); laser = laser.filter(q => now - q[2] < 900); const beam = state.laser.c === 'green' ? '20,190,60' : '255,32,32'; if (laser.length) {
      cx.setTransform(kx, 0, 0, ky, -kx * x, -ky * y); for (let i = 1; i < laser.length; i++) { const a = laser[i - 1], b = laser[i]; if (b[3]) continue; const f = 1 - (now - b[2]) / 900; for (const [w, c] of [[11 * f, `rgba(${beam},${0.3 * f})`], [4 * f + 1, `rgba(${beam},${f})`]]) { cx.strokeStyle = c; cx.lineWidth = w; cx.beginPath(); cx.moveTo(a[0], a[1]); cx.lineTo(b[0], b[1]); cx.stroke(); } }
      const q = laser[laser.length - 1]; cx.fillStyle = `rgb(${beam})`; cx.beginPath(); cx.arc(q[0], q[1], 5, 0, 7); cx.fill(); soon();
    }
  }

  /* ---------- pointers ---------- */
  const PALM = 80, REST = 500, HOLD = 480;     // px of a contact taken for the hand; ms after the Pencil in which a touch is; ms to hold still for a clean shape
  const touches = new Set();
  const isHand = e => e.pointerType === 'touch' && state.pencil && (!state.finger || performance.now() - penT < REST || max(e.width || 0, e.height || 0) > PALM);
  for (const t of ['pointerdown', 'pointermove', 'pointerup', 'pointercancel']) addEventListener(t, e => { if (e.pointerType === 'pen') penT = performance.now(); }, { capture: true, passive: true });
  addEventListener('pointerdown', e => { if (e.pointerType !== 'touch') return; if (e.isPrimary) touches.clear(); touches.add(e.pointerId); if (touches.size > 1 && active && active.type === 'touch' && e.timeStamp - active.t0 < 500) drop(); }, { capture: true, passive: true });   // a second finger: zoom or scroll, not writing
  for (const t of ['pointerup', 'pointercancel']) addEventListener(t, e => touches.delete(e.pointerId), { capture: true, passive: true });
  function drop() { if (!active) return; clearTimeout(active.timer); if (active.was) back(active.was); active = null; frameSel(); soon(); }
  const place = (P, e) => { const r = P.el.getBoundingClientRect(), s = r.width / P.w; return [r2((e.clientX - r.left) / s), r2((e.clientY - r.top) / s)]; };
  const near = (q, a, b) => { const dx = b[0] - a[0], dy = b[1] - a[1], l = dx * dx + dy * dy, t = l ? max(0, min(1, ((q[0] - a[0]) * dx + (q[1] - a[1]) * dy) / l)) : 0; return hypot(q[0] - a[0] - t * dx, q[1] - a[1] - t * dy); };
  const encloses = (l, x, y) => { let c = false; for (let i = 0, j = l.length - 1; i < l.length; j = i++) { const [a, b] = l[i], [u, v] = l[j]; if ((b > y) !== (v > y) && x < (u - a) * (y - b) / (v - b) + a) c = !c; } return c; };
  const hits = (m, q, r) => { if (BOXED[m.t]) { const [x, y] = into(m, q), [w, h] = sizeOf(m); return x > -r && x < w + r && y > -r && y < h + r; } if (m.f && encloses(m.p, q[0], q[1])) return true; const R = r + m.w / 2; return m.p.length < 2 ? hypot(q[0] - m.p[0][0], q[1] - m.p[0][1]) < R : m.p.some((b, i) => i && near(q, m.p[i - 1], b) < R); };
  const back = was => was.forEach((l, P) => { P.marks = l; draw(P); });      // the pages as they were when the gesture began
  const alter = (P, l) => { if (!active.was.has(P)) active.was.set(P, P.marks); P.marks = l; draw(P); };
  function cut(m, q, r) {              // what is left of a stroke when a round eraser has been at q
    if (BOXED[m.t]) return []; const R = r + m.w / 2, S = m.s || m.t === 'hl' || m.d ? (m.s ? m.p : samples(m.p)) : samples(m.p), D = [S[0]];
    for (let i = 1; i < S.length; i++) { const a = S[i - 1], b = S[i], k = max(1, ceil(hypot(b[0] - a[0], b[1] - a[1]) / 2.5)); for (let j = 1; j <= k; j++) D.push(b.map((v, d) => r2((a[d] == null ? v : a[d]) + (v - (a[d] == null ? v : a[d])) * j / k))); }
    const out = [[]]; for (const p of D) if (hypot(p[0] - q[0], p[1] - q[1]) > R) out[out.length - 1].push(p); else if (out[out.length - 1].length) out.push([]);
    return out.filter(l => l.length > 1).map(l => { const n = { ...m, i: id(), p: l }; delete n.f; return n; });
  }
  function rub(P, q) {
    const whole = state.tool !== 'eraser' || state.eraser.m === 'whole', r = whole ? 9 / scaleOf(P) : WIDTHS.eraser[state.eraser.w] * (P.w > 1000 ? 1.75 : 1), [Q, dy] = pageAt(P, q[1]);
    for (const N of [Q, ...beside(Q)]) { const at = [q[0], q[1] - dy - offset(N, Q)]; const on = m => m.t !== 'im' && m.t !== 'fig' && hits(m, at, r); if (N.marks.some(on)) alter(N, N.marks.flatMap(m => (!on(m) ? [m] : whole ? [] : cut(m, at, r)))); }      // the writing on a picture or a figure goes, not what it is written on
  }
  const commit = was => { const l = [...was].map(([P, old]) => { const now = P.marks; P.marks = old; return [P.key, now]; }); if (l.length) change(l); };

  /* ---------- select: a loop around marks, or a tap on one; then move, resize, turn, recolor, repeat or delete them ---------- */
  // state.sel = { B: the page whose units are used, l: [[page, id of the mark]] }
  const picked = () => { if (!state.sel) return []; const l = state.sel.l.map(([P, i]) => [P, P.marks.find(m => m.i === i)]).filter(q => q[1]); if (!l.length) state.sel = null; return l; };
  function selBox() { const b = [1e9, 1e9, -1e9, -1e9]; for (const [P, m] of picked()) { const q = boxOf(m), o = offset(P, state.sel.B); b[0] = min(b[0], q[0]); b[1] = min(b[1], q[1] + o); b[2] = max(b[2], q[2]); b[3] = max(b[3], q[3] + o); } const z = 7 / scaleOf(state.sel.B); return [b[0] - z, b[1] - z, b[2] + z, b[3] + z]; }
  // The line, arrow or curved arrow that a clean mark shows, found again from its points (ink-shapes.js), or null. Its height s is that of its middle point over the chord.
  function shapeOf(m) {
    if (!m.s || BOXED[m.t] || ![2, 5, 49, 52].includes(m.p.length)) return null; const n = m.p.length, p = m.p.map(q => q.slice(0, 2)), head = n === 5 || n === 52, b = p[head ? n - 4 : n - 1], a = p[0], d = hypot(b[0] - a[0], b[1] - a[1]); if (d < 1) return null;
    const o = { k: n > 5 ? 'arc' : head ? 'arrow' : 'line', a, b }; if (n > 5) o.s = ((p[24][1] - (a[1] + b[1]) / 2) * (b[0] - a[0]) - (p[24][0] - (a[0] + b[0]) / 2) * (b[1] - a[1])) / (d * d); if (head) o.h = hypot(p[n - 1][0] - b[0], p[n - 1][1] - b[1]);
    const q = InkShapes.path(o); return q.length === n && q.every((v, i) => hypot(v[0] - p[i][0], v[1] - p[i][1]) < 0.5 + 0.01 * d) ? o : null;
  }
  const drawnAs = (m, s) => ({ ...m, p: InkShapes.path(s).map(q => [r2(q[0]), r2(q[1])]) });
  const single = () => { const l = picked(), s = l.length === 1 && shapeOf(l[0][1]); return s ? InkShapes.shift(s, 0, offset(l[0][0], state.sel.B)) : null; };
  // One line or arrow has a handle at each end and one in its middle that bends it. All else has corners, and sides that stretch it, as long as nothing in it (a word, a figure) would be distorted.
  function grips() {
    const z = scaleOf(state.sel.B), s = single(); if (s) return InkShapes.handles(s, 0).filter(h => h.id !== 'move' && (h.id !== 'bend' || hypot(s.b[0] - s.a[0], s.b[1] - s.a[1]) * z > 90)).map(h => [h.id, h.x, h.y]);
    const [a, b, c, d] = selBox(), X = (a + c) / 2, Y = (b + d) / 2, l = [['nw', a, b], ['ne', c, b], ['se', c, d], ['sw', a, d], ['turn', X, b - 30 / z < 0 && !(state.flow && state.sel.B.prev) ? d + 30 / z : b - 30 / z]];      // below, where there is no page above
    if (picked().some(q => BOXED[q[1].t])) return l; if ((c - a) * z > 70) l.push(['n', X, b], ['s', X, d]); if ((d - b) * z > 70) l.push(['e', c, Y], ['w', a, Y]); return l;
  }
  let frameEl = null;
  function frameSel() {
    if (frameEl) { frameEl.remove(); frameEl = null; } if (!picked().length || !state.sel.B.el.getClientRects().length) return; const { B } = state.sel, [a, b, c, d] = selBox(), z = scaleOf(B); frameEl = document.createElementNS(NS, 'svg'); frameEl.setAttribute('class', 'marks sel'); frameEl.setAttribute('aria-hidden', 'true');
    frameEl.innerHTML = `<rect x="${a}" y="${b}" width="${c - a}" height="${d - b}" style="fill:none;stroke:var(--accent);stroke-width:${1.5 / z};stroke-dasharray:${6 / z} ${4 / z}${single() ? ';stroke-opacity:.35' : ''}"/>` + grips().map(([k, x, y]) => (k === 'turn' ? `<path d="M${x} ${y < b ? b : d}V${y}" style="stroke:var(--accent);stroke-width:${1.5 / z}"/>` : '') + (k.length === 1 && 'nesw'.includes(k) ? `<path class="grip" d="M${x - 5 / z} ${y - 5 / z}h${10 / z}v${10 / z}h${-10 / z}z" style="fill:var(--paper);stroke:var(--accent);stroke-width:${2 / z}"/>` : `<circle class="grip" cx="${x}" cy="${y}" r="${7 / z}" style="fill:${k === 'bend' ? 'var(--accent)' : 'var(--paper)'};stroke:var(--accent);stroke-width:${2 / z}"/>`)).join(''); B.el.append(frameEl);
  }
  const letGo = () => { state.sel = state.spot = null; frameSel(); };
  // marks that are in a group are picked with all of it
  const whole = l => { const g = new Set(l.map(([P, i]) => (P.marks.find(m => m.i === i) || {}).g).filter(Boolean)); return g.size ? [...pages.values()].flatMap(P => P.marks.filter(m => (m.g && g.has(m.g)) || l.some(q => q[0] === P && q[1] === m.i)).map(m => [P, m.i])) : l; };
  function selDown(P, e) {           // true when it takes a handle or the marks that are picked
    const q = place(P, e), z = scaleOf(P); if (!picked().length) return false;
    const { B } = state.sel, p = [q[0], q[1] + offset(P, B)], b = selBox(), far = ([, x, y]) => hypot(p[0] - x, p[1] - y), g = grips().filter(h => far(h) < 20 / z).sort((x, y) => far(x) - far(y))[0], inside = p[0] > b[0] && p[0] < b[2] && p[1] > b[1] && p[1] < b[3];
    if (!g && !inside) return false; active.was = new Map(); active.drag = { k: g ? g[0] : 'move', from: p, box: b, items: picked().map(([Q, m]) => [Q, m, offset(Q, B)]) }; return true;
  }
  // the marks of a drag that is under way, with the pen at p (in the units of the page state.sel.B)
  function selMove(p) {
    const { k, from, box: [a, b, c, d], items } = active.drag; let f, g = 1, t = 0, stretch = false;
    if (['a', 'b', 'bend'].includes(k)) {          // the end or the middle of one line; the head of an arrow that was too short for it grows to its size
      const [Q, m, o] = items[0], s = shapeOf(m), at = InkShapes.handles(s, 0).find(h => h.id === k), len = hypot(s.b[0] - s.a[0], s.b[1] - s.a[1]); if (s.h && s.h > 0.44 * len) s.h = max(s.h, 11 * (Q.w > 1000 ? 1.75 : 1), m.w * 4.5);
      const n = InkShapes.drag(s, k, [at.x + p[0] - from[0], at.y + p[1] - from[1]], 1); if (hypot(n.b[0] - n.a[0], n.b[1] - n.a[1]) * scaleOf(Q) < 8) return; alter(Q, (active.was.get(Q) || Q.marks).map(x => (x.i === m.i ? drawnAs(m, n) : x))); frameSel(); return;
    }
    if (k === 'move') f = (x, y) => [x + p[0] - from[0], y + p[1] - from[1]];
    else if (k === 'turn') { const X = (a + c) / 2, Y = (b + d) / 2; t = Math.atan2(p[1] - Y, p[0] - X) - Math.atan2(from[1] - Y, from[0] - X); const near45 = round(t / (Math.PI / 4)) * Math.PI / 4; if (abs(t - near45) < 0.05) t = near45; const C = Math.cos(t), S = Math.sin(t); f = (x, y) => [X + (x - X) * C - (y - Y) * S, Y + (x - X) * S + (y - Y) * C]; }
    else if (k.length === 1) { const side = 'ew'.includes(k), X = k === 'w' ? c : a, Y = k === 'n' ? d : b, u = side ? max(0.05, (p[0] - X) / (from[0] - X)) : 1, v = side ? 1 : max(0.05, (p[1] - Y) / (from[1] - Y)); stretch = true; f = (x, y) => [X + (x - X) * u, Y + (y - Y) * v]; }
    else { const X = k.includes('w') ? c : a, Y = k.includes('n') ? d : b, u = [from[0] - X, from[1] - Y]; g = max(0.12, ((p[0] - X) * u[0] + (p[1] - Y) * u[1]) / (u[0] * u[0] + u[1] * u[1])); f = (x, y) => [X + (x - X) * g, Y + (y - Y) * g]; }
    const news = new Map(); for (const [Q, m, o] of items) { if (!news.has(Q)) news.set(Q, new Map()); const s = stretch && shapeOf(m); if (s && s.h) { const h = q => { const [x, y] = f(q[0], q[1] + o); return [x, y - o]; }, n = shapeOf({ ...m, p: InkShapes.path({ ...s, h: 0 }).map(h) }) || {}; news.get(Q).set(m.i, drawnAs(m, { ...s, a: h(s.a), b: h(s.b), ...(s.s ? { s: n.s || s.s } : {}) })); continue; }      // the head of an arrow keeps its form
      news.get(Q).set(m.i, { ...m, ...(m.t === 'tx' ? { w: max(6, r2(m.w * g)) } : BOXED[m.t] ? { k: m.k * g, ...(m.l && m.l.w ? { l: { ...m.l, w: m.l.w * g } } : {}) } : {}), ...(BOXED[m.t] && t ? { a: (m.a || 0) + t } : {}), p: m.p.map(q => { const [x, y] = f(q[0], q[1] + o); return [r2(x), r2(y - o), ...q.slice(2)]; }) }); }
    news.forEach((l, Q) => alter(Q, (active.was.get(Q) || Q.marks).map(m => l.get(m.i) || m))); frameSel();
  }
  // the mark under a tap, pictures last
  function under(P, q) { const [Q, dy] = pageAt(P, q[1]), l = [Q, ...beside(Q)].map(N => [N, [q[0], q[1] - dy - offset(N, Q)]]); for (const pic of [false, true]) for (const [N, at] of l) { const m = [...N.marks].reverse().find(m => (m.t === 'im') === pic && hits(m, at, 9 / scaleOf(P))); if (m) return [[N, m.i]]; } return []; }
  function selUp(e) {
    const { P, loop, drag, was } = active; active = null; soon();
    let tapped = loop; if (drag && !was.size) { if (drag.k !== 'move') return; tapped = [place(P, e)]; }      // a tap inside the frame picks what is there
    else if (drag) {                   // a mark that was moved onto another page goes there
      const moved = picked(); const B = state.sel.B, l = new Map(), get = Q => { if (!l.has(Q)) l.set(Q, Q.marks); return l.get(Q); }, sel = [];
      for (const [Q, m] of moved) { const [H, n] = home(Q, m); if (H === Q) l.set(Q, get(Q).map(x => (x === m ? n : x))); else { l.set(Q, get(Q).filter(x => x !== m)); l.set(H, [...get(H), n]); } sel.push([H, n.i]); }
      was.forEach((old, Q) => { Q.marks = old; }); state.sel = { B, l: sel }; change([...l].map(([Q, m]) => [Q.key, m])); return;
    }
    const way = tapped, xs = way.map(q => q[0]), ys = way.map(q => q[1]), small = max(...xs) - min(...xs) < 8 / scaleOf(P) && max(...ys) - min(...ys) < 8 / scaleOf(P); let l = [];
    if (small) l = under(P, way[0]);
    else for (const [N, dy] of [pageAt(P, min(...ys)), pageAt(P, max(...ys))].flatMap(([Q]) => [Q, ...beside(Q)]).filter((q, i, a) => a.indexOf(q) === i).map(Q => [Q, offset(Q, P)])) for (const m of N.marks) { const pts = BOXED[m.t] ? corners(m) : m.p; if (pts.filter(q => encloses(way, q[0], q[1] + dy)).length >= 0.6 * pts.length) l.push([N, m.i]); }
    l = whole(l); state.sel = l.length ? { B: P, l } : null; state.spot = small && !l.length ? { P, at: way[0] } : null; frameSel(); onChange();
  }
  const redo1 = f => { const l = new Map(); for (const [P, m] of picked()) l.set(P, (l.get(P) || P.marks).flatMap(x => (x === m ? f(m) : [x]))); if (l.size) change([...l].map(([P, m]) => [P.key, m])); };
  function remove() { redo1(() => []); letGo(); onChange(); }
  // copies of marks, in the units of page P, moved by dx and dy; they are picked then. Groups stay together, under new names.
  function put(P, marks, dx = 0, dy = 0) {
    const l = new Map(), sel = [], names = {}; for (const m of marks) { const [Q, n] = home(P, { ...shifted(m, dx, dy), i: id() }); if (n.g) n.g = names[n.g] = names[n.g] || id(); l.set(Q, [...(l.get(Q) || Q.marks), n]); sel.push([Q, n.i]); } if (!l.size) return;
    endText(); state.tool = 'select'; state.spot = null; change([...l].map(([P, m]) => [P.key, m])); state.sel = { B: P, l: sel }; frameSel(); onChange();
  }
  const around = l => l.map(boxOf).reduce((a, b) => [min(a[0], b[0]), min(a[1], b[1]), max(a[2], b[2]), max(a[3], b[3])]);
  const center = (P, marks, at) => { const b = around(marks); put(P, marks, r2(at[0] - (b[0] + b[2]) / 2), r2(at[1] - (b[1] + b[3]) / 2)); };
  const flat = () => picked().map(([P, m]) => shifted(m, 0, offset(P, state.sel.B)));      // what is picked, in the units of one page
  const repeat = () => { if (picked().length) put(state.sel.B, flat(), 18, 18); };
  // what was copied goes from one section to another in the same tab
  let clip = null; const CLIP = 'mae5020-clip';
  function copy() { const l = picked(); if (!l.length) return false; clip = { t: Date.now(), w: state.sel.B.w, l: flat() }; try { sessionStorage.setItem(CLIP, JSON.stringify(clip)); } catch (e) { try { sessionStorage.removeItem(CLIP); } catch (x) { /* none */ } } return true; }
  function copied() { if (!clip) try { const v = JSON.parse(sessionStorage.getItem(CLIP)); if (v) clip = { t: +v.t || 0, w: +v.w || 0, l: clean(v.l) }; } catch (e) { /* none */ } return clip && clip.l.length ? clip : null; }
  const paste = (P, at) => { if (copied()) center(P, clip.l, at); };
  function all(P) { if (!P.marks.length) return; endText(); state.tool = 'select'; state.spot = null; state.sel = { B: P, l: whole(P.marks.map(m => [P, m.i])) }; frameSel(); onChange(); }
  const group = on => { const g = id(); redo1(m => { const n = { ...m }; if (on) n.g = g; else delete n.g; return [n]; }); };
  function apart() {                   // figures become ordinary lines and texts
    const sel = [], B = state.sel && state.sel.B; if (!picked().some(q => q[1].t === 'fig')) return;
    const l = new Map(); for (const [P, m] of picked()) l.set(P, (l.get(P) || P.marks).flatMap(x => { if (x !== m) return [x]; const out = m.t !== 'fig' ? [m] : loose(m).map(q => ({ ...q, i: id(), ...(m.b ? { b: m.b, y: m.y } : {}) })); out.forEach(q => sel.push([P, q.i])); return out; }));
    change([...l].map(([P, m]) => [P.key, m])); state.sel = { B, l: sel }; frameSel(); onChange();
  }
  const loose = m => m.m.flatMap((q, j) => {
    const l = inFigure(m)[j], c = l.c === 'rule' ? 'gray' : l.c, w = r2((l.w || 0) * m.k), at = (x, y) => outOf(m, x * m.k, y * m.k).map(r2);
    if (q.q == null) return [{ t: 'pen', c, w: max(0.5, w), s: 1, p: q.p.map(v => at(...v)), ...(l.dash ? { d: l.dash[0] < 0.1 ? 'dot' : 'dash' } : {}), ...(q.f ? { f: 1 } : {}) }];
    const s = q.s * m.k; return q.q.trim() ? [{ t: 'tx', c, w: max(0.5, r2(s)), x: q.q, p: [at(l.x, l.y - words({ x: q.q, w: s }).base / m.k)], ...(m.a ? { a: m.a } : {}) }] : [];
  });
  // o = { c }, { w: step }, { d } or { f }, for the marks picked
  const restyle = o => redo1(m => {
    const n = { ...m }, w = o.w == null ? 0 : r2(WIDTHS[m.t === 'im' ? 'tx' : m.t][o.w] * (state.sel.B.w > 1000 ? 1.75 : 1)); if (m.t === 'im') return [m];
    if (m.t === 'fig') n.l = { ...m.l, ...(o.c ? { c: o.c } : {}), ...(w ? { w } : {}), ...(o.d != null ? { d: o.d } : {}) }; else if (o.c && COLORS[m.t].includes(o.c)) n.c = o.c;
    if (w && m.t === 'eq') n.k = w; else if (w && m.t !== 'fig') n.w = w; if (o.d != null && m.t === 'pen') { if (o.d) n.d = o.d; else delete n.d; } if (o.f != null && closed(m)) { if (o.f) n.f = 1; else delete n.f; } return [n];
  });

  /* ---------- text ---------- */
  let ed = null, spot = null;          // the text being typed; where the text tool was tapped
  // Safari on the iPad shows its keyboard only for a focus set in the tap itself, so the box opens in the touchend or in the click
  function openText() {
    if (!spot || state.tool !== 'tx') return; const { P, q } = spot; spot = null; endText(); const [Q, dy] = pageAt(P, q[1]), at = [q[0], q[1] - dy], old = [...Q.marks].reverse().find(m => m.t === 'tx' && hits(m, at, 3)), w = old ? old.w : WIDTHS.tx[state.tx.w] * (P.w > 1000 ? 1.75 : 1), el = document.createElement('textarea');
    ed = { P: Q, old, w, c: old ? old.c : state.tx.c, x: old ? old.p[0][0] : max(4, at[0]), y: old ? old.p[0][1] : at[1] - w * 0.6, el }; el.className = 'typing'; el.setAttribute('aria-label', 'Text'); el.value = old ? old.x : ''; el.spellcheck = false; el.wrap = 'off'; el.rows = 1;
    const fit = () => { const t = words({ x: el.value || ' ', w }); Object.assign(el.style, { left: ed.x + 'px', top: ed.y + 'px', fontSize: w + 'px', width: t.w + w + 'px', height: t.h + 2 + 'px', color: `var(--pen-${ed.c})`, ...(old && old.a ? { transformOrigin: '0 0', transform: `rotate(${old.a}rad)` } : {}) }); };
    el.oninput = fit; el.onkeydown = e => { e.stopPropagation(); if (e.key === 'Escape') endText(); }; el.onblur = endText; if (old) element(old).style.visibility = 'hidden'; Q.el.append(el); fit(); el.focus();
  }
  function endText() {
    if (!ed) return; const { P, old, w, c, x, y, el } = ed, room = P.w - x - 8; ed = null; el.onblur = null; el.remove(); if (old) element(old).style.visibility = '';
    // a line that would leave the page is broken between two words
    const wide = t => { pen2d.font = `${w}px ${css('--f-body')}`; return pen2d.measureText(t).width; }, text = el.value.replace(/\r/g, '').replace(/\s+$/, '').split('\n').flatMap(line => { const out = []; let now = ''; for (const t of line.split(/(?<= )/)) { if (now && wide((now + t).trimEnd()) > room) { out.push(now.trimEnd()); now = ''; } now += t; } return [...out, now]; }).join('\n').slice(0, 2000);
    if (old && (text === old.x)) return; if (!text.trim()) { if (old) change([[P.key, P.marks.filter(m => m !== old)]]); return; }
    const [Q, m] = home(P, { i: old ? old.i : id(), t: 'tx', c, w: r2(w), x: text, p: [[r2(x), r2(y)]], ...(old && old.a ? { a: old.a } : {}), ...(old && old.g ? { g: old.g } : {}) }); if (Q === P) change([[P.key, old ? P.marks.map(k => (k === old ? m : k)) : [...P.marks, m]]]); else change([[P.key, P.marks.filter(k => k !== old)], [Q.key, [...Q.marks, m]]]);
  }

  function add(e) {
    const { P, m, soft } = active, raw = place(P, e), pr = e.pointerType === 'pen' && e.pressure > 0 && (m.t === 'pen' || m.t === 'pc') && !m.d ? e.pressure : null;
    if (!active.soft) active.soft = [...raw, pr]; else { soft[0] += (raw[0] - soft[0]) * 0.55; soft[1] += (raw[1] - soft[1]) * 0.55; if (pr != null) soft[2] += (pr - soft[2]) * 0.3; }      // takes out the tremor of a fast stylus
    const s = active.soft, l = m.p[m.p.length - 1]; if (l && hypot(s[0] - l[0], s[1] - l[1]) * scaleOf(P) < 0.6) return; m.p.push([r2(s[0]), r2(s[1]), ...(s[2] == null ? [] : [r2(s[2])])]);
  }
  function hold(e) {                   // the pen rests at the end of a stroke: a drawn line, arrow, circle or box becomes a clean one
    if (!active.at || hypot(e.clientX - active.at[0], e.clientY - active.at[1]) > 4) { active.at = [e.clientX, e.clientY]; clearTimeout(active.timer); active.timer = setTimeout(() => {
      if (!active || !active.m || active.m.s) return; active.soft = null; add(e); const { P, m } = active, k = scaleOf(P), sh = InkShapes.recognize(m.p.map(q => [q[0] * k, q[1] * k]), { lineOnly: m.t === 'hl' }); if (!sh) return;
      m.p = InkShapes.path(sh).map(q => [r2(q[0] / k), r2(q[1] / k)]); m.s = 1; soon();
    }, HOLD); }
  }
  function down(P, e) {
    const side = e.pointerType === 'pen' && (e.button === 5 || e.button === 2 || !!(e.buttons & 34)); if (!state.tool || (e.button > 0 && !side)) return;
    if (e.pointerType === 'pen' && !state.pencil) { state.pencil = true; try { sessionStorage.setItem('mae5020-pencil', '1'); } catch (x) { /* private mode */ } onChange(); }
    if (isHand(e) || (e.pointerType === 'touch' && touches.size > 1)) return;
    if (active) { if (e.pointerType === 'pen' && active.type !== 'pen') drop(); else return; }
    hush(); state.spot = null; e.preventDefault(); try { P.pad.setPointerCapture(e.pointerId); } catch (x) { /* already gone */ }
    active = { P, id: e.pointerId, type: e.pointerType, t0: e.timeStamp, at0: [e.clientX, e.clientY], far: 0, undo: undo.length }; const { tool } = state;
    if (side || tool === 'eraser') { active.was = new Map(); active.rub = true; rub(P, place(P, e)); return; }
    if (tool === 'laser') { active.laser = true; laser.push([e.clientX, e.clientY, performance.now(), 1]); soon(); return; }
    if (tool === 'tx') { active.type2 = 'tx'; active.q = place(P, e); return; }
    if ((tool === 'select' || tool === 'shape') && selDown(P, e)) return; if (state.sel) { letGo(); onChange(); }
    if (tool === 'select') { active.loop = [place(P, e)]; onChange(); return; }
    const s = state[tool], big = P.w > 1000 ? 1.75 : 1; active.m = { i: id(), t: tool === 'shape' ? 'pen' : tool, c: s.c, w: r2(WIDTHS[tool][s.w] * big), ...(s.d ? { d: s.d } : {}), ...(tool === 'shape' && s.f && !OPEN.includes(s.k) ? { f: 1 } : {}), p: [] };
    if (tool === 'shape') { active.from = place(P, e); active.m.s = 1; active.m.p = [active.from]; } else { add(e); hold(e); } soon();
  }
  function move(e) {
    if (!active || active.id !== e.pointerId) return; const l = e.getCoalescedEvents ? e.getCoalescedEvents() : [], all = l.length ? l : [e], { P } = active; active.far = max(active.far, hypot(e.clientX - active.at0[0], e.clientY - active.at0[1]));
    if (active.rub) all.forEach(q => rub(P, place(P, q))); else if (active.laser) { all.forEach(q => laser.push([q.clientX, q.clientY, performance.now()])); soon(); }
    else if (active.q) return; else if (active.loop) { all.forEach(q => active.loop.push(place(P, q))); soon(); } else if (active.drag) { if (active.far > 3) { const q = place(P, e); selMove([q[0], q[1] + offset(P, state.sel.B)]); } }
    else if (active.from) { const { m, from } = active, q = place(P, e); m.p = InkShapes.path(InkShapes.make(state.shape.k, from, q, { h: max(11 * (P.w > 1000 ? 1.75 : 1), m.w * 4.5), least: 2, even: e.shiftKey })).map(v => [r2(v[0]), r2(v[1])]); soon(); }
    else { if (!active.m.s) all.forEach(add); hold(e); soon(); }
  }
  /* Two quick taps of the Pencil on one spot change to the eraser, and back to the tool before it. The two dots do not stay. The spot is
     small and the time short, so that the dots of a colon are not taken for it. After js/ink.js of ml-to-genai by Sabit Ekin. */
  let tap = null, before = 'pen';
  function flips(a, e) {
    const p = tap; tap = null; if (a.type !== 'pen' || a.far > 5 || e.timeStamp - a.t0 > 220 || !['pen', 'pc', 'hl', 'eraser'].includes(state.tool) || (a.rub && undo.length > a.undo)) return false;
    if (!p || a.t0 - p.t > 300 || hypot(a.at0[0] - p.at[0], a.at0[1] - p.at[1]) > 8) { tap = { at: a.at0, t: e.timeStamp, undo: a.undo }; return false; }
    while (undo.length > p.undo) step(undo, redo); redo = []; if (state.tool === 'eraser') state.tool = before; else { before = state.tool; state.tool = 'eraser'; } onChange('flip'); return true;
  }
  function up(e) {
    if (!active || active.id !== e.pointerId) return; const { P, m, was } = active; if (e.type === 'pointercancel' && active.type === 'touch') { drop(); return; }
    clearTimeout(active.timer); const a = active; if (a.loop || a.drag) { selUp(e); return; } if (a.q) { active = null; if (a.far < 12 && e.type === 'pointerup') spot = { P, q: a.q }; return; }
    if (a.rub) { active = null; commit(was); flips(a, e); return; }
    if (a.from && a.far < 5) { active = null; soon(); const l = whole(under(P, a.from)); if (l.length) { state.sel = { B: P, l }; frameSel(); onChange(); } return; }      // a tap with the shape tool picks a mark, to change it
    if (m && !m.s && e.type === 'pointerup') { active.soft = null; add(e); } active = null; soon(); if (m) { const [Q, n] = home(P, m); change([[Q.key, [...Q.marks, n]]]); flips(a, e); }
  }

  function attach(el, key, w, h) {
    const svg = c => { const s = document.createElementNS(NS, 'svg'); s.setAttribute('class', 'marks ' + c); s.setAttribute('aria-hidden', 'true'); el.append(s); return s; };
    const P = { el, key, w, h, prev: null, next: null, flows: h > w, marks: [], pic: svg('pic'), hl: svg('hl'), pen: svg('pen'), pad: document.createElement('div') }; P.pad.className = 'pad'; el.append(P.pad); pages.set(key, P);
    P.pad.addEventListener('pointerdown', e => down(P, e)); P.pad.addEventListener('pointermove', move); P.pad.addEventListener('pointerup', up); P.pad.addEventListener('pointercancel', up);
    P.pad.addEventListener('click', openText); P.pad.addEventListener('contextmenu', e => e.preventDefault());
    // iPad Safari takes quick touches for taps, a text selection or Scribble and then drops their pointer events. Claiming the touch stops that,
    // and keeps the Pencil from scrolling. A finger's touch is left alone, so that it can scroll and zoom.
    const claim = e => { if (e.type === 'touchend') openText(); if (state.tool && e.cancelable && (performance.now() - penT < REST || [...e.touches, ...e.changedTouches].some(t => t.touchType === 'stylus' || (state.pencil && 2 * max(t.radiusX || 0, t.radiusY || 0) > PALM)))) e.preventDefault(); };
    ['touchstart', 'touchmove', 'touchend'].forEach(t => P.pad.addEventListener(t, claim, { passive: false }));
  }
  const saveLook = () => { try { localStorage.setItem('mae5020-ink2', JSON.stringify(Object.fromEntries(Object.keys(LOOK).map(t => [t, state[t]])))); } catch (e) { /* none */ } };
  function readLook() { const v = JSON.parse(localStorage.getItem('mae5020-ink2') || '{}'); for (const t in LOOK) { const o = v[t] || {}, s = state[t]; if (COLORS[t] && COLORS[t].includes(o.c)) s.c = o.c; if (WIDTHS[t] && WIDTHS[t][o.w]) s.w = o.w; if (['', 'dash', 'dot'].includes(o.d) && 'd' in s) s.d = o.d; if (KINDS.includes(o.k)) s.k = o.k; if (o.m === 'part' || o.m === 'whole') s.m = o.m; if (t === 'shape') s.f = o.f === true; } }
  return {
    state, COLORS, WIDTHS, KINDS, OPACITY, pages, attach, outline, words, boxOf, token, css, change, extras, merges, picked, remove, repeat, restyle, BOXED, OPEN, TINT, ink, inFigure, sizeOf, outOf, closed, element, shapeOf, center, none() { letGo(); onChange(); }, copy, copied, paste, all, group, apart, replace, settled: hush,
    // made() runs when the extras are known and before the marks are read: it can add the reader's own pages
    async start(name, keys, tell, made) {
      prefix = name + '/'; onChange = tell; try { state.pencil = sessionStorage.getItem('mae5020-pencil') === '1'; readLook(); } catch (e) { /* none */ }
      for (const k of keys) extras[k] = await read(k); if (made) made(); await Promise.all([...pages.values()].map(P => this.load(P)));
    },
    async load(P) { const v = gone.get(P.key) || await read(P.key); gone.delete(P.key); if (v) { const had = P.marks; P.marks = [...clean(v.marks), ...had]; } },
    // which pages follow each other without a gap (none: the pages are apart)
    link(l) { pages.forEach(P => { P.prev = P.next = null; }); state.flow = l.length > 0; l.forEach((P, i) => { P.prev = l[i - 1] || null; P.next = l[i + 1] || null; }); },
    detach(k) { const P = pages.get(k); if (P) { pages.delete(k); gone.set(k, P); if (state.sel) letGo(); } }, offset, tall, near: blockAt, topOf,
    settle: () => { if (state.sel && !state.sel.B.el.getClientRects().length) letGo(); if (!active) pages.forEach(P => { if (P.marks.length) settle(P); }); pages.forEach(P => { if (!P.flows || P.el.getClientRects().length) draw(P); }); frameSel(); },
    pick(tool) { hush(); state.spot = null; if (active) drop(); endText(); if (tool !== 'select') letGo(); state.tool = tool; onChange(); }, look(t, o) { Object.assign(state[t], o); saveLook(); onChange(); },
    finger(on) { state.finger = on; onChange(); }, undo: () => step(undo, redo), redo: () => step(redo, undo), can: () => [undo, redo].map(l => l.filter(there).length), busy: () => !!active,
    keep(k, v) { extras[k] = v; keep(k); }, flush, clean, redraw: soon
  };
})();

/* Saves the notes or the slides as a PDF. The clean PDF was made when the site was built (tools/print.js); here the marks are laid
   over its pages, as vectors. A figure whose values were changed is drawn anew, as a picture, over the one on the page, and typed
   answers are written into their boxes. map = where each block of a page is in the PDF, in the units of the page. */
const Export = (() => {
  let PDFLib = null; const light = {};
  const load = async src => { try { PDFLib = PDFLib || await import(new URL(src, location.href).href); } catch (e) { throw new Error('A part of the site could not be loaded. Check the connection and try again.'); } };
  const get = async u => { const r = await fetch(u); if (!r.ok) throw new Error('The PDF of this section could not be loaded. Check the connection and try again.'); return r; };
  // the colors for paper, whatever the theme on the screen
  function paper(n) { if (!light[n]) { const e = document.createElement('i'); e.className = 'lightscope'; document.body.append(e); light[n] = getComputedStyle(e).getPropertyValue(n).trim(); e.remove(); } return light[n]; }
  const rgb = h => PDFLib.rgb(...[1, 3, 5].map(i => parseInt(h.slice(i, i + 2), 16) / 255));

  /* draws an SVG figure on a canvas: line, polyline, polygon, path, circle, rect and text, as fig.js makes them */
  function picture(svg, k) {
    const box = document.createElement('div'); box.className = 'lightscope'; box.style.cssText = 'position:absolute;left:0;top:0;width:704px;opacity:0;pointer-events:none;z-index:-1'; const fig = document.createElement('figure'), q = svg.cloneNode(true); fig.append(q); box.append(fig); document.body.append(box);
    const V = svg.viewBox.baseVal, cv = document.createElement('canvas'); cv.width = Math.round(V.width * k); cv.height = Math.round(V.height * k); const c = cv.getContext('2d'); c.scale(k, k); c.fillStyle = '#fff'; c.fillRect(0, 0, V.width, V.height);
    q.querySelectorAll('line,polyline,polygon,path,circle,rect,text').forEach(e => {
      const s = getComputedStyle(e), a = n => parseFloat(e.getAttribute(n) || 0), fill = s.fill !== 'none' && s.fill, stroke = s.stroke !== 'none' && s.stroke; c.save(); c.lineWidth = parseFloat(s.strokeWidth) || 1; c.lineJoin = s.strokeLinejoin; c.lineCap = s.strokeLinecap; c.setLineDash((e.getAttribute('stroke-dasharray') || '').split(/[ ,]+/).filter(Boolean).map(Number)); if (fill) c.fillStyle = fill; if (stroke) c.strokeStyle = stroke;
      if (e.tagName === 'text') {
        const m = e.transform.baseVal.consolidate(); if (m) c.transform(m.matrix.a, m.matrix.b, m.matrix.c, m.matrix.d, m.matrix.e, m.matrix.f); c.font = `${s.fontWeight} ${s.fontSize} ${s.fontFamily}`; c.textAlign = { middle: 'center', end: 'right' }[s.textAnchor] || 'left';
        if (stroke) c.strokeText(e.textContent, a('x'), a('y')); c.fillText(e.textContent, a('x'), a('y'));
      } else {
        const p = new Path2D(e.tagName === 'path' ? e.getAttribute('d') : undefined);
        if (e.tagName === 'line') { p.moveTo(a('x1'), a('y1')); p.lineTo(a('x2'), a('y2')); } else if (e.points) { [...e.points].forEach((v, i) => (i ? p.lineTo(v.x, v.y) : p.moveTo(v.x, v.y))); if (e.tagName === 'polygon') p.closePath(); } else if (e.tagName === 'circle') p.arc(a('cx'), a('cy'), a('r'), 0, 2 * Math.PI); else if (e.tagName === 'rect') p.rect(a('x'), a('y'), a('width'), a('height'));
        if (fill) c.fill(p); if (stroke) c.stroke(p);
      }
      c.restore();
    });
    box.remove(); return new Promise(ok => cv.toBlob(async b => ok(new Uint8Array(await b.arrayBuffer())), 'image/png'));
  }

  // the words of a figure, as one picture of its size
  function wordsOf(m, k) {
    const cv = document.createElement('canvas'), pad = 12; cv.width = Math.ceil((m.e[0] + 2 * pad) * k); cv.height = Math.ceil((m.e[1] + 2 * pad) * k); const c = cv.getContext('2d'); c.scale(k, k); c.translate(pad, pad);
    Ink.inFigure(m).forEach(q => { if (q.q == null) return; c.font = `${q.s}px ${Ink.css('--f-body')}`; c.fillStyle = paper(Ink.ink(q.c)); c.fillText(q.q, q.x, q.y); }); return new Promise(ok => cv.toBlob(async b => ok({ bytes: new Uint8Array(await b.arrayBuffer()), pad, w: cv.width / k, h: cv.height / k }), 'image/png'));
  }
  // a text as a picture, so that every letter and symbol the reader can type is in the PDF
  function letters(m) {
    const t = Ink.words(m), k = 5, cv = document.createElement('canvas'), w = t.w + 4; cv.width = Math.ceil(w * k); cv.height = Math.ceil(t.h * k); const c = cv.getContext('2d'); c.scale(k, k); c.font = `${m.w}px ${Ink.css('--f-body')}`; c.fillStyle = paper(Ink.token(m)); t.l.forEach((x, i) => c.fillText(x, 0, t.base + i * t.h / t.l.length));
    return new Promise(ok => cv.toBlob(async b => ok({ bytes: new Uint8Array(await b.arrayBuffer()), w: cv.width / k, h: cv.height / k }), 'image/png'));
  }
  // the color and the lines of the design, laid over the page like a tint: what is dark stays dark
  function paperOn(page, lines, unit, BlendMode, LineCapStyle) {
    const { width, height } = page.getSize(), s = width / unit, blendMode = BlendMode.Multiply, c = paper('--paper'), rule = rgb(paper('--rule')), slide = unit > 1000; if (c !== '#ffffff') page.drawRectangle({ x: 0, y: 0, width, height, color: rgb(c), blendMode });
    const put = (step, o, cross) => { for (let y = step; y < height / s; y += step) page.drawLine({ start: { x: 0, y: height - y * s }, end: { x: width, y: height - y * s }, color: rule, blendMode, thickness: s, opacity: 0.26, ...o }); if (cross) for (let x = step; x < unit; x += step) page.drawLine({ start: { x: x * s, y: 0 }, end: { x: x * s, y: height }, color: rule, blendMode, thickness: s, opacity: 0.26, ...o }); };
    if (lines === 'ruled') put(slide ? 40 : 32); else if (lines === 'grid') put(slide ? 40 : 24, {}, true); else if (lines === 'eng') { put(16, { opacity: 0.2 }, true); put(80, { opacity: 0.2 }, true); } else if (lines === 'dots') { const g = slide ? 40 : 22; put(g, { dashArray: [0.01, g * s], lineCap: LineCapStyle.Round, thickness: 2.4 * s, opacity: 0.6 }); }
  }

  // some pages of the PDF as a file of its own; the name is a picture, so that every letter is possible
  async function some(doc, pages, { only, name, day }, unit, title) {
    await doc.flush(); const out = await PDFLib.PDFDocument.create(), keep = pages.map((p, i) => (only.includes(p.key) ? i : -1)).filter(i => i >= 0), l = await out.copyPages(doc, keep), cv = document.createElement('canvas'), k = 4, w = unit - 112; cv.width = w * k; cv.height = 20 * k; const c = cv.getContext('2d'); c.scale(k, k); c.fillStyle = paper('--ink');
    const put = (text, px, x) => { c.font = `${px}px ${Ink.css('--f-body')}`; c.textAlign = x ? 'right' : 'left'; c.fillText(text, x, 15, w - 170); }; put(name ? `Name: ${name}` : 'Name:', 15, 0); put(day, 13, w);
    const top = await out.embedPng(await new Promise(ok => cv.toBlob(async b => ok(new Uint8Array(await b.arrayBuffer())), 'image/png'))); l.forEach(p => { out.addPage(p); const { width, height } = p.getSize(), s = width / unit; p.drawImage(top, { x: 56 * s, y: height - 40 * s, width: w * s, height: 20 * s }); }); out.setTitle(title.replace(/notes$/, 'practice')); return out;
  }

  /* pages = [{ key, own (an added empty page), marks, guests: [{ from, part, m }] (marks of a neighbor that reach into this page), figs: [{ svg, b, dy, x, w, h }], fields: [{ text, b, dy, x, size }] }] in the order of the PDF;
     dy = how far below the top of its block b. part = { only: [keys], name, day } gives these pages alone, with the name and the day at the top */
  async function make({ pdf, map, pages, unit, lib: src, title, design, part }) {
    const [bytes, tops] = await Promise.all([get(pdf).then(r => r.arrayBuffer()), get(map).then(r => r.json()), load(src)]);
    const { PDFDocument, BlendMode, LineCapStyle, StandardFonts, pushGraphicsState, popGraphicsState, setLineJoin, LineJoinStyle, radians } = PDFLib, doc = await PDFDocument.load(bytes, { updateMetadata: false }), num = pages.some(p => p.fields.length) && await doc.embedFont(StandardFonts.TimesRoman);
    if (doc.getPageCount() !== pages.filter(p => !p.own).length) throw new Error('The PDF belongs to another version of this section. Reload the page and try again.'); doc.setTitle(title);
    const { width: W0, height: H0 } = doc.getPage(0).getSize(); pages.forEach((p, i) => { if (p.own) doc.insertPage(i, [W0, H0]); }); const sheets = doc.getPages(), high = H0 / W0 * unit;      // the reader's own pages
    for (let i = 0; i < pages.length; i++) {
      const { key, marks, figs, fields, guests } = pages[i], page = sheets[i], { width, height } = page.getSize(), s = width / unit, top = tops[key] || {};
      if (design != null) paperOn(page, design, unit, BlendMode, LineCapStyle);
      for (const f of figs) { const im = await doc.embedPng(await picture(f.svg, 4)), y = top[f.b]; page.drawImage(im, { x: f.x * s, y: height - (y + f.dy + f.h) * s, width: f.w * s, height: f.h * s }); }
      for (const f of fields) page.drawText(f.text, { x: f.x * s, y: height - (top[f.b] + f.dy + f.size * 0.33) * s, size: f.size * s, font: num, color: rgb(paper('--pen-blue')) });
      page.pushOperators(pushGraphicsState(), setLineJoin(LineJoinStyle.Round));
      // A mark that reaches into the next page of the continuous notes is on that page too, if much of it is there or its own page of the PDF has no room for it.
      const here = guests.filter(g => { const at = tops[g.from] || {}, own = pages.find(p => p.key === g.from).marks.find(m => m.i === g.m.i), b = Ink.boxOf(own), dy = own.b && at[own.b] != null ? at[own.b] - own.y : 0; return g.part > 0.3 || b[3] + dy > high || b[1] + dy < 0; }).map(g => g.m), all = [...marks, ...here];
      const layer = m => (m.t === 'im' ? 0 : m.t === 'hl' ? 1 : 2);
      for (const m of [0, 1, 2].flatMap(k => all.filter(m => layer(m) === k))) {
        if (Ink.BOXED[m.t]) {          // drawn in units of its own, then moved, scaled and turned
          const q = { ...m, p: [[m.p[0][0], m.p[0][1] + (m.b && top[m.b] != null ? top[m.b] - m.y : 0)]] }, k = m.k || 1, rotate = radians(-(m.a || 0)), at = (x, y) => { const v = Ink.outOf(q, x, y); return { x: v[0] * s, y: height - v[1] * s }; };
          const put = async (b, x, y, w, h) => { const im = await (b[0] === 0xff ? doc.embedJpg(b) : doc.embedPng(b)); page.drawImage(im, { ...at(x, y + h), width: w * s, height: h * s, rotate }); }, path = (d, o) => page.drawSvgPath(d, { ...at(0, 0), scale: s * k, rotate, ...o }), line = (c, w, dash) => ({ borderColor: c, borderWidth: w, borderLineCap: LineCapStyle.Round, ...(dash ? { borderDashArray: dash } : {}) });
          if (m.t === 'tx') { const { bytes: b, w, h } = await letters(m); await put(b, 0, 0, w, h); } else if (m.t === 'im') await put(Uint8Array.from(atob(m.x.slice(m.x.indexOf(',') + 1)), c => c.charCodeAt(0)), 0, 0, m.e[0] * k, m.e[1] * k);
          else if (m.t === 'eq') m.m.forEach(p => { const c = rgb(p.c || paper(Ink.token(m))); path(p.d, p.w ? line(c, p.w) : { color: c }); });
          else { Ink.inFigure(m).forEach(p => { if (p.q != null) return; const c = rgb(paper(Ink.ink(p.c))); if (p.tint) path(p.d, { color: c, opacity: Ink.TINT }); path(p.d, line(c, p.w, p.dash)); }); const l = await wordsOf(m, Math.min(6, 5 * k)); await put(l.bytes, -l.pad * k, -l.pad * k, l.w * k, l.h * k); }
          continue;
        }
        const o = Ink.outline(m, m.b && top[m.b] != null ? top[m.b] - m.y : 0), c = rgb(paper(Ink.token(m))); if (o.tint) page.drawSvgPath(o.d, { x: 0, y: height, scale: s, color: c, opacity: Ink.TINT });
        page.drawSvgPath(o.d, { x: 0, y: height, scale: s, ...(o.fill ? { color: c } : { borderColor: c, borderWidth: o.w, borderLineCap: LineCapStyle.Round, ...(o.dash ? { borderDashArray: o.dash } : {}) }), ...(Ink.OPACITY[m.t] ? { opacity: Ink.OPACITY[m.t], borderOpacity: Ink.OPACITY[m.t] } : {}), ...(m.t === 'hl' ? { blendMode: BlendMode.Multiply } : {}) });
      }
      page.pushOperators(popGraphicsState());
    }
    return new Blob([await (part ? await some(doc, pages, part, unit, title) : doc).save()], { type: 'application/pdf' });
  }

  // On an iPad or iPhone the share sheet saves to Files, AirDrop or a notes app; elsewhere it is a normal download.
  const IOS = /iP(ad|hone|od)/.test(navigator.userAgent) || (/Mac/.test(navigator.userAgent) && navigator.maxTouchPoints > 1);
  // true = done; false = Safari wants a new tap before it opens the share sheet, because making the file took too long
  async function deliver(blob, name) {
    const D = Export.hook; if (D) return D(blob, name); const files = [new File([blob], name, { type: blob.type })];
    if (IOS && navigator.canShare && navigator.canShare({ files })) { try { await navigator.share({ files }); return true; } catch (e) { if (e.name === 'AbortError') return true; if (e.name === 'NotAllowedError') return false; } }
    const a = document.createElement('a'); a.href = URL.createObjectURL(blob); a.download = name; document.body.append(a); a.click(); a.remove(); setTimeout(() => URL.revokeObjectURL(a.href), 60000); return true;
  }
  return { make, deliver, picture };
})();

/* What the toolbox puts on a page beside pen marks: aerodynamics figures whose values can be changed (aero.js), equations in LaTeX (eq.js)
   and pictures. After Slide Writer (github.com/kursatkara/slide-writer). Each becomes one mark, see the top of ink.js, which holds everything
   that is needed to draw it; aero.js, eq.js and MathJax are loaded only when somebody inserts or changes something.
     Insert.setup({ libs, spot, say })   libs = their addresses, spot() = { P, at, own }: the page and the point where new things go, own = an empty page
     Insert.figures(), Insert.equation(mark?), Insert.picture(file, spot?), Insert.tune(mark), Insert.sync() after every change of the marks */
const Insert = (() => {
  const { min, max, hypot, round } = Math, r2 = v => round(v * 100) / 100, NAMES = { '#1b1b1f': 'black', '#1f55b5': 'blue', '#c8202c': 'red', '#1c7a3a': 'green', '#d2600a': 'orange', '#7a7f87': 'gray', '#c9ced4': 'rule' };
  let libs = {}, spot = null, say = () => {};
  const el = (tag, o = {}, ...inside) => { const e = document.createElement(tag); for (const k in o) if (k.startsWith('on')) e[k] = o[k]; else if (o[k] === true) e.setAttribute(k, ''); else if (o[k] != null && o[k] !== false) e.setAttribute(k, o[k]); e.append(...inside); return e; };
  const btn = (text, onclick, o = {}) => el('button', { type: 'button', class: 'btn', onclick, ...o }, text);
  const got = {}, load = k => got[k] || (got[k] = new Promise((ok, no) => { const s = el('script', { src: libs[k] }); s.onload = ok; s.onerror = () => { got[k] = null; s.remove(); no(new Error('This part of the toolbox could not be loaded. Check the connection and try again.')); }; document.head.append(s); }));
  // an SVG of a mark, for the lists and the previews
  function drawing(m, label) { const [w, h] = m.e, b = 0.03 * max(w, h), s = document.createElementNS('http://www.w3.org/2000/svg', 'svg'); s.setAttribute('viewBox', `${-b} ${-b} ${w + 2 * b} ${h + 2 * b}`); if (label) { s.setAttribute('role', 'img'); s.setAttribute('aria-label', label); } else s.setAttribute('aria-hidden', 'true'); s.append(Ink.element({ ...m, k: 1, a: 0, p: [[0, 0]] })); return s; }
  const boxes = {};
  function dialog(key, title, ...inside) {
    const x = btn('✕', () => d.close(), { class: 'btn x', 'aria-label': 'Close' }), d = boxes[key] = el('dialog', { class: 'ins', id: key, 'aria-labelledby': key + 'T' }, el('h2', { id: key + 'T' }, title), x, ...inside);
    d.addEventListener('click', e => { if (e.target === d) d.close(); }); document.body.append(d); return d;
  }
  // a new mark in the middle of what is on the screen, not wider or higher than a share of the page
  function add(m, most, s = spot()) { const { P, at } = s, k = most(P, s.own), h = k * m.e[1] / 2 + 12; Ink.center(P, [{ w: 1, c: 'black', ...m, k, p: [[0, 0]] }], [at[0], max(h, min(P.h - h, at[1]))]); }
  const share = (m, cap) => (P, own) => { const f = own ? 0.9 : P.w > 1000 ? 0.7 : 0.62; return min(cap, f * P.w / m.e[0], (own ? 0.85 : P.w > 1000 ? 0.7 : 0.42) * P.h / m.e[1]); };

  /* ---------- figures ---------- */
  const ruler = document.createElement('canvas').getContext('2d'), wide = (t, size) => { ruler.font = `${size}px ${Ink.css('--f-body')}`; return ruler.measureText(t).width; };
  let foils = {}; try { foils = JSON.parse(localStorage.getItem('mae5020-foils')) || {}; } catch (e) { /* none */ }      // airfoils loaded from coordinates stay on this device: { name: text }
  const known = [];                    // the values to use for them, '@' and the name
  async function aero() { await document.fonts.ready; await load('aero'); if (!aero.done) { aero.done = true; Object.keys(foils).forEach(n => { try { known.push(Aero.load(n, foils[n])); } catch (e) { /* not an airfoil any more */ } }); } }
  // { mark, note, bad }: a figure with these values; bad = the theory does not cover them, and the figure says so
  function made(id, values, held) {
    let b, bad = false; try { b = Aero.build(id, values, wide, held); } catch (e) { if (!e.theory) throw e; bad = true; b = { marks: Aero.refuse(id, values, e.message, wide), note: e.message, v: values, held: held || [] }; }
    const box = [1e9, 1e9, -1e9, -1e9], see = (x, y, r) => { box[0] = min(box[0], x - r); box[1] = min(box[1], y - r); box[2] = max(box[2], x + r); box[3] = max(box[3], y + r); }, m = [];
    for (const q of b.marks) {
      const c = NAMES[q.c] || 'black', d = q.dash ? { d: q.dash } : {}; if (q.text != null) { see(q.x, q.y, 0); see(q.x + wide(q.text, q.size), q.y + 1.25 * q.size, 0); m.push({ q: q.text, x: q.x, y: q.y, s: q.size, c }); continue; }
      if (q.pts) { q.pts.forEach(v => see(...v, q.w / 2)); m.push({ p: q.pts, c, w: q.w, ...d, ...(q.fill ? { f: 1 } : {}) }); continue; }
      const [a, z] = q.arrow, l = InkShapes.path({ k: 'arrow', a, b: z, h: min(0.4 * hypot(z[0] - a[0], z[1] - a[1]), 9 + 2.6 * q.w) }); l.forEach(v => see(...v, q.w / 2)); m.push({ p: l.slice(0, -3), c, w: q.w, ...d }, { p: l.slice(-3), c, w: q.w, n: 1 });
    }
    const [X, Y] = box; m.forEach(q => { if (q.p) q.p = q.p.map(v => [r2(v[0] - X), r2(v[1] - Y)]); else { q.x = r2(q.x - X); q.y = r2(q.y - Y); q.s = r2(q.s); } });
    return { note: b.note, bad, mark: { t: 'fig', id, v: b.v, h: b.held, o: [r2(-X), r2(-Y)], e: [r2(box[2] - X), r2(box[3] - Y)], m } };
  }
  const kind = id => Aero.list.find(t => t.id === id);
  /* The fields of a figure: a slider with a number for each value, a box for yes or no, a list, or a NACA number. get(name) = its value now,
     set(name, value, done) = a new one; done is false while a slider moves. Gives a function that shows the values again. */
  let count = 0;
  function fields(box, t, get, set) {
    const sync = []; box.replaceChildren(...t.params.map(p => {
      const id = 'ins' + ++count, name = el('label', { for: id }, p.label), row = el('div', { class: 'val' });
      if (typeof p.v === 'boolean') { const c = el('input', { type: 'checkbox', id }); c.onchange = () => set(p.name, c.checked, true); sync.push(() => { c.checked = get(p.name); }); row.classList.add('on'); row.append(c, name); return row; }
      if (p.of) { const s = el('select', { id }, ...p.of.map(o => el('option', {}, o))); s.onchange = () => set(p.name, s.value, true); sync.push(() => { s.value = get(p.name); }); row.append(name, s); return row; }
      if (p.text) {
        const i = el('input', { type: 'text', id, autocomplete: 'off', spellcheck: 'false', size: 9, ...(p.name === 'code' ? { inputmode: 'numeric', maxlength: 5 } : {}) }); i.oninput = () => { if (p.name !== 'code' || i.value.length > 3) set(p.name, i.value, false); }; i.onchange = () => set(p.name, i.value, true); row.append(name);
        if (p.name === 'code') {
          const s = el('select', { 'aria-label': 'Airfoil' }), own = el('span', { class: 'line' }, s, i, btn('Load coordinates', () => foil(code => set(p.name, code, true)))); s.onchange = () => set(p.name, s.value || p.v, true); row.append(own);
          sync.push(() => { const v = get(p.name), mine = v[0] === '@', all = mine && !known.includes(v) ? [...known, v] : known; s.replaceChildren(el('option', { value: '' }, 'NACA number'), ...all.map(k => el('option', { value: k }, k.slice(1)))); s.hidden = !all.length; s.value = mine ? v : ''; i.hidden = mine; if (!mine && document.activeElement !== i) i.value = v; });
        } else { row.append(i); sync.push(() => { if (document.activeElement !== i) i.value = get(p.name); }); }
        return row;
      }
      const [lo, hi, st] = p.slide || [p.lo, p.hi, p.step], n = el('input', { type: 'number', id, min: p.lo, max: p.hi, step: 'any' }), bar = el('input', { type: 'range', min: lo, max: hi, step: st, 'aria-label': p.label });
      const go = d => () => set(p.name, max(p.lo, min(p.hi, +(+get(p.name) + d * st).toFixed(4))), true);      // buttons, because an iPad has no arrows in a number field
      bar.oninput = () => { n.value = bar.value; set(p.name, +bar.value, false); }; bar.onchange = () => set(p.name, +bar.value, true); n.onchange = () => { const x = n.value === '' ? NaN : +n.value; set(p.name, isFinite(x) ? max(p.lo, min(p.hi, x)) : get(p.name), true); };
      sync.push(() => { n.value = bar.value = get(p.name); }); row.append(name, n, el('span', { class: 'line' }, btn('−', go(-1), { 'aria-label': 'Less: ' + p.label }), bar, btn('+', go(1), { 'aria-label': 'More: ' + p.label }))); return row;
    })); const show = () => sync.forEach(f => f()); show(); return show;
  }

  let now = 'airfoil'; const typed = {};      // the figure that is open in the dialog, and what was chosen for each
  async function figures() {
    if (!boxes.dFig) {
      try { await aero(); } catch (e) { say(e.message); return; }
      const all = el('div', { class: 'pick', id: 'figList' }), view = el('div', { class: 'view', id: 'figView' }), note = el('p', { class: 'note', id: 'figNote', role: 'status' }), name = el('h3', { id: 'figName' }), vals = el('div', { class: 'vals', id: 'figVals' }), ok = btn('Add to the page', () => { boxes.dFig.close(); add(fresh.mark, share(fresh.mark, 1)); }, { id: 'figAdd', class: 'btn main' }); let fresh = null;
      const show = () => { fresh = null; try { fresh = made(now, typed[now]); view.replaceChildren(drawing(fresh.mark, kind(now).name)); note.textContent = fresh.note; } catch (e) { note.textContent = e.message; } const bad = !fresh || fresh.bad; note.classList.toggle('bad', bad); ok.disabled = bad; };
      const choose = id => { now = id; const t = kind(id), v = typed[id] = typed[id] || {}, get = k => (v[k] != null ? v[k] : t.params.find(p => p.name === k).v); name.textContent = t.name; all.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', b.dataset.id === id)); const again = fields(vals, t, get, (k, x) => { v[k] = x; again(); show(); }); show(); };
      let group = ''; const later = []; Aero.list.forEach(t => { if (t.group !== group) { group = t.group; all.append(el('h3', {}, group)); } const b = btn('', () => choose(t.id), { class: 'btn item', 'data-id': t.id }), i = el('i'); b.append(i, t.name); all.append(b); later.push(() => { const m = made(t.id).mark; i.append(drawing({ ...m, m: m.m.map(q => (q.p ? { ...q, w: q.w * 1.8 } : q)) })); }); });
      dialog('dFig', 'Aerodynamics figures', el('div', { class: 'two' }, all, el('div', { class: 'side' }, name, view, note, vals)), el('div', { class: 'foot' }, ok)); choose(now);
      const next = () => { const f = later.shift(); if (f) { f(); setTimeout(next); } }; setTimeout(next, 50);
    }
    boxes.dFig.showModal();
  }
  function foil(use) {                 // coordinates of an airfoil, from a file or typed
    if (!boxes.dFoil) {
      const name = el('input', { type: 'text', id: 'foilName', maxlength: 40, autocomplete: 'off' }), text = el('textarea', { id: 'foilText', rows: 8, spellcheck: 'false', autocapitalize: 'off' }), err = el('p', { class: 'note bad', role: 'alert' }), file = el('input', { type: 'file', hidden: true, 'aria-label': 'Coordinate file' });
      file.onchange = async () => { const f = file.files[0]; file.value = ''; if (!f) return; err.textContent = ''; if (f.size > 500000) { err.textContent = 'This file is too large for a list of coordinates.'; return; } text.value = await f.text(); if (!name.value) name.value = f.name.replace(/\.[^.]*$/, '').slice(0, 40); };
      const go = () => { let code; try { code = Aero.load(name.value, text.value); } catch (e) { err.textContent = e.message; return; } if (!known.includes(code)) known.push(code); foils[code.slice(1)] = text.value; try { localStorage.setItem('mae5020-foils', JSON.stringify(foils)); } catch (e) { /* kept until the page closes */ } boxes.dFoil.close(); boxes.dFoil.use(code); };
      const d = dialog('dFoil', 'Load an airfoil', el('p', { class: 'note' }, 'Choose a coordinate file or paste its text: an x and a y on each line, from the trailing edge over the top to the nose and back underneath. Files that list the upper side and then the lower side also work.'), el('label', { for: 'foilName' }, 'Name'), name, el('label', { for: 'foilText' }, 'Coordinates'), text, err, file, el('div', { class: 'foot' }, btn('Choose a file', () => file.click()), btn('Use this airfoil', go, { class: 'btn main', id: 'foilUse' })));
      d.clear = () => { name.value = text.value = err.textContent = ''; };
    }
    boxes.dFoil.clear(); boxes.dFoil.use = use; boxes.dFoil.showModal();
  }

  /* ---------- the values of a figure that is on a page ---------- */
  let tuned = null;                    // { i: the id of its mark, show, last: its values when they were shown, timer }
  const markOf = i => { for (const P of Ink.pages.values()) { const m = P.marks.find(q => q.i === i); if (m) return [P, m]; } return null; };
  function remake(i, k, x) {
    const [, m] = markOf(i), v = { ...m.v, [k]: x }, f = made(m.id, v, m.h || []);
    Ink.replace(i, q => { const at = Ink.outOf(q, q.k * q.o[0], q.k * q.o[1]), c = Math.cos(q.a || 0), s = Math.sin(q.a || 0), X = q.k * f.mark.o[0], Y = q.k * f.mark.o[1]; return { ...q, ...f.mark, v: f.bad ? v : f.mark.v, p: [[r2(at[0] - X * c + Y * s), r2(at[1] - X * s - Y * c)]] }; });      // the origin of the figure stays where it is
    return f;
  }
  async function tune(mark) {
    try { await aero(); } catch (e) { say(e.message); return; } const t = kind(mark.id), found = markOf(mark.i); if (!t || !found) return; shut();
    const vals = el('div', { class: 'vals' }), note = el('p', { class: 'note', role: 'status' }), box = el('section', { class: 'tune', id: 'tune', 'aria-label': 'Values of the figure' }, el('div', { class: 'top' }, el('h2', {}, t.name), btn('Done', () => shut(), { id: 'tuneDone' })), vals, note), me = tuned = { i: mark.i, box };
    const tell = (text, bad) => { note.textContent = text; note.classList.toggle('bad', !!bad); }, get = k => { const q = markOf(me.i), v = q && q[1].v[k]; return v != null ? v : t.params.find(p => p.name === k).v; };
    let wait = null, tick = 0; const run = () => { tick = 0; if (!wait || tuned !== me || !markOf(me.i)) return; const [k, x, done] = wait; wait = null; try { const f = remake(me.i, k, x); tell(f.note, f.bad); } catch (e) { tell(e.message + ' The figure is unchanged.', true); } me.last = markOf(me.i)[1]; me.show(); clearTimeout(me.timer); if (done) Ink.settled(); else me.timer = setTimeout(Ink.settled, 900); };
    me.show = fields(vals, t, get, (k, x, done) => { if (wait && wait[0] !== k) run(); wait = [k, x, done]; if (done) { cancelAnimationFrame(tick); run(); } else if (!tick) tick = requestAnimationFrame(run); });
    if (!t.params.length) vals.append(el('p', { class: 'note' }, 'This figure has no values to change.')); try { const f = made(mark.id, mark.v, mark.h); tell(f.note, f.bad); } catch (e) { tell(e.message, true); }
    me.last = found[1]; const r = Ink.pages.get(found[0].key).el.getBoundingClientRect(), b = Ink.boxOf(found[1]); box.classList.toggle('left', r.left + (b[0] + b[2]) / 2 * r.width / found[0].w > innerWidth / 2); document.body.append(box);      // on the side where the figure is not
  }
  function shut() { if (!tuned) return; clearTimeout(tuned.timer); tuned.box.remove(); tuned = null; Ink.settled(); }
  // undo, redo or another tab may have changed the figure or taken it away
  function sync() { if (!tuned) return; const q = markOf(tuned.i); if (!q) shut(); else if (q[1] !== tuned.last) { tuned.last = q[1]; tuned.show(); } }

  /* ---------- equations ---------- */
  async function equation(mark) {
    try { await load('eq'); } catch (e) { say(e.message); return; } Eq.from = libs.mathjax;
    if (!boxes.dEq) {
      const all = el('div', { class: 'pick one', id: 'eqList' }), view = el('div', { class: 'view eqs', id: 'eqView' }), note = el('p', { class: 'note', id: 'eqNote', role: 'status' }), text = el('textarea', { id: 'eqText', rows: 4, maxlength: 5000, spellcheck: 'false', autocapitalize: 'off', autocomplete: 'off', autocorrect: 'off' }), keys = el('div', { class: 'keys', role: 'group', 'aria-label': 'Symbols' }), ok = btn('Add to the page', () => use(), { id: 'eqAdd', class: 'btn main' }); let turn = 0, ready = null;
      const show = async () => {
        const n = ++turn, tex = text.value, from = Eq.list.find(q => q.tex === tex); ready = null; ok.disabled = true; let e = null, bad = ''; all.querySelectorAll('button').forEach(b => b.setAttribute('aria-pressed', !!from && b.dataset.t === from.title));
        if (tex.trim()) { note.textContent = Eq.up ? '' : 'Loading the equation tool …'; try { e = await Eq.make(tex); Eq.up = true; } catch (x) { bad = x.message; } } if (n !== turn) return;
        note.textContent = bad || (from ? from.note : ''); note.classList.toggle('bad', !!bad); if (!bad) view.replaceChildren(...(e ? [drawing({ t: 'eq', c: 'black', ...e }, 'Preview of the equation')] : [])); if (e) { const s = view.firstChild; s.style.width = min(100, e.e[0] * 5.5) + '%'; ready = { x: tex, ...e }; ok.disabled = false; }
      };
      const use = () => { if (!ready) return; const d = boxes.dEq, was = d.mark && markOf(d.mark.i), m = { t: 'eq', ...ready }; d.close(); if (was) { if (was[1].x !== m.x) { Ink.replace(was[1].i, q => ({ ...q, ...m })); Ink.settled(); } return; } add({ ...m, c: Ink.state.tx.c }, P => min(Ink.WIDTHS.tx[Ink.state.tx.w] * (P.w > 1000 ? 1.75 : 1), 0.9 * P.w / m.e[0], 0.85 * P.h / m.e[1])); };
      const type = tex => {            // puts a piece at the cursor, around what is selected; | is where the cursor goes
        const a = text.selectionStart, b = text.selectionEnd, i = tex.indexOf('|'), inner = i < 0 ? '' : text.value.slice(a, b), put = tex.replace('|', () => inner); text.setRangeText(put, a, b, 'end'); if (i >= 0) { const p = inner ? (/\{\}$/.test(tex) ? a + put.length - 1 : a + put.length) : a + i; text.setSelectionRange(p, p); } text.focus(); show(); };
      keys.append(...Eq.KEYS.map(([label, tex]) => { const b = btn(label, () => type(tex), { 'aria-label': tex.trim().replace('|', '') || 'New line' }); b.onpointerdown = b.onmousedown = e => e.preventDefault(); return b; })); text.oninput = show;
      let group = ''; const later = []; Eq.list.forEach(q => { if (q.group !== group) { group = q.group; all.append(el('h3', {}, group)); } const b = btn('', () => { text.value = q.tex; show(); }, { class: 'btn item', 'data-t': q.title }), i = el('i'); b.append(i, q.title); all.append(b); later.push([q, i]); });
      dialog('dEq', 'Equation', el('div', { class: 'two' }, all, el('div', { class: 'side' }, view, note, el('label', { for: 'eqText' }, 'LaTeX'), text, keys)), el('div', { class: 'foot' }, ok)); boxes.dEq.show2 = m => { boxes.dEq.mark = m; if (m) text.value = m.x; ok.textContent = m ? 'Change' : 'Add to the page'; show(); };
      (async () => { for (const [q, i] of later) { const e = await Eq.make(q.tex), s = drawing({ t: 'eq', c: 'black', ...e }); s.style.width = min(100, e.e[0] * 5) + '%'; i.append(s); await new Promise(f => setTimeout(f)); } })().catch(e => { note.textContent = e.message; note.classList.add('bad'); boxes.dEq.addEventListener('close', () => { boxes.dEq.remove(); delete boxes.dEq; }, { once: true }); });      // without a connection: everything anew the next time
    }
    boxes.dEq.show2(mark && mark.t === 'eq' ? mark : null); boxes.dEq.showModal();
  }

  /* ---------- pictures ---------- */
  const TYPES = /^image\/(png|jpeg|webp|gif|bmp|heic|heif|avif|svg\+xml)$/;
  // a picture is kept with the marks, so it is made no larger than a page needs
  async function picture(file, at = spot()) {
    const url = URL.createObjectURL(file), im = new Image(); try { im.src = url; await im.decode(); } catch (e) { say('This picture cannot be read. Use a PNG or JPEG file.'); return; } finally { setTimeout(() => URL.revokeObjectURL(url), 1000); }
    const W = im.naturalWidth || 800, H = im.naturalHeight || 600, f = min(1, 1600 / max(W, H)), cv = el('canvas'); cv.width = max(1, round(W * f)); cv.height = max(1, round(H * f)); const c = cv.getContext('2d'); c.imageSmoothingQuality = 'high'; c.drawImage(im, 0, 0, cv.width, cv.height);
    const d = c.getImageData(0, 0, cv.width, cv.height).data; let clear = false; for (let i = 3; i < d.length && !clear; i += 4) clear = d[i] < 250; let x = cv.toDataURL('image/png'); if (!clear && x.length > 400000) x = cv.toDataURL('image/jpeg', 0.86);
    const m = { t: 'im', x, e: [cv.width, cv.height] }; add(m, share(m, at.P.w > 1000 ? 1.6 : 1), at);
  }
  const imageIn = l => [...(l || [])].find(i => i.kind === 'file' && TYPES.test(i.type));
  return { setup(o) { ({ libs, spot, say } = o); }, figures, equation, picture, tune, shut, sync, imageIn, TYPES, made, aero };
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

/* Reads what a reader typed as the answer of a problem. No DOM, so that tools/check-answers.js can test it.
   Answer.read(text, unit) gives { v: [every sensible reading] } or { why: 'number' | 'unit' }. "10,819" is read as 10819 and as 10.819, because
   both are usual; the answer counts if one reading is right. After a wrong answer, close() knows a value that is nearly right and slip() the usual slips. The unit of the field may stand behind the number, any other text may not. */
const Answer = (() => {
  const SUP = '⁰¹²³⁴⁵⁶⁷⁸⁹', { abs, min, sqrt, log, PI } = Math, plain = s => s.replace(/[⁰¹²³⁴-⁹]/g, c => SUP.indexOf(c)).replace(/⁻/g, '-').replace(/⁺/g, '');
  const same = u => plain(u).replace(/[−–—]/g, '-').replace(/\\cdot|\\[()]|[\s{}^*·⋅×.]/g, '').replace(/μ/g, 'µ').replace(/^(deg|degrees?)$/, '°').replace(/^percent$/, '%');
  const power = u => { const q = /10\^?(-?\d+)/.exec(plain(u).replace(/[{}\s]/g, '')); return q ? 10 ** q[1] : 1; };      // of a unit such as "× 10⁻³"
  // digits with separators: the numbers they can mean
  function digits(s) {
    const group = c => new RegExp(`^[1-9]\\d{0,2}([${c}]\\d{3})+$`), out = []; let t = s;
    if (/[ ']/.test(t)) { const [a, ...r] = t.split(/(?=[.,])/); if (r.length > 1 || !group(" '").test(a) || /[ ']/.test(r.join(''))) return []; t = a.replace(/[ ']/g, '') + r.join(''); }
    if (/^(\d+[.,]?\d*|[.,]\d+)$/.test(t)) out.push(+t.replace(',', '.'));
    if (group(',').test(t) || (group('.').test(t) && t.split('.').length > 2)) out.push(+t.replace(/[.,]/g, ''));
    const q = /^(.*)([.,])(\d*)$/.exec(t); if (q && q[1].includes(q[2] === '.' ? ',' : '.') && group(q[2] === '.' ? ',' : '.').test(q[1])) out.push(+`${q[1].replace(/[.,]/g, '')}.${q[3]}`);
    return out;
  }
  const NUM = "([-+]?)\\s*((?:\\d|[.,](?=\\d))(?:[\\d.,]|[ '](?=\\d))*)(?:e([-+]?\\d+))?", ONE = new RegExp(`^${NUM}$`, 'i'), TWO = new RegExp(`^${NUM}\\s*/\\s*${NUM}$`, 'i'), HEAD = new RegExp(`^${NUM}`, 'i');
  const value = ([sign, d, e]) => digits(d.trim()).map(x => (sign === '-' ? -1 : 1) * x * 10 ** (e || 0));
  function number(t) {
    let q = ONE.exec(t); if (q) return value(q.slice(1, 4)); q = TWO.exec(t); if (!q) return [];
    const a = value(q.slice(1, 4)), b = value(q.slice(4, 7)).filter(x => x); return a.flatMap(x => b.map(y => x / y));
  }
  function read(text, unit = '') {
    let t = text.replace(/[−–—]/g, '-').replace(/[\u00a0\u2009\u202f]/g, ' ').replace(/’/g, "'").trim(), part = 1; const u = same(unit);
    if (u) { for (let i = 1; i < t.length; i++) if (same(t.slice(i)) === u && (!/^[\d.,-]/.test(t.slice(i)) || t[i - 1] === ' ') && t.slice(0, i).trim()) { const v = read(t.slice(0, i)); if (v.v) return v; } } else if (/%$/.test(t)) { t = t.slice(0, -1).trim(); part = 0.01; }
    t = t.replace(/10([⁻⁺]?[⁰¹²³⁴-⁹]+)/g, (m, e) => `10^${plain(e)}`).replace(/(\d[.,]?)\s*[×x*·⋅]\s*10\s*(?:\^|\*\*)\s*\(?\s*([-+]?\d+)\s*\)?/i, '$1e$2').replace(/^([-+]?)\s*10\s*(?:\^|\*\*)\s*\(?\s*([-+]?\d+)\s*\)?/, '$11e$2').replace(/(\d)\s+(e[-+]?\d)/i, '$1$2');
    const v = number(t).filter(isFinite).map(x => x * part), p = power(unit); if (v.length) return { v: p !== 1 && /\de/i.test(t) ? [...v, ...v.map(x => x / p)] : v };
    const h = HEAD.exec(t), rest = h ? t.slice(h[0].length).trim() : ''; return { why: h && value(h.slice(1, 4)).length && /^[a-zµΩ°%√/]/i.test(rest) && !/^(e|x)[-+\d]*$/i.test(rest) && !/^\/\s*[-+\d]/.test(rest) ? 'unit' : 'number' };
  }
  const near = (x, a, tol) => abs(x - a) <= abs(a) * tol, right = (v, a, tol) => v.some(x => near(x, a, tol));
  const by1 = (v, k, a, tol) => right(v.map(x => x / k), a, tol);
  // a number that is counted, such as 18 readings: it is right or wrong, and not rounded
  const count = (a, tol) => tol <= 0.001 && Number.isInteger(a) && abs(a) < 1e5;
  // nearly right: rounded too far, or a few percent off; '' if it is not. t is what the reader typed
  function close(t, v, a, tol) {
    const x = v.find(x => near(x, a, 0.2)); if (count(a, tol)) return ''; if (!a || x === undefined || near(x, a, tol)) return ''; const n = plain(t).replace(/[eE].*$|\s*[×x*·⋅].*$/, '').replace(/[^\d.,]/g, ''), d = (/[.,]/.test(n) ? n.replace(/[.,]/g, '') : n.replace(/0+$/, '')).replace(/^0+/, '').length; let need = 3; while (need < 8 && !near(+a.toPrecision(need), a, tol)) need++;
    if (d && d < need && abs(+a.toPrecision(d) - x) <= 1e-9 * abs(x)) return `Close, but rounded too far. Give ${['three', 'four', 'five', 'six', 'seven', 'eight'][need - 3]} digits.`;
    return near(x, a, min(0.05, 5 * tol)) ? 'Close, but a few percent off. Keep all digits until the last step, and compare your constants with those of the problem.'.replace('a few percent', near(x, a, 0.02) ? 'one or two percent' : 'a few percent') : '';
  }
  // the usual slips, by name; '' if it is none of them
  function slip(v, a, tol, unit = '') {
    if (!a) return ''; if (right(v.map(x => -x), a, tol)) return 'The size is right. Check the sign.';
    const by = k => right(v.map(x => x / k), a, tol), D = 180 / PI; if (by(D)) return 'Too large by a factor of 57.3. Check degrees and radians.'; if (by(1 / D)) return unit === '°' ? 'This looks like radians. The answer is asked in degrees.' : 'Too small by a factor of 57.3. Check degrees and radians.';
    for (let e = 1; e < 10; e++) for (const s of [e, -e]) if (by(10 ** s)) return `The digits are right, but the number is too ${s > 0 ? 'large' : 'small'} by a factor of ${e > 3 ? '10' + [...String(e)].map(c => SUP[c]).join('') : 10 ** e}. Check ${e === 2 ? 'the units, and percent or fraction' : 'the units'}.`;
    if (count(a, tol)) return '';
    const t = min(tol, 0.01), is = y => right(v, y, t), big = abs(log(abs(a))); if (/^m\/s$/.test(unit) && by1(v, 3.6, a, t)) return 'This looks like km/h. The answer is asked in m/s.'; if (unit === 'K' && is(a - 273.15)) return 'This looks like °C. The answer is asked in K.';
    if (/^(N|kN|kg|g)$/.test(unit) && (by1(v, 9.81, a, t) || by1(v, 1 / 9.81, a, t))) return 'Off by a factor of 9.81. Check mass and weight.'; if (is(2 * a)) return 'This is twice the answer. Look for a missing ½, or for something that you counted twice.'; if (is(a / 2)) return 'This is half the answer. Look for a ½ too many, or for a factor of 2 that is missing.';
    if (is(a * Math.LN10) || is(a / Math.LN10)) return 'Off by a factor of 2.303. Check the natural logarithm and the logarithm to base 10.';
    if (big > 0.1 && is(1 / a)) return 'This is the inverse of the answer. Check which quantity is divided by which.'; if (big > 0.1 && is(a * a)) return 'This is the square of the answer. Take the root: is this a variance in place of a standard deviation?'; if (big > 0.1 && a > 0 && is(sqrt(a))) return 'This is the square root of the answer. Is this a standard deviation in place of a variance?';
    if (!unit && a > 0 && a < 1 && is(1 - a)) return 'This is 1 minus the answer. Check which part is asked.'; if (unit === '%' && a > 0 && a < 100 && is(100 - a)) return 'This is 100% minus the answer. Check which part is asked.';
    return '';
  }
  return { read, right, close, slip };
})();

/* A section of the site: its notes and slides, the figures in them, the pen, the practice problems and the PDFs. */
(() => {
  const $ = id => document.getElementById(id), body = document.body, DATA = JSON.parse($('data').textContent), { min, max, round } = Math;
  const icon = n => `<svg viewBox="0 0 24 24" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linecap="round" stroke-linejoin="round" aria-hidden="true">${{
    pc: '<path d="M12 21l-3.500-7V3h7v11z M8.500 14h7 M12 3v8"/>', shape: '<path d="M3 3h10v10H3z M16.500 9.600a6 6 0 1 1-6.900 6.900"/>', tx: '<path d="M5 7V5h14v2 M12 5v14 M9 19h6"/>', select: '<path d="M6 3l12 9-5.400 1L10 19z"/>', add: '<path d="M12 5v14M5 12h14"/>',
    pen: '<path d="M4 20l1.2-4.4L16.6 4.2a1.7 1.7 0 0 1 2.4 0l.8.8a1.7 1.7 0 0 1 0 2.4L8.4 18.8z"/><path d="M14.6 6.2l3.2 3.2"/>', hl: '<path d="M9 14l-3 3v2h4l2-2"/><path d="M9 14l8.6-9.4a1.6 1.6 0 0 1 2.3 0l.5.5a1.6 1.6 0 0 1 0 2.3L12 17z"/><path d="M3 22h18"/>', eraser: '<path d="M8.5 19L4 14.5a1.6 1.6 0 0 1 0-2.3L12.2 4a1.6 1.6 0 0 1 2.3 0l5 5a1.6 1.6 0 0 1 0 2.3L11.8 19z"/><path d="M8 8.3l7.2 7.2M8.500 19H20"/>', laser: '<path d="M4 20l9-9"/><circle cx="15.500" cy="8.500" r="2"/><path d="M15.500 2v2M22 8.500h-2M20 4l-1.500 1.500M20 13l-1.500-1.500M11 4l1.500 1.500"/>',
    fig: '<path d="M3 13c1.500-5.500 9-6.500 18 1-7 1.500-16 3-18-1z M8 5.500c3-1.500 6-1 9 1 M7 19.500h9"/>', eq: '<path d="M17 7V5H6l6 7-6 7h11v-2"/>', pic: '<rect x="3" y="5" width="18" height="14" rx="1.500"/><circle cx="8.500" cy="10" r="1.600"/><path d="M4 18l5.500-5 3 2.500L16 12l5 5"/>',
    grip: '<g fill="currentColor" stroke="none"><circle cx="9" cy="5" r="1.500"/><circle cx="15" cy="5" r="1.500"/><circle cx="9" cy="12" r="1.500"/><circle cx="15" cy="12" r="1.500"/><circle cx="9" cy="19" r="1.500"/><circle cx="15" cy="19" r="1.500"/></g>',
    undo: '<path d="M8 5L4 9l4 4"/><path d="M4 9h10a5.500 5.500 0 0 1 0 11h-4"/>', redo: '<path d="M16 5l4 4-4 4"/><path d="M20 9H10a5.500 5.500 0 0 0 0 11h4"/>', more: '<circle cx="5" cy="12" r="1.200"/><circle cx="12" cy="12" r="1.200"/><circle cx="19" cy="12" r="1.200"/>', prev: '<path d="M15 5l-7 7 7 7"/>', full: '<path d="M4 9V4h5 M15 4h5v5 M20 15v5h-5 M9 20H4v-5"/>',
    twice: '<rect x="8" y="8" width="12" height="12"/><path d="M5 16H4V4h12v1 M14 11v6 M11 14h6"/>', copy: '<rect x="8" y="8" width="12" height="12"/><path d="M5 16H4V4h12v1"/>', cut: '<circle cx="6" cy="18" r="2.500"/><circle cx="18" cy="18" r="2.500"/><path d="M7.500 16L17 3 M16.500 16L7 3"/>', bin: '<path d="M4 7h16 M9 7V4h6v3 M6 7l1 13h10l1-13 M10 11v5 M14 11v5"/>', shut: '<path d="M6 6l12 12M18 6L6 18"/>', next: '<path d="M9 5l7 7-7 7"/>' }[n]}</svg>`;
  const sheets = [...document.querySelectorAll('.sheet')].map(el => { const p = el.firstElementChild, slide = p.classList.contains('slide'); return { el, p, id: p.id, slide, w: slide ? 1600 : 816, h: slide ? 900 : 1056 }; }), notes = sheets.filter(s => !s.slide), slides = sheets.filter(s => s.slide), roll = $('roll'), root = document.documentElement;
  const look = Look.now;      // look.js: the design, the paper and the layout
  let view = 'notes', at = 0, zoom = 1, grow = 1, over = false;      // grow = the size of the slides, 1 = the whole slide in the window; over = all slides are shown at once
  try { zoom = min(2, max(0.6, +localStorage.getItem('mae5020-zoom') || 1)); } catch (e) { /* none */ }
  const narrow = () => innerWidth < 700;

  /* ---------- size and view ---------- */
  function fit() {
    const w = document.documentElement.clientWidth, room = $('slides'), at = body.dataset.dock, side = at === 'l' || at === 'r' ? $('tools').offsetWidth + 14 : 0;      // side = what the toolbox takes at the left or right
    if (narrow()) $('notes').style.height = roll.style.transform = roll.style.marginLeft = '';
    else if (view === 'notes') { const z = min((w - 12 - side) / 816, 1.35 * zoom), free = w - 816 * z; roll.style.transform = `scale(${z})`; roll.style.marginLeft = max(0, at === 'l' ? max(side, free / 2) : at === 'r' ? min(free - side, free / 2) : free / 2) + 'px'; $('notes').style.height = roll.offsetHeight * z + 128 + 'px'; }
    if (view === 'slides' && over) { const wide = w - 32, most = max(2, Math.floor((wide + 16) / (narrow() ? 160 : 250))), size = n => Math.floor((wide - 16 * (n - 1)) / n), tall = n => Math.ceil(slides.length / n) * (size(n) * 9 / 16 + 38) + 20; let n = narrow() ? 2 : min(3, most); while (n < most && tall(n) > room.clientHeight) n++; const z = size(n) / 1600;      // as large as they can be with all of them in the window, but not smaller than 234 px
      $('slides').style.setProperty('--n', n); slides.forEach(s => { s.el.style.width = s.w * z + 'px'; s.el.style.height = s.h * z + 'px'; s.p.style.transform = `scale(${z})`; }); }
    else if (view === 'slides') slides.forEach(s => { const q = getComputedStyle(room), z = min((w - 8 - side) / s.w, (room.clientHeight - parseFloat(q.paddingTop) - parseFloat(q.paddingBottom) - 8) / s.h) * grow; s.el.style.width = s.w * z + 'px'; s.el.style.height = s.h * z + 'px'; s.p.style.transform = `scale(${z})`; });
    body.classList.toggle('grown', grow > 1); $('zoomer').hidden = over || (narrow() && view === 'notes');
  }
  // The lines to write on fill what is left of a page of the PDF. In the continuous notes they get the same height.
  function layout() {
    const flow = look.layout !== 'pages' && !narrow(), hide = $('notes').hidden; $('notes').hidden = false; body.classList.remove('flow'); const l = [...roll.querySelectorAll('.page .lines')], h = l.map(e => { e.style.removeProperty('--h'); return e.offsetHeight; });
    l.forEach((e, i) => e.style.setProperty('--h', h[i] + 'px')); body.classList.toggle('flow', flow); $('notes').hidden = hide; Ink.link(flow ? notes.map(s => Ink.pages.get(s.id)).filter(Boolean) : []); fit();
  }
  const here = () => { if (view === 'slides') return slides[at]; const mid = innerHeight * 0.4; return notes.find(s => s.el.getBoundingClientRect().bottom > mid) || notes[notes.length - 1]; };
  here.of = id => sheets.find(x => x.id === id).el;
  function setView(v) { if (v !== 'slides') overview(false, true); view = v; $('notes').hidden = v !== 'notes'; $('slides').hidden = v !== 'slides'; if (!$('look').hidden) $('lookFlow').hidden = v === 'slides'; if (slides.length) { $('vNotes').setAttribute('aria-pressed', v === 'notes'); $('vSlides').setAttribute('aria-pressed', v === 'slides'); } body.classList.toggle('deck', v === 'slides'); fit(); Phone.fit(); }
  const said = Object.assign(document.createElement('p'), { className: 'said' }); said.setAttribute("role", "status"); body.append(said);      // tells a screen reader which slide is shown
  function go(id, quiet) {             // to a page or a slide
    const one = /^p\d+$/.test(id) && $(id); if (one) { const P = sheets.find(x => x.p.contains(one)); if (!go(P.id, true)) return false; one.scrollIntoView({ block: 'start' }); clearTimeout(fit.t); history.replaceState(null, '', '#' + id); go.last = scrollY; return true; }      // one practice problem
    const s = sheets.find(x => x.id === id); if (!s) return false; if (s.slide !== (view === 'slides') || !quiet) setView(s.slide ? 'slides' : 'notes');
    if (s.slide) { overview(false, true); at = slides.indexOf(s); slides.forEach(x => x.el.classList.toggle('on', x === s)); fit(); scrollTo(0, 0); $('slides').scrollTo(0, 0); } else s.el.scrollIntoView({ block: 'start' });
    history.replaceState(null, '', '#' + id); Ink.settle(); mark(); if (s.slide) said.textContent = `Slide ${at + 1} of ${slides.length}: ${titleOf(s)}`; return true;
  }
  /* All slides at once, with what is written on them: the slides themselves, drawn small. A button over each one leads to it. The toolbox waits meanwhile, and the
     tool in use is taken up again afterwards. After ml-to-genai by Sabit Ekin. */
  let held = null;
  const titleOf = s => (s.own ? 'My slide' : ((document.querySelector(`.drawer a[href="#${s.id}"]`) || {}).textContent || '').replace(/^\d+\s*/, ''));
  function overview(on = !over, quiet) {
    if (on === over || (on && view !== 'slides')) return; over = on; body.classList.toggle('over', on); $('overBar').hidden = !on; $('pop').hidden = true;
    if (on) {
      held = Ink.state.tool; Ink.pick(null); $('overCount').textContent = `${slides.length} slides`; $('overNumber').max = slides.length; $('overNumber').value = '';
      slides.forEach((s, i) => { const b = document.createElement('button'), t = document.createElement('span'); b.type = 'button'; b.className = 'toslide'; b.setAttribute('aria-label', `Slide ${i + 1}: ${titleOf(s)}`); if (i === at) b.setAttribute('aria-current', 'true'); t.textContent = `${i + 1}  ${titleOf(s)}`; b.append(t); b.onclick = () => go(s.id, true); s.p.inert = true; s.el.append(b); });
      fit(); const b = slides[at].el.lastElementChild; b.focus({ preventScroll: true }); slides[at].el.scrollIntoView({ block: 'center' }); scrollTo(0, 0);
    } else { sheets.forEach(s => { if (s.slide) { s.p.inert = false; s.el.querySelectorAll('.toslide').forEach(b => b.remove()); } }); fit(); $('slides').scrollTo(0, 0); if (held) Ink.pick(held); held = null; if (!quiet) $('pos').focus(); }
  }
  $('overForm').onsubmit = e => { e.preventDefault(); const n = Math.round(+$('overNumber').value); if (n >= 1) go(slides[min(slides.length, n) - 1].id, true); }; $('overShut').onclick = () => overview(false);
  function overKeys(e, k) {            // the arrows go from slide to slide, a digit begins a number
    const l = slides.map(s => s.el.lastElementChild), i = max(0, l.indexOf(document.activeElement)), n = +getComputedStyle($('slides')).getPropertyValue('--n'), to = { arrowright: i + 1, arrowleft: i - 1, arrowdown: i + n, arrowup: i - n, home: 0, end: l.length - 1 }[k];
    if (k === 'escape' || k === 's') { e.preventDefault(); overview(false); } else if (to != null) { e.preventDefault(); if (l[to]) { l[to].focus(); l[to].parentNode.scrollIntoView({ block: 'nearest' }); } } else if (/^\d$/.test(k)) { $('overNumber').value = ''; $('overNumber').focus(); }
  }
  const turn = d => { const s = slides[at + d]; if (s) go(s.id, true); };
  function mark() {                    // the place in the contents, and the number in the toolbar
    const s = here(), l = s.slide ? slides : notes; $('pos').dataset.tip = s.slide ? 'All slides (S)' : 'Go to a page by its number'; document.querySelectorAll('.drawer li a').forEach(a => a.classList.toggle('on', a.hash === '#' + s.id)); $('pos').innerHTML = (s.slide ? '<svg viewBox="0 0 13 13" fill="currentColor" aria-hidden="true"><path d="M0 0h5.500v5.500H0zM7.500 0H13v5.500H7.500zM0 7.500h5.500V13H0zM7.500 7.500H13V13H7.500z"/></svg>' : '') + `${l.indexOf(s) + 1} / ${l.length}`; $('pos').setAttribute('aria-label', `${s.slide ? 'Slide' : 'Page'} ${l.indexOf(s) + 1} of ${l.length}. ${s.slide ? 'Show all slides' : 'Go to another one'}`); $('posName').textContent = DATA.title; $('bPrev').disabled = s.slide && !at; $('bNext').disabled = s.slide && at === slides.length - 1; Progress.last(DATA, s.id, ((document.querySelector(`.drawer a[href="#${s.id}"]`) || {}).textContent || '').replace(/^Graduate: /, ''));
    document.querySelectorAll('.drawer [data-view]').forEach(e => { e.hidden = e.dataset.view !== view; });
  }
  if (slides.length) { const near = s => DATA.near[s.id] || near(sheets.find(x => x.id === s.after));      // the slide on the subject of a page, and back
  // back from the slides to the same line of the notes, and the other way round, as long as the reader has not gone on in between
  const was = {}, change = v => { if (view === v) return; const s = here(), r = s.el.getBoundingClientRect(), back = was[v], same = back && back.to === s.id && sheets.some(x => x.id === back.id), id = same ? back.id : near(s); was[view] = { id: s.id, part: (90 - r.top) / r.height, to: id }; go(id); if (same && v === 'notes') { const q = here.of(id).getBoundingClientRect(); scrollBy(0, q.top + back.part * q.height - 90); } };
  $('vNotes').onclick = () => change('notes'); $('vSlides').onclick = () => change('slides'); }      // the sections "Start here" have no slides
  const setZoom = f => { if (view === 'slides') { const q = $('slides'), x = (q.scrollLeft + q.clientWidth / 2) / q.scrollWidth, y = (q.scrollTop + q.clientHeight / 2) / q.scrollHeight; grow = min(8, max(1, grow * (f > 1 ? 1.3 : 1 / 1.3))); if (grow < 1.02) grow = 1; fit(); q.scrollTo(x * q.scrollWidth - q.clientWidth / 2, y * q.scrollHeight - q.clientHeight / 2); return; } const s = here(), r = s.el.getBoundingClientRect(), y = (90 - r.top) / r.height; zoom = min(2, max(0.6, zoom * f)); try { localStorage.setItem('mae5020-zoom', zoom); } catch (e) { /* none */ } fit(); const q = s.el.getBoundingClientRect(); scrollBy(0, q.top + y * q.height - 90); };
  $('zOut').onclick = () => setZoom(1 / 1.15); $('zIn').onclick = () => setZoom(1.15);
  let tick = 0; addEventListener('scroll', () => { if (!tick) tick = requestAnimationFrame(() => { tick = 0; if (view === 'notes' && Math.abs(scrollY - go.last) > 40) { go.last = NaN; } if (view === 'notes' && !(Math.abs(scrollY - go.last) <= 40)) { mark(); const h = '#' + here().id; if (location.hash !== h) { clearTimeout(fit.t); fit.t = setTimeout(() => { if (!(Math.abs(scrollY - go.last) <= 40)) history.replaceState(null, '', '#' + here().id); }, 400); } } }); }, { passive: true });
  addEventListener('resize', () => { const s = here(); if (body.classList.contains('flow') !== (look.layout !== 'pages' && !narrow())) layout(); setDock(); if (view === 'notes' && fit.w !== innerWidth) s.el.scrollIntoView({ block: 'nearest' }); fit.w = innerWidth; Ink.redraw(); tools(); });
  addEventListener('hashchange', () => go(location.hash.slice(1))); addEventListener('resize', () => Phone.fit());

  /* ---------- contents ---------- */
  const drawer = $('drawer'), bMenu = $('bContents'), openDrawer = on => { drawer.classList.toggle('open', on); bMenu.setAttribute('aria-expanded', on); if (on) { const a = drawer.querySelector('a.on'); if (a) a.focus({ preventScroll: true }); } };
  bMenu.onclick = () => openDrawer(!drawer.classList.contains('open')); drawer.addEventListener('click', e => { const a = e.target.closest('a[href^="#"]'); if (a) { e.preventDefault(); go(a.hash.slice(1)); openDrawer(false); } });
  document.addEventListener('pointerdown', e => { if (drawer.classList.contains('open') && !drawer.contains(e.target) && !bMenu.contains(e.target)) openDrawer(false); if (!$('pop').hidden && $('pop').dataset.k !== 'sel' && !$('pop').contains(e.target) && !$('tools').contains(e.target)) $('pop').hidden = true; });
  addEventListener('keydown', e => {
    if (over && !document.querySelector('dialog[open]') && !e.ctrlKey && !e.metaKey && !e.altKey && (!e.target.closest('input') || e.key === 'Escape' || e.key === 'ArrowDown')) { overKeys(e, e.key.toLowerCase()); return; } if (over && (e.ctrlKey || e.metaKey)) return;
    if (view === 'slides' && e.target.matches('input[type=range]') && ['PageDown', 'PageUp', ' '].includes(e.key)) e.target.blur();      // a presenter remote turns the slide, also after a slider was moved
    else if (e.target.closest('input,select,textarea,dialog')) return; const k = e.key.toLowerCase(), mod = e.ctrlKey || e.metaKey;
    const KEYS = { l: 'line', a: 'arrow', r: 'rect', o: 'ellipse', g: 'triangle' };
    if ((k === 'delete' || k === 'backspace') && Ink.picked().length) { e.preventDefault(); Ink.remove(); return; }
    const picked = Ink.picked().length; if (mod && !narrow() && !(getSelection() + '')) {
      if ((k === 'c' || k === 'x') && picked) { e.preventDefault(); Ink.copy(); if (k === 'x') Ink.remove(); return; } if (k === 'd' && picked) { e.preventDefault(); Ink.repeat(); return; }
      if (k === 'a' && Ink.state.tool === 'select') { e.preventDefault(); Ink.all(spot().P); return; }
    }
    if (k === 'escape') { openDrawer(false); $('pop').hidden = true; if (Ink.state.tool) Ink.pick(null); else setFull(false); } else if (mod && k === 'z') { e.preventDefault(); e.shiftKey ? Ink.redo() : Ink.undo(); } else if (mod && k === 'y') { e.preventDefault(); Ink.redo(); } else if (mod || e.altKey) return;
    else if (view === 'slides' && ['arrowright', 'pagedown', ' '].includes(k)) { if (k === ' ' && e.target.closest('button,a')) return; e.preventDefault(); turn(1); } else if (view === 'slides' && ['arrowleft', 'pageup'].includes(k)) { e.preventDefault(); turn(-1); }
    else if (!look.keys) return;
    else if (k === 'n' && view === 'slides' && !narrow()) addPage(); else if (k === 'f' && view === 'slides') setFull(); else if (k === 's' && view === 'slides') overview(true);
    else if (!narrow() && 'mqi'.includes(k)) { e.preventDefault(); $({ m: 'bFig', q: 'bEq', i: 'bPic' }[k]).click(); } else if (!narrow() && KEYS[k]) { Ink.look('shape', { k: KEYS[k] }); if (Ink.state.tool !== 'shape') choose('shape'); }
    else { const t = { p: 'pen', b: 'pc', h: 'hl', u: 'shape', t: 'tx', e: 'eraser', v: 'select', k: 'laser' }[k]; if (t && !narrow()) choose(t); }
  });
  // a finger that does not write turns the slides
  let swipe = null; $('slides').addEventListener('touchstart', e => { swipe = !over && e.touches.length === 1 && grow === 1 && e.touches[0].touchType !== 'stylus' && (!Ink.state.tool || (Ink.state.pencil && !Ink.state.finger)) && !e.target.closest('.ctl') && !(visualViewport && visualViewport.scale > 1.05) ? [e.touches[0].clientX, e.touches[0].clientY] : null; }, { passive: true });
  $('slides').addEventListener('touchend', e => { if (!swipe || Ink.busy()) return; const t = e.changedTouches[0], dx = t.clientX - swipe[0], dy = t.clientY - swipe[1]; swipe = null; if (Math.abs(dx) > 70 && Math.abs(dx) > 2 * Math.abs(dy)) turn(dx < 0 ? 1 : -1); }, { passive: true });

  /* ---------- figures on a phone ---------- */
  /* The whole figure fits the screen, and each label is drawn as large as its neighbors allow, up to 12 px. A button shows the figure in its own size,
     to be moved sideways. A label that had no room once stays small while the values change, so that it does not flicker. */
  const Phone = (() => {
    const WANT = 12, STEPS = [1, 0.85, 0.72, 0.62], all = [...document.querySelectorAll('.page figure>svg')], tight = new WeakMap();
    const meet = (a, b) => min(a.right, b.right) - max(a.left, b.left) > -1 && min(a.bottom, b.bottom) - max(a.top, b.top) > 1.5;
    function labels(svg) {
      const l = [...svg.querySelectorAll('text')].filter(t => t.textContent.trim()); if (!l.length) return; l.forEach(t => { t.style.fontSize = ''; }); const w = svg.viewBox.baseVal.width, box = svg.getBoundingClientRect(), k = box.width / w; if (!narrow() || !k || k > 0.85 || svg.closest('.large')) return;
      const size = l.map(t => parseFloat(getComputedStyle(t).fontSize)), rect = () => l.map(t => t.getBoundingClientRect()), now = rect(), at = tight.get(svg) || new Map(); tight.set(svg, at);
      const sets = STEPS.map(q => { l.forEach((t, i) => { t.style.fontSize = max(size[i], q * WANT / k) + 'px'; }); return rect(); });      // all sizes are measured first, then chosen
      // the numbers along one axis, and the rows of a table, have one size: they grow together or not at all. In rounds, so that no label takes the room of another
      const same = new Map(), of = l.map((t, i) => { const c = t.classList; if (c.contains('rowq') || c.contains('rowa')) return 'rows'; if (!c.contains('tick')) return i; return ['x', 'y'].map(a => a + t.getAttribute(a)).find(k => l.filter(o => o.classList.contains('tick') && k[0] + o.getAttribute(k[0]) === k).length > 2) || i; }); of.forEach((g, i) => same.set(g, [...(same.get(g) || []), i]));
      const free = (i, n, g) => { const b = sets[n][i]; return b.left >= box.left - 1 && b.right <= box.right + 1 && b.top >= box.top - 1 && b.bottom <= box.bottom + 1 && now.every((c, j) => j === i || !meet(b, of[j] === g ? sets[n][j] : c)); }, step = new Map([...same.keys()].map(g => [g, STEPS.length]));
      for (let n = STEPS.length - 1; n >= 0; n--) same.forEach((m, g) => { if (n < (at.get(g) || 0) || step.get(g) !== n + 1 || !m.every(i => free(i, n, g))) return; step.set(g, n); m.forEach(i => { now[i] = sets[n][i]; }); });
      same.forEach((m, g) => { const n = step.get(g); at.set(g, n); m.forEach(i => { l[i].style.fontSize = n < STEPS.length ? max(size[i], STEPS[n] * WANT / k).toFixed(1) + 'px' : ''; }); });
    }
    function button_(svg) {
      const f = svg.closest('figure'), old = f.querySelector('.bigger'), small = narrow() && svg.getBoundingClientRect().width / svg.viewBox.baseVal.width < 0.85; if (old || !small) { if (old && !narrow()) { if (f.classList.contains('large')) old.click(); old.remove(); } return; }
      const b = document.createElement('button'), name = () => { const on = f.classList.contains('large'); b.textContent = on ? 'Fit the screen' : 'Larger figure'; b.setAttribute('aria-pressed', on); }; b.type = 'button'; b.className = 'btn bigger'; (svg.closest('.scroll') || svg).after(b); name();
      b.onclick = () => { if (f.classList.toggle('large')) { const d = document.createElement('div'); d.className = 'scroll'; d.tabIndex = 0; d.setAttribute('role', 'group'); d.setAttribute('aria-label', 'Figure, move it sideways'); d.style.setProperty('--w', svg.viewBox.baseVal.width + 'px'); svg.replaceWith(d); d.append(svg); } else svg.parentNode.replaceWith(svg); name(); labels(svg); };
    }
    // Equations and tables that are wider than the screen. An equation gets its number below and smaller letters, down to 0.7 of their size (11 px). What is still
    // too wide moves sideways: its end fades, and a line below says so. They are measured when they appear, so also inside a solution that a reader opens
    const LEAST = 0.7, seen = new Map(), boxes = [...document.querySelectorAll('#notes .page .eq,#notes .page table')];
    const ends = e => e.classList.toggle('end', e.scrollLeft + e.clientWidth > e.scrollWidth - 4);
    function wide(l) {
      const eq = e => e.classList.contains('eq'), math = e => [...e.children].filter(c => !c.classList.contains('no'));
      l.forEach(e => { e.classList.remove('wide', 'more', 'end'); if (eq(e)) math(e).forEach(c => { c.style.fontSize = ''; }); if (e.nextElementSibling && e.nextElementSibling.classList.contains('aside-hint')) { e.nextElementSibling.remove(); e.removeAttribute('tabindex'); } }); if (!narrow()) return;
      const over = l.filter(e => e.clientWidth && e.scrollWidth > e.clientWidth + 1), need = over.map(e => (eq(e) ? math(e).reduce((n, c) => n + c.getBoundingClientRect().width, 0) : 0)); over.forEach(e => { if (eq(e)) e.classList.add('wide'); });
      const room = over.map(e => e.clientWidth - 2); over.forEach((e, i) => { if (need[i] > room[i]) math(e).forEach(c => { c.style.fontSize = max(LEAST, room[i] / need[i]).toFixed(3) + 'em'; }); });
      over.filter(e => e.scrollWidth > e.clientWidth + 3).forEach(e => { e.classList.add('more'); const p = document.createElement('p'); p.className = 'aside-hint'; p.textContent = 'Move it sideways to see the rest.'; e.after(p); e.tabIndex = 0; e.onscroll = () => ends(e); });
    }
    const look = l => { const now = l.filter(e => { const n = narrow() ? e.clientWidth : 0; if ((seen.get(e) || 0) === n) return false; seen.set(e, n); return true; }); if (now.length) wide(now); };
    if (window.ResizeObserver) { const watch = new ResizeObserver(l => look(l.map(x => x.target))); boxes.forEach(e => watch.observe(e)); }
    // a window that is narrow or wide for a moment only (an iPad that turns, a split screen) can leave an equation with the size it had: look again when it rests
    let calm = 0; addEventListener('resize', () => { clearTimeout(calm); calm = setTimeout(() => look(boxes), 120); });
    let w = 0; const fit = again => { if (view !== 'notes' || (w === innerWidth && again !== true)) return; const before = w; w = innerWidth; if (!narrow() && !(before && before < 700)) return; all.forEach(svg => { tight.delete(svg); button_(svg); labels(svg); }); };
    return { labels, fit };
  })();

  /* ---------- figures ---------- */
  const figs = [...document.querySelectorAll('figure[data-fig]')].map(el => {
    const name = el.dataset.fig, def = FIG.list[name], F = { el, name, key: el.closest('.page,.slide').id + '/' + name, svg: el.querySelector('svg'), S: FIG.initial(name), first: FIG.initial(name) }, rail = el.querySelector('.rail'); if (!def.specs) return F;
    const syncs = def.specs.map(s => { const c = document.createElement('div'), i = document.createElement('input'), l = document.createElement('label'), o = document.createElement('output'); c.className = 'ctl'; i.type = 'range'; i.min = s.min; i.max = s.max; i.step = s.step; i.id = F.key.replace('/', '-') + '-' + s.k; l.htmlFor = i.id; l.textContent = s.label; l.append(o); c.append(l, i); rail.prepend(c); if (rail.children.length > 1) rail.insertBefore(c, rail.querySelector('.online'));
      i.oninput = () => { F.S[s.k] = +i.value; F.soon(); keepFigs(F.key); }; return () => { i.value = F.S[s.k]; o.textContent = s.show ? s.show(F.S[s.k]) : FIG.f(F.S[s.k], s.dec) + (s.unit === '°' ? '°' : (s.unit ? ' ' + s.unit : '')); i.setAttribute('aria-valuetext', o.textContent); }; });
    let wait = 0; F.draw = () => { wait = 0; F.svg.innerHTML = FIG.svg(name, F.S); Phone.labels(F.svg); syncs.forEach(f => f()); }; F.sync = () => syncs.forEach(f => f()); F.soon = () => { if (!wait) wait = requestAnimationFrame(F.draw); }; F.set = v => { for (const s of def.specs) if (v && isFinite(v[s.k])) F.S[s.k] = min(s.max, max(s.min, +v[s.k])); F.draw(); }; F.fits = v => def.specs.some(s => isFinite(v[s.k]) && v[s.k] !== null && +v[s.k] !== F.S[s.k]); F.says = v => def.specs.filter(s => isFinite(v[s.k])).map(s => (s.show ? s.show(+v[s.k]) : FIG.f(+v[s.k], s.dec) + (s.unit === '°' ? '°' : s.unit ? ' ' + s.unit : ''))).join(', '); F.sync(); return F;      // the page already holds the drawing with the first values
  }), changed = F => F.draw && Object.keys(F.first).some(k => F.first[k] !== F.S[k]);
  const fields = [...document.querySelectorAll('.ans input')];
  /* What is kept: { t, figs: { key: values }, answers: { id: text }, at: { key or id: when the reader changed it } }. A key in at that has no value
     was emptied or set back. Two tabs, or the kept values and those on the page, come together one by one: the later change of each counts. */
  const LONG = 40, plain = o => (o && typeof o === 'object' && !Array.isArray(o) ? o : {}), at_ = {};
  const when = (v, kind, k) => { const t = +plain(v.at)[k]; return t > 0 ? t : k in plain(v[kind]) ? +v.t || 0 : -1; };
  const values = () => ({ t: Date.now(), figs: Object.fromEntries(figs.filter(changed).map(F => [F.key, { ...F.S }])), answers: Object.fromEntries(fields.filter(i => i.value).map(i => [i.id, i.value])), at: { ...at_ } }), keepFigs = k => { at_[k] = Date.now(); Ink.keep('+values', values()); };
  Ink.merges['+values'] = (a, b) => {
    a = plain(a); b = plain(b); const o = { t: max(+a.t || 0, +b.t || 0), figs: {}, answers: {}, at: {} };
    for (const kind of ['figs', 'answers']) for (const k of new Set([a, b].flatMap(v => [...Object.keys(plain(v[kind])), ...Object.keys(plain(v.at)).filter(q => q.includes('/') === (kind === 'figs'))]))) { const x = when(a, kind, k), y = when(b, kind, k), v = plain((x > y ? a : b)[kind]); o.at[k] = max(x, y); if (k in v) o[kind][k] = v[k]; }
    return o;
  };
  const text = v => (typeof v === 'string' ? v.slice(0, LONG) : '');
  function setValues(v) {              // what was changed later than on this page
    if (!v) return; const touched = new Set(), newer = (kind, k) => { const t = when(v, kind, k); if (t < 0 || t <= (at_[k] ?? -1)) return false; at_[k] = t; return true; };
    figs.forEach(F => { if (F.set && newer('figs', F.key)) F.set(plain(v.figs)[F.key] || F.first); });
    fields.forEach(i => { if (newer('answers', i.id) && i.value !== text(plain(v.answers)[i.id])) { i.value = text(plain(v.answers)[i.id]); touched.add(i.closest('.prob')); } }); back.forEach(f => f(touched));
  }

  /* ---------- the answer below an example on a slide: covered until it is asked for ---------- */
  slides.forEach(s => s.p.querySelectorAll('.foot').forEach(p => {
    if (!/^Answers?:/.test(p.textContent.trim())) return; const b = document.createElement('button'), box = document.createElement('div'); b.type = 'button'; b.className = 'btn cover'; b.textContent = 'Show the answer'; box.className = 'covered'; p.before(box); box.append(p, b); p.setAttribute('aria-hidden', 'true');
    b.onclick = () => { box.classList.add('open'); p.removeAttribute('aria-hidden'); b.remove(); };
  }));

  /* ---------- practice ---------- */
  const dlg = $('dlg'), show = (title, html) => { $('dlgT').textContent = title; $('dlgB').replaceChildren(html); dlg.showModal(); dlg.scrollTop = 0; }; $('dlgX').onclick = () => dlg.close(); dlg.addEventListener('click', e => { if (e.target === dlg) dlg.close(); });
  const back = [];      // for each problem: forgets the judgment of an answer that was replaced, and shows that the answer on the page is right
  document.querySelectorAll('.prob').forEach(p => {
    const n = p.dataset.n, name = `Problem ${n}`, l = [...p.querySelectorAll('.ans input')], fb = p.querySelector('.fb'), hints = [...$('hints' + n).content.children]; let k = 0, tries = 0;
    const read = i => Answer.read(i.value, i.dataset.unit), right = i => { const r = read(i); return !!r.v && Answer.right(r.v, +i.dataset.a, +i.dataset.tol); }, which = i => (l.length > 1 ? `${['First', 'Second', 'Third', 'Fourth', 'Fifth', 'Sixth'][l.indexOf(i)] || 'One'} answer: ` : ''), clear = () => { l.forEach(i => { i.classList.remove('ok', 'no'); i.removeAttribute('aria-invalid'); }); fb.textContent = ''; };
    const judge = () => {
      const odd = l.find(i => i.value.trim() && read(i).why); if (odd) { clear(); odd.classList.add('no'); fb.textContent = which(odd) + (read(odd).why === 'unit' ? `Enter only the number${odd.dataset.unit ? `, in ${odd.dataset.unit}` : ''}.` : 'I cannot read this as a number. Write it like 10819, 1.08e4 or 3/4.'); return; }
      const ok = l.map(i => (i.value.trim() ? right(i) : null)); l.forEach((i, j) => { i.classList.toggle('ok', ok[j] === true); i.classList.toggle('no', ok[j] === false); }); if (ok.every(x => x === null)) { fb.textContent = 'Enter an answer first.'; return; } tries++;
      // one sentence for each field, so that nobody has to see the color: a slip of this problem, a value nearly right, the usual slips, the value of another field
      const said = l.map((i, j) => { if (ok[j]) return 'correct.'; if (ok[j] === null) return 'still empty.'; const v = read(i).v, a = +i.dataset.a, tol = +i.dataset.tol, own = JSON.parse(i.dataset.slips || '[]').find(q => Answer.right(v, q[0], Math.min(tol, 0.01))); return (own && own[1]) || Answer.close(i.value, v, a, tol) || Answer.slip(v, a, tol, i.dataset.unit) || (l.some(o => o !== i && Answer.right(v, +o.dataset.a, +o.dataset.tol)) ? 'This is the value of another field.' : ''); });
      l.forEach((i, j) => i.setAttribute('aria-invalid', ok[j] === false)); if (ok.every(x => x)) Progress.solve(DATA.slug, +n); const help = tries < 2 ? 'Try again, or take a hint.' : 'A hint or the solution may help.';
      fb.textContent = ok.every(x => x) ? 'Correct.' : l.length === 1 ? said[0] || `Not yet. ${help}` : l.map((i, j) => which(i) + (said[j] || 'not yet.')).join(' ') + (said.includes('') ? ' ' + help : '');
    };
    back.push(touched => { if (touched.has(p)) clear(); if (l.every(i => i.value.trim() && right(i))) { l.forEach(i => i.classList.add('ok')); fb.textContent = 'Correct.'; } });
    p.querySelector('.go').onclick = () => { judge(); fb.scrollIntoView({ block: 'nearest' }); }; l.forEach(i => { i.oninput = () => { i.classList.remove('ok', 'no'); i.removeAttribute('aria-invalid'); fb.textContent = ''; keepFigs(i.id); }; i.onkeydown = e => { if (e.key === 'Enter') judge(); }; });
    p.querySelector('.hint').onclick = () => { k = min(k + 1, hints.length); const d = document.createElement('div'); d.className = 'in'; hints.slice(0, k).forEach(h => d.append(h.cloneNode(true))); show(`${name}: hint ${k} of ${hints.length}`, d); };
    const solution = () => { const d = document.createElement('div'); d.className = 'in'; d.append($('sol' + n).content.cloneNode(true)); show(`${name}: solution`, d); };
    p.querySelector('.sol').onclick = () => {      // after one attempt, or at once if the reader insists
      if (tries || l.every(i => i.classList.contains('ok'))) return solution();
      const d = document.createElement('div'), t = document.createElement('p'), b = document.createElement('button'); d.className = 'in'; t.textContent = 'Try it first: enter an answer and check it. A wrong attempt also helps you to remember the solution.'; b.type = 'button'; b.className = 'btn'; b.id = 'bAnyway'; b.textContent = 'Show the solution anyway'; b.onclick = () => { dlg.close(); solution(); }; d.append(t, b); show(name, d); };
  });

  document.querySelectorAll('[id^=bTry]').forEach(b => b.onclick = () => { const d = document.createElement('div'); d.className = 'in'; d.append($('try' + b.id.slice(4)).content.cloneNode(true)); show('Try this: answers', d); });
  let paintDone = () => {}; { const b = $('bDone'), done = () => Progress.of(DATA.slug).done, paint = () => { b.textContent = done() ? '✓ Marked as read' : 'Mark this section as read'; b.setAttribute('aria-pressed', done()); }; b.onclick = () => { Progress.finish(DATA.slug, !done()); paint(); }; paint(); paintDone = paint; }

  /* ---------- the toolbar ---------- */
  const say = (t, act) => { const b = $('toast'); b.replaceChildren(document.createTextNode(t)); if (act) { const q = document.createElement('button'); q.className = 'btn'; q.textContent = act[0]; q.onclick = () => { b.hidden = true; act[1](); }; b.append(q); } b.hidden = false; clearTimeout(say.t); if (!act || act[2]) say.t = setTimeout(() => { b.hidden = true; }, 5000); };
  [['tPen', 'pen'], ['tPencil', 'pc'], ['tShape', 'shape'], ['tText', 'tx'], ['tSelect', 'select'], ['tHl', 'hl'], ['tEraser', 'eraser'], ['tLaser', 'laser'], ['bUndo', 'undo'], ['bRedo', 'redo'], ['bMore', 'more'], ['bPrev', 'prev'], ['bNext', 'next'], ['bAdd', 'add'], ['bFig', 'fig'], ['bEq', 'eq'], ['bPic', 'pic'], ['bGrip', 'grip'], ['bFull', 'full']].forEach(([i, n]) => { $(i).innerHTML = icon(n); });
  const TOOL = { tPen: 'pen', tPencil: 'pc', tHl: 'hl', tShape: 'shape', tText: 'tx', tEraser: 'eraser', tSelect: 'select', tLaser: 'laser' };
  const tb0 = [...$('tools').querySelectorAll('[title]')];
  let shown = '';                      // the shape on the button of the shapes
  function tools() {
    if (narrow() && Ink.state.tool) { Ink.state.tool = null; }
    const { tool, pencil, finger } = Ink.state, [u, r] = Ink.can(); if (tool && body.classList.contains('notools')) setTools(true, true); for (const i in TOOL) $(i).setAttribute('aria-pressed', tool === TOOL[i]); body.classList.toggle('writing', !!tool); body.dataset.tool = tool || ''; body.classList.toggle('pencil', pencil); body.classList.toggle('finger', finger); $('bUndo').disabled = !u; $('bRedo').disabled = !r;
    const o = Ink.state[tool], p = $('pop'), k = p.dataset.k; for (const i in TOOL) { const c = (Ink.state[TOOL[i]] || {}).c; if (c) $(i).style.setProperty('--now', shade(TOOL[i], c)); } if (shown !== Ink.state.shape.k) { shown = Ink.state.shape.k; $('tShape').innerHTML = drawn(shown); $('tShape').setAttribute('aria-label', 'Shapes: ' + NAMES[shown].toLowerCase()); }
    Insert.sync(); if (narrow()) Insert.shut();
    if (Ink.picked().length) selPop(); else if (Ink.state.spot) spotPop(); else if (!p.hidden && (k === 'sel' || k === 'spot')) p.hidden = true; else if (!p.hidden && k === 'look') (o && tool ? lookPop() : (p.hidden = true)); mark();
  }
  const shade = (t, c) => (t === 'laser' ? { red: '#ff2020', green: '#14be3c' }[c] : `var(--${t === 'hl' ? 'hl' : 'pen'}-${c})`);
  /* A tool is taken up with one tap, and its colors, thicknesses and lines open beside it at once. They close when the writing begins. A tap on the tool in use
     opens them again, and a tap while they are open puts it away. After ml-to-genai by Sabit Ekin. */
  function choose(t) { const on = Ink.state.tool === t, p = $('pop'), open = !p.hidden && p.dataset.k === 'look'; if (on && (open || !Ink.state[t])) { p.hidden = true; Ink.pick(null); return; } if (on) Ink.none(); else { p.hidden = true; Ink.pick(t); } if (Ink.state[t]) lookPop(true); }
  for (const i in TOOL) $(i).onclick = () => choose(TOOL[i]);
  // the names of the buttons and their keys, shown under the mouse at once and not after a second
  tb0.forEach(b => { b.dataset.tip = b.title; b.removeAttribute('title'); });
  /* ---------- where the toolbox stands: at the bottom, the top, the left or the right. It is dragged by its grip, and goes to the nearest edge. After ml-to-genai by Sabit Ekin. ---------- */
  const EDGES = { b: 'Bottom', t: 'Top', l: 'Left', r: 'Right' }, tb = $('tools'); let dock = 'b'; try { dock = localStorage.getItem('mae5020-dock') || 'b'; } catch (e) { /* none */ }
  function setDock(d) {
    if (EDGES[d]) { dock = d; try { localStorage.setItem('mae5020-dock', d); } catch (e) { /* none */ } } if (!EDGES[dock]) dock = 'b'; const at = narrow() ? 'b' : dock; body.dataset.dock = at; tb.classList.remove('double');
    if (at === 'l' || at === 'r') tb.classList.toggle('double', tb.scrollHeight > innerHeight - tb.getBoundingClientRect().top - 6 || tb.getBoundingClientRect().bottom > innerHeight - 4); measure(); fit(); place();
  }
  function measure() { root.style.setProperty('--tw', tb.offsetWidth + 'px'); root.style.setProperty('--th', tb.offsetHeight + 'px'); }
  let size = ''; if (typeof ResizeObserver !== 'undefined') new ResizeObserver(() => { const s = tb.offsetWidth + ' ' + tb.offsetHeight; if (s === size || pull) return; setDock(); size = tb.offsetWidth + ' ' + tb.offsetHeight; }).observe(tb);
  let pull = null; const grip = $('bGrip'), nearest = (x, y) => Object.entries({ l: x, r: innerWidth - x, t: y, b: innerHeight - y }).reduce((a, b) => (b[1] < a[1] ? b : a))[0];
  grip.addEventListener('pointerdown', e => { if (e.button > 0) return; const r = tb.getBoundingClientRect(); pull = { id: e.pointerId, x: e.clientX, y: e.clientY, dx: e.clientX - r.left, dy: e.clientY - r.top, far: false }; grip.setPointerCapture(e.pointerId); });
  grip.addEventListener('pointermove', e => {
    if (!pull || e.pointerId !== pull.id || (!pull.far && Math.hypot(e.clientX - pull.x, e.clientY - pull.y) < 5)) return; if (!pull.far) { pull.far = true; $('pop').hidden = true; tb.classList.add('dragging'); }
    tb.style.left = e.clientX - pull.dx + 'px'; tb.style.top = e.clientY - pull.dy + 'px'; body.dataset.drop = nearest(e.clientX, e.clientY);
  });
  const letGo = e => { if (!pull || e.pointerId !== pull.id) return; const { far } = pull; pull = null; if (!far) return; tb.classList.remove('dragging'); tb.style.left = tb.style.top = ''; delete body.dataset.drop; grip.dataset.moved = '1'; setTimeout(() => { delete grip.dataset.moved; }, 60); setDock(e.type === 'pointerup' ? nearest(e.clientX, e.clientY) : null); tools(); };
  grip.addEventListener('pointerup', letGo); grip.addEventListener('pointercancel', letGo); grip.addEventListener('touchstart', e => e.preventDefault(), { passive: false });
  // a tap on the grip, or Enter on it, gives the four places to choose from
  const dockPop = () => pop('dock', [row('Toolbox', Object.keys(EDGES).map(d => choice(EDGES[d], EDGES[d], dock === d, () => { setDock(d); dockPop(); }, 'text')))], 'opts', grip), openDock = () => { if (grip.dataset.moved) return; if (!$('pop').hidden && $('pop').dataset.k === 'dock') $('pop').hidden = true; else dockPop(); };
  // it can be put away, to have the whole screen for reading (a laptop at 200 % zoom, a phone); one button brings it back
  const setTools = (on, quiet) => { body.classList.toggle('notools', !on); try { localStorage.setItem('mae5020-tools', on ? '1' : '0'); } catch (e) { /* none */ } if (on) setDock(); else { $('pop').hidden = true; if (Ink.state.tool) Ink.pick(null); } measure(); fit(); if (!quiet) $(on ? 'bMore' : 'bShow').focus(); };
  $('bShow').onclick = () => setTools(true); try { if (localStorage.getItem('mae5020-tools') === '0') setTools(false, true); } catch (e) { /* none */ }
  grip.addEventListener('click', openDock); grip.addEventListener('touchend', e => { e.preventDefault(); openDock(); });

  /* ---------- what is put on the page: figures, equations, pictures ---------- */
  // the page on the screen and the middle of what is seen of it, in its units
  function spot() { const s = here(), P = Ink.pages.get(s.id), r = s.p.getBoundingClientRect(), z = r.width / s.w; return { P, own: !!s.own, at: [s.w / 2, s.slide ? s.h / 2 : min(s.h - 120, max(120, (innerHeight * 0.45 - r.top) / z))] }; }
  Insert.setup({ libs: DATA.tools, spot, say: t => say(t) }); const opens = f => () => { $('pop').hidden = true; f(); };
  $('bFig').onclick = opens(() => Insert.figures()); $('bEq').onclick = opens(() => Insert.equation()); $('bPic').onclick = opens(() => $('picFile').click()); $('picFile').onchange = () => { const f = $('picFile').files[0]; $('picFile').value = ''; if (f) Insert.picture(f); };
  let away = 0; addEventListener('blur', () => { away = Date.now(); });      // after the window was left, the clipboard of the device may hold something newer than the marks copied here
  addEventListener('paste', e => {
    if (over || narrow() || document.querySelector('dialog[open]') || e.target.closest?.('input,textarea,select')) return; const f = Insert.imageIn(e.clipboardData && e.clipboardData.items), c = Ink.copied(); if (!f && !c) return; e.preventDefault(); const s = spot();
    if (c && (c.t > away || !f)) Ink.paste(s.P, s.at); else Insert.picture(f.getAsFile());
  });
  async function pasteAt(s) {          // the button: the browser may ask before it shows the clipboard
    const c = Ink.copied(); if (c && c.t > away) { Ink.paste(s.P, s.at); return; } let l = []; try { l = await navigator.clipboard.read(); } catch (e) { /* not allowed, or not there */ }
    for (const i of l) { const t = i.types.find(x => Insert.TYPES.test(x)); if (t) { Insert.picture(await i.getType(t), s); return; } } if (c) Ink.paste(s.P, s.at); else say('Nothing to paste yet. Copy marks or a picture first.');
  }
  $('bUndo').onclick = Ink.undo; $('bRedo').onclick = Ink.redo; $('bPdf').onclick = () => savePdf(view); $('bPrev').onclick = () => turn(-1); $('bNext').onclick = () => turn(1); $('bAdd').onclick = () => addPage();
  const button = (text, fn, cls = '') => { const b = document.createElement('button'); b.type = 'button'; b.className = 'btn ' + cls; b.innerHTML = text; b.onclick = fn; return b; };
  // by = the button that the panel belongs to: it stands beside it. A choice made with the keyboard keeps its place in the panel.
  let by = null; function pop(k, l, cls, from = null) { const p = $('pop'), f = p.contains(document.activeElement) && document.activeElement.getAttribute('aria-label'); p.dataset.k = k; p.className = 'pop ' + (cls || ''); p.style.left = p.style.right = p.style.top = p.style.transform = ''; p.replaceChildren(...l); p.hidden = false; by = from; place(); if (f) { const q = [...p.querySelectorAll('[aria-label]')].find(e => e.getAttribute('aria-label') === f); if (q) q.focus(); } }
  function place() {
    const p = $('pop'); if (p.hidden || !by) return; const r = by.getBoundingClientRect(), side = body.dataset.dock === 'l' || body.dataset.dock === 'r'; p.style.right = 'auto'; p.style.left = '8px'; p.style.transform = 'none'; if (side) { p.style.left = p.style.right = ''; const t = tb.getBoundingClientRect().top; p.style.top = max(t, min(r.top - 8, innerHeight - p.offsetHeight - 8)) + 'px'; }
    else p.style.left = max(8, min(r.left + r.width / 2 - p.offsetWidth / 2, innerWidth - p.offsetWidth - 8)) + 'px';
  }
  /* the settings of a tool: rows of buttons */
  const row = (name, l) => { const d = document.createElement('div'), b = document.createElement('b'); d.className = 'row'; d.setAttribute('role', 'group'); d.setAttribute('aria-label', name); b.textContent = name; d.append(b, ...l); return d; };
  const choice = (html, name, on, fn, cls = '') => { const b = button(html, fn, cls); b.setAttribute('aria-label', name); b.title = name; if (on != null) b.setAttribute('aria-pressed', on); return b; };
  const SIZE = ['Extra small', 'Small', 'Medium', 'Large', 'Extra large'], DASH = [['', 'Solid', ''], ['dash', 'Dashed', '6 5'], ['dot', 'Dotted', '.01 5']], NAMES = { line: 'Line', arrow: 'Arrow', curve: 'Curved arrow', rect: 'Rectangle', square: 'Square', ellipse: 'Ellipse', circle: 'Circle', triangle: 'Triangle', right: 'Right triangle', diamond: 'Diamond' };
  const colors = (t, now, fn) => row('Color', Ink.COLORS[t].map(c => choice(`<i style="background:${shade(t, c)}"></i>`, c[0].toUpperCase() + c.slice(1), now === c, () => fn(c), 'color')));
  const line = (w, dash, c = 'currentColor') => `<svg viewBox="0 0 26 26" aria-hidden="true"><path d="M3 ${13}H23" fill="none" stroke="${c}" stroke-width="${w}" stroke-linecap="round"${dash ? ` stroke-dasharray="${dash}"` : ''}/></svg>`;
  const thick = (t, now, fn) => row(t === 'tx' || t === 'eraser' ? 'Size' : 'Thickness', SIZE.map((n, i) => choice(t === 'tx' ? `<span style="font-size:${13 + 4 * i}px">A</span>` : t === 'eraser' ? `<i style="display:block;border:1.8px solid;border-radius:50%;width:${7 + 6 * i}px;height:${7 + 6 * i}px"></i>` : line(t === 'hl' ? 5 + 3.5 * i : [1, 1.8, 3, 5, 8][i], '', t === 'hl' ? shade('hl', Ink.state.hl.c) : undefined), n, now === i, () => fn(i))));
  const styles = (now, fn) => row('Line', DASH.map(([d, n, a]) => choice(line(2.4, a), n, now === d, () => fn(d))));
  const drawn = k => { const s = InkShapes.path(InkShapes.make(k, k === 'line' || k === 'arrow' ? [4, 22] : [3, 5], k === 'line' || k === 'arrow' ? [22, 4] : [23, k === 'square' || k === 'circle' || k === 'triangle' || k === 'diamond' ? 23 : 20], { h: 7 })); return `<svg viewBox="0 0 26 26" fill="none" stroke="currentColor" stroke-width="1.8" stroke-linejoin="round" stroke-linecap="round" aria-hidden="true"><path d="${s.map((q, i) => (i ? 'L' : 'M') + q.map(v => v.toFixed(1)).join(' ')).join('')}"/></svg>`; };
  const inside = (now, fn) => row('Inside', [[false, 'Empty'], [true, 'Tinted']].map(([f, n]) => choice(n, n, now === f, () => fn(f), 'text')));
  const lines = l => l.reduce((a, r) => { if (r) a[a.length - 1].push(r); else a.push([]); return a; }, [[]]).filter(r => r.length).map(r => { const d = document.createElement('div'); d.className = 'ln'; d.append(...r); return d; });      // groups side by side; null begins a new line
  const HINT = { pen: 'Hold still at the end of a line, circle or box to make it a clean shape.', shape: 'Tap a shape that you drew to move it, reshape it by its handles or change its color.', eraser: 'Pictures and figures stay. To delete one, tap it with Select marks.' }, seen = {};
  try { Object.assign(seen, JSON.parse(localStorage.getItem('mae5020-tips'))); } catch (e) { /* none */ }
  function hintOf(t, fresh) {          // each hint is shown the first three times that the tool is taken up
    if (!HINT[t] || (fresh ? seen[t] >= 3 : seen[t] > 3)) return []; if (fresh) { seen[t] = (seen[t] || 0) + 1; try { localStorage.setItem('mae5020-tips', JSON.stringify(seen)); } catch (e) { /* none */ } } const p = document.createElement('p'); p.className = 'note'; p.textContent = HINT[t]; return [p];
  }
  function lookPop(fresh) {
    const t = Ink.state.tool, s = Ink.state[t], set = o => Ink.look(t, o), l = []; if (!s) return;
    if (t === 'shape') { l.push(row('Shape', Ink.KINDS.map(k => choice(drawn(k), NAMES[k], s.k === k, () => set({ k }))))); if (!Ink.OPEN.includes(s.k)) l.push(inside(s.f, f => set({ f }))); l.push(null); }
    if (t === 'eraser') l.push(row('Erases', [['whole', 'Whole marks'], ['part', 'Only what it touches']].map(([m, n]) => choice(n, n, s.m === m, () => set({ m }), 'text'))));
    if (s.c) l.push(colors(t, s.c, c => set({ c }))); if (s.w != null && (t !== 'eraser' || s.m === 'part')) l.push(thick(t, s.w, w => set({ w }))); if (s.d != null) l.push(styles(s.d, d => set({ d })));
    if (t === 'eraser') l.push(row('Page', [choice(`Erase this ${view === 'slides' ? 'slide' : 'page'}`, `Erase my marks on this ${view === 'slides' ? 'slide' : 'page'}`, null, () => wipe([here()]), 'text')]));
    pop('look', [...lines(l), ...hintOf(t, fresh === true)], 'opts strip', $(Object.keys(TOOL).find(i => TOOL[i] === t)));
  }
  /* the panel of a selection stands where it covers the least of what is picked, and no handle if there is room */
  function clear() {
    const f = document.querySelector('.marks.sel rect'), p = $('pop'); if (!f) return; const a = f.getBoundingClientRect(), grips = [...document.querySelectorAll('.marks.sel .grip')].map(e => e.getBoundingClientRect()), span = (l, r, t, b, q) => Math.max(0, Math.min(r, q.right) - Math.max(l, q.left)) * Math.max(0, Math.min(b, q.bottom) - Math.max(t, q.top));
    const low = p.getBoundingClientRect(); p.classList.add('away'); const high = p.getBoundingClientRect(), least = dock === 'l' ? low.left : 8, most = dock === 'r' ? low.left : innerWidth - 8 - low.width; let best = null;
    for (const [away, r] of [[false, low], [true, high]]) for (const x of [r.left, least, most]) { const cost = span(x, x + r.width, r.top, r.bottom, a) + 1e5 * grips.filter(g => span(x - 4, x + r.width + 4, r.top - 4, r.bottom + 4, g) > 0).length; if (!best || cost < best.cost - 1) best = { cost, away, x, moved: x !== r.left }; }
    p.classList.toggle('away', best.away); if (best.moved) { p.style.left = best.x + 'px'; p.style.right = 'auto'; p.style.transform = 'none'; }
  }
  function selPop() {
    const l = Ink.picked().map(q => q[1]), inks = l.filter(m => m.t !== 'im'), t = l.every(m => m.t === 'hl') ? 'hl' : 'pen', only = k => inks.length && inks.every(m => m.t === k), own = m => (m.t === 'fig' ? (m.l || {}).c : m.c), c = inks.length && inks.every(m => own(m) === own(inks[0])) ? own(inks[0]) : null, one = l.length === 1 ? l[0] : null, act = (n, f) => choice(n, n, null, f, 'text'), pic = (i, n, f) => choice(icon(i), n, null, f);
    const shut = l.filter(Ink.closed), rows = [row('Marks', [pic('twice', 'Duplicate', Ink.repeat), pic('copy', 'Copy', () => { Ink.copy(); say('Copied. Tap an empty spot of any page or slide to paste.'); }), pic('cut', 'Cut', () => { Ink.copy(); Ink.remove(); }), pic('bin', 'Delete', Ink.remove), pic('shut', 'Done', Ink.none)])], more = [];
    if (one && one.t === 'fig') more.push(act('Change values', () => { Ink.none(); Insert.tune(one); })); if (one && one.t === 'eq') more.push(act('Edit equation', () => Insert.equation(one)));
    if (l.some(m => m.t === 'fig')) more.push(act('Take apart', Ink.apart)); if (l.length > 1 && !(l[0].g && l.every(m => m.g === l[0].g))) more.push(act('Group', () => Ink.group(true))); if (l.some(m => m.g)) more.push(act('Ungroup', () => Ink.group(false))); if (more.length) rows.push(row(one && one.t === 'fig' ? 'Figure' : one && one.t === 'eq' ? 'Equation' : 'Together', more));
    if (inks.length) { rows.push(null, colors(t, c, c => Ink.restyle({ c })), thick(only('tx') || only('eq') ? 'tx' : t, null, w => Ink.restyle({ w }))); if (l.some(m => m.t === 'pen' || m.t === 'fig')) rows.push(styles(null, d => Ink.restyle({ d }))); } if (shut.length) rows.push(inside(shut.every(m => m.f) ? true : shut.some(m => m.f) ? null : false, f => Ink.restyle({ f })));
    pop('sel', lines(rows), 'opts strip'); clear();
  }
  function spotPop() { const s = Ink.state.spot, act = (n, f) => choice(n, n, null, f, 'text'); pop('spot', [row('Here', [act('Paste', () => pasteAt(s)), ...(s.P.marks.length ? [act('Select all', () => Ink.all(s.P))] : [])])], 'opts'); }
  // the number in the toolbar: a tap on it shows all slides, or asks for the number of another page of the notes
  $('pos').onclick = () => {
    if (view === 'slides') { overview(true); return; }
    if (!$('pop').hidden && $('pop').dataset.k === 'go') { $('pop').hidden = true; return; } const f = document.createElement('form'), t = document.createElement('label'), i = document.createElement('input'), b = button('Go', null); t.textContent = 'Go to page'; Object.assign(i, { type: 'number', min: 1, max: notes.length, value: notes.indexOf(here()) + 1, inputMode: 'numeric' }); t.append(i); b.type = 'submit'; f.className = 'goto'; f.append(t, b);
    f.onsubmit = e => { e.preventDefault(); const n = Math.round(+i.value); $('pop').hidden = true; if (n >= 1) go(notes[min(notes.length, n) - 1].id); $('pos').focus(); }; i.onkeydown = e => { if (e.key === 'Escape') { $('pop').hidden = true; $('pos').focus(); } }; pop('go', [f], 'opts', $('pos')); i.focus(); i.select();
  };
  // the slide on the whole screen, without the bar at the top; where the browser has no full screen, the bar goes all the same
  function setFull(on = !body.classList.contains('full')) {
    if (on === body.classList.contains('full')) return; body.classList.toggle('full', on); $('bFull').setAttribute('aria-pressed', on); $('pop').hidden = true; const ask = on ? root.requestFullscreen : document.fullscreenElement && document.exitFullscreen; if (ask) Promise.resolve(ask.call(on ? root : document)).catch(() => {}); setDock();
  }
  $('bFull').onclick = () => setFull(); document.addEventListener('fullscreenchange', () => { if (!document.fullscreenElement) setFull(false); else setDock(); });
  const all = l => l.map(s => Ink.pages.get(s.id)).filter(P => P.marks.length).map(P => [P.key, []]), wipe = l => { const c = all(l); if (c.length) Ink.change(c); say(c.length ? 'Marks erased.' : 'There are no marks here.', c.length ? ['Undo', Ink.undo, 1] : null); };
  // all marks of a section are many hours of work: say how many there are, and offer the backup first
  const wipeAll = () => { const l = all(sheets), n = l.reduce((s, [k]) => s + Ink.pages.get(k).marks.length, 0); if (!n) { wipe(sheets); return; } const d = document.createElement('div'), p = document.createElement('p'), a = document.createElement('p'), erase = button('Erase', () => { dlg.close(); wipe(sheets); }), keep = button('Back up first', () => { backup(); erase.focus(); }), no = button('Cancel', () => dlg.close()); p.textContent = `This erases ${n} ${n === 1 ? 'mark' : 'marks'} on ${l.length} ${l.length === 1 ? 'page' : 'pages'} of the notes and slides. You can undo it only until you close or reload the page. Typed answers stay.`; a.className = 'acts'; a.append(keep, erase, no); d.append(p, a); show('Erase all your marks in this section?', d); no.focus(); };
  $('bMore').onclick = () => {
    if (!$('pop').hidden && $('pop').dataset.k === 'more') { $('pop').hidden = true; return; } const run = f => () => { $('pop').hidden = true; f(); }, w = view === 'slides' ? 'slide' : 'page';
    pop('more', [...(view === 'slides' ? [button('Show all slides', run(() => overview(true)))] : []), button('Save notes as PDF', run(() => savePdf('notes'))), ...(slides.length ? [button('Save slides as PDF', run(() => savePdf('slides')))] : []), ...(practice().length ? [button('Save practice pages to hand in', run(handIn))] : []), button('Back up my work to a file', run(backup)), button('Open a backup', run(() => $('file').click())), button('Hide the toolbox', run(() => setTools(false))), ...(narrow() ? [] : [
      button(`Add an empty ${w} after this one`, run(() => addPage())), ...(here().own ? [button(`Remove this ${w}`, run(() => dropPage(here())))] : []),
      ...(Ink.state.pencil ? [button(Ink.state.finger ? 'Finger: writes. Change to scroll' : 'Finger: scrolls. Change to write', run(() => Ink.finger(!Ink.state.finger)))] : []),
      button(`Erase my marks on this ${w}`, run(() => wipe([here()]))), button('Erase all my marks in this section', run(wipeAll))])], 'list', $('bMore'));
  };

  /* ---------- the reader's own empty pages and slides: { id, after }, kept with the marks ---------- */
  // t = when it was added or moved, gone = when it was removed; a removed page stays in the list, so that another tab does not bring it back
  const gone = new Map(), list = v => (Array.isArray(v) ? v : []).filter(o => o && o.id), last = o => max(+o.t || 0, +o.gone || 0), own = () => sheets.filter(s => s.own).map(({ id, after, t }) => ({ id, after, t })), keepOwn = () => Ink.keep('+pages', [...own(), ...gone.values()]);
  Ink.merges['+pages'] = (a, b) => { const o = new Map(list(a).map(q => [q.id, q])); list(b).forEach(q => { if (!o.has(q.id) || last(q) >= last(o.get(q.id))) o.set(q.id, q); }); return [...o.values()]; };
  function insertAll(l) {              // a page can stand after another page of the reader, or after one that was removed
    l = list(l); l.filter(o => o.gone && !sheets.some(s => s.id === o.id)).forEach(o => gone.set(o.id, o)); const by = new Map(l.map(o => [o.id, o])), place = (o, n = 0) => { const q = by.get(o.after); return q && q.gone && n < 50 ? place(q, n + 1) : o.after; };
    let wait = l.filter(o => !o.gone), out = [], n; do { n = wait.length; wait = wait.filter(o => { const s = insert({ id: String(o.id), after: String(place(o)), t: o.t }); if (s) out.push(s); return !s && !sheets.some(x => x.id === o.id); }); } while (wait.length && wait.length < n); return out;
  }
  function insert({ id, after, t }) {
    const a = sheets.find(s => s.id === after); if (!a || sheets.some(s => s.id === id) || !/^x-[a-z0-9]{4,20}$/.test(id)) return null; const el = document.createElement('div'), p = document.createElement('section'), { slide, w, h } = a, lab = document.createElement('span');
    el.className = 'sheet'; p.className = (slide ? 'slide' : 'page') + ' own'; p.id = id; p.setAttribute('aria-label', slide ? 'My slide' : 'My page'); lab.className = 'lab'; lab.textContent = slide ? 'My slide' : 'My page'; p.append(lab); el.append(p); a.el.after(el);
    const s = { el, p, id, slide, w, h, after, t: +t || 0, own: true }, l = slide ? slides : notes; sheets.push(s); l.splice(l.indexOf(a) + 1, 0, s); Ink.attach(p, id, w, h); return s;
  }
  const renew = () => { if (view === 'notes') layout(); else Ink.link([]); };
  async function addPage(o) { const s = insert(o || { id: 'x-' + Date.now().toString(36) + Math.random().toString(36).slice(2, 5), after: here().id, t: Date.now() }); if (!s) return; s.t = Date.now(); gone.delete(s.id); keepOwn(); await Ink.load(Ink.pages.get(s.id)); renew(); go(s.id, true); tools(); }
  function dropPage(s) {
    const { id, after } = s, l = s.slide ? slides : notes, i = l.indexOf(s); sheets.filter(x => x.after === id).forEach(x => { x.after = after; x.t = Date.now(); }); gone.set(id, { id, after, gone: Date.now() }); sheets.splice(sheets.indexOf(s), 1); l.splice(i, 1); Ink.detach(id); s.el.remove(); keepOwn(); if (s.slide) at = max(0, i - 1); renew(); go(after, true); tools();
    say(s.slide ? 'Slide removed.' : 'Page removed.', ['Undo', () => addPage({ id, after }), 1]);
  }

  /* ---------- appearance: look.js has the panel, a section adds the layout of its notes ---------- */
  Look.on.open = () => { $('lookFlow').hidden = view === 'slides' || narrow(); $('pop').hidden = true; };
  Look.on.layout = change => { const s = here(); change(); layout(); go(s.id, true); };

  /* ---------- PDF and backup ---------- */
  // marks of the page above or below that reach into page P in the continuous notes, in the units of P and tied to its blocks; far = how much of the mark is here
  const guests = P => [P.prev, P.next].filter(Boolean).flatMap(Q => { const dy = Ink.offset(Q, P), h = Ink.tall(P); return Q.marks.filter(m => m.t !== 'tx').map(m => { const b = Ink.boxOf(m), y0 = b[1] + dy, y1 = b[3] + dy, part = (min(y1, h) - max(y0, 0)) / (y1 - y0 || 1); if (part <= 0) return null; const k = Ink.near(P, [(b[0] + b[2]) / 2, max(0, min(h, (y0 + y1) / 2))]); return { from: Q.key, part, m: { ...m, p: m.p.map(q => [q[0], q[1] + dy, ...q.slice(2)]), b: k ? k.dataset.b : '', y: k ? Ink.topOf(P, k) : 0 } }; }).filter(Boolean); });
  function jobs(l) {                   // positions are taken from the page as it is on the screen, in its own units
    return l.map(s => {
      const r = s.p.getBoundingClientRect(), z = r.width / s.w, box = e => { const q = e.getBoundingClientRect(); return { x: (q.left - r.left) / z, y: (q.top - r.top) / z, w: q.width / z, h: q.height / z }; }, block = e => { const b = e.closest('[data-b]'); return { b: b.dataset.b, y: box(b).y }; };
      const P = Ink.pages.get(s.id);
      return { key: s.id, own: s.own, marks: P.marks, tall: Ink.tall(P), guests: guests(P),
        figs: figs.filter(F => s.p.contains(F.el) && changed(F)).map(F => { const q = box(F.svg), V = F.svg.viewBox.baseVal, k = min(q.w / V.width, q.h / V.height), w = V.width * k, h = V.height * k, b = block(F.el); return { svg: F.svg, b: b.b, x: q.x + (q.w - w) / 2, dy: q.y + (q.h - h) / 2 - b.y, w, h }; }),
        fields: fields.filter(i => s.p.contains(i) && i.value.trim()).map(i => { const q = box(i), b = block(i); return { text: i.value.trim().replace(/[−–]/g, '-').replace(/[⁻⁰¹²³⁴-⁹]+/g, m => '^' + [...m].map(c => (c === '⁻' ? '-' : '⁰¹²³⁴⁵⁶⁷⁸⁹'.indexOf(c))).join('')).replace(/[^\x20-\x7e\xa1-\xff]/g, ' '), b: b.b, dy: q.y + q.h / 2 - b.y, x: q.x + 8, size: 16 }; }) };
    });
  }
  // The pages with practice problems, each with the pages that the reader added after it. They can be saved alone, with a name on each page. The name is not stored.
  const practice = () => { const l = []; notes.forEach(s => { if (s.p.querySelector('.prob')) l.push({ s, n: [...s.p.querySelectorAll('.prob')].map(e => e.dataset.n), ids: [s.id] }); else if (s.own && l.length && l[l.length - 1].ids.includes(s.after)) l[l.length - 1].ids.push(s.id); }); return l; };
  function handIn() {
    const d = document.createElement('form'), field = document.createElement('label'), who = document.createElement('input'), set = document.createElement('fieldset'), leg = document.createElement('legend'), note = document.createElement('p'), acts = document.createElement('p'), save = document.createElement('button'), l = practice();
    d.className = 'handin'; field.textContent = 'Name'; who.type = 'text'; who.maxLength = 80; who.autocomplete = 'name'; field.append(who); leg.textContent = 'Problems'; set.append(leg);
    const boxes = l.map(q => { const a = document.createElement('label'), c = document.createElement('input'); c.type = 'checkbox'; c.checked = true; c.onchange = () => { save.disabled = !boxes.some(b => b.checked); }; a.append(c, `${q.n.join(' and ')}${q.ids.length > 1 ? ', with your own pages' : ''}`); set.append(a); return c; });
    note.textContent = 'The PDF has these pages with your answers and everything that you wrote on them. Your name and today’s date stand at the top of each page. The name is not stored and not sent to anyone.';
    save.type = 'submit'; save.className = 'btn'; save.textContent = 'Save as PDF'; acts.className = 'acts'; acts.append(save, button('Cancel', () => dlg.close())); d.append(field, set, note, acts);
    d.onsubmit = e => { e.preventDefault(); const only = l.filter((q, i) => boxes[i].checked).flatMap(q => q.ids); if (!only.length) return; dlg.close(); savePdf('notes', { only, name: who.value.trim(), day: new Date().toLocaleDateString('en-US', { year: 'numeric', month: 'long', day: 'numeric' }) }); };
    show('Practice pages to hand in', d); who.focus();
  }
  async function savePdf(which, part) {
    say('Making the PDF …', ['Hide', () => {}]);
    try {
      if (narrow()) { hand(await onDesk(which, part), `${DATA.slug}-${part ? 'practice' : which}.pdf`, 'The PDF is ready.'); return; }
      const { blob, name } = await make(which, part); hand(blob, name, 'The PDF is ready.');
    } catch (e) { console.error(e); say(e.message || 'The PDF could not be made.'); }
  }
  // On a phone the notes are laid out anew, so nothing is where it is in the PDF. The same section in a wide frame out of sight has every answer, figure and mark in its place.
  async function onDesk(which, part) {
    await Ink.flush(); const f = document.createElement('iframe'); f.title = 'PDF'; f.setAttribute('aria-hidden', 'true'); f.tabIndex = -1; f.style.cssText = 'position:fixed;left:-3000px;top:0;width:1100px;height:900px;border:0;visibility:hidden';
    try {
      f.src = location.pathname + location.search; document.body.append(f); await new Promise((ok, no) => { f.onload = ok; f.onerror = no; setTimeout(() => no(new Error('The PDF could not be made. Check the connection and try again.')), 60000); });
      const R = f.contentWindow.Reader; await R.ready; R.setValues(values()); await new Promise(ok => setTimeout(ok, 60)); const { blob } = await R.make(which, part); return new Blob([await blob.arrayBuffer()], { type: 'application/pdf' });
    } finally { f.remove(); }
  }
  async function make(which, part) {
      const other = which !== view, l = which === 'slides' ? slides : notes, back = here().id;
      let pages; { if (other) setView(which); l.forEach(s => s.el.classList.add('on')); fit(); Ink.settle(); pages = jobs(l); if (which === 'slides') slides.forEach((s, i) => s.el.classList.toggle('on', i === at)); if (other) go(back); fit(); }
      const blob = await Export.make({ pdf: DATA.pdf[which], map: DATA.map, lib: DATA.lib, pages, unit: l[0].w, title: `${DATA.title}: ${which}`, design: look.pdf ? look.lines : null, part }), name = `${DATA.slug}-${part ? 'practice' : which}.pdf`; return { blob, name };
  }
  async function hand(blob, name, text) { $('toast').hidden = true; if (!await Export.deliver(blob, name)) say(text, ['Save it', () => hand(blob, name, text)]); }
  const backup = () => { const marks = {}; Ink.pages.forEach(P => { if (P.marks.length) marks[P.key] = P.marks; }); const v = values(), done = Progress.of(DATA.slug); if (!Object.keys(marks).length && !own().length && !Object.keys(v.figs).length && !Object.keys(v.answers).length && !done.p.length && !done.done) { say('There is nothing to back up in this section yet.'); return; } hand(new Blob([JSON.stringify({ app: 'mae5020', version: 1, section: DATA.slug, marks, pages: own(), values: v, progress: done })], { type: 'application/json' }), `${DATA.slug}-backup.json`, 'The backup is ready.'); };
  $('file').onchange = async () => {
    const f = $('file').files[0]; $('file').value = ''; if (!f) return; let v; try { v = JSON.parse(await f.text()); } catch (e) { v = null; }
    if (!v || v.app !== 'mae5020' || !v.marks) { say('This file is not a backup of this site, or it is damaged. Nothing was changed.'); return; } if (v.section !== DATA.slug) { say('This backup belongs to another section. Nothing was changed.'); return; }
    let marks; try { marks = Object.fromEntries(Object.entries(plain(v.marks)).map(([k, l]) => [k, Ink.clean(l)])); } catch (e) { say('This backup is damaged. Nothing was changed.'); return; }
    // a page gets the marks of the file that it does not have yet, so nothing written since is lost
    const pages = insertAll(list(v.pages).map(o => ({ id: o.id, after: o.after, t: Date.now() }))); if (pages.length) { pages.forEach(s => gone.delete(s.id)); keepOwn(); for (const s of pages) await Ink.load(Ink.pages.get(s.id)); renew(); }
    const l = []; let n = 0; Ink.pages.forEach(P => { const have = new Set(P.marks.map(m => m.i)), add = (marks[P.key] || []).filter(m => !have.has(m.i)); n += add.length; if (add.length) l.push([P.key, [...P.marks, ...add]]); }); if (l.length) { Ink.change(l); Ink.settle(); }
    const o = plain(v.progress); (Array.isArray(o.p) ? o.p : []).filter(k => document.querySelector(`.prob[data-n="${+k}"]`)).forEach(k => Progress.solve(DATA.slug, +k)); if (o.done === true && !Progress.of(DATA.slug).done) { Progress.finish(DATA.slug, true); paintDone(); }
    // answers and figures: what is empty here is filled, what differs is the reader's choice
    const theirs = plain(v.values), some = (k, w) => (k ? `${k} ${w}${k > 1 ? 's' : ''}` : ''), fill = [], differ = [];
    fields.forEach(i => { const x = text(plain(theirs.answers)[i.id]); if (x && x !== i.value) (i.value ? differ : fill).push({ name: `Problem ${i.closest('.prob').dataset.n}`, now: i.value, x, k: i.id, kind: 'answers' }); });
    figs.forEach(F => { const x = plain(plain(theirs.figs)[F.key]); if (F.set && F.fits(x)) (changed(F) ? differ : fill).push({ name: 'Figure', now: F.says(F.S), x: F.says(x), k: F.key, kind: 'figs', v: x }); });
    const put = l => { const t = Date.now(), w = { t, figs: {}, answers: {}, at: {} }; l.forEach(q => { w.at[q.k] = max(t, (at_[q.k] || 0) + 1); w[q.kind][q.k] = q.v || q.x; }); setValues(w); Ink.keep('+values', values()); }, end = more => { const w = [some(n, 'mark'), some(pages.length, 'page'), some(more.filter(q => q.kind === 'answers').length, 'answer'), some(more.filter(q => q.kind === 'figs').length, 'figure')].filter(Boolean); say(w.length ? `Added from the backup: ${w.join(', ')}.` : 'Nothing was added. Your work here stays as it is.'); };
    if (fill.length) put(fill); if (!differ.length) { end(fill); return; }
    const d = document.createElement('div'), p = document.createElement('p'), u = document.createElement('ul'); d.className = 'in'; p.textContent = 'Some of your answers or figures here differ from this backup. Which ones do you want?'; differ.forEach(q => { const e = document.createElement('li'); e.textContent = `${q.name}: now ${q.now}, in the backup ${q.x}`; u.append(e); });
    const mine = button('Keep what is here now', () => { dlg.close(); end(fill); }), other = button('Take those of the backup', () => { dlg.close(); put(differ); end([...fill, ...differ]); }); mine.id = 'bMine'; other.id = 'bTheirs'; d.append(p, u, mine, ' ', other); show('Open a backup', d); mine.focus();
  };

  /* ---------- start ---------- */
  sheets.forEach(s => Ink.attach(s.p, s.id, s.w, s.h)); setDock(); layout(); setView('notes'); if (slides.length) slides[0].el.classList.add('on');
  const first = location.hash;
  if (!go(slides.length && location.hash.slice(1) === 'slides' ? slides[0].id : location.hash.slice(1), false)) mark(); tools();
  addEventListener('beforeprint', () => { $('notes').hidden = view !== 'notes'; $('slides').hidden = view !== 'slides'; });
  // undo goes to the page it changed only when that page is not on the screen
  const inView = k => { const s = sheets.find(x => x.id === k), r = s && s.p.getBoundingClientRect(); return !s || (r.height > 0 && r.bottom > 120 && r.top < innerHeight - 120); };
  // another tab of this section has kept something: answers and figures are taken over at once, new pages when nobody is writing
  async function fromTab(key) {
    if (key === '+values') { setValues(Ink.extras[key]); return; } if (Ink.busy()) { setTimeout(() => fromTab(key), 1500); return; } const s = here(), y = s.el.getBoundingClientRect().top, l = insertAll(Ink.extras[key]); if (!l.length) return;
    for (const q of l) await Ink.load(Ink.pages.get(q.id)); if (view === 'slides') at = slides.indexOf(s); renew(); if (view === 'notes') scrollBy(0, s.el.getBoundingClientRect().top - y); Ink.settle(); tools();
  }
  Phone.fit(); document.fonts.ready.then(() => Phone.fit(true));      // the widths of the labels change with the fonts
  const ready = Ink.start(DATA.slug, ['+values', '+pages'], (what, key) => { if (what === 'extra') { fromTab(key); return; } if (what === 'full') say('Your last work could not be saved on this device. Back it up to a file from the ••• menu.'); if (what === 'page' && key && !inView(key)) go(key, true); tools(); if (what === 'flip') say(Ink.state.tool === 'eraser' ? 'Eraser. Tap twice to go back.' : 'Back to writing.'); }, () => { if (insertAll(Ink.extras['+pages']).length) layout(); if (location.hash.startsWith('#x-')) go(location.hash.slice(1), false); }).then(() => { setValues(Ink.extras['+values']); return document.fonts ? document.fonts.ready : null; }).then(() => { layout(); Ink.settle(); tools(); });
  // in a narrow window the notes reflow and the marks cannot be shown: say that they are still there
  let told = false; const hidden = () => { if (told || !narrow()) return; const n = [...Ink.pages.values()].reduce((s, P) => s + P.marks.length, 0); if (!n) return; told = true; say(`Your ${n === 1 ? 'mark is' : n + ' marks are'} kept, but not shown in a window this narrow. A wider window or a tablet shows ${n === 1 ? 'it' : 'them'}.`, ['Back up', backup]); };
  ready.then(() => { if (/^#p\d+$/.test(first)) go(first.slice(1), true); hidden(); }); addEventListener('resize', () => { clearTimeout(hidden.t); hidden.t = setTimeout(hidden, 400); });
  window.Reader = { ready, setValues, make, go, jobs, figs, notes, slides, savePdf, here, addPage, dropPage, setLook: Look.set, layout, setDock };      // for the checks in tools/
})();

/* Questions with a few choices and a reply to each of them. A wrong choice says why, and the reader can choose again.
   The answers of the starting check (the questions in a .qset) are kept in this browser; those of the other questions are not. */
(() => {
  const KEY = 'mae5020-check', all = [...document.querySelectorAll('.quiz')], sets = [...document.querySelectorAll('.qset')]; let kept = {};
  if (sets.length) try { kept = JSON.parse(localStorage.getItem(KEY)) || {}; } catch (e) { /* none */ }
  const keep = () => { try { localStorage.setItem(KEY, JSON.stringify(kept)); } catch (e) { /* private window: the answers stay until the page is closed */ } };
  const el = (tag, text, more) => Object.assign(document.createElement(tag), { textContent: text }, more);
  all.forEach(q => {
    const l = [...q.querySelectorAll('button')], out = q.querySelector('.rep'), set = q.closest('.qset'), id = set && q.dataset.b;
    if (set) { const b = el('button', 'I do not know', { type: 'button' }), t = document.createElement('template'); b.setAttribute('aria-pressed', 'false'); b.dataset.pass = ''; t.content.append('This is useful to know. The module of this part explains it. Choose an answer now, if you like, and read the reply.'); q.querySelector('.picks').append(b, t); l.push(b); }
    const show = i => {
      const b = l[i], right = b.dataset.right != null, w = el('b', right ? 'Right. ' : b.dataset.pass != null ? 'Noted. ' : 'Not quite. ');
      l.forEach(o => { o.setAttribute('aria-pressed', o === b); }); if (b.dataset.pass == null) b.classList.add(right ? 'ok' : 'no'); out.replaceChildren(w, b.nextElementSibling.content.cloneNode(true));
    };
    l.forEach((b, i) => { b.onclick = () => { if (!q.dataset.first) q.dataset.first = b.dataset.right != null ? 'yes' : 'no'; show(i); out.scrollIntoView({ block: 'nearest' }); if (set) { kept[id] = [q.dataset.first, i]; keep(); score(set); plan(); } }; });
    const was = id && kept[id]; if (Array.isArray(was) && l[was[1]]) { q.dataset.first = was[0] === 'yes' ? 'yes' : 'no'; show(was[1]); }
  });
  // the first choice of each question counts, and the line below a part says whether to repeat it
  const link = set => el('a', set.dataset.page, { className: 'inl', href: set.dataset.to });
  function count(set) { const l = [...set.querySelectorAll('.quiz')]; return { of: l.length, done: l.filter(q => q.dataset.first).length, good: l.filter(q => q.dataset.first === 'yes').length }; }
  function score(set) {
    const c = count(set), out = set.querySelector('.score'); if (!c.done) return; if (c.done < c.of) { out.textContent = `${c.done} of ${c.of} answered.`; return; }
    out.replaceChildren(el('b', `${set.dataset.title}: ${c.good} of ${c.of} at the first try. `), c.good >= c.of - 1 ? 'You can skip this module, or use it to look things up: ' : 'Work through this module: ', link(set), '.');
  }
  // the plan: the modules to repeat, in the order in which the course needs them
  const WHEN = { Python: 'this week, before homework 1', Statistics: 'before homework 2', 'Linear algebra': 'before Monday of week 3', Calculus: 'before Monday of week 3' };
  function plan() {
    const box = document.getElementById('plan'); if (!box) return; const l = sets.map(set => ({ set, ...count(set) })), open = l.filter(x => x.done < x.of); if (!l.some(x => x.done)) return;
    const weak = Object.keys(WHEN).map(k => l.find(x => x.set.dataset.title === k)).filter(x => x && x.done === x.of && x.good < x.of - 1), p = el('p', ''), again = el('button', 'Clear my answers', { type: 'button', className: 'btn' }), kids = [p];
    p.append(el('b', open.length ? 'Your plan so far. ' : 'Your plan. '), open.length ? `Not finished yet: ${open.map(x => x.set.dataset.title).join(', ')}. ` : '', weak.length ? `Repeat ${weak.length === 1 ? 'one module' : weak.length + ' modules'}, about one to two hours each:` : open.length ? '' : 'You need no module. Go on with the sections of week 1.');
    if (weak.length) { const ol = document.createElement('ol'); weak.forEach(x => { const li = document.createElement('li'); li.append(link(x.set), ', ' + WHEN[x.set.dataset.title]); ol.append(li); }); kids.push(ol); }
    again.onclick = () => { if (!confirm('Clear all answers of this check?')) return; kept = {}; try { localStorage.removeItem(KEY); } catch (e) { /* none */ } location.reload(); };
    box.replaceChildren(...kids, again);
  }
  sets.forEach(score); plan();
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
