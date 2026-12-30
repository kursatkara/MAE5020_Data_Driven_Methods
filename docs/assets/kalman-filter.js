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

/* Figures of the section on the Kalman filter. Uses fig.js (FIG), numerics.js (NU), attitude.js (ATT: a motion sensor that is moved by hand, measured) and kalman.js (KAL: the filter).
   The motion sensor is measured, the airplane that climbs and the curves of the gain are made up. */
(() => {
  const { f, line, area, poly, text, dot, frame, arrow, add } = FIG, { sin, cos, PI, sqrt, exp, max, min, abs, round, atan2 } = Math, L = (a, b, n = 200) => Array.from({ length: n + 1 }, (_, i) => a + (b - a) * i / n), hold = g => { let v = null; return () => v || (v = g()); }, mid = { at: 'middle' }, S = { cls: 'state' }, name = (p, s, c, at = 'start') => text(p, s, { c, at, halo: true });
  const H = ATT.dt, FROM = 8, every = (l, m, a = 0, b = 1e9) => { const o = []; for (let k = 0; k < l.length; k += m) { const t = (k + 1) * H; if (t >= a && t <= b) o.push([t, l[k]]); } return o; };
  const kept = {}, run = (o = {}, which = 'hand') => { const k = which + JSON.stringify(o); return kept[k] || (kept[k] = KAL.angle(ATT[which], o)); };
  const GOOD = {}, LAB = { r: 0.08, q: 0.006 }, NOB = { offset: false }, dead = hold(() => KAL.dead(ATT.hand));
  const band = (F, l, c) => { const lo = F.Y.bind(null), cut = v => v; return area([...l.map(([t, m, s]) => [F.X(t), lo(cut(m + 2 * s))]), ...l.slice().reverse().map(([t, m, s]) => [F.X(t), lo(cut(m - 2 * s))])], c, null); };

  /* ---------- the idea ---------- */
  add('up', { w: 704, h: 372, label: 'The roll angle of a small sensor that is carried by hand for 140 seconds. Above: the gyro alone drifts away from the true angle by 71 degrees. Below, 20 seconds of it: the angle from the accelerometer jumps by up to 15 degrees around the true curve, and the Kalman filter, which uses both, lies on the true curve.', draw() {
    const T = ATT.hand.true(), A = ATT.hand.acc(), K = run(GOOD), F = frame({ x0: 50, y0: 34, w: 636, h: 118, xmin: 0, xmax: 140, ymin: -20, ymax: 80, xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [0, 40, 80], xlab: 'time, s' }), G = frame({ x0: 50, y0: 218, w: 636, h: 112, xmin: 60, xmax: 80, ymin: -20, ymax: 20, xt: [60, 65, 70, 75, 80], yt: [-15, 0, 15], xlab: 'time, s' });
    return text([50, 18], 'roll angle, degrees', S) + F.svg + F.curve(every(dead(), 10), 'comp', 2.4) + F.curve(every(T, 5), 'exp', 1.8) + name([F.X(96), F.Y(62)], 'gyro alone', 'comp', 'end') + name([F.X(30), F.Y(-17)], 'cameras: the truth', 'exp') + text([50, 202], 'the same, 20 seconds', S) + G.svg + G.curve(every(A, 1, 60, 80), 'mach', 1.1) + G.curve(every(T, 2, 60, 80), 'exp', 4.4) + G.curve(every(K.x, 2, 60, 80), 'accent', 1.8) + text([686, 202], 'gray: accelerometer, blue: cameras, orange: filter', { at: 'end' }); } });

  /* ---------- two opinions ---------- */
  const bell = (m, s) => x => exp(-((x - m) ** 2) / 2 / s / s) / s / sqrt(2 * PI);
  add('fuse', { w: 704, h: 226, label: 'Three bell curves over the altitude. The forecast of 1000 meters with a standard deviation of 3 meters, the reading of 1006 meters with 4 meters, and between them their combination at 1002.2 meters, narrower than both.', draw() {
    const F = frame({ x0: 50, y0: 34, w: 636, h: 146, xmin: 988, xmax: 1020, ymin: 0, ymax: 0.19, xt: [990, 995, 1000, 1005, 1010, 1015, 1020], yt: [], xlab: 'altitude, m' }), c = (m, s, k, w) => F.curve(L(988, 1020, 300).map(x => [x, bell(m, s)(x)]), k, w);
    return text([50, 18], 'probability density', S) + F.svg + c(1000, 3, 'exp', 2.4) + c(1006, 4, 'mach', 2.4) + c(1002.16, 2.4, 'accent', 3) + name([F.X(996), F.Y(0.093)], 'forecast', 'exp', 'end') + name([F.X(1009.5), F.Y(0.078)], 'reading', 'mach') + name([F.X(1004.6), F.Y(0.14)], 'both together', 'accent'); } });

  /* ---------- the cycle ---------- */
  const CL = hold(() => { const N = NU.normal(12), n = 12, y = [], z = [100]; for (let k = 1; k <= n; k++) z.push(z[k - 1] + 5 + N()); const R = [null]; for (let k = 1; k <= n; k++) R.push(z[k] + sqrt(2) * N()); R[1] = 108; R[2] = 111; return { n, z, y: R, k: KAL.scalar({ x: 100, P: 7, Q: 1, R: 2 }, Array(n).fill(5), R.slice(1)) }; });
  add('saw', { w: 704, h: 240, label: 'An airplane climbs 5 meters each second. The variance of its estimated altitude rises by 1 in each forecast and falls with each reading, a sawtooth that settles after a few seconds between 2 and 1. On the right the gain falls from 0.8 to 0.5.', draw() {
    const { k, n } = CL(), F = frame({ x0: 50, y0: 34, w: 350, h: 154, xmin: 0, xmax: 10.4, ymin: 0, ymax: 9, xt: [0, 2, 4, 6, 8, 10], yt: [0, 2, 4, 6, 8], xlab: 'time, s' }), G = frame({ x0: 456, y0: 34, w: 230, h: 154, xmin: 0, xmax: 10, ymin: 0, ymax: 1, xt: [0, 2, 4, 6, 8, 10], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'time, s' }); let s = '', p = 7;
    k.slice(0, 10).forEach((q, i) => { s += arrow([F.X(i), F.Y(p)], [F.X(i + 1), F.Y(q.Pf)], 'exp', 2.2, 8) + arrow([F.X(i + 1), F.Y(q.Pf)], [F.X(i + 1), F.Y(q.P)], 'accent', 2.6, 8); p = q.P; });
    return text([50, 18], 'variance of the altitude, m²', S) + F.svg + s + name([F.X(2.4), F.Y(6.6)], 'blue: forecast, orange: reading', 'ink') + text([456, 18], 'gain K', S) + G.svg + G.curve(k.slice(0, 10).map((q, i) => [i + 1, q.K]), 'accent', 2) + k.slice(0, 10).map((q, i) => dot([G.X(i + 1), G.Y(q.K)], 'accent', 4)).join(''); } });

  /* ---------- the gain in the long run ---------- */
  add('gain', { w: 704, h: 236, label: 'Left: the gain in the long run against the ratio of the variances Q and R on a logarithmic axis. It is about 0.1 for a ratio of 0.01, 0.62 for a ratio of 1, and close to 1 for 100. Right: the weights of the last 15 readings for the gains 0.5 and 0.1. With 0.5 only the last few count, with 0.1 the weights fall slowly.', draw() {
    const F = frame({ x0: 50, y0: 34, w: 290, h: 150, xmin: -4, xmax: 2, ymin: 0, ymax: 1, xt: [-4, -3, -2, -1, 0, 1, 2], yt: [0, 0.5, 1], fx: v => ({ 0: '1', 1: '10', 2: '100', '-1': '0.1', '-2': '0.01', '-3': '0.001', '-4': '0.0001' }[v]), fy: v => f(v, 1), xlab: 'Q / R' }), G = frame({ x0: 400, y0: 34, w: 286, h: 150, xmin: -0.7, xmax: 14.7, ymin: 0, ymax: 0.55, xt: [0, 5, 10], yt: [0, 0.25, 0.5], fy: v => f(v, 2), xlab: 'age of the reading, steps' }), w = (K, c, d) => L(0, 14, 14).map(j => line([G.X(j) + d, G.Y(0)], [G.X(j) + d, G.Y(K * (1 - K) ** j)], c, 6)).join('');
    return text([50, 18], 'gain in the long run', S) + F.svg + F.curve(L(-4, 2).map(x => [x, KAL.steady(10 ** x, 1).gain]), 'accent', 2.8) + dot([F.X(Math.log10(0.5)), F.Y(0.5)], 'ink', 5) + name([F.X(Math.log10(0.5)) - 10, F.Y(0.5) - 6], 'example 3', 'ink', 'end') + text([400, 18], 'weight of a reading in the estimate', S) + G.svg + w(0.5, 'accent', -4) + w(0.1, 'exp', 4) + name([G.X(4), G.Y(0.36)], 'orange: K = 0.5', 'accent') + name([G.X(4), G.Y(0.28)], 'blue: K = 0.1', 'exp'); } });

  /* ---------- angle and offset ---------- */
  const ell = (m, P, k = 2) => { const [a, c, v] = P, t = atan2(2 * c, a - v) / 2, h = sqrt((a - v) ** 2 / 4 + c * c), p = sqrt(max(0, (a + v) / 2 + h)) * k, q = sqrt(max(0, (a + v) / 2 - h)) * k; return L(0, 2 * PI, 80).map(s => [m[0] + p * cos(s) * cos(t) - q * sin(s) * sin(t), m[1] + p * cos(s) * sin(t) + q * sin(s) * cos(t)]); };
  add('ellipse', { w: 704, h: 262, label: 'The uncertainty of the angle and of the offset as an ellipse. Before the reading it is wide and tilted: a larger offset goes with a smaller angle. The reading of the angle cuts it to a narrower ellipse and moves its center, in the angle and also in the offset, which was never measured.', draw() {
    const F = frame({ x0: 50, y0: 34, w: 636, h: 182, xmin: -6, xmax: 10, ymin: -3, ymax: 3, xt: [-4, 0, 4, 8], yt: [-2, 0, 2], xlab: 'angle θ, degrees' }), R = 6, P = [6, -1, 1], K = [P[0] / 12, P[1] / 12], y = 4, m = [K[0] * y, K[1] * y], U = [P[0] - K[0] * P[0], P[1] - K[0] * P[1], P[2] - K[1] * P[1]];
    return text([50, 18], 'offset b, degrees per second', S) + F.svg + line([F.X(y), F.Y(-3)], [F.X(y), F.Y(3)], 'mach', 2, '6 4') + name([F.X(y) + 8, F.Y(-2.6)], 'reading: 4°', 'mach') + F.curve(ell([0, 0], P), 'exp', 2.6) + F.curve(ell(m, U), 'accent', 3) + dot([F.X(0), F.Y(0)], 'exp', 5) + dot([F.X(m[0]), F.Y(m[1])], 'accent', 5) + arrow([F.X(0), F.Y(0)], [F.X(m[0]) - 5, F.Y(m[1]) - 1], 'ink', 1.8, 9) + name([F.X(-4.6), F.Y(1.9)], 'before', 'exp', 'end') + name([F.X(5.2), F.Y(1.1)], 'after', 'accent'); } });
  add('offset', { w: 704, h: 366, label: 'Above: the offset of the gyro as the filter finds it, with a band of two standard deviations. After about 20 seconds it is close to 0.5 degrees per second and stays there. Below: the error of the angle. A filter that does not know about the offset is wrong by about 7 degrees all the time. With the offset as a second state the error stays near zero.', draw() {
    const K = run(GOOD), N = run(NOB), T = ATT.hand.true(), F = frame({ x0: 50, y0: 34, w: 636, h: 118, xmin: 0, xmax: 140, ymin: -0.5, ymax: 1.5, xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'time, s' }), G = frame({ x0: 50, y0: 218, w: 636, h: 106, xmin: 0, xmax: 140, ymin: -2, ymax: 10, xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [0, 4, 8], xlab: 'time, s' }), b = []; for (let k = 20; k < K.t.length; k += 20) if (K.sb[k] < 0.5) b.push([K.t[k], K.b[k], min(K.sb[k], (1.5 - K.b[k]) / 2, (K.b[k] + 0.5) / 2)]); const e = o => o.x.map((x, k) => x - T[k]);
    return text([50, 18], 'offset of the gyro found by the filter, degrees per second', S) + band(F, b, 'line') + F.svg + line([F.X(0), F.Y(0.506)], [F.X(140), F.Y(0.506)], 'exp', 1.8, '6 4') + F.curve(b.map(q => [q[0], q[1]]), 'accent', 2.6) + name([F.X(139), F.Y(0.506) + 20], 'blue: from the cameras', 'exp', 'end') + text([50, 202], 'error of the angle, degrees', S) + G.svg + G.curve(every(e(N), 8), 'comp', 2) + G.curve(every(e(K), 8), 'accent', 2) + name([G.X(139), G.Y(4.6)], 'without the offset', 'comp', 'end') + name([G.X(139), G.Y(1.2)], 'with the offset', 'accent', 'end'); } });

  /* ---------- does it know? ---------- */
  add('honest', { w: 704, h: 238, label: 'The error of the filter over 60 seconds with its claimed band of two standard deviations. Left, with the noise of the sensors at rest: the claimed band is as thin as a line and the error is far outside. Right, with the scatter of the accelerometer during the motion: the band is about half a degree wide on each side and holds most of the error.', draw() {
    const T = ATT.hand.true(); return [LAB, GOOD].map((o, i) => { const K = run(o), F = frame({ x0: 50 + 346 * i, y0: 34, w: 290, h: 152, xmin: 40, xmax: 100, ymin: -2, ymax: 2, xt: [40, 60, 80, 100], yt: [-2, -1, 0, 1, 2], xlab: 'time, s' }), l = []; for (let k = 0; k < T.length; k += 6) if (K.t[k] >= 40 && K.t[k] <= 100) l.push([K.t[k], 0, K.s[k], K.x[k] - T[k]]);
      return text([50 + 346 * i, 18], i ? 'σ = 4°: error in degrees' : 'σ = 0.08°, as at rest: error in degrees', S) + F.svg + band(F, l, 'line') + F.curve(l.map(q => [q[0], 0]), i ? 'mach' : 'exp', 1.2) + F.curve(l.map(q => [q[0], q[3]]), i ? 'accent' : 'comp', 1.8); }).join(''); } });

  /* ---------- live ---------- */
  add('live', { w: 704, h: 340, label: 'The error of the filter on the measured record over the time with its claimed band, for a chosen noise of the accelerometer and of the gyro, with or without the offset as a state, and with a time without accelerometer.', specs: [{ k: 'r', label: 'σ of the accelerometer', unit: '°', min: -1, max: 1.5, step: 0.1, v: 0.6, show: v => f(10 ** v, v < 0 ? 2 : 1) }, { k: 'q', label: 'σ of the gyro in 1 s', unit: '°', min: -2.3, max: 0.5, step: 0.1, v: -1.3, show: v => f(10 ** v, v < -1 ? 3 : 2) }, { k: 'o', label: 'Offset as a state', unit: '', min: 0, max: 1, step: 1, v: 1, show: v => (v ? 'yes' : 'no') }, { k: 'g', label: 'Accelerometer off', unit: 's', min: 0, max: 80, step: 5, v: 0, dec: 0 }], draw(V) {
    const o = { r: +(10 ** V.r).toFixed(4), q: +(10 ** V.q).toFixed(5), offset: !!V.o, off: V.g ? [50, 50 + V.g] : null }, K = KAL.angle(ATT.hand, o), T = ATT.hand.true(), c = KAL.score(ATT.hand, K, FROM), most = K.x.reduce((m, x, k) => (K.t[k] > FROM ? max(m, abs(x - T[k])) : m), 0), up = [1, 2, 5, 10, 20, 50].find(u => u >= 0.95 * most) || 100, F = frame({ x0: 50, y0: 34, w: 636, h: 236, xmin: 0, xmax: 140, ymin: -up, ymax: up, xt: [0, 20, 40, 60, 80, 100, 120, 140], yt: [-up, 0, up], xlab: 'time, s' }), l = []; for (let k = 0; k < T.length; k += 8) l.push([K.t[k], 0, min(K.s[k], up / 2), K.x[k] - T[k]]);
    return text([50, 18], 'error of the angle in degrees, and the band that the filter claims', S) + F.svg + (V.g ? line([F.X(50), 40], [F.X(50 + V.g), 40], 'comp', 5) : '') + band(F, l, 'line') + F.curve(l.map(q => [q[0], q[3]]), c.share > 0.8 ? 'accent' : 'comp', 2) + (V.g ? name([F.X(50), 58], 'no accelerometer', 'comp') : '') + text([50, 326], `error ${f(c.rms, 2)}°, claimed ${f(c.claim, 2)}°`, { cls: 'state' }) + text([686, 326], `${f(100 * c.share, 0)}% of the time inside the band`, { at: 'end', cls: 'state' }); } });

  /* ---------- extension: the way back ---------- */
  const GAP = { off: [60, 120] };
  add('back', { w: 704, h: 268, label: 'The error of the angle while the accelerometer is off from 60 to 120 seconds. The band of the filter grows during the gap and shrinks at once when the readings return. After the way back the band is widest in the middle of the gap and much narrower.', draw() {
    const K = run({ ...GAP, back: true }), T = ATT.hand.true(); return [['x', 's', 'the filter: error in degrees', 'accent'], ['xs', 'ss', 'with the way back: error in degrees', 'exp']].map(([x, s, t, c], i) => { const F = frame({ x0: 50 + 346 * i, y0: 34, w: 290, h: 182, xmin: 40, xmax: 140, ymin: -2, ymax: 2, xt: [40, 60, 80, 100, 120, 140], yt: [-2, -1, 0, 1, 2], xlab: 'time, s' }), l = []; for (let k = 0; k < T.length; k += 8) if (K.t[k] >= 40) l.push([K.t[k], 0, min(1, K[s][k]), K[x][k] - T[k]]); return text([50 + 346 * i, 18], t, S) + F.svg + band(F, l, 'line') + line([F.X(60), F.Y(-1.9)], [F.X(120), F.Y(-1.9)], 'comp', 5) + name([F.X(90), F.Y(-1.9) - 8], 'no accelerometer', 'comp', 'middle') + F.curve(l.map(q => [q[0], q[3]]), c, 1.8); }).join(''); } });

  FIG.kf = { run, GOOD, LAB, NOB, GAP, CL, FROM, dead };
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
