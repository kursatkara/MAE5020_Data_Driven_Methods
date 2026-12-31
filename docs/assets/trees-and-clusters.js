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

/* Logistic regression and measures of error. Used by the section on logistic regression and its playground.
     LOGIT.ORINGS                    [joint temperature in deg F, 1 = thermal distress of an O-ring] of the 23 shuttle flights before Challenger with recovered boosters
     LOGIT.sigma(z)
     LOGIT.fit(X, y, { alpha })      Newton's method for the mean cross-entropy plus alpha/2 |w|^2 without the intercept. X without a column of ones.
                                     { w, b, loss, steps, cov, p(x), z(x) }; cov = covariance of (b, w) from the curvature, for alpha = 0
     LOGIT.loss(p, y)                mean cross-entropy
     LOGIT.count(p, y, t)            { TP, FN, FP, TN } for alarms at p >= t
     LOGIT.roc(p, y)                 { pts: [[false alarm rate, hit rate, threshold], ...], auc }
     LOGIT.gear(seed, n, share)      made-up hours of a gearbox: { X: [[vibration, temperature], ...], y }. Both classes are normal with the same scatter,
                                     so the logistic model is right for them. LOGIT.truth(share) = its exact { w, b } */
const LOGIT = (() => {
  const { exp, log, sqrt, max, min, abs } = Math, sigma = z => (z >= 0 ? 1 / (1 + exp(-z)) : exp(z) / (1 + exp(z))), soft = z => max(z, 0) + log(1 + exp(-abs(z)));
  const ORINGS = [[53, 1], [57, 1], [58, 1], [63, 1], [66, 0], [67, 0], [67, 0], [67, 0], [68, 0], [69, 0], [70, 1], [70, 0], [70, 1], [70, 0], [72, 0], [73, 0], [75, 0], [75, 1], [76, 0], [76, 0], [78, 0], [79, 0], [81, 0]];
  const solve = (A, b) => { const n = b.length, M = A.map((r, i) => [...r, b[i]]); for (let i = 0; i < n; i++) { let k = i; for (let j = i + 1; j < n; j++) if (abs(M[j][i]) > abs(M[k][i])) k = j; [M[i], M[k]] = [M[k], M[i]]; for (let j = 0; j < n; j++) if (j !== i) { const q = M[j][i] / M[i][i]; for (let c = i; c <= n; c++) M[j][c] -= q * M[i][c]; } } return M.map((r, i) => r[n] / r[i]); };
  const loss = (p, y) => -p.reduce((s, v, i) => s + (y[i] ? log(v) : log(1 - v)), 0) / p.length;
  function fit(X, y, { alpha = 0, steps = 50 } = {}) {
    const m = X.length, d = X[0].length, mu = X[0].map((_, j) => X.reduce((s, x) => s + x[j], 0) / m), sd = X[0].map((_, j) => sqrt(X.reduce((s, x) => s + (x[j] - mu[j]) ** 2, 0) / m)), Z = X.map(x => [1, ...x.map((v, j) => (v - mu[j]) / sd[j])]), pen = [0, ...sd.map(s => alpha / s ** 2)]; let q = new Array(d + 1).fill(0), n = 0, H;
    const zz = (c, z) => z.reduce((s, v, j) => s + v * c[j], 0), cost = c => Z.reduce((s, z, i) => { const t = zz(c, z); return s + soft(t) - y[i] * t; }, 0) / m + c.reduce((s, v, j) => s + pen[j] * v * v / 2, 0);
    for (; n < steps; n++) { const g = q.map((v, j) => pen[j] * v); H = q.map((_, j) => q.map((_, k) => (j === k ? pen[j] : 0))); Z.forEach((z, i) => { const p = sigma(zz(q, z)); for (let j = 0; j <= d; j++) { g[j] += (p - y[i]) * z[j] / m; for (let k = 0; k <= d; k++) H[j][k] += p * (1 - p) * z[j] * z[k] / m; } }); if (max(...g.map(abs)) < 1e-12) break; const s = solve(H, g); let h = 1; const e = cost(q); while (h > 1e-6 && cost(q.map((v, j) => v - h * s[j])) > e + 1e-14) h /= 2; q = q.map((v, j) => v - h * s[j]); if (max(...s.map(abs)) * h < 1e-13) { n++; break; } }
    const w = q.slice(1).map((v, j) => v / sd[j]), b = q[0] - w.reduce((s, v, j) => s + v * mu[j], 0), z = x => b + w.reduce((s, v, j) => s + v * x[j], 0), p = x => sigma(z(x));
    // covariance: inverse of the curvature of the sum, in the units of x
    const I = q.map((_, j) => solve(H, q.map((_, k) => +(j === k)))), T = q.map((_, j) => q.map((_, k) => (j === 0 ? (k === 0 ? 1 : -mu[k - 1] / sd[k - 1]) : (j === k ? 1 / sd[k - 1] : 0)))), cov = q.map((_, a) => q.map((_, c) => { let s = 0; for (let j = 0; j <= d; j++) for (let k = 0; k <= d; k++) s += T[a][j] * I[j][k] * T[c][k]; return s / m; }));
    return { w, b, z, p, steps: n, cov, loss: X.reduce((s, x, i) => { const t = z(x); return s + soft(t) - y[i] * t; }, 0) / m };
  }
  const count = (p, y, t) => { const c = { TP: 0, FN: 0, FP: 0, TN: 0 }; p.forEach((v, i) => c[v >= t ? (y[i] ? 'TP' : 'FP') : (y[i] ? 'FN' : 'TN')]++); return c; };
  function roc(p, y) { const o = p.map((v, i) => [v, y[i]]).sort((a, b) => b[0] - a[0]), P = y.reduce((s, v) => s + v, 0), N = y.length - P, pts = [[0, 0, Infinity]]; let t = 0, f = 0, auc = 0; for (let i = 0; i < o.length;) { const v = o[i][0], t0 = t, f0 = f; for (; i < o.length && o[i][0] === v; i++) o[i][1] ? t++ : f++; auc += (f - f0) * (t + t0) / 2; pts.push([f / N, t / P, v]); } return { pts, auc: auc / P / N }; }
  // a gearbox: vibration and oil temperature, both as deviations from normal running in units of its scatter; a fault moves the mean to (1.8, 1.4); correlation 0.3
  const MU = [1.8, 1.4], R = 0.3, truth = share => { const w = [(MU[0] - R * MU[1]) / (1 - R * R), (MU[1] - R * MU[0]) / (1 - R * R)]; return { w, b: log(share / (1 - share)) - (w[0] * MU[0] + w[1] * MU[1]) / 2 }; };
  function gear(seed, n, share) { const N = NU.normal(seed), k = Math.round(n * share), X = [], y = []; for (let i = 0; i < n; i++) { const c = i < k ? 1 : 0, a = N(), b = R * a + sqrt(1 - R * R) * N(); X.push([a + c * MU[0], b + c * MU[1]]); y.push(c); } return { X, y }; }
  return { ORINGS, sigma, fit, loss, count, roc, gear, truth, MU, R };
})();

/* Airfoil Self-Noise: T. F. Brooks, D. S. Pope and M. A. Marcolini, NASA RP-1218 (1989); UCI Machine Learning Repository, doi 10.24432/C5VW2C, CC BY 4.0.
   Written by tools/make-noise.js from the 1503 rows of the table, grouped into 106 tests. c = chord in m, U = speed in m/s, a = angle of attack in degrees,
   d = displacement thickness on the suction side in m, f = frequencies in Hz, L = scaled sound pressure levels in dB,
   p = part of the test in airfoil_noise_split.csv: 0 training, 1 tuning, 2 sealed. No model may use or be scored with p = 2 before week 9. */
const NOISE = (() => {
  const tests = [
    [.3048,71.3,0,.00266337,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[126.201,125.201,125.951,127.591,127.461,125.571,125.201,123.061,121.301,119.541,117.151,115.391,112.241,108.721],1],
    [.3048,55.5,0,.00283081,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[126.416,127.696,128.086,126.966,126.086,126.986,126.616,124.106,123.236,121.106,119.606,117.976,116.476,113.076,111.076],1],
    [.3048,39.6,0,.00310138,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[118.129,119.319,122.779,124.809,126.959,128.629,129.099,127.899,125.499,124.049,123.689,121.399,120.319,119.229,117.789,116.229,114.779,112.139,109.619],0],
    [.3048,31.7,0,.00331266,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[117.195,118.595,122.765,125.045,127.315,129.095,129.235,127.365,124.355,122.365,122.375,120.755,119.135,118.145,115.645,113.775,110.515,108.265],2],
    [.3048,71.3,1.5,.00336729,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[127.122,125.992,125.872,126.632,126.642,124.512,123.392,121.762,119.632,118.122,115.372,113.492,109.222,106.582],1],
    [.3048,39.6,1.5,.00392107,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[121.851,124.001,126.661,128.311,128.831,127.581,125.211,122.211,122.101,120.981,119.111,117.741,116.241,114.751,112.251,108.991,106.111],0],
    [.3048,71.3,3,.00425727,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[127.564,128.454,129.354,129.494,129.004,127.634,126.514,125.524,124.024,121.514,120.264,118.134,116.134,114.634,110.224],0],
    [.3048,55.5,3,.00452492,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[126.159,128.179,129.569,129.949,129.329,127.329,124.439,123.069,122.439,120.189,118.689,117.309,115.679,113.799,112.169],2],
    [.3048,39.6,3,.00495741,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[123.312,125.472,127.632,129.292,129.552,128.312,125.802,122.782,120.532,120.162,118.922,116.792,115.792,114.042,110.652],0],
    [.3048,31.7,3,.00529514,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[123.118,125.398,127.548,128.698,128.708,126.838,124.838,122.088,120.088,119.598,118.108,115.608,113.858,109.718],0],
    [.3048,71.3,4,.00497773,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[126.395,128.175,129.575,130.715,131.615,131.755,131.015,129.395,126.645,124.395,123.775,121.775,119.535,117.785,116.165,113.665,110.905,107.405],0],
    [.3048,39.6,4,.00579636,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000],[123.543,126.843,128.633,130.173,131.073,130.723,128.723,126.343,123.213,120.963,120.233,118.743,115.863,113.733],1],
    [.2286,71.3,0,.00214345,[1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[128.144,129.134,128.244,128.354,127.834,125.824,124.304,122.044,118.024,118.134,117.624,114.984,114.474],1],
    [.2286,55.5,0,.00229336,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[119.54,121.66,123.78,126.16,127.53,128.29,127.91,126.79,126.54,126.54,125.16,123.41,122.41,118.41],0],
    [.2286,39.6,0,.00253511,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[121.055,123.565,126.195,128.705,130.205,130.435,129.395,127.095,125.305,125.025,124.625,123.465,122.175,117.465],0],
    [.2286,31.7,0,.0027238,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[120.595,123.635,126.675,129.465,130.725,130.595,128.805,125.625,123.455,123.445,123.445,122.035,120.505,116.815],2],
    [.2286,71.3,2,.00293031,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[125.116,126.486,127.356,128.216,128.956,128.816,127.796,126.896,127.006,126.116,124.086,122.816,120.786,115.996,113.086],0],
    [.2286,55.5,2,.00313525,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[122.292,124.692,126.842,128.492,129.002,128.762,126.752,124.612,123.862,123.742,122.232,120.472,118.712],0],
    [.2286,39.6,2,.00346574,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[120.137,122.147,125.157,127.417,129.037,129.147,128.257,125.837,122.797,121.397,121.627,120.227,118.827,116.417],2],
    [.2286,31.7,2,.00372371,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[120.147,123.417,126.677,129.057,130.307,130.307,128.677,125.797,123.037,121.407,121.527,120.527,118.267,115.137],0],
    [.2286,71.3,4,.00400603,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[126.758,129.038,130.688,131.708,131.718,129.468,126.218,124.338,124.108,121.728,121.118,118.618,112.848,113.108,114.258,112.768,109.638],0],
    [.2286,55.5,4,.0042862,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[123.274,127.314,129.964,131.864,132.134,131.264,128.264,124.254,122.384,122.394,120.654,120.034,117.154,112.524],1],
    [.2286,39.6,4,.00473801,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[122.229,123.879,127.039,129.579,130.469,129.969,128.339,125.319,121.659,119.649,120.419,119.159,117.649,114.249,113.129],0],
    [.2286,31.7,4,.00509068,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[120.189,123.609,126.149,128.939,130.349,130.869,129.869,128.119,125.229,122.089,120.209,120.229,118.859,115.969,112.699],0],
    [.2286,71.3,5.3,.0051942,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[127.7,129.88,131.8,133.48,134,133.38,130.46,125.89,123.74,123.12,120.33,118.05,116.92,114.9,111.35],0],
    [.2286,39.6,5.3,.00614329,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[127.011,129.691,131.221,132.251,132.011,129.491,125.581,125.721,123.081,117.911,116.151,118.441,115.801,115.311,112.541],1],
    [.2286,71.3,7.3,.0104404,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[138.758,139.918,139.808,139.438,136.798,133.768,130.748,126.838,127.358,125.728,122.708,122.088,120.458,119.208,115.298,115.818],2],
    [.2286,55.5,7.3,.0111706,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[135.234,136.384,136.284,135.924,133.174,130.934,128.444,125.194,125.724,123.354,120.354,118.994,117.134,117.284,113.144,111.534],0],
    [.2286,39.6,7.3,.0123481,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[130.989,131.889,132.149,132.039,130.299,128.929,126.299,122.539,123.189,121.059,117.809,116.559,114.309,114.079,111.959,110.839],2],
    [.2286,31.7,7.3,.0132672,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[128.679,130.089,130.239,130.269,128.169,126.189,123.209,119.099,120.509,119.039,115.309,114.709,113.229,112.639,111.029,110.689],1],
    [.1524,71.3,0,.0015988,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[125.817,127.307,128.927,129.667,128.647,128.127,129.377,128.857,126.457,125.427,122.527,120.247,117.087,113.297],1],
    [.1524,55.5,0,.00172668,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[120.573,123.583,126.713,128.583,129.953,130.183,129.673,127.763,127.753,127.233,125.203,123.303,121.903,119.253,117.093,112.803],0],
    [.1524,39.6,0,.00193287,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[119.513,124.403,127.903,130.033,131.023,131.013,129.633,126.863,125.603,125.343,123.453,121.313,120.553,115.413],2],
    [.1524,31.7,0,.00209405,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[121.617,125.997,129.117,130.987,131.467,130.817,128.907,125.867,124.207,123.807,122.397,119.737,117.957],0],
    [.1524,71.3,2.7,.00243851,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[127.404,127.394,128.774,130.144,130.644,130.114,128.334,127.054,126.534,124.364,121.944,120.534,116.724,113.034,110.364],0],
    [.1524,39.6,2.7,.00294804,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[121.009,125.809,128.829,130.589,130.829,130.049,128.139,125.589,122.919,121.889,121.499,119.209,116.659,112.589,108.649],1],
    [.1524,71.3,5.4,.00401199,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[124.121,126.291,128.971,131.281,133.201,134.111,133.241,131.111,127.591,123.311,121.431,120.061,116.411],0],
    [.1524,55.5,5.4,.00433288,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[126.807,129.367,131.807,133.097,132.127,130.777,130.567,128.707,124.077,121.587,119.737,118.757,117.287,114.927],0],
    [.1524,39.6,5.4,.00485029,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[125.347,127.637,129.937,132.357,132.757,130.507,127.117,126.267,124.647,120.497,119.137,117.137,117.037,116.677],1],
    [.1524,31.7,5.4,.00525474,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[125.741,127.781,129.681,131.471,131.491,128.241,123.991,123.761,122.771,119.151,118.291,116.181,115.691,115.591],0],
    [.1524,71.3,7.2,.00752039,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[128.713,130.123,132.043,134.853,136.023,134.273,132.513,130.893,128.643,124.353,116.783,119.343,118.343,116.603,113.333,110.313],0],
    [.1524,39.6,7.2,.00909175,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[127.488,130.558,132.118,132.658,133.198,132.358,128.338,122.428,120.058,120.228,117.478,111.818,114.258,113.288,112.688,111.588,110.868],0],
    [.1524,71.3,9.9,.0193001,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[134.319,135.329,135.459,135.079,131.279,129.889,128.879,126.349,122.679,121.789,120.779,119.639,116.849,115.079,114.569,112.039],1],
    [.1524,55.5,9.9,.0208438,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[131.955,133.235,132.355,131.605,127.815,127.315,126.565,124.665,121.635,119.875,119.505,118.365,115.085,112.945,112.065,110.555],1],
    [.1524,39.6,9.9,.0233328,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[127.315,128.335,128.595,128.345,126.835,126.465,126.345,123.835,120.555,118.545,117.925,116.295,113.525,112.265,111.135,109.885],0],
    [.1524,31.7,9.9,.0252785,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[127.299,128.559,128.809,128.939,127.179,126.049,125.539,122.149,118.619,117.119,116.859,114.729,112.209,111.459,109.949,108.689],0],
    [.1524,71.3,12.6,.0483159,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[128.354,129.744,128.484,127.094,121.664,123.304,123.054,122.044,120.154,120.534,117.504,115.234,113.334,108.034,108.034,107.284],0],
    [.1524,39.6,12.6,.0584113,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[114.75,115.89,116.02,115.91,114.9,116.55,116.56,114.67,112.16,110.78,109.52,106.88,106.26,104.5,104.13,103.38],2],
    [.0508,71.3,0,.000740478,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[130.96,129.45,128.56,129.68,131.06,131.31,135.07,134.43,134.43,133.04,130.89,128.74,125.22],0],
    [.0508,55.5,0,.00076193,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[124.336,125.586,127.076,128.576,131.456,133.956,134.826,134.946,134.556,132.796,130.156,127.636,125.376],0],
    [.0508,39.6,0,.000791822,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[126.508,127.638,129.148,130.908,132.918,134.938,135.938,135.308,134.308,131.918,128.518,125.998,123.988],2],
    [.0508,31.7,0,.000812164,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[122.79,126.78,129.27,131.01,133.01,134.87,135.49,134.11,133.23,130.34,126.59,122.45,119.07],1],
    [.0508,71.3,4.2,.00142788,[1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[124.318,129.848,131.978,133.728,133.598,132.828,129.308,125.268,121.238,117.328],0],
    [.0508,39.6,4.2,.00152689,[1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[125.647,128.427,130.197,132.587,133.847,133.587,131.807,129.777,125.717,120.397,116.967],0],
    [.0508,71.3,8.4,.00529514,[800,1000,1250,1600,2000,2500,3150,4000,5000],[127.556,129.946,132.086,133.846,134.476,134.226,131.966,126.926,121.146],0],
    [.0508,55.5,8.4,.00544854,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000],[121.582,123.742,126.152,128.562,130.722,132.252,133.032,133.042,131.542,128.402,122.612,115.812],1],
    [.0508,39.6,8.4,.00566229,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[120.015,122.905,126.045,128.435,130.195,131.205,130.965,129.965,127.465,123.965,118.955],0],
    [.0508,31.7,8.4,.00580776,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[120.076,122.966,125.856,128.246,129.516,130.156,129.296,127.686,125.576,122.086,118.106],0],
    [.0508,71.3,11.2,.014072,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[125.941,127.101,128.381,129.281,130.311,133.611,136.031,136.941,136.191,135.191,133.311,130.541,127.141,122.471],0],
    [.0508,39.6,11.2,.0150478,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[125.01,126.43,128.99,130.67,131.96,133.13,133.79,132.43,130.05,126.54,124.42,122.17,119.67,115.52],1],
    [.0508,71.3,15.4,.0264269,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[123.595,124.835,126.195,126.805,127.285,129.645,131.515,131.865,130.845,130.065,129.285,127.625,125.715,122.675,119.135,115.215,112.675],0],
    [.0508,55.5,15.4,.0271925,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[122.94,124.17,125.39,126.5,127.22,129.33,130.43,130.4,130,128.2,127.04,125.63,123.46,120.92,117.11,112.93],0],
    [.0508,39.6,15.4,.0282593,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[121.783,122.893,124.493,125.353,125.963,127.443,128.423,127.893,126.743,124.843,123.443,122.413,120.513,118.113,114.453,109.663],0],
    [.0508,31.7,15.4,.0289853,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[119.975,121.225,122.845,123.705,123.695,124.685,125.555,124.525,123.255,121.485,120.835,119.945,118.045,115.635,112.355,108.185],1],
    [.0508,71.3,19.7,.0341183,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[118.005,119.115,121.235,123.865,126.995,128.365,124.555,121.885,121.485,120.575,120.055,118.385,116.225,113.045],2],
    [.0508,39.6,19.7,.036484,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[125.974,127.224,129.864,130.614,128.444,120.324,119.174,118.904,118.634,117.604,117.724,116.184,113.004,108.684],0],
    [.0254,71.3,0,.000400682,[2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[133.707,137.007,138.557,136.837,134.987,129.867,130.787,133.207,130.477,123.217],0],
    [.0254,55.5,0,.00041229,[2000,2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[127.623,130.073,130.503,133.223,135.803,136.103,136.163,134.563,131.453,125.683,121.933],0],
    [.0254,39.6,0,.000428464,[1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[124.156,130.026,131.836,133.276,135.346,136.536,136.826,135.866,133.376,129.116,124.986],0],
    [.0254,31.7,0,.000439472,[1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000],[125.127,127.947,129.267,130.697,132.897,135.227,137.047,138.607,138.537,137.207,134.227,128.977,125.627],0],
    [.0254,71.3,4.8,.000848633,[2000,2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[128.398,130.828,133.378,134.928,135.468,134.498,131.518,127.398,127.688,124.208,119.708],0],
    [.0254,55.5,4.8,.000873218,[1600,2000,2500,3150,4000,5000,6300,8000,10000,12500,16000,20000],[121.474,125.054,129.144,132.354,133.924,135.484,135.164,132.184,126.944,125.094,124.394,121.284],1],
    [.0254,39.6,4.8,.000907475,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[116.366,118.696,120.766,122.956,125.026,125.966,128.916,131.236,133.436,134.996,135.426,134.336,131.346,126.066],0],
    [.0254,31.7,4.8,.000930789,[500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[116.128,120.078,122.648,125.348,127.408,128.718,130.148,132.588,134.268,135.328,135.248,132.898,127.008],0],
    [.0254,71.3,9.5,.00420654,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[125.726,127.206,129.556,131.656,133.756,134.976,135.956,136.166,134.236,131.186,127.246],0],
    [.0254,55.5,9.5,.0043284,[400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[120.952,123.082,125.452,128.082,130.332,132.202,133.062,134.052,134.152,133.252,131.582,128.412,124.222],0],
    [.0254,39.6,9.5,.00449821,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[116.074,116.924,119.294,121.154,123.894,126.514,129.014,130.374,130.964,131.184,131.274,131.234,129.934,127.864,125.044,120.324],2],
    [.0254,31.7,9.5,.00461377,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[119.146,120.136,122.766,124.756,126.886,129.006,130.746,131.346,131.446,131.036,130.496,130.086,128.536,126.736,124.426,120.726],0],
    [.0254,71.3,12.7,.0121808,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[119.698,122.938,125.048,126.898,128.878,130.348,131.698,133.048,134.528,134.228,134.058,133.758,131.808,128.978,125.398,120.538,114.418],1],
    [.0254,39.6,12.7,.0130253,[250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[121.547,123.537,125.527,127.127,128.867,130.217,130.947,130.777,129.977,129.567,129.027,127.847,126.537,125.107,123.177,120.607,116.017],0],
    [.0254,71.3,17.4,.016104,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[112.506,113.796,115.846,117.396,119.806,122.606,124.276,125.816,126.356,126.406,126.826,126.746,126.536,125.586,123.126,119.916,115.466],0],
    [.0254,55.5,17.4,.0165706,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[109.951,110.491,111.911,115.461,119.621,122.411,123.091,126.001,129.301,126.471,125.261,124.931,124.101,121.771,118.941,114.861],2],
    [.0254,39.6,17.4,.0172206,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000],[114.044,114.714,115.144,115.444,117.514,124.514,135.324,138.274,131.364,127.614,126.644,124.154,123.564,122.724,119.854],2],
    [.0254,31.7,17.4,.0176631,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000],[116.146,116.956,118.416,120.766,127.676,136.886,139.226,131.796,128.306,126.846,124.356,124.166,123.466,121.996,117.996],0],
    [.0254,71.3,22.2,.0214178,[315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[115.857,117.927,117.967,120.657,123.227,134.247,140.987,131.817,127.197,126.097,124.127,123.917,125.727,123.127,121.657],0],
    [.0254,39.6,22.2,.0229028,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000],[116.066,117.386,120.716,123.416,129.776,137.026,137.076,128.416,126.446,122.216,121.256,121.306,120.856,119.646,118.816],0],
    [.1016,71.3,0,.00121072,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[124.155,126.805,128.825,130.335,131.725,132.095,132.595,131.955,130.935,130.795,129.395,125.465,123.305,119.375],2],
    [.1016,55.5,0,.00131983,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000,12500],[126.17,127.92,129.8,131.43,132.05,132.54,133.04,131.78,129.5,128.36,127.73,124.45,121.93,119.91],2],
    [.1016,39.6,0,.00146332,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[125.401,128.401,130.781,132.271,133.261,133.251,132.611,130.961,127.801,126.021,125.631,122.341,119.561],2],
    [.1016,31.7,0,.00150092,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[126.413,129.053,131.313,133.063,133.553,133.153,132.003,129.973,126.933,124.393,124.253,120.193,115.893],2],
    [.1016,71.3,3.3,.00202822,[800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[131.074,131.434,132.304,133.664,134.034,133.894,132.114,128.704,127.054,124.904,121.234,116.694],2],
    [.1016,55.5,3.3,.002211,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[126.599,129.119,131.129,132.769,133.649,133.649,132.889,130.629,127.229,124.839,123.839,120.569,115.659],0],
    [.1016,39.6,3.3,.00245138,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000,10000],[127.251,129.991,131.971,133.211,133.071,132.301,130.791,128.401,124.881,122.371,120.851,118.091,115.321],2],
    [.1016,31.7,3.3,.00251435,[630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300,8000],[128.952,131.362,133.012,134.022,133.402,131.642,130.392,128.252,124.852,122.082,120.702,117.432],2],
    [.1016,71.3,6.7,.00478288,[630,800,1000,1250,1600,2000,2500,3150],[131.448,134.478,136.758,137.658,136.678,134.568,131.458,124.458],0],
    [.1016,55.5,6.7,.0052139,[500,630,800,1000,1250,1600,2000,2500],[129.343,133.023,135.953,137.233,136.883,133.653,129.653,124.273],0],
    [.1016,39.6,6.7,.00578076,[400,500,630,800,1000,1250,1600,2000],[128.295,130.955,133.355,134.625,134.515,132.395,127.375,122.235],0],
    [.1016,31.7,6.7,.00592927,[315,400,500,630,800,1000,1250,1600,2000],[126.266,128.296,130.206,132.116,132.886,131.636,129.256,124.346,120.446],0],
    [.1016,71.3,8.9,.0103088,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[133.503,134.533,136.583,138.123,138.523,138.423,137.813,135.433,132.793,128.763,124.233,123.623,123.263,120.243,116.723,117.253],0],
    [.1016,39.6,8.9,.0124596,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[133.42,134.34,135.38,135.54,133.79,131.92,130.94,129.58,127.71,123.82,119.04,119.19,119.35,116.22,113.08,113.11],0],
    [.1016,71.3,12.3,.0337792,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[130.588,131.568,137.068,139.428,140.158,135.368,127.318,127.928,126.648,124.748,122.218,121.318,120.798,118.018,116.108,113.958],2],
    [.1016,55.5,12.3,.0368233,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[132.304,133.294,135.674,136.414,133.774,124.244,125.114,125.484,124.214,121.824,118.564,117.054,116.914,114.404,112.014,110.124],1],
    [.1016,39.6,12.3,.0408268,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[128.545,129.675,129.415,128.265,122.205,121.315,122.315,122.435,121.165,117.875,114.085,113.315,113.055,110.905,108.625,107.985],0],
    [.1016,31.7,12.3,.0418756,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[124.987,125.857,124.717,123.207,118.667,119.287,120.037,119.777,118.767,114.477,110.447,110.317,110.307,108.407,107.147,107.267],1],
    [.1016,71.3,15.6,.0437259,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000],[130.898,132.158,133.808,134.058,130.638,122.288,124.188,124.438,123.178,121.528,119.888,118.998,116.468,113.298],0],
    [.1016,39.6,15.6,.0528487,[200,250,315,400,500,630,800,1000,1250,1600,2000,2500,3150,4000,5000,6300],[123.514,124.644,122.754,120.484,115.304,118.084,118.964,119.224,118.214,114.554,110.894,110.264,109.254,106.604,106.224,104.204],0]
  ].map(([c, U, a, d, f, L, p]) => ({ c, U, a, d, f, L, p }));
  const set = k => [...new Set(tests.map(t => t[k]))].sort((x, y) => x - y), chords = set('c'), speeds = set('U');
  // the angles that were tested for a chord and a speed; at(c, U, i) = the test with the angle number i, counted from 0, or the last one
  const angles = (c, U) => tests.filter(t => t.c === c && t.U === U).sort((x, y) => x.a - y.a), at = (c, U, i) => { const l = angles(c, U); return l[Math.min(i, l.length - 1)]; };
  const peak = t => { const i = t.L.indexOf(Math.max(...t.L)); return { f: t.f[i], L: t.L[i], St: t.f[i] * t.d / t.U }; };
  return { tests, chords, speeds, angles, at, peak, rows: tests.reduce((n, t) => n + t.f.length, 0) };
})();

/* Three classic data sets, written by tools/make-classics.py. Credits: THIRD-PARTY.md.
   bearings: mean size of the vibration of four bearings on one shaft, in units of 0.00001 as in the file, every ten minutes; days: time since the first reading.
   cancer: scores of 216 patients on the first ten principal components of 4000 intensities, in units of 0.001; sick: 1 for cancer; total: sum of all squares
   without the mean; right: patients put into the right group by a linear rule on k scores, each one left out of the fit once.
   jupiter: size of the gray photograph and its 2260 singular values; errors: of the randomized SVD with the ranks and 0, 1, 2 power iterations, medians of 9. */
const CLASSIC = {
  bearings: [[5833,7183,8324,4307],[5900,7401,8444,4454],[6024,7423,8393,4444],[6146,7384,8446,4508],[6136,7561,8284,4512],[6166,7328,8488,4417],[6194,7459,8263,4466],[6123,7417,8202,4384],[6228,7581,8437,4427],[5989,7511,8451,4397],[6237,7550,8224,4417],[6084,7465,8055,4360],[6109,7483,8079,4352],[6260,7549,8063,4468],[6234,7560,8040,4425],[6163,7528,8100,4469],[6188,7599,8330,4455],[6125,7403,8017,4348],[6148,7533,8176,4416],[6184,7582,8151,4355],[6221,7592,8090,4392],[6263,7641,8229,4377],[6251,7491,8181,4343],[6261,7650,8113,4504],[6245,7665,8357,4452],[6133,7514,8257,4414],[6145,7666,8087,4387],[6128,7556,8217,4418],[6191,7515,8252,4384],[6189,7588,8026,4373],[6173,7565,8136,4328],[6321,7552,8135,4509],[6069,7611,8007,4403],[6227,7644,8201,4452],[6153,7732,8342,4421],[6151,7580,7936,4417],[6063,7619,8224,4437],[6268,7653,8133,4479],[6122,7575,8236,4438],[6141,7676,8168,4503],[6158,7702,8199,4468],[6192,7583,8108,4419],[6115,7549,7966,4366],[6146,7511,7857,4421],[6138,7671,8184,4397],[6012,7534,8125,4429],[6226,7609,8219,4443],[6079,7491,8278,4428],[6178,7634,8129,4468],[6062,7474,7951,4378],[6151,7669,8101,4454],[6164,7628,8007,4470],[6239,7597,8021,4393],[6058,7614,7999,4538],[6035,7479,8133,4391],[6146,7621,8162,4471],[6092,7606,8023,4387],[6097,7527,7948,4313],[6020,7481,7935,4292],[6161,7699,8146,4310],[6209,7583,8093,4438],[6078,7589,8137,4335],[6226,7572,8128,4516],[6065,7635,7917,4434],[6084,7515,8073,4399],[6068,7604,7927,4435],[6082,7616,8137,4372],[6051,7613,8050,4366],[6052,7633,8049,4318],[6075,7605,8059,4436],[5940,7487,7983,4402],[6053,7673,8193,4424],[6077,7572,8063,4505],[6174,7780,8116,4440],[6189,7697,8186,4471],[6124,7546,7919,4468],[6041,7673,8058,4415],[6160,7602,8013,4375],[6002,7504,7704,4395],[6084,7633,8232,4458],[6048,7488,8100,4337],[5913,7498,7953,4444],[6068,7566,7994,4406],[6073,7454,7785,4454],[6110,7639,7802,4367],[6075,7523,7877,4458],[6092,7495,7895,4351],[5888,7451,7852,4434],[6084,7619,8101,4485],[6119,7577,8182,4384],[6206,7565,7987,4357],[6006,7527,8102,4422],[6058,7537,8169,4352],[5936,7501,7893,4410],[6148,7578,8110,4393],[6068,7605,7910,4402],[6148,7595,7998,4449],[6037,7640,7926,4441],[6107,7550,7822,4488],[5984,7584,7918,4427],[6109,7535,7945,4395],[6035,7573,7927,4443],[6018,7586,7997,4400],[6026,7666,7849,4415],[6068,7593,7854,4421],[6119,7642,7968,4462],[6041,7536,7892,4387],[5984,7575,8042,4363],[5987,7529,7885,4391],[6104,7541,7981,4498],[6010,7588,7928,4405],[6014,7423,7922,4363],[6129,7661,8179,4501],[5983,7542,7947,4398],[6035,7616,7818,4350],[5949,7475,7967,4407],[6227,7568,8064,4451],[6070,7552,8099,4385],[6115,7703,7985,4478],[6068,7537,8043,4411],[6059,7610,7806,4424],[6125,7607,8087,4320],[6140,7517,8102,4422],[6221,7614,7912,4429],[6034,7436,7949,4342],[6059,7683,7930,4370],[6021,7511,7820,4306],[5998,7510,7921,4393],[6021,7533,7937,4431],[5926,7494,7803,4377],[6011,7615,8112,4383],[5988,7546,8152,4397],[6005,7501,7903,4360],[6055,7563,8204,4351],[6101,7622,8020,4411],[6149,7524,8093,4360],[6133,7666,8046,4444],[6015,7611,7977,4399],[6120,7672,8007,4466],[5939,7557,7715,4284],[6043,7584,7773,4392],[6098,7578,7988,4402],[6027,7571,8010,4415],[6063,7651,8095,4382],[5984,7508,8053,4395],[5975,7663,8240,4366],[6007,7580,7955,4369],[5967,7593,7858,4498],[5992,7488,7799,4364],[6046,7607,7968,4347],[5908,7514,7809,4389],[6199,7543,8012,4446],[6045,7625,7951,4384],[6025,7575,8078,4487],[6039,7533,7878,4378],[6108,7512,7751,4342],[6138,7686,8169,4447],[6201,7615,7753,4398],[6047,7479,7950,4340],[6099,7551,7922,4380],[6028,7527,7782,4439],[6189,7670,7941,4419],[6045,7519,7712,4430],[6086,7633,8090,4389],[6001,7530,7659,4345],[6126,7549,7889,4297],[6061,7592,7982,4391],[6108,7608,7983,4390],[6134,7599,7891,4431],[6114,7668,7910,4493],[6046,7480,7760,4313],[6176,7551,7878,4368],[6003,7534,7709,4355],[5960,7551,7768,4305],[6047,7515,7687,4409],[5973,7585,7829,4395],[6159,7597,7810,4398],[5964,7534,7792,4399],[5943,7496,7773,4445],[6048,7506,7599,4384],[6022,7526,7716,4358],[6019,7554,7971,4395],[5948,7459,7719,4313],[6154,7549,7913,4416],[6007,7565,7983,4345],[6140,7582,7857,4412],[6034,7585,8102,4405],[6182,7587,7895,4566],[5926,7493,7683,4355],[6058,7573,7770,4430],[5959,7508,7706,4294],[6156,7495,7919,4473],[6116,7527,7671,4438],[6097,7533,7653,4421],[6146,7542,8022,4467],[6009,7586,7878,4441],[5994,7580,8097,4332],[5924,7390,7851,4287],[6038,7594,7867,4409],[6047,7489,7774,4425],[6217,7611,7956,4399],[6053,7490,7781,4408],[6019,7594,7937,4332],[6094,7569,7928,4449],[5973,7436,7805,4424],[5967,7521,7732,4351],[5974,7457,7785,4392],[6089,7587,7717,4433],[6045,7609,7756,4485],[6067,7389,7587,4314],[5994,7389,7722,4331],[6167,7587,7894,4481],[6086,7541,7964,4414],[6081,7472,7855,4294],[6198,7592,8055,4480],[6103,7503,7840,4477],[6055,7525,7723,4476],[6129,7550,7961,4407],[6117,7469,7721,4408],[6174,7579,7844,4443],[6118,7475,7666,4378],[6083,7484,7779,4409],[5983,7489,7778,4349],[6106,7464,7796,4345],[6100,7413,7817,4368],[6042,7431,7807,4404],[5996,7468,7795,4356],[6020,7498,7763,4456],[6153,7555,7733,4391],[6117,7546,7899,4450],[6086,7505,7607,4469],[6124,7475,7908,4528],[6001,7506,7520,4381],[6150,7520,7857,4541],[6051,7536,7639,4338],[6144,7478,7651,4405],[6187,7502,7924,4385],[6162,7560,7744,4405],[6089,7513,7792,4474],[6075,7467,7751,4393],[6135,7480,7716,4367],[6020,7375,7786,4397],[6088,7506,8004,4515],[5949,7402,7606,4387],[6063,7596,7700,4400],[6127,7537,7969,4442],[5971,7555,8026,4460],[6078,7528,7698,4479],[6006,7486,8095,4478],[6013,7604,7788,4447],[5983,7448,7645,4397],[5994,7569,7684,4433],[6177,7520,7829,4391],[6062,7476,7777,4384],[6033,7493,7839,4433],[6055,7557,7813,4447],[6047,7553,7723,4401],[6080,7541,7755,4479],[5950,7415,7656,4359],[6173,7619,7890,4379],[6114,7547,7774,4441],[6107,7541,7712,4394],[6113,7450,7776,4427],[5974,7398,7869,4322],[5989,7513,7793,4352],[6193,7440,7837,4406],[6151,7513,7655,4380],[6125,7546,7844,4472],[6163,7491,7958,4394],[5984,7505,7857,4393],[6017,7479,7725,4460],[6106,7487,7751,4320],[6152,7475,7631,4490],[6023,7495,7716,4380],[6150,7463,7899,4416],[6153,7492,7755,4463],[6209,7500,7780,4412],[6052,7463,7594,4378],[6178,7449,7653,4413],[6019,7424,7497,4392],[6122,7488,7677,4395],[6075,7394,7776,4391],[6048,7282,7733,4343],[6114,7424,7857,4356],[6160,7506,7710,4442],[5992,7407,7582,4387],[6100,7573,7763,4355],[5991,7396,7658,4357],[6080,7575,7817,4419],[6012,7433,7588,4382],[6086,7579,7655,4439],[6018,7368,7877,4428],[6132,7516,8029,4510],[6055,7459,8115,4528],[6140,7511,7777,4476],[6031,7415,7789,4463],[6176,7426,7790,4465],[6099,7559,8158,4397],[6078,7511,7886,4505],[6142,7461,7801,4386],[6245,7530,7813,4441],[5946,7492,7887,4369],[6074,7412,7692,4458],[5992,7451,7786,4351],[6184,7427,7731,4416],[6069,7406,7536,4425],[6127,7434,7592,4414],[6082,7534,7693,4396],[5999,7372,7647,4402],[6110,7458,7541,4497],[6157,7598,7900,4423],[6203,7580,7847,4436],[6158,7434,7424,4374],[6045,7434,7515,4455],[6139,7483,7711,4420],[6082,7403,7729,4311],[6181,7470,7639,4378],[6015,7388,7736,4366],[6074,7444,7705,4380],[6031,7433,7573,4326],[6146,7451,7754,4394],[6159,7337,7756,4408],[6012,7560,7611,4431],[6139,7413,7672,4413],[6145,7515,7724,4397],[6030,7446,7738,4387],[6169,7525,7632,4397],[5988,7389,7854,4459],[6140,7528,7783,4400],[6160,7501,7636,4388],[6106,7421,7661,4415],[6035,7466,7745,4388],[5920,7445,7576,4450],[5946,7407,7527,4364],[6034,7416,7707,4311],[6131,7454,7631,4395],[5926,7472,7642,4420],[6238,7552,7792,4435],[6141,7478,7778,4470],[6194,7469,7735,4379],[6097,7502,7652,4484],[6082,7456,7551,4342],[6048,7415,7647,4388],[6090,7424,7804,4395],[6032,7223,7657,4435],[6147,7433,7799,4438],[6038,7439,7823,4405],[6199,7411,7753,4438],[6078,7300,7616,4442],[6076,7372,7565,4316],[5959,7295,7580,4293],[6048,7342,7752,4409],[6077,7454,7843,4413],[6055,7470,7612,4413],[6115,7454,7647,4415],[6000,7451,7451,4402],[6182,7521,7773,4369],[6158,7475,7703,4415],[6012,7434,7720,4374],[6093,7476,7607,4375],[6042,7419,7717,4354],[5945,7315,7478,4336],[6060,7354,7661,4396],[6134,7410,7727,4441],[6122,7449,7817,4451],[6043,7492,7756,4383],[6096,7421,7662,4426],[6101,7481,7915,4416],[6059,7410,7568,4324],[6161,7401,7642,4377],[5974,7379,7682,4360],[5927,7454,7442,4436],[5980,7396,7622,4394],[6127,7360,7683,4405],[6144,7438,7619,4355],[6003,7447,7934,4358],[6138,7469,7631,4530],[6081,7404,7529,4411],[6048,7332,7553,4384],[5993,7423,7569,4344],[6177,7341,7717,4348],[6114,7477,8005,4436],[6112,7310,7722,4396],[6076,7449,7857,4318],[5935,7282,7804,4333],[6045,7504,7729,4446],[6012,7376,7758,4332],[5987,7276,7561,4478],[5921,7471,7658,4352],[6147,7343,7822,4443],[6162,7464,7600,4428],[6125,7375,7714,4365],[6141,7550,7807,4426],[6224,7488,7742,4331],[6187,7508,7689,4378],[6089,7433,7666,4426],[6063,7486,7718,4411],[6167,7392,7662,4378],[5881,7313,7421,4336],[6098,7406,7860,4370],[6090,7417,7702,4390],[5943,7311,7548,4344],[6044,7449,7762,4322],[5829,7264,7393,4350],[6083,7349,7521,4424],[6046,7384,7691,4441],[6036,7467,7571,4342],[6003,7252,7579,4364],[6030,7363,7804,4335],[5998,7332,7673,4467],[6074,7313,7670,4370],[6075,7522,7652,4432],[6009,7395,7660,4356],[6009,7214,7531,4419],[6069,7409,7758,4365],[6073,7399,7721,4393],[6063,7376,7685,4333],[6135,7382,7602,4396],[6062,7313,7669,4438],[6036,7310,7549,4302],[6016,7440,7768,4446],[6154,7454,7687,4387],[6079,7352,7693,4400],[6060,7447,7829,4369],[6027,7416,7568,4377],[6125,7474,7780,4433],[6066,7385,7643,4421],[6051,7353,7738,4325],[5988,7367,7638,4505],[6069,7463,7723,4418],[6126,7382,7637,4386],[6124,7385,7626,4389],[6096,7450,7629,4323],[6031,7323,7519,4328],[6129,7411,7695,4379],[6166,7476,7607,4355],[6057,7373,7833,4499],[6018,7293,7665,4354],[6156,7499,7493,4455],[6179,7375,7619,4405],[6082,7415,7824,4364],[6125,7396,7584,4349],[6054,7349,7608,4394],[6053,7438,7814,4417],[6092,7334,7764,4291],[6179,7420,7960,4432],[6165,7433,7583,4374],[6167,7404,7645,4480],[5993,7405,7550,4402],[5995,7397,7682,4349],[6059,7444,7708,4425],[6208,7458,7746,4387],[6075,7432,7703,4308],[6205,7426,7787,4390],[6213,7408,7745,4402],[6188,7368,7590,4433],[6117,7376,7465,4423],[6084,7423,7612,4388],[6281,7503,7695,4490],[6200,7381,7816,4458],[6162,7465,7616,4431],[6252,7502,8042,4512],[6145,7522,7821,4407],[6087,7341,7656,4413],[6104,7396,7630,4332],[6000,7307,7512,4367],[6114,7431,7847,4338],[6040,7256,7680,4362],[6163,7415,7864,4442],[5966,7316,7595,4287],[6051,7422,7799,4382],[6095,7437,7593,4455],[6173,7394,7614,4350],[5997,7244,7627,4453],[6206,7486,7609,4353],[6136,7339,7730,4358],[6073,7394,7726,4367],[6110,7292,7618,4435],[6069,7366,7735,4316],[6118,7400,7857,4338],[5951,7291,7655,4348],[6045,7355,7699,4371],[6022,7448,7576,4392],[5955,7352,7634,4430],[6060,7285,7709,4358],[6020,7403,7665,4366],[6029,7259,7643,4394],[5993,7306,7664,4427],[6180,7444,7740,4416],[5911,7329,7533,4348],[5940,7323,7581,4278],[6098,7303,7601,4423],[6108,7305,7607,4447],[6146,7341,7583,4406],[6013,7329,7383,4332],[6126,7311,7496,4351],[6078,7312,7665,4446],[6165,7414,7758,4489],[6071,7425,7673,4343],[6046,7307,7812,4307],[5983,7229,7514,4388],[6113,7363,7563,4373],[6145,7331,7728,4377],[6110,7464,7705,4369],[6256,7450,7717,4462],[6139,7440,7746,4410],[6198,7372,7620,4427],[6239,7466,7764,4417],[6248,7416,7673,4370],[6156,7455,7647,4401],[6119,7402,7637,4378],[6132,7333,7932,4332],[6416,7446,7792,4452],[6075,7369,7703,4421],[6164,7259,7643,4419],[6091,7355,7709,4440],[6164,7299,7664,4363],[6112,7399,7778,4375],[5953,7318,7712,4303],[6153,7352,7628,4368],[6204,7362,7782,4407],[6009,7307,7626,4324],[6157,7311,7676,4415],[6280,7418,7914,4483],[6266,7391,7643,4419],[6300,7451,7672,4502],[6149,7350,7687,4388],[6205,7340,7716,4430],[6170,7403,7707,4407],[6129,7211,7698,4357],[6270,7461,7744,4479],[6087,7320,7651,4412],[6464,7401,7767,4479],[6621,7482,7753,4473],[6648,7389,7608,4412],[6558,7286,7613,4481],[6542,7434,7579,4450],[6627,7299,7716,4446],[6762,7558,7960,4592],[6647,7447,7767,4556],[6514,7388,7837,4437],[6574,7396,7678,4446],[6611,7416,7707,4446],[6716,7367,7768,4464],[6633,7355,7566,4404],[6813,7401,7550,4456],[6658,7301,7676,4457],[6720,7407,7790,4453],[6827,7384,7666,4443],[6850,7512,7700,4453],[6884,7453,7855,4568],[6740,7479,7709,4481],[6704,7354,7674,4543],[6807,7391,7706,4415],[6880,7426,7960,4431],[6929,7326,7653,4468],[6746,7269,7584,4358],[7014,7387,7701,4488],[6725,7315,7409,4447],[6929,7452,7632,4433],[6978,7378,7692,4480],[6872,7409,7654,4441],[6867,7371,7664,4478],[6982,7475,7578,4449],[6780,7347,7717,4414],[6924,7408,7658,4424],[6867,7455,7771,4517],[6818,7314,7644,4416],[6807,7262,7637,4473],[6942,7463,7633,4479],[6905,7378,7840,4394],[7040,7437,7728,4433],[6929,7397,7525,4412],[6865,7370,7930,4424],[7003,7329,7675,4411],[6995,7532,7948,4439],[6879,7419,7668,4426],[6929,7399,7588,4466],[7017,7378,7568,4398],[7107,7528,7611,4573],[7036,7361,7670,4405],[7153,7433,7696,4448],[7035,7325,7582,4437],[7169,7438,7830,4529],[6950,7327,7678,4426],[7039,7363,7542,4443],[7124,7440,7649,4519],[7175,7381,7753,4554],[7020,7379,7617,4436],[7143,7425,7750,4537],[7089,7363,7516,4500],[7018,7355,7584,4399],[7029,7409,7721,4420],[7150,7439,7608,4528],[7205,7478,7684,4519],[7062,7317,7663,4491],[7164,7453,7606,4407],[7124,7489,7864,4444],[7097,7527,7742,4454],[7118,7437,7742,4472],[7122,7402,7848,4496],[7300,7419,7473,4450],[7209,7393,7608,4382],[7155,7464,7673,4463],[7147,7399,7589,4454],[7319,7467,7819,4419],[7248,7422,7574,4324],[7283,7555,7698,4493],[7380,7531,7891,4502],[7423,7439,7744,4432],[7492,7505,7644,4556],[7381,7471,7564,4443],[7385,7447,7632,4528],[7453,7336,7800,4475],[7520,7532,7646,4538],[7510,7404,7640,4543],[7355,7475,7608,4510],[7410,7478,7716,4573],[7415,7534,7814,4553],[7374,7524,7713,4519],[7225,7406,7452,4430],[7661,7437,7786,4607],[7393,7466,7683,4493],[7422,7397,7785,4511],[7532,7510,7821,4495],[7502,7533,7599,4482],[7484,7414,7533,4511],[7484,7407,7624,4461],[7459,7577,7737,4565],[7450,7336,7794,4512],[7259,7481,7649,4483],[7594,7429,7630,4538],[7557,7372,8004,4538],[7305,7333,7655,4476],[7490,7467,7666,4539],[7407,7327,7700,4554],[7597,7404,7536,4471],[7580,7340,7674,4497],[7345,7485,7535,4531],[7586,7452,7773,4505],[7657,7428,7574,4480],[7685,7337,7588,4519],[7642,7502,7566,4535],[7578,7387,7550,4498],[7569,7476,7640,4477],[7530,7469,7637,4514],[7631,7443,7759,4506],[7894,7451,7853,4520],[8147,7366,7627,4597],[8039,7407,7811,4552],[8096,7537,7664,4627],[8140,7451,7546,4538],[7997,7394,7619,4573],[8076,7454,7607,4679],[8167,7419,7667,4487],[7849,7444,7729,4597],[8167,7379,7608,4600],[8147,7407,7779,4608],[8011,7400,7793,4543],[8079,7476,7931,4584],[8013,7486,7619,4654],[8180,7463,7542,4623],[8194,7459,7774,4735],[8062,7338,7495,4604],[7980,7385,7539,4589],[8145,7391,7679,4621],[8173,7365,7726,4747],[8072,7416,7554,4543],[7943,7357,7418,4609],[8214,7394,7654,4600],[8146,7327,7613,4679],[8075,7513,7731,4564],[7921,7518,7823,4552],[7834,7418,7900,4618],[8040,7469,7558,4658],[7890,7411,7649,4576],[8018,7399,7604,4564],[8103,7528,7771,4604],[8096,7539,7594,4635],[7913,7471,7587,4603],[8005,7467,7760,4575],[8032,7395,7512,4517],[8035,7470,7558,4574],[8012,7391,7598,4637],[8085,7464,7594,4608],[8183,7337,7532,4567],[8148,7508,7686,4633],[8063,7347,7600,4562],[8052,7658,7721,4653],[8094,7445,7679,4642],[8057,7497,7729,4613],[8155,7475,7569,4681],[8190,7413,7847,4575],[8233,7516,7708,4673],[8108,7520,7642,4621],[8071,7489,7537,4592],[8156,7579,7690,4651],[8279,7444,7614,4534],[8143,7435,7565,4517],[8378,7601,7727,4665],[8571,7483,7699,4676],[9000,7525,7636,4769],[11649,7749,8099,5085],[11980,7815,8144,5128],[12031,7735,7822,5119],[11844,7796,7934,5134],[11736,7685,7821,5134],[12105,7739,7911,4997],[11735,7788,7948,5157],[11516,7815,8094,5045],[12101,7750,7869,5100],[11764,8185,8025,5094],[11797,7708,7790,5065],[11826,7764,7977,5169],[11887,7775,7932,5103],[11847,7774,7748,5053],[11374,7739,7965,5142],[11534,7768,7796,5090],[11538,7753,7869,5123],[11773,7746,7920,5065],[11438,7690,7841,5154],[11580,7664,7775,5034],[11391,7730,7720,5090],[11488,7772,7847,5053],[11360,7758,7929,5186],[11795,7827,7985,5140],[11731,7746,7877,5180],[11517,7839,7934,5185],[11509,7753,7742,5119],[11640,7768,7743,5038],[11624,7767,7825,5178],[10965,7785,7997,5091],[11390,7796,7826,5062],[11044,7726,7841,5062],[11118,7838,7859,5115],[10978,7802,7945,4981],[11010,7729,7916,5009],[11050,7798,7827,5135],[10378,7685,7862,5046],[10159,7582,7796,5043],[10660,7727,7929,5118],[10430,7776,7736,5045],[10416,7720,7803,5059],[10006,7818,7926,5020],[10147,7883,7721,5065],[10120,7810,7852,4980],[10339,7785,7833,4951],[10047,7835,7952,5033],[10200,7800,7974,5100],[9624,7825,7893,4956],[10208,7792,7759,5057],[10091,7789,7942,4966],[9795,7748,7848,5020],[9916,7836,7710,5018],[9812,7772,7884,5023],[9634,7832,7987,5058],[9459,7639,7799,4949],[9275,7686,7767,4943],[9295,7814,7777,5004],[9175,7831,7839,5016],[9142,7605,7845,4890],[8996,7793,7870,4950],[8809,7780,8167,5062],[8809,7735,7883,4875],[8510,7703,7775,4934],[8490,7703,7721,4785],[8433,7710,7939,4874],[8426,7683,7712,4868],[8374,7703,7950,5019],[8394,7804,8086,4861],[8375,7769,7801,4864],[8160,7729,7798,4952],[8211,7738,7785,4917],[8247,7761,7849,4821],[8078,7798,7772,4818],[8004,7892,7984,4832],[8164,7896,7831,4901],[8117,7860,8165,4831],[7993,7761,7889,4886],[7950,7880,8079,4801],[7919,7822,7864,4892],[7678,7773,7835,4810],[7916,7845,7793,4866],[7824,7930,7815,4783],[7804,7747,7842,4803],[7698,7821,7976,4833],[7929,7850,8014,4814],[7752,7836,7859,4716],[7971,7922,7825,4819],[7791,7710,7967,4808],[7741,7864,8211,4796],[7884,7789,7905,4828],[7949,7742,7772,4778],[7956,7791,7735,4801],[8071,7749,7950,4885],[8081,7831,7950,4831],[8019,7752,7950,4773],[8107,7823,7759,4787],[7881,7680,7800,4772],[8147,7763,8133,4772],[8141,7892,7868,4771],[8114,7854,8021,4733],[8160,7759,7931,4801],[8100,7682,7836,4775],[8334,7783,7943,4845],[8225,7770,7787,4743],[8297,7823,7800,4765],[8415,7796,7995,4795],[8431,7809,7999,4923],[8320,7706,7921,4712],[8434,7737,7849,4734],[8414,7673,7885,4643],[8273,7839,8012,4786],[8330,7728,7879,4717],[8390,7779,8066,4734],[8459,7735,8003,4738],[8438,7915,8003,4733],[8447,7882,7958,4837],[8492,7752,7833,4682],[8580,7859,8027,4798],[8653,7872,7865,4799],[8474,7785,7857,4783],[8603,7954,8154,4765],[10158,7872,8068,4830],[10179,7934,8043,4918],[10005,7985,8156,4952],[10488,8098,8132,4887],[10200,7891,8026,4854],[10476,8088,8197,4954],[10702,7925,8165,5002],[10451,8074,8229,4903],[10830,7970,8010,4980],[10716,8007,8076,4980],[10999,7971,8006,4989],[10994,7927,8245,4868],[11442,7906,8244,4979],[11167,8040,8102,4989],[11485,8122,8140,5054],[11694,8051,8172,5040],[11676,8098,8153,5004],[11631,8065,8402,5140],[11679,8112,8146,5021],[11826,8062,8181,5089],[11790,8230,8132,5071],[11857,8115,8233,5047],[11901,8172,8281,5185],[11834,8036,8138,5133],[11681,7958,8286,5010],[12197,8113,8293,5113],[12401,8210,8161,5157],[12353,8072,8227,5130],[12379,8195,8309,5214],[12062,8125,8451,5118],[11739,8121,8177,5039],[11565,8029,8182,5121],[11736,8113,8225,5135],[11812,8236,8346,5241],[12218,8179,8287,5133],[11730,8082,8181,5171],[11562,8034,8282,5111],[11780,8049,8241,5153],[11537,8100,8300,5135],[12012,8300,8448,5184],[11887,8094,8192,5088],[11674,8106,8311,5128],[11630,8072,8116,5029],[11143,8171,8262,5178],[11011,7996,8450,5049],[10921,8055,8265,5054],[10898,8107,8236,5183],[10960,8130,8386,5089],[10870,8060,8292,5147],[11875,8250,8468,5353],[12194,8189,8430,5246],[11609,8380,8520,5321],[11481,8328,8491,5415],[11596,8256,8478,5349],[11243,8318,8621,5319],[10987,8405,8467,5313],[11152,8418,8579,5307],[11319,8421,8655,5392],[11035,8403,8557,5369],[10867,8523,8531,5398],[11059,8522,8531,5396],[11285,8476,8570,5415],[11329,8604,8773,5396],[11241,8515,8529,5512],[11149,8665,8842,5517],[11250,8533,8662,5425],[11694,8632,8865,5662],[11235,8708,8643,5507],[10556,8583,8795,5369],[10125,8751,8926,5531],[9899,8847,9007,5472],[9556,8647,8882,5515],[9482,8918,9085,5442],[9398,8797,9068,5472],[9209,8862,8906,5420],[9362,9012,9161,5402],[9314,8855,9085,5391],[9339,8822,9190,5373],[9741,9154,9223,5495],[9935,9029,9209,5491],[10905,9258,9442,5527],[11511,9140,9416,5427],[12251,9349,9393,5559],[12976,9476,9573,5706],[13362,9424,9689,5524],[13430,9511,9814,5694],[13459,9249,9548,5669],[12973,9370,9651,5603],[12411,9344,9737,5535],[12942,9592,10048,5651],[13104,9433,9803,5541],[13031,9501,9838,5717],[14066,9704,10009,5795],[13239,9806,10292,5788],[12704,9623,10168,5968],[13003,9588,10046,5938],[12518,9818,10266,6033],[12989,9962,10318,6106],[12622,10043,10605,6240],[13544,10170,10648,6463],[13354,10146,10755,6582],[12994,10316,10659,6448],[12925,10409,10917,6437],[12224,10456,11012,6387],[11612,10359,11033,6211],[12288,10410,11086,6345],[13252,10492,11111,6504],[13017,10210,11018,6079],[13849,10203,10961,6268],[14577,10523,11339,6305],[15188,10471,11432,6351],[16506,10511,11372,6415],[18909,10694,11293,6900],[14994,10662,11555,6564],[14829,10488,11774,6880],[14838,10733,11926,6987],[12903,10423,11637,6610],[12588,10634,11739,6691],[13192,10600,11809,6888],[12967,10725,11940,6900],[15188,10857,12053,7050],[14586,10801,12065,6864],[16089,10865,12115,7063],[14288,11087,12569,7058],[12945,10922,12522,6834],[12357,10372,12051,6748],[12454,10220,11899,6736],[13982,10922,12168,7373],[16090,11405,12372,7855],[17741,11350,12252,7930],[15332,10646,11564,7415],[17945,10983,11563,7673],[15562,9784,10814,7231],[17180,9744,10145,7533],[16295,9635,9686,7186],[19725,10748,10161,7921],[15504,10284,9709,7344],[17243,12671,11974,8187],[20411,13638,13270,8885],[18301,14681,14963,8644],[18232,11339,13548,7744],[19477,11253,12089,7410],[23014,13945,13316,8628],[22803,14629,13295,8788],[28040,14384,13007,9088],[25396,11586,12071,8710],[25512,11855,12534,9505],[26934,14922,14612,10621],[29423,15253,14783,10995],[29984,12848,12227,9860],[24854,10733,9504,9074],[32918,15280,13408,10228],[41671,14992,14259,9536],[35195,13250,12753,11119],[33826,13677,11817,11686],[30134,14044,11146,11450],[45334,16102,13744,11905],[33758,13240,14499,9212],[35111,15227,15130,10082],[186,373,366,179],[117,77,72,170]].map(r => r.map(v => v / 1e5)),
  days: [0.0,0.0069,0.0139,0.0208,0.0278,0.0347,0.0417,0.0486,0.0556,0.0625,0.0694,0.0764,0.0833,0.0903,0.0972,0.1042,0.1111,0.1181,0.125,0.1319,0.1389,0.1458,0.1528,0.1597,0.1667,0.1736,0.1806,0.1875,0.1944,0.2014,0.2083,0.2153,0.2222,0.2292,0.2361,0.2431,0.25,0.2569,0.2639,0.2708,0.2778,0.2847,0.2917,0.2986,0.3056,0.3125,0.3194,0.3264,0.3333,0.3403,0.3472,0.3542,0.3611,0.3681,0.375,0.3819,0.3889,0.3958,0.4028,0.4097,0.4167,0.4236,0.4306,0.4375,0.4444,0.4514,0.4583,0.4653,0.4722,0.4792,0.4861,0.4931,0.5,0.5069,0.5139,0.5208,0.5278,0.5347,0.5417,0.5486,0.5556,0.5625,0.5694,0.5764,0.5833,0.5903,0.5972,0.6042,0.6111,0.6181,0.625,0.6319,0.6389,0.6458,0.6528,0.6597,0.6667,0.6736,0.6806,0.6875,0.6944,0.7014,0.7083,0.7153,0.7222,0.7292,0.7361,0.7431,0.75,0.7569,0.7639,0.7708,0.7778,0.7847,0.7917,0.7986,0.8056,0.8125,0.8194,0.8264,0.8333,0.8403,0.8472,0.8542,0.8611,0.8681,0.875,0.8819,0.8889,0.8958,0.9028,0.9097,0.9167,0.9236,0.9306,0.9375,0.9444,0.9514,0.9583,0.9653,0.9722,0.9792,0.9861,0.9931,1.0,1.0069,1.0139,1.0208,1.0278,1.0347,1.0417,1.0486,1.0556,1.0625,1.0694,1.0764,1.0833,1.0903,1.0972,1.1042,1.1111,1.1181,1.125,1.1319,1.1389,1.1458,1.1528,1.1597,1.1667,1.1736,1.1806,1.1875,1.1944,1.2014,1.2083,1.2153,1.2222,1.2292,1.2361,1.2431,1.25,1.2569,1.2639,1.2708,1.2778,1.2847,1.2917,1.2986,1.3056,1.3125,1.3194,1.3264,1.3333,1.3403,1.3472,1.3542,1.3611,1.3681,1.375,1.3819,1.3889,1.3958,1.4028,1.4097,1.4167,1.4236,1.4306,1.4375,1.4444,1.4514,1.4583,1.4653,1.4722,1.4792,1.4861,1.4931,1.5,1.5069,1.5139,1.5208,1.5278,1.5347,1.5417,1.5486,1.5556,1.5625,1.5694,1.5764,1.5833,1.5903,1.5972,1.6042,1.6111,1.6181,1.625,1.6319,1.6389,1.6458,1.6528,1.6597,1.6667,1.6736,1.6806,1.6875,1.6944,1.7014,1.7083,1.7153,1.7222,1.7292,1.7361,1.7431,1.75,1.7569,1.7639,1.7708,1.7778,1.7847,1.7917,1.7986,1.8056,1.8125,1.8194,1.8264,1.8333,1.8403,1.8472,1.8542,1.8611,1.8681,1.875,1.8819,1.8889,1.8958,1.9028,1.9097,1.9167,1.9236,1.9306,1.9375,1.9444,1.9514,1.9583,1.9653,1.9722,1.9792,1.9861,1.9931,2.0,2.0069,2.0139,2.0208,2.0278,2.0347,2.0417,2.0486,2.0556,2.0625,2.0694,2.0764,2.0833,2.0903,2.0972,2.1042,2.1111,2.1181,2.125,2.1319,2.1389,2.1458,2.1528,2.1597,2.1667,2.1736,2.1806,2.1875,2.1944,2.2014,2.2083,2.2153,2.2222,2.2292,2.2361,2.2431,2.25,2.2569,2.2639,2.2708,2.2778,2.2847,2.2917,2.2986,2.3056,2.3125,2.3194,2.3264,2.3333,2.3403,2.3472,2.3542,2.3611,2.3681,2.375,2.3819,2.3889,2.3958,2.4028,2.4097,2.4167,2.4236,2.4306,2.4375,2.4444,2.4514,2.4583,2.4653,2.4722,2.4792,2.4861,2.4931,2.5,2.5069,2.5139,2.5208,2.5278,2.5347,2.5417,2.5486,2.5556,2.5625,2.5694,2.5764,2.5833,2.5903,2.5972,2.6042,2.6111,2.6181,2.625,2.6319,2.6389,2.6458,2.6528,2.6597,2.6667,2.6736,2.6806,2.6875,2.6944,2.7014,2.7083,2.7153,2.7222,2.7292,2.7361,2.7431,2.75,2.7569,2.7639,2.7708,2.7778,2.7847,2.7917,2.7986,2.8056,2.8125,2.8194,2.8264,2.8333,2.8403,2.8472,2.8542,2.8611,2.8681,2.875,2.8819,2.8889,2.8958,2.9028,2.9097,2.9167,2.9236,2.9306,2.9375,2.9444,2.9514,2.9583,2.9653,2.9722,2.9792,2.9861,2.9931,3.0,3.0069,3.0139,3.0208,3.0278,3.0347,3.0417,3.0486,3.0556,3.0625,3.0694,3.0764,3.0833,3.0903,3.0972,3.1042,3.1111,3.1181,3.125,3.1319,3.1389,3.1458,3.1528,3.1597,3.1667,3.1736,3.1806,3.1875,3.1944,3.2014,3.2083,3.2153,3.2222,3.2292,3.2361,3.2431,3.25,3.2569,3.2639,3.2708,3.2778,3.2847,3.2917,3.2986,3.3056,3.3125,3.3194,3.3264,3.3333,3.3403,3.3472,3.3542,3.3611,3.3681,3.375,3.3819,3.3889,3.3958,3.4028,3.4097,3.4167,3.4236,3.4306,3.4375,3.4444,3.4514,3.4583,3.4653,3.4722,3.4792,3.4861,3.4931,3.5,3.5069,3.5139,3.5208,3.5278,3.5347,3.5417,3.5486,3.5556,3.5625,3.5694,3.5764,3.5833,3.5903,3.5972,3.6042,3.6111,3.6181,3.625,3.6319,3.6389,3.6458,3.6528,3.6597,3.6667,3.6736,3.6806,3.6875,3.6944,3.7014,3.7083,3.7153,3.7222,3.7292,3.7361,3.7431,3.75,3.7569,3.7639,3.7708,3.7778,3.7847,3.7917,3.7986,3.8056,3.8125,3.8194,3.8264,3.8333,3.8403,3.8472,3.8542,3.8611,3.8681,3.875,3.8819,3.8889,3.8958,3.9028,3.9097,3.9167,3.9236,3.9306,3.9375,3.9444,3.9514,3.9583,3.9653,3.9722,3.9792,3.9861,3.9931,4.0,4.0069,4.0139,4.0208,4.0278,4.0347,4.0417,4.0486,4.0556,4.0625,4.0694,4.0764,4.0833,4.0903,4.0972,4.1042,4.1111,4.1181,4.125,4.1319,4.1389,4.1458,4.1528,4.1597,4.1667,4.1736,4.1806,4.1875,4.1944,4.2014,4.2083,4.2153,4.2222,4.2292,4.2361,4.2431,4.25,4.2569,4.2639,4.2708,4.2778,4.2847,4.2917,4.2986,4.3056,4.3125,4.3194,4.3264,4.3333,4.3403,4.3472,4.3542,4.3611,4.3681,4.375,4.3819,4.3889,4.3958,4.4028,4.4097,4.4167,4.4236,4.4306,4.4375,4.4444,4.4514,4.4583,4.4653,4.4722,4.4792,4.4861,4.4931,4.5,4.5069,4.5139,4.5208,4.5278,4.5347,4.5417,4.5486,4.5556,4.5625,4.5694,4.5764,4.5833,4.5903,4.5972,4.6042,4.6111,4.6181,4.625,4.6319,4.6389,4.6458,4.6528,4.6597,4.6667,4.6736,4.6806,4.6875,4.6944,4.7014,4.7083,4.7153,4.7222,4.7292,4.7361,4.7431,4.75,4.7569,4.7639,4.7708,4.7778,4.7847,4.7917,4.7986,4.8056,4.8125,4.8194,4.8264,4.8333,4.8403,4.8472,4.8542,4.8611,4.8681,4.875,4.8819,4.8889,4.8958,4.9028,4.9097,4.9167,4.9236,4.9306,4.9375,4.9444,4.9514,4.9583,4.9653,4.9722,4.9792,4.9861,4.9931,5.0,5.0069,5.0139,5.0208,5.0278,5.0347,5.0417,5.0486,5.0556,5.0625,5.0694,5.0764,5.0833,5.0903,5.0972,5.1042,5.1111,5.1181,5.125,5.1319,5.1389,5.1458,5.1528,5.1597,5.1667,5.1736,5.1806,5.1875,5.1944,5.2014,5.2083,5.2153,5.2222,5.2292,5.2361,5.2431,5.25,5.2569,5.2639,5.2708,5.2778,5.2847,5.2917,5.2986,5.3056,5.3125,5.3194,5.3264,5.3333,5.3403,5.3472,5.3542,5.3611,5.3681,5.375,5.3819,5.3889,5.3958,5.4028,5.4097,5.4167,5.4236,5.4306,5.4375,5.4444,5.4514,5.4583,5.4653,5.4722,5.4792,5.4861,5.4931,5.5,5.5069,5.5139,5.5208,5.5278,5.5347,5.5417,5.5486,5.5556,5.5625,5.5694,5.5764,5.5833,5.5903,5.5972,5.6042,5.6111,5.6181,5.625,5.6319,5.6389,5.6458,5.6528,5.6597,5.6667,5.6736,5.6806,5.6875,5.6944,5.7014,5.7083,5.7153,5.7222,5.7292,5.7361,5.7431,5.75,5.7569,5.7639,5.7708,5.7778,5.7847,5.7917,5.7986,5.8056,5.8125,5.8194,5.8264,5.8333,5.8403,5.8472,5.8542,5.8611,5.8681,5.875,5.8819,5.8889,5.8958,5.9028,5.9097,5.9167,5.9236,5.9306,5.9375,5.9444,5.9514,5.9583,5.9653,5.9722,5.9792,5.9861,5.9931,6.0,6.0069,6.0139,6.0208,6.0278,6.0347,6.0417,6.0486,6.0556,6.0625,6.0694,6.0764,6.0833,6.0903,6.0972,6.1042,6.1111,6.1181,6.125,6.1319,6.1389,6.1458,6.1528,6.1597,6.1667,6.1736,6.1806,6.1875,6.1944,6.2014,6.2083,6.2153,6.2222,6.2292,6.2361,6.2431,6.25,6.2569,6.2639,6.2708,6.2778,6.2847,6.2917,6.2986,6.3056,6.3125,6.3194,6.3264,6.3333,6.3403,6.3472,6.3542,6.3611,6.3681,6.375,6.3819,6.3889,6.3958,6.4028,6.4097,6.4167,6.4236,6.4306,6.4375,6.4444,6.4514,6.4583,6.4653,6.4722,6.4792,6.4861,6.4931,6.5,6.5069,6.5139,6.5208,6.5278,6.5347,6.5417,6.5486,6.5556,6.5625,6.5694,6.5764,6.5833,6.5903,6.5972,6.6042,6.6111,6.6181,6.625,6.6319,6.6389,6.6458,6.6528,6.6597,6.6667,6.6736,6.6806,6.6875,6.6944,6.7014,6.7083,6.7153,6.7222,6.7292,6.7361,6.7431,6.75,6.7569,6.7639,6.7708,6.7778,6.7847,6.7917,6.7986,6.8056,6.8125,6.8194,6.8264],
  cancer: { values: 4000, total: 52000.4666, sick: [1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,1,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0,0], right: {"1":154,"3":177,"10":205},
    scores: [[7967,-1273,939,-1677,-467,-1866,3124,-331,1519,-212],[9232,302,-593,-1288,-132,-1776,1496,2208,1406,-84],[19916,-481,-3237,-5158,-1276,-277,132,1557,536,1122],[12532,-771,-1665,-987,540,-1906,499,1261,1577,187],[29609,9245,892,-4084,3479,-1670,-3177,1350,916,3],[22252,9293,-175,-4826,1985,1781,-2437,328,-1085,-233],[-12406,3311,-2815,565,-530,948,-582,-771,619,109],[-2783,-1552,-1320,-85,1364,-741,-2512,675,321,-247],[15120,-2134,-4274,-3760,-1752,2314,-823,-630,996,462],[12294,-2864,-985,-1803,-1626,1391,-811,-718,356,377],[31034,-6207,-11123,-5608,-8929,8043,-2107,1130,133,2913],[24257,-1913,-2088,-2577,-1070,1011,1452,-1085,-51,-400],[19804,-1616,1439,-1860,170,-515,-959,-716,33,565],[-15419,4360,945,1071,-1933,-297,-627,-1963,1456,831],[-9377,368,1700,-831,122,-112,-18,38,2135,-17],[13815,-2398,-3155,-2371,-1989,1188,1394,810,1517,-1200],[18881,-2703,-5656,-7100,-5610,4783,-994,535,997,1062],[12854,-2059,-2212,214,489,1415,250,-1185,798,843],[16488,-3346,1258,-3354,-3084,924,840,-745,-894,-1400],[31428,1013,816,-4734,2601,-2090,-1568,-1609,-972,1645],[-13496,3861,-3048,1241,1398,1494,-627,-1212,318,683],[15258,961,-3481,-4691,-108,1440,-377,103,1387,255],[-9622,-1140,1364,-1072,1272,1301,-107,1089,-112,560],[9451,-1713,-1751,-377,341,1833,1334,-386,597,-691],[5379,-518,3312,92,-1010,-564,-56,212,1760,-165],[20934,56,-37,-5952,-1340,1875,-493,-1571,-365,-40],[10628,-1300,1118,-1061,-842,1523,807,-687,587,-1273],[2196,3506,-2184,-87,854,1367,863,-790,1381,65],[-11405,-1864,162,-2202,-664,2710,404,-1073,1880,-634],[-4787,-811,3340,-301,-2627,680,-2095,1789,659,161],[-4420,-1050,2434,-362,-1440,1954,-268,-806,1064,1080],[21905,-1723,-2512,-4076,-759,2408,-1742,-1212,236,1800],[13266,7136,2566,-381,1644,2301,-2734,-175,-1026,-804],[6397,-532,4964,1002,505,-108,-2134,-1015,100,236],[-6907,4472,-1275,361,1593,2712,956,-984,498,908],[-1852,1220,-606,493,1219,1020,132,1682,967,124],[5917,869,-1825,-1795,-233,1827,248,806,1386,-786],[14259,2871,-1540,-698,2332,263,-1614,1379,337,-307],[42502,1759,-4051,-5250,1378,-1166,-1010,-249,-1174,248],[22916,-640,-2513,-2915,-803,2326,256,211,-335,1043],[-3071,1365,-1798,-1772,-458,2627,-247,808,1158,-969],[1437,-835,-1985,-231,1440,2610,-2874,867,-54,282],[9227,-1107,-2214,1530,2914,1349,-796,-139,863,702],[2530,721,529,662,1085,3188,-1593,1049,75,-720],[7567,2143,915,-1893,2350,1396,-201,-1174,0,-557],[13964,-1854,-198,-2501,1035,1298,1207,-907,-357,-1154],[33864,1003,-2219,-1385,1989,-1303,-686,626,-683,-156],[2170,1861,-6277,2494,1115,2519,1250,139,766,-56],[-15240,1407,221,510,-433,902,-46,-2,841,120],[9574,-3061,-2187,802,1884,-274,1041,2293,161,35],[-11592,2430,3745,-1838,-1884,-868,-694,707,849,165],[-6610,1402,2580,-2375,211,-633,864,1597,566,34],[-5508,-1302,-338,1372,1249,222,-87,981,261,398],[-3263,-3097,1875,334,837,421,-1554,2634,-1251,74],[-9577,5026,-1412,1484,448,1316,1033,-623,1518,565],[-15783,987,-384,754,2042,1213,-691,-1895,1310,72],[-12051,129,1171,-827,-845,-294,-642,876,-252,-139],[-8907,-27,2047,-1668,2780,773,-896,912,555,-264],[699,-2809,-873,2707,403,-373,-1487,1068,431,430],[-3699,-3785,3312,2359,-323,1920,-1998,991,144,657],[11262,5657,-2816,-1301,3054,-2130,199,1401,780,442],[-10254,190,-467,1159,1873,1141,-2214,-410,1231,-609],[1195,-1714,-2257,3008,3844,963,-2509,1594,-42,-156],[-126,-723,392,1270,1805,254,-2035,1069,516,43],[696,-3658,920,834,2214,1049,-1364,1356,-247,497],[850,-1702,3724,-2006,2860,-943,415,-362,384,173],[5914,-3397,2315,-2281,-228,596,1649,250,-148,181],[-19580,1622,7394,256,-1799,3057,2541,1623,-1367,1836],[-15351,1750,4031,940,-2022,504,-312,-1543,868,1992],[13594,2069,1676,-5359,2621,-3210,-253,-844,1478,-650],[-3138,1976,1985,-4703,-733,-292,-111,345,575,477],[-926,540,3845,-1381,456,-996,-432,299,1347,737],[13876,149,802,2097,-124,-312,-428,1071,1393,1457],[9884,-245,3353,-51,169,-644,6,-626,150,912],[31390,3051,2281,-3892,2177,-1528,296,-3311,-2799,1338],[-17999,6640,975,1648,2512,3390,606,441,-1545,1168],[13071,4307,1022,1821,2579,-887,3005,3119,1928,-1561],[-13673,6490,1307,1660,1737,2363,1769,714,-778,1904],[-11045,6743,4854,-361,1244,1921,1259,323,1048,482],[12239,4863,2462,3668,217,2039,-3200,1156,169,-557],[28838,3813,1189,2178,1151,-1373,-1670,688,-336,-1803],[25316,2782,2756,4800,-2178,-917,-1527,733,-919,-824],[39141,1868,-2040,-1173,-2266,475,426,-965,-991,-4365],[-7627,4561,-338,1548,1891,3383,1593,435,-182,-94],[-3686,5299,1749,-1350,1930,524,2100,1174,634,-761],[19712,4279,3416,1847,1814,-2207,-1448,366,66,-579],[11822,1620,4605,5488,-2051,599,-1583,494,-1085,557],[22940,-961,1619,3539,-1075,-743,2192,-860,-1790,-71],[-13108,6100,-1305,2721,2836,2601,1826,-571,-287,1771],[-990,1339,372,142,1431,1627,1427,638,1060,-879],[17053,8015,2787,-1083,3274,-1094,-1232,988,122,-206],[17154,1408,2904,4066,1590,-471,-716,-600,-287,1421],[17316,-3223,355,1744,-2985,1411,5241,998,-1036,-2314],[26018,1626,1725,-1634,-200,954,483,-447,-2487,543],[-11208,5413,1318,549,-367,481,1209,729,10,1196],[10688,1372,410,4327,472,-750,-749,-1300,2535,-141],[9023,-1658,4413,1380,-2440,1193,1549,-1637,-1072,-2122],[13888,-916,5462,5822,-3371,241,-2247,249,22,1303],[9169,-1324,5791,3326,-1183,818,441,-75,-1550,1834],[-3976,760,-3555,2800,2956,2537,1234,-1222,279,702],[-7296,275,2523,-1894,-440,785,618,549,348,392],[8265,-2141,-108,-4,-2082,3153,2230,-1781,-66,-4162],[16416,273,4729,2148,-1558,-678,-531,-687,-497,-955],[12676,-3549,1907,6935,-2757,2191,2112,-634,732,-2747],[26509,-728,4773,11991,-7127,-608,-6677,-482,2843,-1059],[-8451,6162,1724,-3,2962,2015,1718,1690,-483,1023],[31402,2446,402,1598,2031,-2250,1768,-898,-1766,-19],[-127,5715,1665,2287,400,312,-348,324,663,249],[18151,-85,-1639,3573,186,-1781,-1416,-429,148,90],[10920,-677,4303,4398,-3396,1,-2071,-1103,-236,176],[13465,386,4153,702,312,-696,252,-581,-2168,392],[13813,-978,3924,3882,-2035,-760,1480,28,-606,831],[8242,-2039,3761,1823,-666,870,-754,-88,-1724,487],[21245,532,3353,-319,1535,-2043,1912,-741,-2498,141],[8094,-2123,4430,1062,-479,1464,3065,-814,-2073,246],[12551,-1611,4083,2449,-2354,1123,572,357,-132,1207],[5660,4123,-2623,2642,-1503,1701,3166,693,361,-1589],[-8373,3261,545,3109,1490,3593,3175,-2179,2376,-769],[358,3671,4927,1641,695,2040,272,-676,-427,288],[-3323,4624,6096,-545,833,2157,3966,-1533,-331,561],[1985,1346,5186,-477,-1736,3273,4848,-1418,54,-1427],[-5665,1323,-2587,-659,-1496,-2781,482,-1020,805,534],[-12459,-1430,-678,-1469,-1328,-1622,-610,-754,15,37],[7524,-4306,-2259,289,1886,-2306,-217,-1352,619,-290],[4648,-2641,1562,-1188,608,-3397,-464,-204,1220,-239],[6214,-5269,-1486,567,4014,-2162,272,-1819,-50,183],[3058,-8326,-1775,2079,3975,-708,-662,-2064,-785,776],[-1581,-7982,-2108,2036,971,-574,197,-367,-647,129],[-6335,2060,-3775,3100,-905,-1214,-518,-2351,1077,-6],[1906,-2224,-4215,1747,200,-2243,1345,-768,299,-71],[1084,-2822,-69,-1108,2451,-2986,483,-1501,830,133],[-18606,-4599,1106,-1650,1185,521,-1551,-569,-487,-810],[-543,-7183,-3602,2394,3110,488,357,-1107,-412,-731],[3389,-6505,-1957,1994,4072,-999,153,-1391,-269,213],[-9451,-7065,2213,-324,1694,124,458,-25,111,615],[2812,2839,-5971,3745,-2120,-2659,2755,-474,544,1442],[-4857,-219,-3674,479,-673,-2076,11,789,-874,294],[-3244,-744,-4168,746,1060,-1880,-565,-318,235,-413],[-9062,1188,1548,-2523,-769,-2323,660,-63,548,25],[-12212,851,789,-917,-953,-1308,-688,892,-167,-422],[6436,-810,158,-1277,1695,-3571,1609,2032,1330,-347],[-9156,-5507,251,-317,1599,69,80,948,28,-317],[12152,531,-7947,5686,-2417,-3028,3014,1235,-1277,1571],[-5230,5125,-983,-74,-571,-2378,131,517,638,-126],[-11921,-2016,737,-1310,-2768,-1920,-122,1304,-443,564],[-5971,-3442,-1200,-1066,-1229,-737,565,-63,661,-1065],[-5446,-4880,-92,-1449,-1368,-1824,394,2259,-1029,-90],[-913,-7115,-1058,574,1485,-1017,349,462,645,-65],[-594,4337,-5339,2357,-1718,-1915,1885,-1346,-379,1506],[-15068,5261,-690,-1934,-2603,-1793,-1316,734,-845,-615],[-10933,-572,-956,-994,165,-462,-881,563,-549,-740],[1975,-578,-2807,2013,-2467,-1923,2817,1509,-377,892],[18041,-1182,-5472,3614,-2174,-3241,3438,3064,419,570],[-5192,799,1018,-1748,-256,-1670,795,-388,830,181],[-3967,259,680,-2134,-481,-1312,924,2811,-752,-416],[-2757,2223,-7029,3206,-1927,-1891,459,-170,-1851,972],[-1511,2822,-3262,-512,-702,-1947,-1521,266,59,-127],[-12604,4558,-3743,1708,-1279,259,-1194,438,-1552,-874],[-11170,-3412,-2980,2089,2684,1691,-1608,1611,-2080,-112],[-8417,-2861,-1620,2680,3225,1410,425,-233,182,500],[-17476,1586,702,-1296,209,420,-50,1099,-1289,-619],[-14918,3501,-3171,702,-1697,-1297,-435,-2212,514,-193],[-12857,100,-2126,-673,-454,-1227,-980,-635,49,-602],[2030,-310,-2745,662,-334,-2130,1385,910,358,-22],[-8313,1815,-2003,174,-533,-1192,970,-34,259,11],[8170,-2336,-4039,2675,-415,-1801,2131,2573,-122,226],[-5449,-2159,-2111,1200,194,-770,1586,501,286,273],[-18412,1787,4062,-4275,-1016,-960,-304,1140,-604,-1049],[-12361,2996,-4657,1694,-2414,-1423,271,-570,-1384,486],[-16668,1923,-1692,145,-1740,180,703,-34,-1137,-248],[-12157,398,-1293,288,-1601,-862,1044,-83,-396,310],[-21346,1573,2543,-2543,-1787,-681,1270,-1431,408,-128],[-19572,206,804,-484,-1500,502,1345,-97,-684,434],[-11921,-4192,-653,283,2283,735,-1278,251,-54,-883],[-9854,-6140,-952,1385,3204,1273,-249,302,62,-348],[-16226,3708,-4780,833,-1915,-1536,-553,-1901,-882,354],[-25563,2285,881,-3091,-3138,-858,-1068,-6,-954,-678],[-26051,2425,490,-2557,-1880,-318,-1265,-380,-1008,-1141],[-16556,-2198,853,-806,-1394,-96,986,488,-840,692],[-11681,-4661,-3049,1249,2513,1203,-1655,1005,-1576,-511],[-2962,-1668,-58,-1683,794,-2469,267,572,-106,-389],[-15033,-4753,2438,-1477,-388,-2,1253,960,-694,335],[-17941,-674,-1338,-467,-1405,-911,23,-1392,-394,147],[-20928,-1741,666,-2214,-1615,-569,-515,-29,-720,-553],[-15378,-3003,309,-1523,-1205,-862,34,356,-815,-480],[-9241,-6280,-1326,835,1537,336,59,748,-494,-50],[-15642,-600,-1927,1978,3196,2591,-613,412,-592,-663],[-20124,9444,-6060,-569,-3126,-1902,-2505,-760,-1968,-1554],[-9758,-1329,-5661,2033,1225,-742,-1187,-1826,-249,-317],[-18111,1964,1905,-3310,-2926,-2040,-78,-1287,507,-452],[-14938,-2532,-1432,-550,-1589,-427,-75,1046,-2056,-69],[-21426,2458,-1610,-11,46,1408,-1445,1133,-2219,-1261],[-12134,-2767,-2219,1807,1918,1529,-111,414,-977,-723],[-10127,769,660,-933,1784,144,304,1995,184,-946],[-22764,9226,-6630,197,-1796,-529,-3381,-804,-2146,-1641],[-11966,-320,-4001,2330,376,-201,207,-2186,309,349],[-10190,-3788,-4041,1255,1396,-250,-1060,-990,-354,-479],[-14202,1224,-405,-1562,-1108,-897,100,-172,-282,-518],[-12177,-4107,-688,-736,2020,160,-1318,-317,368,-1083],[-15522,-4323,-789,453,2429,1306,-719,-597,239,-380],[-14984,-4080,-410,424,3154,1633,-818,36,-96,-385],[-17418,-1609,2497,-1898,-2495,-1588,245,-1141,1437,776],[-11291,-2697,226,-912,-581,-1131,-2440,-293,-231,-13],[-9866,-759,3722,-3106,-2479,-2647,-518,267,342,-121],[-8893,-1710,2574,-938,-2639,-2004,-272,183,404,-38],[-12857,-3657,4333,-967,-2778,-610,210,1184,-543,863],[9004,-1227,3933,-3550,2011,-2455,-104,-2276,-1091,473],[-2894,-4989,5960,2921,-3921,-390,-3373,1192,554,391],[-21820,-531,-305,-938,-235,-143,-938,-2416,116,556],[-13689,-2159,2256,-2328,-1831,-2114,1087,-1328,962,408],[-8278,-1057,-221,-542,15,-1166,-815,327,214,-28],[-9372,-4631,4550,-3467,167,-1254,-522,107,717,-412],[-2911,-1059,3164,-3332,914,-1735,1410,612,529,384],[-594,-5645,3527,-890,1947,336,-965,-1730,-1094,125],[-3906,-6615,4354,-1998,1631,240,310,-296,-917,419],[-150,2174,-753,2360,202,-1741,261,-813,2354,763]].map(r => r.map(v => v / 1e3)) },
  jupiter: { m: 3207, n: 2260, ranks: [10,20,50,100,200], errors: [[0.10525,0.07852,0.04848,0.03062,0.01822],[0.08634,0.05885,0.03274,0.01942,0.01102],[0.08623,0.0584,0.03212,0.01892,0.0107]], s: [242307.0,54873.0,31904.4,21423.2,17257.8,13119.2,11291.1,9676.16,8296.18,7946.1,6871.87,6437.5,5621.88,5465.13,4620.7,4561.94,4226.15,4181.64,4048.25,3982.24,3674.79,3343.29,3126.04,3029.53,2847.1,2773.37,2672.6,2583.82,2541.74,2387.62,2300.08,2258.54,2210.97,2189.1,2115.46,2015.7,1993.69,1944.7,1921.17,1819.13,1766.31,1737.67,1712.05,1669.0,1586.89,1535.68,1472.64,1453.03,1404.4,1383.61,1369.99,1341.33,1295.96,1270.73,1263.67,1219.25,1203.78,1167.08,1156.18,1136.42,1130.55,1106.54,1077.79,1045.49,1014.28,1010.81,995.393,974.246,962.725,941.62,933.399,931.247,886.311,870.37,862.567,851.879,840.749,826.932,805.588,801.507,788.37,784.396,768.843,758.495,746.745,735.96,728.827,723.279,716.275,698.434,695.96,683.932,668.421,660.255,650.36,649.391,640.031,633.27,623.673,615.192,608.404,598.975,595.002,590.413,581.35,569.596,560.456,550.519,543.192,538.653,532.06,527.341,522.51,516.381,509.384,505.321,501.382,497.424,492.218,489.529,485.695,476.775,472.52,467.138,460.998,457.448,451.88,447.021,445.563,435.158,433.151,425.8,423.955,423.4,413.518,410.397,403.312,400.451,397.67,396.072,391.794,388.379,385.027,384.251,376.474,374.339,368.487,366.218,363.54,357.949,352.9,350.23,348.753,347.569,344.673,340.13,336.806,335.607,332.745,330.018,326.12,324.119,323.174,315.561,314.139,312.185,310.943,308.28,305.778,301.053,300.709,295.601,293.612,288.342,287.881,287.311,284.225,282.915,281.273,280.594,278.359,277.354,275.494,271.72,266.765,265.615,263.425,261.882,259.977,258.92,257.902,255.344,254.496,253.539,250.545,249.481,248.857,246.218,245.254,241.843,241.517,240.018,237.737,235.788,233.871,231.775,228.939,228.658,227.677,225.046,222.61,222.455,219.507,218.195,217.518,216.761,216.24,214.769,213.804,213.18,210.908,208.413,207.876,206.471,205.307,202.438,200.933,200.384,199.531,198.8,196.044,195.147,194.977,193.757,193.333,191.701,190.631,189.473,188.752,187.341,185.237,184.787,183.308,182.279,181.322,180.635,179.537,178.549,177.499,176.26,174.715,174.224,172.574,171.488,170.079,169.942,169.053,167.572,167.067,166.036,164.571,163.64,163.167,162.928,162.22,161.754,160.646,159.815,159.061,158.396,157.621,157.197,156.412,154.384,153.882,153.117,152.804,152.224,151.436,150.956,150.133,149.026,148.715,148.033,145.945,145.846,145.46,144.789,143.792,142.944,142.327,141.982,141.398,140.817,140.293,139.716,138.981,138.025,137.213,136.825,136.755,135.921,135.523,134.933,134.491,133.976,133.232,132.753,131.626,131.241,131.174,130.3,130.033,129.678,128.986,128.424,127.955,127.214,126.891,126.22,126.041,125.211,125.037,124.37,124.177,123.325,122.778,122.085,121.744,121.28,120.902,120.814,119.969,119.681,119.286,119.025,118.213,117.967,117.629,116.949,116.245,115.748,115.494,115.12,114.596,113.977,113.654,113.207,112.828,112.518,112.06,111.758,111.401,111.058,110.632,110.019,109.836,109.595,108.69,108.64,108.432,108.259,107.836,107.165,106.83,106.331,105.98,105.54,105.372,105.212,104.293,104.12,103.884,103.732,103.63,102.752,102.51,102.28,101.721,101.427,101.048,100.758,100.548,100.141,100.018,99.8205,99.2694,98.8482,98.2903,98.1136,97.9353,97.5763,97.5403,97.1765,96.8157,96.4875,95.9491,95.8771,95.3606,95.2366,94.9778,94.5166,94.2329,93.9643,93.6949,93.4173,92.9868,92.8351,92.5689,92.1526,91.695,91.4898,91.3433,91.1798,90.7634,90.3144,90.2736,89.7964,89.6504,89.3419,89.0543,88.8728,88.6928,88.1537,88.0581,87.9107,87.6167,87.3276,87.1143,86.9454,86.5399,86.2765,86.1744,86.0451,85.6159,85.4591,85.2363,85.0277,84.7527,84.3446,84.2013,83.9703,83.7267,83.5013,83.1324,82.9983,82.6343,82.5118,82.3895,82.0867,81.9887,81.6866,81.5825,81.1323,80.9168,80.7788,80.5724,80.5119,80.3267,79.942,79.7932,79.6187,79.5292,79.4126,78.9684,78.8275,78.6266,78.2979,78.0824,78.0286,77.9887,77.4932,77.4038,77.2225,76.9252,76.8534,76.8096,76.4873,76.4079,76.3671,76.07,75.9207,75.673,75.4627,75.3445,75.1612,74.9567,74.6748,74.5904,74.4351,74.0664,73.8547,73.7291,73.3207,73.2667,73.2079,73.0319,72.8541,72.7748,72.5208,72.3827,72.2998,72.1021,72.022,71.8844,71.7777,71.6301,71.3939,71.1288,70.9942,70.9098,70.7305,70.6499,70.5165,70.3852,69.9754,69.8829,69.7556,69.6302,69.4042,69.3703,69.2,69.1379,68.8764,68.8225,68.6856,68.507,68.2935,68.211,68.1351,67.9859,67.8295,67.7376,67.5257,67.4775,67.3668,67.134,67.0635,67.0016,66.8809,66.7822,66.542,66.4286,66.2801,66.2382,66.126,65.973,65.8054,65.6145,65.53,65.412,65.3006,65.1585,65.0438,64.9714,64.8322,64.6345,64.5621,64.4521,64.3794,64.2959,64.2248,63.9545,63.9172,63.8411,63.7111,63.6407,63.555,63.4295,63.3462,63.3127,63.1744,63.015,63.0137,62.8364,62.6614,62.5233,62.4197,62.401,62.3587,62.296,62.1944,62.0697,61.8984,61.8449,61.7366,61.6097,61.5048,61.2948,61.2593,61.1954,61.1314,60.9484,60.9297,60.8232,60.6868,60.5864,60.4961,60.4304,60.3028,60.2701,60.1938,60.0398,59.9629,59.8228,59.7395,59.559,59.5003,59.395,59.3249,59.2579,59.205,59.1836,59.0137,58.9486,58.853,58.7901,58.7656,58.7143,58.6178,58.5101,58.3641,58.3302,58.2025,58.0854,58.0247,57.8989,57.8473,57.8188,57.6363,57.5708,57.5035,57.4339,57.3405,57.262,57.2236,57.1493,57.1149,56.9931,56.9268,56.8403,56.7513,56.6265,56.533,56.4798,56.3785,56.2785,56.2416,56.2086,56.1736,56.0683,56.0062,55.9338,55.9293,55.7962,55.7274,55.6582,55.6109,55.5667,55.4127,55.3395,55.2782,55.1586,55.1217,55.0785,55.0047,54.9475,54.8574,54.7847,54.7072,54.6368,54.586,54.4923,54.4398,54.3513,54.3305,54.2339,54.1072,54.045,54.0221,53.9812,53.837,53.818,53.7168,53.7028,53.6248,53.5509,53.4663,53.4191,53.3889,53.3378,53.2717,53.2086,53.1562,53.1263,53.017,52.9234,52.829,52.7534,52.7105,52.61,52.5907,52.5371,52.4945,52.2797,52.2539,52.1987,52.1427,52.1182,52.0603,51.9626,51.9052,51.8783,51.7564,51.7359,51.6905,51.6222,51.5469,51.5196,51.4564,51.4044,51.3257,51.2387,51.1947,51.1489,51.1245,51.0828,51.0589,50.9264,50.8592,50.8038,50.7581,50.6617,50.6244,50.5651,50.5031,50.4744,50.383,50.3535,50.2842,50.2204,50.1553,50.1108,50.0351,49.9697,49.8987,49.8547,49.8024,49.712,49.6653,49.6087,49.6034,49.5439,49.4741,49.4284,49.3707,49.2799,49.258,49.1782,49.1582,49.1157,49.0731,48.94,48.8834,48.8125,48.7781,48.7338,48.6528,48.6374,48.5089,48.4528,48.4294,48.407,48.3055,48.3034,48.2666,48.1694,48.0828,48.068,47.9774,47.9437,47.8974,47.829,47.7889,47.762,47.6895,47.6404,47.5797,47.525,47.4854,47.4397,47.3762,47.3697,47.2879,47.2265,47.1228,47.078,47.0328,46.9811,46.9529,46.9189,46.8816,46.8333,46.772,46.6856,46.6376,46.5994,46.5765,46.5269,46.4719,46.4071,46.3546,46.3065,46.2534,46.2072,46.1601,46.1197,46.0842,46.0062,45.9705,45.9331,45.8637,45.8271,45.7726,45.7213,45.6602,45.6125,45.5542,45.5079,45.4592,45.3837,45.3403,45.3116,45.2739,45.2272,45.1916,45.104,45.0528,45.0067,44.9612,44.9033,44.8953,44.861,44.7936,44.7504,44.7117,44.6678,44.6277,44.5397,44.5215,44.5064,44.4163,44.3636,44.3143,44.2651,44.2317,44.1889,44.1236,44.1049,44.0798,44.0493,44.0031,43.9404,43.8552,43.8015,43.734,43.6982,43.6209,43.6108,43.5799,43.5317,43.4884,43.436,43.3885,43.3526,43.2919,43.2553,43.1594,43.1063,43.0718,43.0004,42.9456,42.9371,42.8931,42.8029,42.7915,42.7136,42.6732,42.631,42.6152,42.5663,42.5145,42.4664,42.4158,42.3598,42.3115,42.2822,42.1762,42.1564,42.1126,42.0864,42.038,42.0096,41.9971,41.9383,41.9053,41.8313,41.8053,41.7505,41.6952,41.6659,41.6114,41.5876,41.5372,41.4361,41.4193,41.3878,41.348,41.2731,41.2338,41.1971,41.1488,41.1077,41.0279,41.0206,40.9807,40.9311,40.9235,40.8602,40.8246,40.7996,40.709,40.6966,40.6276,40.6045,40.5349,40.5,40.4753,40.4285,40.3453,40.3115,40.2718,40.2195,40.1818,40.1573,40.1112,40.0722,40.027,40.0163,39.9413,39.8886,39.8299,39.7619,39.7189,39.7098,39.6777,39.6063,39.5694,39.5421,39.5049,39.4838,39.448,39.3851,39.3121,39.2686,39.2222,39.1692,39.1463,39.074,39.0393,39.0022,38.9894,38.9677,38.8919,38.8754,38.8318,38.798,38.7752,38.7644,38.7593,38.6765,38.6143,38.5735,38.5539,38.5124,38.4787,38.4424,38.375,38.3083,38.2951,38.2512,38.1902,38.1793,38.1657,38.1004,38.0601,38.0228,37.9746,37.9503,37.8797,37.8714,37.824,37.7686,37.7025,37.6736,37.6197,37.6044,37.5712,37.5544,37.5497,37.4965,37.4175,37.3897,37.3735,37.3135,37.2761,37.2508,37.2064,37.1587,37.1279,37.0792,36.9998,36.9517,36.9352,36.9091,36.8651,36.826,36.7727,36.7501,36.662,36.6577,36.6275,36.5906,36.5416,36.5394,36.4258,36.4203,36.3415,36.3185,36.304,36.2603,36.2104,36.1841,36.151,36.1117,36.0564,36.007,35.9725,35.9338,35.9092,35.8781,35.8488,35.7721,35.7488,35.7151,35.6687,35.6586,35.6254,35.5988,35.5561,35.5072,35.4726,35.4277,35.375,35.3408,35.3255,35.3076,35.2797,35.2153,35.1952,35.1362,35.1187,35.0422,34.9992,34.9588,34.9229,34.897,34.8335,34.8017,34.7599,34.7278,34.7169,34.6968,34.6344,34.6163,34.5892,34.5281,34.5129,34.4706,34.4514,34.3816,34.3443,34.306,34.2996,34.2393,34.2148,34.1833,34.1367,34.0749,34.0654,34.0167,33.9813,33.9425,33.9071,33.8437,33.8324,33.8115,33.7779,33.7414,33.6862,33.6594,33.6282,33.6115,33.5485,33.5291,33.479,33.4694,33.401,33.3555,33.3525,33.2868,33.2609,33.2564,33.2274,33.1583,33.0722,33.0497,32.9806,32.9618,32.9396,32.8971,32.8649,32.8395,32.8262,32.7959,32.7648,32.7197,32.7067,32.665,32.6274,32.589,32.568,32.5177,32.5048,32.4789,32.4394,32.4094,32.3265,32.2857,32.2636,32.2242,32.1914,32.1567,32.1208,32.078,32.0374,32.029,31.9908,31.9624,31.9196,31.8992,31.8748,31.8199,31.7909,31.722,31.6831,31.6702,31.6253,31.6088,31.5801,31.5073,31.4959,31.4864,31.4575,31.3849,31.3432,31.3107,31.2659,31.2249,31.2033,31.1431,31.1277,31.1024,31.0665,31.0569,31.0268,31.0146,30.99,30.9557,30.8936,30.8616,30.7788,30.7682,30.712,30.705,30.6428,30.6386,30.6211,30.6095,30.5833,30.5205,30.4588,30.4212,30.3759,30.3562,30.3115,30.2893,30.263,30.2484,30.1861,30.1661,30.1461,30.0767,30.048,30.0283,30.0027,29.9621,29.9565,29.8734,29.8598,29.8308,29.7974,29.7751,29.7557,29.6986,29.6886,29.6552,29.6209,29.5943,29.5526,29.5066,29.4609,29.4357,29.408,29.339,29.3024,29.2677,29.2379,29.1994,29.1559,29.1068,29.0824,29.0725,29.0674,29.0263,29.0155,28.9701,28.9159,28.9071,28.8725,28.8402,28.7973,28.7708,28.7429,28.7022,28.678,28.6275,28.5694,28.5666,28.5561,28.4896,28.4774,28.4215,28.3942,28.3839,28.3559,28.2972,28.2618,28.2292,28.2105,28.1565,28.1321,28.0914,28.0738,28.0005,27.993,27.9711,27.9494,27.8986,27.8908,27.8443,27.8368,27.7941,27.7388,27.722,27.6943,27.6444,27.6308,27.5893,27.5637,27.5146,27.5092,27.4545,27.412,27.406,27.3687,27.3506,27.3086,27.2832,27.2608,27.2342,27.1813,27.1533,27.1494,27.0879,27.0619,27.0518,27.0074,26.9958,26.9704,26.9105,26.896,26.8629,26.827,26.7776,26.7508,26.7106,26.7033,26.659,26.6414,26.5989,26.5704,26.5654,26.4912,26.4669,26.4164,26.3945,26.3878,26.3691,26.3398,26.3005,26.2283,26.1961,26.1576,26.1114,26.0929,26.0787,26.0416,26.0034,25.955,25.9309,25.9158,25.9,25.8835,25.831,25.7938,25.7859,25.7613,25.6884,25.6759,25.6562,25.6334,25.6063,25.5528,25.5247,25.4726,25.445,25.4101,25.3848,25.3553,25.3295,25.3122,25.2783,25.2586,25.2202,25.1891,25.1718,25.1362,25.1034,25.0819,25.0594,24.9951,24.9795,24.9358,24.9006,24.8788,24.8303,24.8181,24.8033,24.796,24.7661,24.7134,24.6815,24.6499,24.6392,24.5694,24.5624,24.5424,24.506,24.4789,24.4227,24.3985,24.3785,24.3585,24.349,24.3072,24.2879,24.2752,24.2124,24.2014,24.1767,24.1063,24.0904,24.0293,24.0103,23.9897,23.9766,23.9279,23.9154,23.9028,23.8667,23.835,23.795,23.791,23.7107,23.6786,23.6595,23.649,23.6294,23.6057,23.518,23.4809,23.4582,23.4439,23.4005,23.3878,23.3672,23.3289,23.315,23.2997,23.2336,23.2076,23.177,23.1408,23.1223,23.0669,23.0603,23.0336,22.9894,22.9591,22.9277,22.9226,22.8787,22.8528,22.8139,22.7934,22.7486,22.7392,22.7311,22.683,22.6757,22.6482,22.6081,22.605,22.5401,22.5266,22.5197,22.4875,22.4662,22.4289,22.3844,22.3738,22.3571,22.2865,22.2732,22.226,22.2144,22.182,22.147,22.1287,22.0947,22.0656,22.0423,21.9965,21.9733,21.9381,21.9163,21.8952,21.8427,21.8321,21.768,21.7528,21.7391,21.7089,21.6949,21.6272,21.6095,21.5859,21.567,21.5385,21.5061,21.472,21.4401,21.4255,21.3905,21.3253,21.3077,21.2988,21.2603,21.2146,21.1836,21.1714,21.1485,21.1371,21.0945,21.0635,21.0243,20.9868,20.9714,20.9253,20.9098,20.8933,20.8779,20.8543,20.8376,20.8105,20.7862,20.7402,20.6843,20.6644,20.6425,20.6299,20.5983,20.5708,20.5584,20.5259,20.476,20.4434,20.4062,20.3887,20.3653,20.35,20.3135,20.2954,20.2676,20.2376,20.2238,20.1848,20.1732,20.0997,20.0947,20.0563,20.0232,19.9792,19.9615,19.9553,19.869,19.854,19.8389,19.8116,19.7616,19.7507,19.73,19.7165,19.6523,19.6362,19.6276,19.5987,19.5781,19.5628,19.5384,19.48,19.4413,19.4274,19.3966,19.3618,19.3348,19.2868,19.2594,19.2451,19.2122,19.1695,19.1673,19.1211,19.1,19.0783,19.043,18.9872,18.9758,18.9354,18.9301,18.8868,18.8566,18.8479,18.8157,18.7892,18.7618,18.7392,18.7321,18.6815,18.6712,18.647,18.6079,18.5933,18.5306,18.5167,18.4909,18.4633,18.4468,18.4151,18.4008,18.3933,18.3468,18.3209,18.2866,18.2795,18.2499,18.2358,18.1899,18.173,18.1236,18.0769,18.058,18.0535,18.028,17.9838,17.968,17.9379,17.9065,17.8956,17.8683,17.8039,17.7882,17.7475,17.7137,17.6938,17.6861,17.6565,17.6189,17.5982,17.5829,17.5539,17.5081,17.4876,17.4636,17.446,17.4249,17.4166,17.3971,17.3536,17.3292,17.3068,17.2632,17.2258,17.1809,17.1589,17.155,17.1167,17.1002,17.0854,17.0396,17.0051,16.9894,16.9588,16.9271,16.886,16.8749,16.8631,16.8314,16.7984,16.7326,16.7195,16.6956,16.661,16.6315,16.6166,16.5856,16.5666,16.5357,16.5213,16.4927,16.4642,16.4389,16.4192,16.4018,16.3726,16.3299,16.3019,16.2953,16.2546,16.2152,16.172,16.1559,16.1364,16.1052,16.088,16.0529,16.045,15.9899,15.9855,15.9564,15.9376,15.8911,15.8556,15.8337,15.8044,15.7861,15.7685,15.7667,15.6924,15.6879,15.6731,15.6361,15.6032,15.5781,15.561,15.5329,15.5144,15.4894,15.4575,15.4407,15.408,15.3806,15.3714,15.3298,15.3083,15.2811,15.2672,15.2256,15.1978,15.1525,15.1154,15.0873,15.0637,15.0494,15.0268,14.9911,14.9698,14.9441,14.9261,14.8715,14.8489,14.8324,14.806,14.7871,14.748,14.7131,14.701,14.6555,14.6451,14.6214,14.5962,14.563,14.5335,14.5107,14.4916,14.4524,14.4371,14.4071,14.3874,14.372,14.338,14.3273,14.2546,14.2404,14.1887,14.182,14.1215,14.1038,14.0854,14.058,14.0429,13.9714,13.9301,13.9175,13.8883,13.8434,13.8116,13.7939,13.7776,13.7412,13.6924,13.6794,13.6422,13.6381,13.6112,13.5916,13.5736,13.5683,13.5275,13.4942,13.4618,13.3974,13.3776,13.3733,13.358,13.3365,13.3177,13.2987,13.2675,13.2512,13.2265,13.1782,13.1551,13.1482,13.0955,13.0684,13.0542,13.0248,12.9706,12.9406,12.9179,12.9035,12.8741,12.8426,12.8004,12.7606,12.7366,12.7233,12.7182,12.6806,12.6662,12.6526,12.6315,12.6052,12.5841,12.5499,12.5132,12.4908,12.4799,12.4358,12.4204,12.391,12.3663,12.3245,12.3029,12.2834,12.2482,12.2358,12.2189,12.1735,12.1394,12.1163,12.0985,12.0733,12.0384,11.9948,11.9855,11.9617,11.9374,11.9053,11.894,11.8403,11.8309,11.8188,11.7843,11.7438,11.6767,11.6651,11.6357,11.6178,11.5565,11.5219,11.5107,11.4832,11.4636,11.4227,11.4157,11.3961,11.3885,11.3174,11.2942,11.2799,11.2479,11.215,11.1932,11.1817,11.1427,11.0881,11.0795,11.0289,11.0232,10.9873,10.9649,10.9374,10.9235,10.8903,10.8839,10.8322,10.8137,10.7965,10.776,10.7203,10.6892,10.6606,10.6135,10.6006,10.5852,10.5642,10.5502,10.5239,10.4857,10.4523,10.4274,10.4119,10.3673,10.356,10.2843,10.2346,10.2261,10.1999,10.1772,10.1626,10.1337,10.115,10.0682,10.0595,10.0318,9.98141,9.96466,9.95098,9.90682,9.885,9.83513,9.81466,9.76146,9.74039,9.73231,9.70924,9.64763,9.64007,9.63226,9.56854,9.53261,9.49524,9.48568,9.47555,9.42601,9.41315,9.39638,9.32924,9.31118,9.29231,9.26374,9.23636,9.21332,9.18938,9.14856,9.13869,9.08657,9.08407,9.04595,9.03117,8.98708,8.9335,8.90521,8.84789,8.83455,8.81316,8.76073,8.74206,8.707,8.68479,8.62605,8.60523,8.58444,8.55672,8.46518,8.43997,8.42919,8.37875,8.34985,8.3355,8.32614,8.26539,8.25666,8.23301,8.17618,8.16496,8.12527,8.06636,8.05461,8.00973,7.99946,7.95368,7.91965,7.88532,7.84111,7.79533,7.77451,7.75798,7.71994,7.67271,7.65756,7.63272,7.60773,7.53247,7.51221,7.49302,7.45688,7.41527,7.39183,7.36041,7.31294,7.30204,7.26971,7.24353,7.19709,7.1885,7.14491,7.1032,7.06285,7.03844,6.92838,6.87581,6.86839,6.84189,6.80786,6.74658,6.712,6.70258,6.66544,6.63096,6.58891,6.57812,6.51714,6.47655,6.34924,6.32876,6.29588,6.24669,6.22367,6.18556,6.15011,6.1182,6.05947,6.02425,5.98476,5.90312,5.87537,5.8286,5.71894,5.61384,5.53661,5.49839,5.47064,5.42955,5.3712,5.34543,5.22985,5.14618,5.12381,4.98665,4.92587,4.89179,4.81129,4.70378,4.60531,4.56588,4.44259,4.40466,4.25594,4.19174,4.14838,4.04967,3.91463,3.78672,3.72778,3.69023,3.6597,3.63379,3.44495,3.32844,3.23271,3.17565,3.04506,3.03191,2.88462,2.81852,2.75956,2.59284,2.52879,2.39566,2.31987,2.22016,2.02525,1.95595,1.89549,1.70489,1.38911,0.930356,0.885002,0.776451,0.674807,0.505008,0.428874,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0,0.0] }
};

/* Decision trees, forests and boosting for numbers. A yes-or-no target is the number 1 or 0; then a leaf holds the share of yes, and the split is the one of the Gini
   impurity, because 2 p (1 - p) is twice the variance of ones and zeros. Used by the section on trees and clusters.
     TREES.grow(X, y, { depth, leaf, tries, rand, w })   one tree: X rows, y numbers, depth = questions in a row, leaf = smallest number of rows in a leaf, tries = columns
                                      looked at in each node (all without it); rand mixes their order, w = how often each row counts
                                      { at(x), leaves, depth, root, gain } ; a node is { v, n, sse, j, t, a, b }: x[j] <= t leads to a, else to b; gain = fall of the sum of
                                      squares for each column
     TREES.forest(X, y, { trees, tries, leaf, depth, seed })   trees grown on samples drawn with repetition: { list, at(x, m), oob, gain }; m = only the first m trees,
                                      oob = for each row the mean of the trees that have not seen it
     TREES.boost(X, y, { trees, rate, depth, leaf })     small trees one after another, each for what is left: { at(x, m) }
     TREES.rms(f, X, y)               root mean square of f(x) - y */
const TREES = (() => {
  const { floor, sqrt, max } = Math;
  const orders = X => X[0].map((_, j) => X.map((_, i) => i).sort((a, b) => X[a][j] - X[b][j] || a - b));
  function grow(X, y, { depth = Infinity, leaf = 1, tries, rand, w, order } = {}) {
    const p = X[0].length, W = w || X.map(() => 1), O = (order || orders(X)).map(l => Int32Array.from(l.filter(i => W[i]))), left = new Uint8Array(X.length), spare = new Int32Array(O[0].length), gain = new Array(p).fill(0); let leaves = 0, deep = 0;
    const cols = () => { const l = Array.from({ length: p }, (_, j) => j); if (!rand) return l; for (let i = 0; i < p; i++) { const k = i + floor(rand() * (p - i)); [l[i], l[k]] = [l[k], l[i]]; } return l; };
    function node(a, b, d) {
      let n = 0, s = 0, q = 0; for (let k = a; k < b; k++) { const i = O[0][k]; n += W[i]; s += W[i] * y[i]; q += W[i] * y[i] * y[i]; }
      const N = { v: s / n, n, sse: max(0, q - s * s / n) }; deep = max(deep, d); if (d >= depth || n < 2 * leaf || N.sse < 1e-12 * (1 + q)) { leaves++; return N; }
      // the best question: the largest fall of the sum of squares, s1^2/n1 + s2^2/n2 - s^2/n. Columns after the first `tries` are looked at only if none of these can divide the rows
      let best = 1e-12 * (1 + q), J = -1, T = 0, m = 0; const l = cols(); for (const j of l) { if (m++ >= (tries || p) && J >= 0) break; const o = O[j]; let n1 = 0, s1 = 0; for (let k = a; k < b - 1; k++) { const i = o[k]; n1 += W[i]; s1 += W[i] * y[i]; const u = X[i][j], v = X[o[k + 1]][j]; if (v - u <= 1e-9 * (1 + (u < 0 ? -u : u)) || n1 < leaf || n - n1 < leaf) continue; const g = s1 * s1 / n1 + (s - s1) ** 2 / (n - n1) - s * s / n; if (g > best * (1 + 1e-9)) { best = g; J = j; T = (u + v) / 2; } } }
      if (J < 0) { leaves++; return N; }
      let c = 0; for (let k = a; k < b; k++) { const i = O[0][k]; left[i] = X[i][J] <= T ? 1 : 0; c += left[i]; } for (const o of O) { let u = a, v = 0; for (let k = a; k < b; k++) { const i = o[k]; if (left[i]) o[u++] = i; else spare[v++] = i; } for (let k = 0; k < v; k++) o[u + k] = spare[k]; }
      gain[J] += best; N.j = J; N.t = T; N.a = node(a, a + c, d + 1); N.b = node(a + c, b, d + 1); return N;
    }
    const root = node(0, O[0].length, 0), at = x => { let N = root; while (N.j !== undefined) N = x[N.j] <= N.t ? N.a : N.b; return N.v; }; return { root, at, leaves, depth: deep, gain };
  }
  function forest(X, y, { trees = 100, tries, leaf = 1, depth, seed = 1, sample = true } = {}) {
    const rand = NU.random(seed), n = X.length, order = orders(X), sum = new Float64Array(n), cnt = new Int32Array(n), list = [], gain = X[0].map(() => 0);
    for (let b = 0; b < trees; b++) { const w = new Int32Array(n); if (sample) for (let i = 0; i < n; i++) w[floor(rand() * n)]++; else w.fill(1); const T = grow(X, y, { depth, leaf, tries, rand, w, order }); list.push(T); T.gain.forEach((g, j) => { gain[j] += g; }); for (let i = 0; i < n; i++) if (!w[i]) { sum[i] += T.at(X[i]); cnt[i]++; } }
    return { list, at: (x, m = trees) => { let s = 0; for (let b = 0; b < m; b++) s += list[b].at(x); return s / m; }, oob: Array.from(sum, (s, i) => (cnt[i] ? s / cnt[i] : NaN)), gain: (t => gain.map(g => g / t))(gain.reduce((s, g) => s + g, 0)) };
  }
  function boost(X, y, { trees = 100, rate = 0.1, depth = 3, leaf = 1 } = {}) {
    const mean = y.reduce((s, v) => s + v, 0) / y.length, order = orders(X), r = y.map(v => v - mean), list = []; for (let b = 0; b < trees; b++) { const T = grow(X, r, { depth, leaf, order }); list.push(T); X.forEach((x, i) => { r[i] -= rate * T.at(x); }); }
    return { mean, list, at: (x, m = trees) => { let s = mean; for (let b = 0; b < m; b++) s += rate * list[b].at(x); return s; } };
  }
  const rms = (f, X, y) => sqrt(X.reduce((s, x, i) => s + (f(x) - y[i]) ** 2, 0) / X.length);
  return { grow, forest, boost, rms };
})();

/* Groups without labels: k-means and a mixture of normal distributions. Used by the section on trees and clusters and by its playground.
     GROUPS.near(X, C)                    for each row the index of the nearest center
     GROUPS.cost(X, C, g)                 the sum of the squared distances to the own center
     GROUPS.run(X, C, steps)              k-means from the centers C: [{ C, g, J }, ...], one entry for each "assign" with the centers used; ends when no row changes its group.
                                          A center without rows stays where it is
     GROUPS.start(X, k, rand, plus)       k different rows as first centers, with plus = true far from each other (k-means++)
     GROUPS.best(X, k, { tries, seed })   the lowest of several starts: { C, g, J, all: [J of every start] }
     GROUPS.silhouette(X, g)              mean of (b - a) / max(a, b); a = mean distance to the own group, b = to the nearest other group
     GROUPS.scale(X)                      each column minus its mean, divided by its scatter
     GROUPS.mix(X, k, { C, steps })       mixture of normal distributions (full covariances) by expectation and maximization from k-means groups: { w, m, S, r, L, at(x) }; r = shares of each row */
const GROUPS = (() => {
  const { floor, sqrt, max, min, log, exp, PI } = Math, d2 = (a, b) => { let s = 0; for (let j = 0; j < a.length; j++) s += (a[j] - b[j]) ** 2; return s; };
  const near = (X, C) => X.map(x => { let b = 0, e = Infinity; C.forEach((c, k) => { const d = d2(x, c); if (d < e) { e = d; b = k; } }); return b; }), cost = (X, C, g) => X.reduce((s, x, i) => s + d2(x, C[g[i]]), 0);
  const means = (X, g, C) => C.map((c, k) => { let n = 0; const s = c.map(() => 0); X.forEach((x, i) => { if (g[i] === k) { n++; x.forEach((v, j) => { s[j] += v; }); } }); return n ? s.map(v => v / n) : c.slice(); });
  function run(X, C, steps = 200) { const out = []; let g = near(X, C); out.push({ C, g, J: cost(X, C, g) }); for (let n = 0; n < steps; n++) { const D = means(X, g, C), h = near(X, D), same = h.every((v, i) => v === g[i]); C = D; g = h; out.push({ C, g, J: cost(X, C, g) }); if (same) break; } return out; }
  function start(X, k, rand, plus = true) { const l = [floor(rand() * X.length)]; while (l.length < k) { const D = X.map((x, i) => (l.includes(i) ? 0 : plus ? min(...l.map(c => d2(x, X[c]))) : 1)), T = D.reduce((s, v) => s + v, 0); if (!(T > 0)) break; let u = rand() * T, i = 0; while (i < D.length - 1 && (u -= D[i]) > 0) i++; if (l.includes(i)) i = D.findIndex((v, j) => v > 0 && !l.includes(j)); l.push(i); } return l.map(i => X[i].slice()); }
  function best(X, k, { tries = 10, seed = 1, plus = true } = {}) { const rand = NU.random(seed); let b = null; const all = []; for (let t = 0; t < tries; t++) { const r = run(X, start(X, k, rand, plus)), e = r[r.length - 1]; all.push(e.J); if (!b || e.J < b.J) b = e; } return { ...b, all }; }
  function silhouette(X, g) { const K = max(...g) + 1, n = new Array(K).fill(0); g.forEach(k => n[k]++); let s = 0; X.forEach((x, i) => { if (n[g[i]] < 2) return; const D = new Array(K).fill(0); X.forEach((q, j) => { D[g[j]] += sqrt(d2(x, q)); }); const a = D[g[i]] / (n[g[i]] - 1), b = min(...D.map((v, k) => (k === g[i] || !n[k] ? Infinity : v / n[k]))); s += (b - a) / max(a, b); }); return s / X.length; }
  const scale = X => { const n = X.length, m = X[0].map((_, j) => X.reduce((s, x) => s + x[j], 0) / n), d = m.map((v, j) => sqrt(X.reduce((s, x) => s + (x[j] - v) ** 2, 0) / n)); return X.map(x => x.map((v, j) => (v - m[j]) / d[j])); };
  function mix(X, k, { C, steps = 200, seed = 1 } = {}) {
    const n = X.length, p = X[0].length; let r = near(X, C || best(X, k, { seed }).C).map(g => Array.from({ length: k }, (_, j) => +(j === g))), w, m, S, L = -Infinity;
    const dens = x => m.map((c, q) => { const A = NU.chol(S[q]), y = x.map((v, j) => v - c[j]); let s = 0, l = 0; const z = []; for (let i = 0; i < p; i++) { let t = y[i]; for (let j = 0; j < i; j++) t -= A[i][j] * z[j]; z.push(t / A[i][i]); s += z[i] ** 2; l += log(A[i][i]); } return log(w[q]) - s / 2 - l - p / 2 * log(2 * PI); });
    const shares = x => { const l = dens(x), t = max(...l), e = l.map(v => exp(v - t)), s = e.reduce((a, b) => a + b, 0); return { r: e.map(v => v / s), L: t + log(s) }; };
    let it = 0; for (; it < steps; it++) { const N = Array.from({ length: k }, (_, q) => r.reduce((s, v) => s + v[q], 0)); w = N.map(v => v / n); m = N.map((v, q) => X[0].map((_, j) => X.reduce((s, x, i) => s + r[i][q] * x[j], 0) / v)); S = N.map((v, q) => X[0].map((_, a) => X[0].map((_, b) => X.reduce((s, x, i) => s + r[i][q] * (x[a] - m[q][a]) * (x[b] - m[q][b]), 0) / v + (a === b ? 1e-6 : 0)))); const o = X.map(shares), T = o.reduce((s, v) => s + v.L, 0) / n; r = o.map(v => v.r); if (T - L < 1e-9) { L = T; break; } L = T; }
    return { w, m, S, r, L, steps: it, at: x => shares(x).r };
  }
  return { near, cost, means, run, start, best, silhouette, scale, mix };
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

/* Figures of the section on trees, forests and clusters. Uses fig.js (FIG), numerics.js (NU), logit.js (LOGIT: the 23 flights), noise.js (NOISE), classics.js (CLASSIC: the bearings), trees.js (TREES)
   and groups.js (GROUPS). Noise, flights and bearings are measured, the clouds of points are made up. Tests with p = 2 are sealed and never used. */
(() => {
  const { f, line, area, poly, text, dot, arrow, frame, add } = FIG, { log10, sqrt, max, min, abs, floor, exp, PI, cos, sin, round } = Math, L = (a, b, n = 120) => Array.from({ length: n + 1 }, (_, i) => a + (b - a) * i / n), hold = g => { let v = null; return () => v || (v = g()); }, mid = { at: 'middle' }, sum = l => l.reduce((s, v) => s + v, 0);
  const box = (x, y, w, h, c, wd = 1.8, fill = 'paper') => `<rect x="${x}" y="${y}" width="${w}" height="${h}" rx="6" style="fill:var(--${fill});stroke:var(--${c})" stroke-width="${wd}"/>`, bar = (x, y, w, h, c) => `<rect x="${x}" y="${y}" width="${w}" height="${h}" style="fill:var(--${c})"/>`;
  // a curve of steps, drawn with its jumps
  const steps = (F, g, a, b, c, w = 2.8, dash = '', n = 1200) => { const l = []; let last; L(a, b, n).forEach(x => { const y = g(x); if (last !== undefined && y !== last) l.push([x, last]); l.push([x, y]); last = y; }); return F.curve(l, c, w, dash); };

  /* ---------- the 23 flights ---------- */
  const O = LOGIT.ORINGS, OX = O.map(q => [q[0]]), OY = O.map(q => q[1]), one = hold(() => TREES.grow(OX, OY, { depth: 1 })), all = hold(() => TREES.grow(OX, OY)), logit = hold(() => LOGIT.fit(OX, OY));
  const seen = {}, stack = O.map(([T, y]) => { const k = T + '|' + y; seen[k] = (seen[k] || 0) + 1; return [T, y, seen[k] - 1]; }), marks = F => stack.map(([T, y, k]) => dot([F.X(T), F.Y(y) + (y ? 1 : -1) * k * 9], y ? 'comp' : 'exp', 4.2, !y)).join('');
  const temps = { xmin: 50, xmax: 84, xt: [50, 60, 70, 80], ymin: -0.2, ymax: 1.2, yt: [0, 0.5, 1], fy: v => f(v, 1) };
  add('tree', { w: 704, h: 268, label: 'Left: a tree with one question, colder than 64.5 degrees Fahrenheit? Yes leads to 4 flights, all with distress. No leads to 19 flights, 3 with distress. Right: the same tree as a function of the temperature, a step from 1 to 0.16 at 64.5 degrees, beside the smooth curve of logistic regression.', draw() {
    const F = frame({ x0: 400, y0: 34, w: 280, h: 178, ...temps, xlab: 'temperature of the joint, °F', dx: 34 }), t = one();
    let s = text([20, 18], 'one question', { cls: 'state' }) + line([180, 84], [90, 164], 'mach', 2) + line([180, 84], [270, 164], 'mach', 2) + box(74, 40, 212, 48, 'accent', 2.2) + text([180, 60], '23 flights, 7 with distress', mid) + text([180, 79], `colder than ${f(t.root.t, 1)} °F?`, { ...mid, c: 'accent' }) + text([122, 118], 'yes', { at: 'end' }) + text([238, 118], 'no', {});
    s += box(20, 164, 140, 48, 'comp', 2.2) + text([90, 184], '4 of 4', mid) + text([90, 203], 'p = 1', { ...mid, c: 'comp' }) + box(200, 164, 140, 48, 'exp', 2.2) + text([270, 184], '3 of 19', mid) + text([270, 203], 'p = 0.16', { ...mid, c: 'exp' });
    return s + text([400, 18], 'the same as a curve', { cls: 'state' }) + F.svg + F.curve(L(50, 84).map(T => [T, logit().p([T])]), 'mach', 2, '6 4') + steps(F, T => t.at([T]), 50, 84, 'accent') + marks(F) + text([F.X(70.5), F.Y(0.5)], 'logistic curve', { c: 'mach', halo: true }); } });
  const gini = (l) => { const p = sum(l) / l.length; return 2 * p * (1 - p); }, splits = hold(() => { const T = [...new Set(O.map(q => q[0]))]; return T.slice(1).map((b, i) => { const t = (T[i] + b) / 2, A = O.filter(q => q[0] < t).map(q => q[1]), B = O.filter(q => q[0] > t).map(q => q[1]); return { t, A, B, G: (A.length * gini(A) + B.length * gini(B)) / 23 }; }); });
  add('impurity', { w: 704, h: 236, label: 'The mean impurity after the split for each of the 15 possible limits of the temperature. Without a split it is 0.42. It is lowest, 0.22, at 64.5 degrees.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 150, xmin: 53, xmax: 81, ymin: 0, ymax: 0.5, xt: [55, 60, 65, 70, 75, 80], yt: [0, 0.1, 0.2, 0.3, 0.4, 0.5], fy: v => f(v, 1), xlab: 'limit in the question, °F', dx: 38 }), l = splits(), b = l.reduce((a, q) => (q.G < a.G ? q : a));
    return text([60, 18], 'mean impurity of the two groups', { cls: 'state' }) + F.svg + F.curve([[53, gini(OY)], [81, gini(OY)]], 'mach', 1.8, '6 4') + F.curve(l.map(q => [q.t, q.G]), 'accent', 1.6) + l.map(q => dot([F.X(q.t), F.Y(q.G)], 'accent', q === b ? 7 : 4)).join('') + text([510, F.Y(gini(OY)) + 4], `before the split: ${f(gini(OY), 2)}`, { c: 'mach' }) + text([F.X(b.t) + 12, F.Y(b.G) + 6], `best: ${f(b.t, 1)} °F, ${f(b.G, 2)}`, { c: 'accent', halo: true }); } });
  add('islands', { w: 704, h: 236, label: 'The tree that asks until every group is pure or has one temperature: 1 in the cold, 0 from 64.5 degrees on, but two narrow islands of one half at 70 and at 75 degrees.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 150, ...temps, xlab: 'temperature of the joint, °F', dx: 34 });
    return text([60, 18], 'probability of distress from the full tree', { cls: 'state' }) + F.svg + steps(F, T => all().at([T]), 50, 84, 'accent') + marks(F) + text([512, 80], `${all().leaves} leaves`, { c: 'accent' }) + text([512, 104], 'an island for each', {}) + text([512, 122], 'warm flight with distress', {}); } });

  /* ---------- the airfoil noise ---------- */
  const X = r => [r.f, r.a, r.c, r.U, r.d], ALL = hold(() => NOISE.tests.filter(t => t.p !== 2).flatMap((t, k) => t.f.map((q, i) => ({ f: log10(q), a: t.a, c: t.c, U: t.U, d: log10(t.d), y: t.L[i], p: t.p, k })))), TR = hold(() => ALL().filter(r => !r.p)), TU = hold(() => ALL().filter(r => r.p)), Y = l => l.map(r => r.y);
  const XS = r => [...X(r), r.f + r.d - log10(r.U)], XT = r => [...XS(r), r.f + log10(r.c) - log10(r.U)], score = (g, l, F = X) => TREES.rms(g, l.map(F), Y(l)), wood = (l, o = {}, F = X) => TREES.forest(l.map(F), Y(l), { trees: 300, seed: 1, ...o });
  const depths = hold(() => Array.from({ length: 16 }, (_, d) => { const t = TREES.grow(TR().map(X), Y(TR()), { depth: d }); return { d, n: t.leaves, tr: score(t.at, TR()), tu: score(t.at, TU()) }; })), full = hold(() => { const t = TREES.grow(TR().map(X), Y(TR())); return { n: t.leaves, d: t.depth, tr: score(t.at, TR()), tu: score(t.at, TU()) }; });
  const forest = hold(() => wood(TR())), forest2 = hold(() => wood(TR(), { tries: 2 })), forestS = hold(() => wood(TR(), {}, XS)), forestT = hold(() => wood(TR(), {}, XT));

  // one spectrum: chord 0.3048 m, 39.6 m/s, 0 degrees, 19 rows, a training test
  const S0 = hold(() => { const t = NOISE.tests.find(t => t.c === 0.3048 && t.U === 39.6 && t.a === 0); if (t.p) throw new Error('not a training test'); return { x: t.f.map(q => [log10(q)]), y: t.L }; }), hz = v => (v < 2.9 ? String(round(10 ** v)) : `${round(10 ** v / 1000)}k`), spec = o => frame({ xmin: 2.2, xmax: 4.2, ymin: 105, ymax: 132, xt: [log10(200), 3, log10(5000), 4], yt: [110, 120, 130], fx: v => (v > 2.99 ? `${round(10 ** v / 1000)} 000` : String(round(10 ** v))), ...o });
  const pts = (F, l, c = 'ink', r = 3.6) => l.x.map((x, i) => dot([F.X(x[0]), F.Y(l.y[i])], c, r)).join('');
  add('stairs', { w: 704, h: 258, label: 'The sound level of one airfoil test over the frequency, 19 points with a peak of 129 decibels near 800 hertz. Three trees: one question gives two steps, three questions in a row give up to eight steps, and the full tree goes through every point.', draw() {
    return [1, 3, 99].map((d, i) => { const F = spec({ x0: 40 + 230 * i, y0: 34, w: 196, h: 170, xt: [log10(200), 3, 4], xlab: 'frequency, Hz' }), t = TREES.grow(S0().x, S0().y, { depth: d }); return text([40 + 230 * i, 18], ['one question', 'three in a row', 'until the end'][i] + `: ${t.leaves} leaves`, { cls: 'state' }) + F.svg + steps(F, x => t.at([x]), 2.2, 4.2, 'accent', 2.4, '', 700) + pts(F, S0()); }).join(''); } });
  add('leaves', { w: 704, h: 236, label: 'Error of single trees on the airfoil noise against the number of leaves, on a logarithmic scale. The training error falls from 6.9 decibels to zero at 890 leaves. The error on the tuning tests falls from 7 to 3.5 and stays there.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 150, xmin: 0, xmax: 3, ymin: 0, ymax: 8, xt: [0, 1, 2, 3], yt: [0, 2, 4, 6, 8], fx: v => 10 ** v, xlab: 'leaves', dx: 30 }), l = [...depths(), full()], e = full();
    return text([60, 18], 'RMS error, dB', { cls: 'state' }) + F.svg + F.curve(l.map(q => [log10(q.n), q.tr]), 'accent', 2.6) + F.curve(l.map(q => [log10(q.n), q.tu]), 'exp', 2.6, '7 4') + l.map(q => dot([F.X(log10(q.n)), F.Y(q.tr)], 'accent', 3) + dot([F.X(log10(q.n)), F.Y(q.tu)], 'exp', 3)).join('') + text([512, F.Y(e.tu) + 4], `tuning tests ${f(e.tu, 1)}`, { c: 'exp' }) + text([512, F.Y(e.tr) - 4], `training rows ${f(e.tr, 1)}`, { c: 'accent' }); } });
  add('wood', { w: 704, h: 276, label: 'The spectrum with 19 points. Five trees, each grown on another sample of the points, give five different staircases. The mean of 300 such trees is a much smoother curve. To the right of the last point it is level.', draw() {
    const F = spec({ x0: 60, y0: 34, w: 440, h: 190, xmax: 4.5, xt: [log10(200), 3, log10(5000), 4], xlab: 'frequency, Hz', dx: 40 }), w = TREES.forest(S0().x, S0().y, { trees: 300, seed: 4 });
    return text([60, 18], 'sound level, dB', { cls: 'state' }) + F.svg + w.list.slice(0, 5).map(t => steps(F, x => t.at([x]), 2.2, 4.5, 'mach', 1)).join('') + steps(F, x => w.at([x]), 2.2, 4.5, 'accent', 3) + pts(F, S0(), 'ink', 4) + text([512, 70], 'gray: five trees', { c: 'mach' }) + text([512, 94], 'orange: mean of 300', { c: 'accent' }) + text([512, 196], 'level outside', { c: 'accent' }) + text([512, 214], 'of the data', { c: 'accent' }); } });
  const grown = hold(() => [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 150, 200, 300].map(m => [m, score(x => forest().at(x, m), TU()), score(x => forest2().at(x, m), TU())]));
  add('many', { w: 704, h: 262, label: 'Error on the tuning tests against the number of trees, on a logarithmic scale. With all five columns at each question it falls from 4 to 2.9 decibels, with two columns chosen at random to 2.6. Beyond about 100 trees little changes.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 176, xmin: 0, xmax: 2.5, ymin: 2, ymax: 4.5, xt: [0, 1, 2], yt: [2, 3, 4], fx: v => 10 ** v, xlab: 'trees', dx: 30 }), l = grown(), e = l[l.length - 1];
    return text([60, 18], 'RMS error on the tuning tests, dB', { cls: 'state' }) + F.svg + F.curve(l.map(q => [log10(q[0]), q[1]]), 'exp', 2.6, '7 4') + F.curve(l.map(q => [log10(q[0]), q[2]]), 'accent', 2.8) + text([512, F.Y(e[1]) + 1], `all 5 columns: ${f(e[1], 1)}`, { c: 'exp' }) + text([512, F.Y(e[2]) + 9], `2 of 5 columns: ${f(e[2], 1)}`, { c: 'accent' }); } });
  // four answers to "how good is the forest?"
  const folds = hold(() => { const N = NU.random(3), l = TR(), T = [...new Set(l.map(r => r.k))], by = new Map(T.map((k, i) => [k, i % 5])), any = l.map(() => floor(N() * 5)); return [(r, i) => any[i], r => by.get(r.k)].map(g => { let s = 0; for (let k = 0; k < 5; k++) { const a = l.filter((r, i) => g(r, i) !== k), b = l.filter((r, i) => g(r, i) === k), w = wood(a, { trees: 100 }); s += sum(b.map(r => (w.at(X(r)) - r.y) ** 2)); } return sqrt(s / l.length); }); });
  const four = hold(() => { const w = forest(), l = TR(); return [score(w.at, l), sqrt(sum(w.oob.map((p, i) => (p - l[i].y) ** 2)) / l.length), ...folds(), score(w.at, TU())]; });
  add('honest', { w: 704, h: 236, label: 'Five numbers for the error of the same forest. Training rows 0.7 decibels, rows left out of the samples 1.8, five random parts of the rows 2.1. With whole tests held out: 3.0 in five parts, 2.9 on the tuning tests.', draw() {
    const l = four(), T = ['training rows', 'rows left out of the sample', '5 parts of random rows', '5 parts of whole tests', 'the tuning tests'], C = ['mach', 'comp', 'comp', 'accent', 'accent'];
    return text([230, 18], 'RMS error of the same forest, dB', { cls: 'state' }) + l.map((v, i) => text([222, 50 + 34 * i], T[i], { at: 'end' }) + bar(230, 36 + 34 * i, f(v * 100, 1), 20, C[i]) + text([238 + v * 100, 51 + 34 * i], f(v, 1), {})).join('') + text([590, 84], 'too good:', { c: 'comp' }) + text([590, 102], 'neighbors of the', { c: 'comp' }) + text([590, 120], 'row were seen', { c: 'comp' }) + text([590, 160], 'new tests', { c: 'accent' }) + line([222, 208], [560, 208], 'mach', 1.2) + text([230, 226], 'one test = one spectrum of 8 to 19 rows', { c: 'mach' }); } });
  const SP = hold(() => NOISE.tests.filter(t => t.c === 0.1524 && t.a === 9.9 && t.p !== 2).sort((a, b) => a.U - b.U));
  // the peak at 0 degrees for four chords: the frequency differs by a factor of 8, the Strouhal number hardly
  const PK = hold(() => [[0.3048, 39.6], [0.2286, 39.6], [0.0508, 55.5], [0.0254, 39.6]].map(([c, U]) => { const t = NOISE.tests.find(t => t.c === c && t.U === U && t.a === 0); if (t.p > 1) throw new Error('a sealed test'); const i = t.L.indexOf(max(...t.L)); return { t, f: t.f[i], S: t.f[i] * t.d / t.U }; }));
  add('strouhal', { w: 704, h: 282, label: 'Four spectra at zero angle of attack for chords from 25 to 305 millimeters. Left, over the frequency, the peaks lie between 800 and 6300 hertz. Right, over the Strouhal number f delta over U, all four peaks lie near 0.06.', draw() {
    const C = ['exp', 'mach', 'accent', 'comp'], K = ['7 4', '2 4', '', '10 4'], F = frame({ x0: 50, y0: 34, w: 270, h: 184, xmin: 2.2, xmax: 4.3, ymin: 105, ymax: 140, xt: [log10(200), 3, log10(5000), 4], yt: [110, 120, 130, 140], fx: v => f(10 ** v, 0), xlab: 'frequency f, Hz', dx: 34 }), G = frame({ x0: 384, y0: 34, w: 270, h: 184, xmin: -2, xmax: 0, ymin: 105, ymax: 140, xt: [-2, -1, 0], yt: [110, 120, 130, 140], fx: v => String(+(10 ** v).toFixed(2)), xlab: 'f δ / U', dx: 34 });
    return text([50, 18], 'sound level, dB', { cls: 'state' }) + text([384, 18], 'the same rows over one combined number', { cls: 'state' }) + F.svg + G.svg + PK().map(({ t }, i) => F.curve(t.f.map((q, j) => [log10(q), t.L[j]]), C[i], 2.4, K[i]) + G.curve(t.f.map((q, j) => [log10(q * t.d / t.U), t.L[j]]), C[i], 2.4, K[i]) + line([50 + 160 * i, 270], [80 + 160 * i, 270], C[i], 2.4, K[i]) + text([88 + 160 * i, 274], `c = ${f(1000 * t.c, 0)} mm`, { c: C[i] })).join(''); } });

  // outside: the fastest tests are held out
  const poly3 = (l, deg = 3, al = 1) => { const R = l.map(X), std = R => { const m = R[0].map((_, j) => sum(R.map(r => r[j])) / R.length), d = m.map((v, j) => sqrt(sum(R.map(r => (r[j] - v) ** 2)) / R.length)); return x => x.map((v, j) => (v - m[j]) / d[j]); }, z = std(R), P = x => { const o = [], u = z(x), rec = (i, k, v) => { for (let j = i; j < 5; j++) { o.push(v * u[j]); if (k > 1) rec(j, k - 1, v * u[j]); } }; rec(0, deg, 1); return o; }, Q = R.map(P), q = std(Q), H = Q.map(q), y0 = sum(Y(l)) / l.length, n = H[0].length, A = Array.from({ length: n }, (_, i) => Array.from({ length: n }, (_, j) => sum(H.map(r => r[i] * r[j])) + (i === j ? al : 0))), c = NU.cholSolve(NU.chol(A), H[0].map((_, i) => sum(H.map((r, k) => r[i] * (l[k].y - y0))))); return x => y0 + sum(q(P(x)).map((v, i) => v * c[i])); };
  const away = hold(() => [31.7, 39.6, 55.5, 71.3].map(U => { const a = ALL().filter(r => r.U !== U), b = ALL().filter(r => r.U === U), w = wood(a, { trees: 200 }), m = sum(Y(a)) / a.length, c = poly3(a), l = poly3(a, 1); return { U, n: b.length, mean: score(() => m, b), wood: score(w.at, b), cubic: score(c, b), line: score(l, b), w, c, l, off: sum(b.map(r => w.at(X(r)) - r.y)) / b.length }; }));
  // one case that was measured at all four speeds: 9.9 degrees, chord 0.1524 m, 1000 Hz. The thickness of the boundary layer between the speeds is interpolated
  const speed = hold(() => { const T = SP(), D = U => { const i = min(2, max(0, T.filter(t => t.U <= U).length - 1)), a = T[i], b = T[i + 1]; return log10(a.d) + (log10(b.d) - log10(a.d)) * (log10(U) - log10(a.U)) / (log10(b.U) - log10(a.U)); }, q = away()[3]; return { T: T.map(t => [t.U, t.L[t.f.indexOf(1000)]]), at: (g, U) => g([3, 9.9, 0.1524, U, D(U)]), q }; });
  // all frequencies above 5 kHz held out, and the silhouette of data without groups: each scaled column drawn evenly between its ends
  const high = hold(() => { const a = ALL().filter(r => r.f < 3.7), b = ALL().filter(r => r.f > 3.7), w = wood(a, { trees: 200 }), c = poly3(a), l = poly3(a, 1); return { n: b.length, wood: score(w.at, b), cubic: score(c, b), line: score(l, b), off: sum(b.map(r => w.at(X(r)) - r.y)) / b.length }; });
  add('outside', { w: 704, h: 286, label: 'Sound level at 1000 hertz against the speed for one airfoil. The models have seen 31.7, 39.6 and 55.5 meters per second. At 71.3 the forest stays level, the cubic curve leaves far from the measured value, and the straight line continues.', draw() {
    const s = speed(), F = frame({ x0: 60, y0: 34, w: 440, h: 200, xmin: 28, xmax: 76, ymin: 100, ymax: 150, xt: [30, 40, 50, 60, 70], yt: [100, 110, 120, 130, 140, 150], xlab: 'speed U, m/s', dx: 40 }), l = L(28, 76, 190), g = h => l.map(U => [U, s.at(h, U)]);
    return text([60, 18], 'sound level at 1000 Hz, dB', { cls: 'state' }) + area([[F.X(57), 34], [500, 34], [500, 234], [F.X(57), 234]], 'soft', '', 0) + F.svg + F.curve(g(s.q.l), 'mach', 2.2, '2 4') + F.curve(g(s.q.c), 'exp', 2.6, '7 4') + steps(F, U => s.at(s.q.w.at, U), 28, 76, 'accent', 2.8, '', 400) + s.T.map((q, i) => dot([F.X(q[0]), F.Y(q[1])], i < 3 ? 'ink' : 'comp', 5.5, i === 3)).join('') + text([F.X(66), 52], 'not in the training', { ...mid, c: 'mach' }) + text([512, 90], 'forest', { c: 'accent' }) + text([512, 112], 'cubic', { c: 'exp' }) + text([512, 134], 'line', { c: 'mach' }) + text([512, 170], 'full dots: seen', {}) + text([512, 192], 'open dot: held out', { c: 'comp' }); } });
  // which column matters: share of the fall of the sum of squares, and the loss of accuracy when one column of the tuning rows is mixed
  const noD = hold(() => { const F = r => X(r).slice(0, 4), w = wood(TR(), {}, F); return { e: score(w.at, TU(), F), gain: w.gain }; }), matter = hold(() => { const w = forest(), l = TU().map(X), y = Y(TU()), e0 = TREES.rms(w.at, l, y), r = NU.random(9), mixed = [0, 1, 2, 3, 4].map(j => { let s = 0; for (let k = 0; k < 10; k++) { const c = l.map(x => x[j]); for (let i = c.length - 1; i > 0; i--) { const q = floor(r() * (i + 1)); [c[i], c[q]] = [c[q], c[i]]; } s += TREES.rms(w.at, l.map((x, i) => x.map((v, m) => (m === j ? c[i] : v))), y) / 10; } return s - e0; }); return { gain: w.gain, mixed, e0 }; });
  add('matter', { w: 704, h: 236, label: 'Importance of the five columns for the forest, by two measures: the share of the fall in the training, and the additional error when the column is mixed. Frequency and thickness come first in both, 37 and 43 percent, 5.9 and 3.4 decibels. The angle of attack has 5 percent and 0.2 decibels.', draw() {
    const m = matter(), T = ['frequency', 'angle of attack', 'chord', 'speed', 'thickness δ'], g = max(...m.gain), q = max(...m.mixed);
    return text([150, 18], 'share of the fall in training', { cls: 'state' }) + text([440, 18], 'more error when mixed, dB', { cls: 'state' }) + T.map((t, i) => { const y = 38 + 38 * i; return text([142, y + 16], t, { at: 'end' }) + bar(150, y, f(200 * m.gain[i] / g, 1), 22, 'exp') + text([158 + 200 * m.gain[i] / g, y + 16], f(100 * m.gain[i], 0) + '%', {}) + bar(440, y, f(200 * max(0, m.mixed[i]) / q, 1), 22, 'accent') + text([448 + 200 * max(0, m.mixed[i]) / q, y + 16], f(m.mixed[i], 1), {}); }).join(''); } });
  const boosted = hold(() => { const b = TREES.boost(TR().map(X), Y(TR()), { trees: 1000, rate: 0.1, depth: 3 }), s = TREES.boost(TR().map(XT), Y(TR()), { trees: 1000, rate: 0.1, depth: 3 }), M = [1, 2, 3, 5, 7, 10, 15, 20, 30, 50, 70, 100, 150, 200, 300, 500, 700, 1000]; return { l: M.map(m => [m, score(x => b.at(x, m), TR()), score(x => b.at(x, m), TU())]), s: score(s.at, TU(), XT) }; });
  add('boost', { w: 704, h: 262, label: 'Error of a sum of small trees against their number, on a logarithmic scale. Both errors fall slowly from 6.5 decibels. After 1000 trees the training error is 0.9 and the error on the tuning tests 2.6.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 176, xmin: 0, xmax: 3, ymin: 0, ymax: 7, xt: [0, 1, 2, 3], yt: [0, 2, 4, 6], fx: v => 10 ** v, xlab: 'small trees added', dx: 30 }), l = boosted().l, e = l[l.length - 1];
    return text([60, 18], 'RMS error, dB', { cls: 'state' }) + F.svg + F.curve(l.map(q => [log10(q[0]), q[1]]), 'accent', 2.6) + F.curve(l.map(q => [log10(q[0]), q[2]]), 'exp', 2.6, '7 4') + text([512, F.Y(e[2]) + 4], `tuning tests ${f(e[2], 1)}`, { c: 'exp' }) + text([512, F.Y(e[1]) + 4], `training rows ${f(e[1], 1)}`, { c: 'accent' }); } });

  /* ---------- live: one spectrum, trees and samples ---------- */
  add('live', { w: 704, h: 322, label: 'The spectrum with 19 points, single trees in gray and their mean in orange.',
    specs: [{ k: 'd', label: 'Questions in a row', unit: '', min: 1, max: 8, step: 1, v: 8, dec: 0 }, { k: 'l', label: 'Smallest leaf, points', unit: '', min: 1, max: 6, step: 1, v: 1, dec: 0 }, { k: 'n', label: 'Trees', unit: '', min: 1, max: 100, step: 1, v: 1, dec: 0 }, { k: 's', label: 'Sample', unit: '', min: 1, max: 20, step: 1, v: 1, dec: 0 }],
    draw(V) {
      const D = S0(), half = { x: D.x.filter((_, i) => i % 3 !== 1), y: D.y.filter((_, i) => i % 3 !== 1) }, rest = { x: D.x.filter((_, i) => i % 3 === 1), y: D.y.filter((_, i) => i % 3 === 1) }, w = TREES.forest(half.x, half.y, { trees: V.n, depth: V.d, leaf: V.l, seed: V.s }), F = spec({ x0: 60, y0: 34, w: 400, h: 230, xmax: 4.5, xlab: 'frequency, Hz', dx: 40 });
      return text([60, 18], 'sound level, dB', { cls: 'state' }) + F.svg + w.list.slice(0, 8).map(t => steps(F, x => t.at([x]), 2.2, 4.5, 'mach', 1, '', 400)).join('') + steps(F, x => w.at([x]), 2.2, 4.5, 'accent', 3, '', 700) + pts(F, half, 'ink', 4.2) + rest.x.map((x, i) => dot([F.X(x[0]), F.Y(rest.y[i])], 'exp', 4.2, true)).join('') + FIG.rows(486, 60, 200, [['Error, full dots, dB', f(TREES.rms(w.at, half.x, half.y), 2), 'accent'], ['Error, open dots, dB', f(TREES.rms(w.at, rest.x, rest.y), 2), 'exp'], ['Leaves, first tree', w.list[0].leaves]], 30) + text([486, 200], 'full dots: training', {}) + text([486, 222], 'open dots: left out', { c: 'exp' }); } });

  /* ---------- groups ---------- */
  const COL = ['accent', 'exp', 'comp', 'mach'], clouds = (seed, l) => { const N = NU.normal(seed); return l.flatMap(([x, y, sx, sy, n]) => Array.from({ length: n }, () => [x + sx * N(), y + sy * N()])); }, cross = (p, c, r = 7) => line([p[0] - r, p[1] - r], [p[0] + r, p[1] + r], c, 3.4) + line([p[0] - r, p[1] + r], [p[0] + r, p[1] - r], c, 3.4);
  const CL = hold(() => clouds(12, [[2, 2, 0.7, 0.7, 25], [6, 3, 0.7, 0.7, 25], [3.8, 6, 0.7, 0.7, 25]])), walk = hold(() => GROUPS.run(CL(), [[1, 5], [2, 7], [7, 6]]));
  const plane = (i, n, o = {}) => { const w = n === 3 ? 206 : 160, g = n === 3 ? 234 : 178; return frame({ x0: 26 + g * i, y0: 34, w, h: w, xmin: 0, xmax: 8, ymin: 0, ymax: 8, xt: [0, 4, 8], yt: [0, 4, 8], ...o }); };
  add('walk', { w: 736, h: 236, label: 'k-means in four pictures on 75 points in three clouds. 1: three centers are placed badly and each point goes to the nearest one. 2: each center moves to the mean of its points. 3: the points choose again. 4: at the end each cloud has its own center.', draw() {
    const l = walk(), e = l[l.length - 1], P = [[l[0].C, l[0].g, '1. choose the nearest'], [l[1].C, l[0].g, '2. move to the mean'], [l[1].C, l[1].g, '3. choose again'], [e.C, e.g, `after ${l.length - 1} rounds`]];
    return P.map(([C, g, t], i) => { const F = plane(i, 4); return text([26 + 178 * i, 18], t, { cls: 'state' }) + F.svg + CL().map((p, k) => dot([F.X(p[0]), F.Y(p[1])], COL[g[k]], 2.6, g[k] === 1)).join('') + (i === 1 ? C.map((c, k) => arrow([F.X(l[0].C[k][0]), F.Y(l[0].C[k][1])], [F.X(c[0]), F.Y(c[1])], 'ink', 1.6)).join('') : '') + C.map(c => cross([F.X(c[0]), F.Y(c[1])], 'ink', 6)).join(''); }).join(''); } });
  const RE = [[0, 0], [0, 1], [4, 0], [4, 1]], stuck = hold(() => [[0, 1], [0, 2]].map(s => { const r = GROUPS.run(RE, s.map(i => RE[i])); return r[r.length - 1]; }));
  add('stuck', { w: 704, h: 188, label: 'Four points at the corners of a rectangle, 4 wide and 1 high. Left: started from the two left corners, k-means ends with an upper and a lower group, sum of squares 16. Right: started from two corners at different ends, it ends with a left and a right group, sum of squares 1.', draw() {
    return stuck().map((r, i) => { const F = frame({ x0: 40 + 350 * i, y0: 34, w: 280, h: 98, xmin: -0.7, xmax: 4.7, ymin: -0.45, ymax: 1.45, xt: [0, 2, 4], yt: [0, 1] }), s = [[0, 1], [0, 2]][i]; return text([40 + 350 * i, 18], `start at ${s.map(k => 'ABCD'[k]).join(' and ')}: J = ${f(r.J, 0)}`, { cls: 'state' }) + F.svg + RE.map((p, k) => dot([F.X(p[0]), F.Y(p[1])], COL[r.g[k]], 6.5, r.g[k] === 1) + text([F.X(p[0]) + 11, F.Y(p[1]) + 5], 'ABCD'[k], {})).join('') + r.C.map(c => cross([F.X(c[0]), F.Y(c[1])], 'ink', 6)).join('') + text([40 + 350 * i, 178], i ? 'the lowest value' : 'no point wants to change, and no center', { c: i ? 'exp' : 'comp' }); }).join(''); } });
  // flight states: altitude in m, speed in m/s; low and slow, low and fast, high and fast
  const FL = hold(() => clouds(5, [[2300, 80, 700, 9, 30], [2500, 210, 700, 11, 30], [9500, 225, 900, 9, 30]])), boxes = hold(() => { const Z = GROUPS.scale(FL()), u = NU.random(4), E = [0, 1].map(j => { const c = Z.map(z => z[j]); return [Math.min(...c), Math.max(...c)]; }); return Array.from({ length: 20 }, (_, k) => { const V = Z.map(() => E.map(([a, b]) => a + (b - a) * u())); return GROUPS.silhouette(V, GROUPS.best(V, 3, { tries: 8, seed: k + 1 }).g); }); }), units = hold(() => { const Z = GROUPS.scale(FL()); return [GROUPS.best(FL(), 3, { tries: 20 }), GROUPS.best(Z, 3, { tries: 20 })].map(r => r.g); });
  add('units', { w: 704, h: 262, label: 'Ninety flight states, altitude against speed, in three clouds: low and slow, low and fast, high and fast. Left, with meters and meters per second as they are, k-means cuts by altitude alone and mixes slow and fast flight. Right, with scaled columns, it finds the three clouds.', draw() {
    return units().map((g, i) => { const F = frame({ x0: 54 + 344 * i, y0: 34, w: 270, h: 176, xmin: 40, xmax: 280, ymin: -1000, ymax: 13000, xt: [50, 150, 250], yt: [0, 5000, 10000], xlab: 'speed, m/s', dx: 46 }); return text([54 + 344 * i, 18], ['altitude, m. Groups from m and m/s', 'altitude, m. Groups from scaled columns'][i], { cls: 'state' }) + F.svg + FL().map((p, k) => { const q = [F.X(p[1]), F.Y(p[0])], c = g[k]; return c === 2 ? line([q[0] - 4, q[1]], [q[0] + 4, q[1]], 'comp', 2.2) + line([q[0], q[1] - 4], [q[0], q[1] + 4], 'comp', 2.2) : dot(q, COL[c], 3.6, c === 1); }).join(''); }).join(''); } });
  const BZ = hold(() => GROUPS.scale(CLASSIC.bearings)), counts = hold(() => [2, 3, 4, 5, 6, 7, 8].map(k => { const r = GROUPS.best(BZ(), k, { tries: 30 }); return { k, J: r.J / BZ().length, s: GROUPS.silhouette(BZ(), r.g), r }; }));
  add('elbow', { w: 704, h: 252, label: 'Left: the mean squared distance to the center for the bearing data against the number of groups. It falls all the way from 4 at one group to 0.2 at eight, with a soft bend at two or three. Right: the silhouette, 0.84 for two groups, 0.81 for three, then about 0.7.', draw() {
    const l = counts(), F = frame({ x0: 50, y0: 34, w: 270, h: 160, xmin: 1, xmax: 8, ymin: 0, ymax: 4, xt: [1, 2, 3, 4, 5, 6, 7, 8], yt: [0, 1, 2, 3, 4], xlab: 'number of groups k', dx: 30 }), G = frame({ x0: 394, y0: 34, w: 270, h: 160, xmin: 1, xmax: 8, ymin: 0, ymax: 1, xt: [1, 2, 3, 4, 5, 6, 7, 8], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'number of groups k', dx: 30 });
    return text([50, 18], 'mean squared distance J/m', { cls: 'state' }) + text([394, 18], 'silhouette', { cls: 'state' }) + F.svg + G.svg + F.curve([[1, 4], ...l.map(q => [q.k, q.J])], 'accent', 2.4) + [[1, 4], ...l.map(q => [q.k, q.J])].map(q => dot([F.X(q[0]), F.Y(q[1])], 'accent', 4)).join('') + G.curve(l.map(q => [q.k, q.s]), 'exp', 2.4) + l.map(q => dot([G.X(q.k), G.Y(q.s)], 'exp', 4)).join(''); } });
  const bear = hold(() => { const g = counts()[2].r.g, m = [0, 1, 2, 3].map(k => { const l = g.map((v, i) => (v === k ? i : -1)).filter(i => i >= 0); return { k, l, mid: l[l.length >> 1] }; }).sort((a, b) => a.mid - b.mid); return { m, of: g.map(v => m.findIndex(q => q.k === v)) }; });
  add('bearings', { w: 704, h: 306, label: 'The vibration of four bearings over seven days, and below it a strip with the group of each reading. k-means with four groups was not told the time, but its groups follow each other: the first until 4.9 days, the second from 4.9 to 6.3 days with a return to the first for ten hours, the third to 6.7 days and the fourth at the end. The last two readings, at standstill, are in the first group again.', draw() {
    const D = CLASSIC.days, F = frame({ x0: 60, y0: 34, w: 500, h: 166, xmin: 0, xmax: 7, ymin: 0, ymax: 0.7, xt: [0, 1, 2, 3, 4, 5, 6, 7], yt: [0, 0.2, 0.4, 0.6], fy: v => f(v, 1), dx: 34 }), C = ['exp', 'mach', 'accent', 'comp'], b = bear(); let s = text([60, 18], 'size of the vibration', { cls: 'state' }) + F.svg;
    [[3, 'mach', 1.2], [2, 'mach', 1.2], [1, 'mach', 1.2], [0, 'ink', 2.2]].forEach(([j, c, w]) => { s += F.curve(CLASSIC.bearings.map((r, i) => [D[i], r[j]]), c, w); });
    s += text([570, F.Y(0.45)], 'bearing 1', {}) + text([570, F.Y(0.13)], 'bearings 2 to 4', { c: 'mach' });
    b.of.forEach((g, i) => { s += line([F.X(D[i]), 232 + 11 * g], [F.X(D[i]), 241 + 11 * g], C[g], 1); }); return s + text([570, 246], 'group of', {}) + text([570, 264], 'each reading', {}) + text([310, 300], 'days', { cls: 'axlab', at: 'middle' }) + [0, 1, 2, 3].map(g => text([52, 241 + 11 * g], g + 1, { cls: 'tick', at: 'end' })).join(''); } });
  // three clouds that k-means gets wrong, or that are none
  const odd = hold(() => { const u = NU.random(21), N = NU.normal(8), A = Array.from({ length: 90 }, () => [0.6 + 6.8 * u(), 0.6 + 6.8 * u()]), B = [0, 1].flatMap(k => Array.from({ length: 45 }, () => { const s = -3 + 6 * u(); return [4 + s + (k ? 0.75 : -0.75), 4 + s - (k ? 0.75 : -0.75) + 0.22 * N()]; })), R = Array.from({ length: 60 }, (_, i) => { const t = 2 * PI * i / 60; return [4 + 3.1 * cos(t) + 0.15 * N(), 4 + 3.1 * sin(t) + 0.15 * N()]; }).concat(Array.from({ length: 30 }, () => [4 + 0.45 * N(), 4 + 0.45 * N()])); return [[A, 3], [B, 2], [R, 2]].map(([l, k]) => ({ l, k, r: GROUPS.best(l, k, { tries: 30 }) })); });
  add('odd', { w: 736, h: 262, label: 'Three results of k-means. Left: 90 points spread evenly over a square, without any groups, are divided into three. Middle: two long parallel clouds are cut across instead of along. Right: a ring around a core is cut into two halves.', draw() {
    return odd().map((q, i) => { const F = plane(i, 3, { x0: 30 + 238 * i }); return text([30 + 238 * i, 18], ['no groups at all', 'long groups', 'a ring around a core'][i], { cls: 'state' }) + F.svg + q.l.map((p, k) => dot([F.X(p[0]), F.Y(p[1])], COL[q.r.g[k]], 3, q.r.g[k] === 1)).join('') + q.r.C.map(c => cross([F.X(c[0]), F.Y(c[1])], 'ink', 6)).join(''); }).join(''); } });
  /* ---------- extension: a mixture in one dimension ---------- */
  const phi = (x, m, s) => exp(-(((x - m) / s) ** 2) / 2) / s / sqrt(2 * PI), MX = { w: [0.7, 0.3], m: [0, 3], s: [1, 1] }, share = x => { const a = MX.w[0] * phi(x, 0, 1), b = MX.w[1] * phi(x, 3, 1); return b / (a + b); };
  add('mix', { w: 704, h: 262, label: 'Two bell curves with the weights 0.7 and 0.3, centers at 0 and 3, and their sum. The share of the second group rises from 0 to 1 between 0.5 and 3 and is one half at 1.78, to the right of the middle.', draw() {
    const F = frame({ x0: 60, y0: 34, w: 440, h: 176, xmin: -3, xmax: 6, ymin: 0, ymax: 1, xt: [-2, 0, 2, 4, 6], yt: [0, 0.5, 1], fy: v => f(v, 1), xlab: 'reading x', dx: 34 }), l = L(-3, 6, 180), x = 1.5 + Math.log(0.7 / 0.3) / 3;
    return text([60, 18], 'two groups, and the share of the second', { cls: 'state' }) + F.svg + area([[F.X(-3), F.Y(0)], ...l.map(q => [F.X(q), F.Y(0.7 * phi(q, 0, 1))]), [F.X(6), F.Y(0)]], 'soft', 'exp', 2) + F.curve(l.map(q => [q, 0.3 * phi(q, 3, 1)]), 'comp', 2.4, '7 4') + F.curve(l.map(q => [q, share(q)]), 'accent', 2.8) + dot([F.X(x), F.Y(0.5)], 'accent', 5) + text([F.X(x) + 10, F.Y(0.5) + 5], `one half at ${f(x, 2)}`, { c: 'accent', halo: true }) + text([512, 60], 'share of group 2', { c: 'accent' }) + text([512, 150], 'group 1, weight 0.7', { c: 'exp' }) + text([512, 172], 'group 2, weight 0.3', { c: 'comp' }); } });

  FIG.tg = { one, all, splits, gini, depths, full, forest, forest2, forestS, forestT, grown, four, away, high, boxes, speed, matter, boosted, walk, stuck, counts, bear, odd, share, S0, ALL, TR, TU, X, XS, XT, score, wood, poly3, SP, PK, noD, FL, units,  BZ, CL, MX };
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
