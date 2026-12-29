md(r"""
# Eigenvalues and eigenvectors in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/eigenvalues-and-eigenvectors.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/which-directions-stay.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Two rows: by hand, by program, in a picture
2. A symmetric positive definite matrix, built from its eigenvectors
3. A ball becomes an ellipsoid: orthogonal and unitary transformations
4. The same rule many times, and a matrix with a million rows
5. Principal stresses
6. Two modes of a Boeing 747
7. Extension: stable, and still growing first
8. Exercises

Parts 1 to 3 build on the examples of the course in 2024 to 2026.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. The notebook needs no data files.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import time
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import expm
from scipy.sparse import diags
from scipy.sparse.linalg import eigsh
from IPython.display import Math, display

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

def eig(A):
    "np.linalg.eig, without imaginary parts that are zero: new versions of NumPy always return complex numbers."
    lam, V = np.linalg.eig(A)
    return np.real_if_close(lam), np.real_if_close(V)

def tex(A, digits=3):
    "A matrix or a vector (as a column) in LaTeX."
    A = np.atleast_2d(np.asarray(A)); A = A.T if A.shape[0] == 1 else A
    return r"\begin{pmatrix}" + r"\\".join(" & ".join(f"{x:.{digits}g}" for x in row) for row in A) + r"\end{pmatrix}"
""")
md(r"""
## 1. Two rows: by hand, by program, in a picture

An eigenvector $\boldsymbol v$ of $\mathbf A$ is only stretched, never turned:

$$\mathbf A\boldsymbol v=\lambda\boldsymbol v,\qquad \boldsymbol v\neq\boldsymbol 0 .$$

For two rows the eigenvalues follow from the trace and the determinant. We compare this with `np.linalg.eig`, called by the small function `eig` above. **The eigenvectors are the columns of `V`.**
""")
code(r"""
A = np.array([[1.0, 2.0], [3.0, 4.0]])
tr, det = np.trace(A), np.linalg.det(A)
by_hand = tr / 2 + np.array([-1, 1]) * np.sqrt((tr / 2)**2 - det)

lam, V = eig(A)
print("by hand :", by_hand)
print("program :", lam)
print("trace and sum      :", tr, lam.sum())
print("determinant, product:", round(det, 6), round(lam.prod(), 6))
for j in range(2):
    v = V[:, j]                                            # a column, not a row
    display(Math(rf"\lambda_{j+1}={lam[j]:.3f},\quad \boldsymbol v_{j+1}={tex(v)},\quad \mathbf A\boldsymbol v_{j+1}={tex(A @ v)}=\lambda_{j+1}\boldsymbol v_{j+1}"))
assert np.allclose(A @ V, V * lam) and np.allclose(np.sort(lam), by_hand)
""")
md(r"""
The vectors have length 1. Their sign is free: $-\boldsymbol v$ is just as good. A picture shows more than the numbers. We send many points of the unit circle through $\mathbf A$.
""")
code(r"""
def picture(A, ax, title, legend="lower right"):
    "Unit circle (gray), its image (black), and the real eigenvectors before and after."
    t = np.linspace(0, 2 * np.pi, 200); circle = np.vstack([np.cos(t), np.sin(t)]); image = A @ circle
    ax.plot(*circle, color=GRAY, ls=":"); ax.plot(*image, color="k", lw=1.2)
    lam, V = eig(A); m = 1.1 * np.abs(image).max()
    if np.isrealobj(lam):
        for l, v, c in zip(lam, V.T, (ORANGE, BLUE)):
            ax.plot([-9 * v[0], 9 * v[0]], [-9 * v[1], 9 * v[1]], color=c, ls="--", lw=0.8)
            ax.annotate("", l * v, (0, 0), arrowprops=dict(arrowstyle="-|>", color=c, lw=2.5))
            ax.plot(*v, "o", color=c, label=rf"$\lambda={l:.2f}$")
        ax.legend(loc=legend, fontsize=10)
    ax.set(xlim=(-m, m), ylim=(-m, m), aspect="equal", title=title)

fig, ax = plt.subplots(1, 2, figsize=(10, 5))
picture(A, ax[0], "not symmetric"); picture(np.array([[3.0, -2.0], [-2.0, 3.0]]), ax[1], "symmetric", "lower left")
plt.tight_layout(); plt.show()
print("v1 . v2 =", round(V[:, 0] @ V[:, 1], 4), " angle", round(np.degrees(np.arccos(abs(V[:, 0] @ V[:, 1]))), 1), "degrees")
""")
md(r"""
The points mark the unit eigenvectors, the arrows their images. The arrow of the negative eigenvalue points the other way. Left, the dashed lines are not perpendicular and are not the axes of the ellipse. Right, they are both.

## 2. A symmetric positive definite matrix, built from its eigenvectors

We go backwards. Choose perpendicular unit vectors $\boldsymbol q_1,\boldsymbol q_2$ and the factors 1 and 5, and build

$$\mathbf C=\mathbf Q\boldsymbol\Lambda\mathbf Q^{\mathsf T}=\lambda_1\boldsymbol q_1\boldsymbol q_1^{\mathsf T}+\lambda_2\boldsymbol q_2\boldsymbol q_2^{\mathsf T}.$$

The QR decomposition of random numbers gives the perpendicular vectors.
""")
code(r"""
rng = np.random.default_rng(3)
Q, _ = np.linalg.qr(rng.normal(size=(2, 2)))               # columns: perpendicular, length 1
C = Q @ np.diag([1.0, 5.0]) @ Q.T
lam, W = np.linalg.eigh(C)                                 # eigh: for symmetric matrices, sorted from small to large
print("Q^T Q =", np.round(Q.T @ Q, 12).tolist())
display(Math(r"\mathbf C=" + tex(C, 4) + rf",\qquad \lambda={lam[0]:.3f},\ {lam[1]:.3f}"))
print("the same directions, up to a sign:", np.round(np.abs(np.sum(Q * W, axis=0)), 12))
x = rng.normal(size=(2, 1000)); ratio = np.sum(x * (C @ x), axis=0) / np.sum(x * x, axis=0)
print(f"x^T C x / x^T x for 1000 random x: from {ratio.min():.3f} to {ratio.max():.3f}")
""")
md(r"""
All values of $\boldsymbol x^{\mathsf T}\mathbf C\boldsymbol x$ are positive, so the matrix is **positive definite**, and the two limits are the eigenvalues. A matrix that is orthogonal is something else: it has $\mathbf Q^{\mathsf T}\mathbf Q=\mathbf I$, as `Q` has here.

This is the matrix of the earlier course. Is it symmetric positive definite, orthogonal, or both?
""")
code(r"""
old = np.array([[2.7348836, -1.98235045], [-1.98235045, 3.2651164]])
print("symmetric:", np.allclose(old, old.T), "  eigenvalues:", np.linalg.eigvalsh(old).round(6))
print("orthogonal:", np.allclose(old.T @ old, np.eye(2)))
# the usual mistake: eigh for a matrix that is not symmetric gives an answer without a warning
print("eigh of A:", np.linalg.eigh(A)[0].round(3), "  right:", np.sort(eig(A)[0]).round(3))
""")
md(r"""
## 3. A ball becomes an ellipsoid: orthogonal and unitary transformations

First stretch the axes by 2, ½ and 1, then turn the body. A turn is an **orthogonal** matrix, the real case of a **unitary** one, $\mathbf U^{*}\mathbf U=\mathbf I$. It keeps all lengths and angles.
""")
code(r"""
def turn(axis, degrees):
    "Matrix of a turn about a coordinate axis: 0, 1 or 2."
    c, s = np.cos(np.radians(degrees)), np.sin(np.radians(degrees)); i, j = [(1, 2), (2, 0), (0, 1)][axis]
    R = np.eye(3); R[i, i] = R[j, j] = c; R[i, j] = -s; R[j, i] = s
    return R

U = turn(0, 15) @ turn(1, -9) @ turn(2, 50)                # three turns in a row are a turn
S = np.diag([2.0, 0.5, 1.0])
u, w = np.meshgrid(np.linspace(0, 2 * np.pi, 41), np.linspace(0, np.pi, 21))
ball = np.stack([np.cos(u) * np.sin(w), np.sin(u) * np.sin(w), np.cos(w)])

fig = plt.figure(figsize=(12, 4.4))
for k, (M, title) in enumerate([(np.eye(3), "ball"), (S, "stretched"), (U @ S, "stretched, then turned")]):
    ax = fig.add_subplot(1, 3, k + 1, projection="3d"); X, Y, Z = np.einsum("ij,j...->i...", M, ball)
    ax.plot_surface(X, Y, Z, facecolors=plt.cm.viridis((ball[2] + 1) / 2), alpha=0.55, linewidth=0, shade=False)
    for j, c in enumerate((ORANGE, BLUE, RED)): ax.plot(*zip((0, 0, 0), 1.25 * M[:, j]), color=c, lw=3)
    ax.set(xlim=(-2, 2), ylim=(-2, 2), zlim=(-2, 2), title=title); ax.set_box_aspect((1, 1, 1))
plt.tight_layout(); plt.show()

print("U^T U = I:", np.allclose(U.T @ U, np.eye(3)), "  determinant:", round(np.linalg.det(U), 6))
print("lengths of the axes after the turn:", np.linalg.norm(U @ S, axis=0).round(6))
lam, V = eig(U)
print("eigenvalues of the turn:", lam.round(4), "  sizes:", np.abs(lam).round(6))
axis = V[:, np.argmin(np.abs(lam - 1))].real
print("axis of the turn:", axis.round(4), "  angle:", round(np.degrees(np.abs(np.angle(lam)).max()), 2), "degrees")
""")
md(r"""
A turn in space has the eigenvalue 1 for its axis, and a complex pair $e^{\pm i\theta}$ whose angle is the angle of the turn. In the plane only the pair is left. No real direction stays.

The discrete Fourier transform is unitary with complex numbers, if it is divided by $\sqrt n$. So a signal and its spectrum have the same energy.
""")
code(r"""
n = 64
F = np.fft.fft(np.eye(n)) / np.sqrt(n)
x = rng.normal(size=n)
print("F* F = I:", np.allclose(F.conj().T @ F, np.eye(n)))
print("energy of the signal and of its spectrum:", round(x @ x, 6), round(np.sum(np.abs(F @ x)**2), 6))
""")
md(r"""
## 4. The same rule many times, and a matrix with a million rows

If $\mathbf A$ gives the next state, then

$$\mathbf A^k\boldsymbol x=c_1\lambda_1^k\boldsymbol v_1+c_2\lambda_2^k\boldsymbol v_2+\dots$$

The largest $|\lambda|$ wins. **Power iteration** uses this to find $\boldsymbol v_1$ with products only.
""")
code(r"""
A = np.array([[2.0, 1.0], [0.5, 1.5]])                    # eigenvalues 2.5 and 1
print("A^5 (0, 1) =", np.linalg.matrix_power(A, 5) @ [0, 1])

def power(A, x, steps):
    "Power iteration. Returns the estimate of the eigenvalue after each step, and the vector."
    x = np.asarray(x, float) / np.linalg.norm(x); out = []
    for _ in range(steps):
        y = A @ x; out.append(x @ y / (x @ x)); x = y / np.linalg.norm(y)
    return np.array(out), x

est, v = power(A, [0, 1], 20)
close = np.array([[2.5, 1.0], [0.0, 2.4]])                 # eigenvalues 2.5 and 2.4
slow, _ = power(close, [0, 1], 20)
plt.semilogy(range(20), np.abs(est - 2.5) + 1e-17, "o-", color=BLUE, label=r"$\lambda_2/\lambda_1=0.4$")
plt.semilogy(range(20), np.abs(slow - 2.5) + 1e-17, "s-", color=ORANGE, label=r"$\lambda_2/\lambda_1=0.96$")
plt.xlabel("step"); plt.ylabel("error of $\\lambda_1$"); plt.legend(); plt.show()
print("v1 =", v.round(6), "  exact:", (np.array([2, 1]) / np.sqrt(5)).round(6))
""")
md(r"""
Large problems use refined versions of this idea (Lanczos, Arnoldi). The vibration of a string with $n$ points has a matrix with $2$ on the diagonal and $-1$ beside it. A full matrix with a million rows would need 8 TB. We store only what is not zero, and ask for four eigenvalues.
""")
code(r"""
n = 1_000_000
K = diags([-np.ones(n - 1), 2 * np.ones(n), -np.ones(n - 1)], [-1, 0, 1], format="csc")
start = time.perf_counter()
lam, V = eigsh(K, k=4, sigma=0)                            # the four closest to zero: the slowest vibrations
lam = np.sort(lam); exact = 2 - 2 * np.cos(np.arange(1, 5) * np.pi / (n + 1))
print(f"{n:,} rows, {K.data.nbytes / 1e6:.0f} MB for the entries, {time.perf_counter() - start:.1f} s")
print("frequencies / lowest one:", np.sqrt(lam / lam[0]).round(4), "  (a string: 1, 2, 3, 4)")
print("largest relative error:", f"{np.max(np.abs(lam / (4 * np.sin(np.arange(1, 5) * np.pi / (2 * (n + 1)))**2) - 1)):.1e}")
""")
md(r"""
## 5. Principal stresses

The stresses in a panel are $\sigma_x=90$, $\sigma_y=30$ and $\tau_{xy}=40$ MPa. The normal stress on a cut with the unit normal $\boldsymbol n$ is $\boldsymbol n^{\mathsf T}\mathbf S\boldsymbol n$. Its maximum is the largest eigenvalue.
""")
code(r"""
S = np.array([[90.0, 40.0], [40.0, 30.0]])                 # MPa
lam, N = np.linalg.eigh(S)
angle = np.degrees(np.arctan2(N[1], N[0])) % 180
print("principal stresses, MPa:", lam.round(3), "  at the angles:", angle.round(2))

a = np.radians(np.arange(0, 181)); n = np.vstack([np.cos(a), np.sin(a)]); t = np.vstack([-np.sin(a), np.cos(a)])
plt.plot(np.degrees(a), np.sum(n * (S @ n), axis=0), color=ORANGE, label="normal stress")
plt.plot(np.degrees(a), np.sum(t * (S @ n), axis=0), color=BLUE, label="shear stress")
for g in angle: plt.axvline(g, color=GRAY, ls="--")
plt.axhline(0, color="k", lw=0.8); plt.xlabel("angle of the cut, degrees"); plt.ylabel("MPa"); plt.legend(); plt.show()
""")
md(r"""
## 6. Two modes of a Boeing 747

Cruise at Mach 0.8 and 40 000 ft, with fixed controls. The state is $\boldsymbol x=(u,w,q,\theta)$: changes of forward speed and vertical speed in m/s, pitch rate in rad/s, pitch angle in rad. The numbers are rounded, after J. P. How, [16.61 Aerospace Dynamics](https://ocw.mit.edu/courses/16-61-aerospace-dynamics-spring-2003/), MIT OpenCourseWare, 2003; see also B. Etkin and L. D. Reid, *Dynamics of Flight*, 3rd ed., 1996.

$$\dot{\boldsymbol x}=\mathbf A\boldsymbol x,\qquad \lambda=g\pm i\omega,\qquad T=\frac{2\pi}{\omega},\qquad t_{1/2}=\frac{\ln 2}{-g}$$
""")
code(r"""
speed = 235.9                                              # flight speed, m/s
A = np.array([[-0.00687,  0.01395,  0.0,   -9.81],
              [-0.0906,  -0.315,    speed,  0.0],
              [ 0.00039, -0.00337, -0.4285, 0.0],
              [ 0.0,      0.0,      1.0,    0.0]])
lam, V = eig(A)
for j in np.argsort(-lam.imag)[:2]:                        # one of each pair
    v = V[:, j] / V[3, j] * np.radians(1)                  # scaled to a pitch angle of 1 degree
    name = "short period" if lam[j].imag > 0.5 else "phugoid"
    print(f"{name:13s} lambda = {lam[j]:.4f}   period {2*np.pi/lam[j].imag:5.1f} s   half after {np.log(2)/-lam[j].real:5.1f} s   "
          f"for 1 deg of pitch: speed {abs(v[0]):.2f} m/s, angle of attack {np.degrees(abs(v[1])/speed):.2f} deg")
""")
code(r"""
x0 = np.array([0, np.radians(2) * speed, 0, 0])            # a gust: 2 degrees more angle of attack
c = np.linalg.solve(V, x0.astype(complex))                 # x0 = sum of c_j v_j
def state(t): return ((V * c) @ np.exp(np.outer(lam, t))).real
assert np.allclose(state([30.0])[:, 0], expm(A * 30) @ x0) # the same from the matrix exponential

t1, t2 = np.linspace(0, 15, 300), np.linspace(0, 400, 800)
fig, ax = plt.subplots(1, 2, figsize=(11, 4))
ax[0].plot(t1, np.degrees(state(t1)[1] / speed), color=ORANGE); ax[0].set(xlabel="time, s", ylabel="angle of attack, degrees", title="short period")
ax[1].plot(t2, state(t2)[0], color=BLUE); ax[1].set(xlabel="time, s", ylabel="speed, m/s", title="phugoid")
plt.tight_layout(); plt.show()
""")
md(r"""
Four coupled equations have become two oscillations that hardly touch each other. In week 11, dynamic mode decomposition finds such modes from data, without the matrix.

## 7. Extension: stable, and still growing first

A small model of a shear flow, after L. N. Trefethen et al., *Science* 261, 1993. A weak upward motion $v$ feeds a streak $u$, and viscosity damps both:

$$\dot u=-\frac{u}{Re}+v,\qquad \dot v=-\frac{2v}{Re}.$$

Both eigenvalues are negative. The largest possible growth at the time $t$ is the norm $\lVert e^{\mathbf At}\rVert$, the largest singular value.
""")
code(r"""
for Re, col in ((10, GRAY), (20, BLUE), (40, ORANGE)):
    A = np.array([[-1 / Re, 1.0], [0.0, -2 / Re]]); t = np.linspace(0, 200, 401)
    growth = np.array([np.linalg.norm(expm(A * s), 2) for s in t])
    lam, V = eig(A)
    print(f"Re = {Re}: eigenvalues {lam}, largest growth {growth.max():.2f} at t = {t[growth.argmax()]:.1f}, "
          f"angle of the eigenvectors {np.degrees(np.arccos(abs(V[:, 0] @ V[:, 1]))):.1f} deg, condition number of V {np.linalg.cond(V):.0f}")
    plt.plot(t, growth, color=col, label=f"Re = {Re}")
plt.xlabel("time"); plt.ylabel(r"largest growth $\|e^{\mathbf{A}t}\|$"); plt.legend(); plt.show()
""")
md(r"""
The same small angle makes the eigenvalues sensitive. We change the entries at random by the same small amount, for this matrix and for a symmetric one.
""")
code(r"""
eps = 1e-3
for name, M in (("shear flow, Re = 40", np.array([[-1 / 40, 1.0], [0, -2 / 40]])), ("symmetric", np.array([[3.0, -2.0], [-2.0, 3.0]]))):
    ref, worst = np.sort(np.linalg.eigvals(M)), 0
    for _ in range(2000):
        E = rng.normal(size=(2, 2)); E = E + E.T if name == "symmetric" else E
        lam = np.sort_complex(np.linalg.eigvals(M + eps * E / np.linalg.norm(E, 2))); worst = max(worst, np.abs(lam - ref).max())
    print(f"{name:20s} largest change of an eigenvalue: {worst / eps:5.1f} times the error of the matrix")
""")
md(r"""
## 8. Exercises

1. By hand, then with NumPy: the eigenvalues and eigenvectors of $\begin{pmatrix}4&1\\2&3\end{pmatrix}$. Test $\mathbf A\boldsymbol v=\lambda\boldsymbol v$.
2. Use `picture` for a turn by 30°, a shear $\begin{pmatrix}1&1\\0&1\end{pmatrix}$ and a matrix with determinant 0. Say for each what the eigenvalues tell you before you look.
3. In part 3, turn first and stretch second, `S @ U`. Which lengths do the axes of the body have now? Are the three colored vectors still perpendicular?
4. In part 4, count the steps until the error of $\lambda_1$ is below $10^{-6}$ for $\lambda_2/\lambda_1=0.4$, 0.8 and 0.96. Compare with the logarithm of this ratio.
5. In part 6, set the entry $-0.00337$ to $+0.00337$. This moves the center of gravity behind the neutral point. Which eigenvalue tells you that the airplane cannot be flown without a controller, and how fast does the pitch angle double?

Homework 4 has a matrix of your own for task 1. It is in the [notebook on SVD and PCA](https://colab.research.google.com/github/kursatkara/MAE5020_Data_Driven_Methods/blob/main/notebooks/svd-and-pca.ipynb).
""")
code(r"""
# your work
""")
