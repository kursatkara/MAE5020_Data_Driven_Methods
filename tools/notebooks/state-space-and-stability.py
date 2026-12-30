md(r"""
# State space and stability in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/state-space-and-stability.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/two-pendulums.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A model on a pivot
2. The pilot of a Boeing 747 pulls
3. One exact step
4. A stable system, an unstable calculation
5. Will it come back?
6. Feedback, and a computer that looks too rarely
7. Extension: the answer to a sine, and to noise
8. Extension: what a sensor can know
9. Extension: the logistic map
10. Extension: two double pendulums
11. Exercises

Homework 10 is in the notebook on Fourier analysis and spectra. Matrices of the 747: Mach 0.8 at 40 000 ft, as in [MIT 16.61, Lecture 17](https://ocw.mit.edu/courses/16-61-aerospace-dynamics-spring-2003/6437b0a10b1c80fd20fbc67cac2ccac7_Lecture17.pdf), rounded.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import numpy as np
import matplotlib.pyplot as plt
from scipy import signal
from scipy.integrate import solve_ivp
from scipy.linalg import expm
from scipy.optimize import brentq, fsolve

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
''')
md(r"""
## 1. A model on a pivot

$$\ddot\theta=-4\,\theta-0.4\,\dot\theta+2\,u\quad\Rightarrow\quad\frac{d}{dt}\begin{bmatrix}\theta\\q\end{bmatrix}=\begin{bmatrix}0&1\\-4&-0.4\end{bmatrix}\begin{bmatrix}\theta\\q\end{bmatrix}+\begin{bmatrix}0\\2\end{bmatrix}u$$
""")
code(r'''
A, B = np.array([[0, 1], [-4, -0.4]]), np.array([[0.0], [2]]); lam = np.linalg.eigvals(A)
print("eigenvalues", np.round(lam, 3), "  period", round(2 * np.pi / abs(lam[0].imag), 2), "s, half after", round(np.log(2) / -lam[0].real, 2), "s")
u = np.array([0.1]); end = -np.linalg.solve(A, B @ u); print("it ends at", end + 0.0)
s = solve_ivp(lambda t, x: A @ x + B @ u, (0, 25), [0, 0], rtol=1e-9, atol=1e-9, dense_output=True); t = np.linspace(0, 25, 500)
plt.plot(t, s.sol(t)[0], color=BLUE); plt.axhline(end[0], color=GRAY, ls="--"); plt.xlabel("time, s"); plt.ylabel("angle, rad"); plt.show()
''')
md(r"""
## 2. The pilot of a Boeing 747 pulls

State $(u,w,q,\theta)$, input $\delta$ = elevator in rad, positive with the trailing edge down. The altitude is one more sum: $\dot h=235.9\,\theta-w$.
""")
code(r'''
J = np.array([[-0.00687, 0.01395, 0, -9.81], [-0.0906, -0.315, 235.9, 0], [0.00039, -0.00337, -0.4285, 0], [0, 0, 1, 0]]); Bj = np.array([[0], [-5.47], [-1.16], [0]])
print("eigenvalues", np.round(np.linalg.eigvals(J), 4)); pull = np.array([-np.radians(1)]); end = -np.linalg.solve(J, Bj @ pull)
print("one degree up ends at u = %.2f m/s, w = %.2f m/s, q = %.0f, theta = %.4f rad" % tuple(np.round(end, 6) + 0.0), " climb %.2f m/s" % (235.9 * end[3] - end[1]))
J5 = np.block([[J, np.zeros((4, 1))], [np.array([[0, -1, 0, 235.9, 0]])]]); B5 = np.vstack([Bj, [[0]]]); t = np.linspace(0, 600, 2401)          # altitude as a fifth state
x = solve_ivp(lambda t, x: J5 @ x + B5 @ pull, (0, 600), np.zeros(5), t_eval=t, rtol=1e-9, atol=1e-9).y; k = x[4][:400].argmax(); print(f"highest point {x[4][k]:.0f} m after {t[k]:.0f} s, lowest speed {x[0].min():.0f} m/s")
fig, ax = plt.subplots(1, 2, figsize=(12, 3.6)); ax[0].plot(t / 60, x[4], color=BLUE); ax[0].set(xlabel="minutes", ylabel="altitude gained, m"); ax[1].plot(t / 60, x[0], color=ORANGE); ax[1].axhline(end[0], color=GRAY, ls="--"); ax[1].set(xlabel="minutes", ylabel="change of the speed, m/s"); plt.show()
''')
md(r"""
## 3. One exact step

$$\mathbf x_{k+1}=\mathbf E\,\mathbf x_k+\mathbf F\,\mathbf u_k,\qquad\exp\!\left(\begin{bmatrix}\mathbf A&\mathbf B\\\mathbf 0&\mathbf 0\end{bmatrix}\Delta t\right)=\begin{bmatrix}\mathbf E&\mathbf F\\\mathbf 0&\mathbf I\end{bmatrix}$$
""")
code(r'''
def exact(A, B, dt):
    "E and F for an input that is constant during dt."
    n, m = B.shape; X = expm(np.block([[A, B], [np.zeros((m, n + m))]]) * dt); return X[:n, :n], X[:n, n:]

E, F = exact(np.array([[-2.0]]), np.array([[120.0]]), 0.1); p = [0.0]; [p.append(E[0, 0] * p[-1] + F[0, 0]) for _ in range(5)]
print(f"roll rate: E = {E[0, 0]:.4f}, F = {F[0, 0]:.2f}, after 0.1 and 0.2 s: {p[1]:.2f}, {p[2]:.2f} °/s"); print("same as 60(1 - exp(-2t)):", np.allclose(p, 60 * (1 - np.exp(-0.2 * np.arange(6)))))
E, F = exact(A, B, 0.1); print("pivot, E =\n", np.round(E, 4), "\nnot the exponential of each entry:\n", np.round(np.exp(A * 0.1), 4))
print("the same from scipy:", np.allclose(signal.cont2discrete((A, B, np.eye(2), np.zeros((2, 1))), 0.1)[0], E))
''')
md(r"""
## 4. A stable system, an unstable calculation

$$\mathbf x_{k+1}=(\mathbf I+\mathbf A\Delta t)\,\mathbf x_k,\qquad\text{stable for }\Delta t<\frac{-2\,\mathrm{Re}\,\lambda}{\lvert\lambda\rvert^2}$$
""")
code(r'''
longest = lambda A: min(-2 * l.real / abs(l)**2 for l in np.linalg.eigvals(A)); print(f"longest Euler step: pivot {longest(A):.3f} s, 747 {longest(J):.2f} s")
def march(M, x, n):
    out = [x]; [out.append(M @ out[-1]) for _ in range(n)]; return np.array(out)

for dt, c in ((0.2, RED), (0.1, GRAY), (0.02, ORANGE)): plt.plot(dt * np.arange(int(14 / dt) + 1), march(np.eye(2) + dt * A, np.array([20.0, 0]), int(14 / dt))[:, 0], color=c, label=f"Euler, {dt} s")
plt.plot(0.2 * np.arange(71), march(exact(A, B, 0.2)[0], np.array([20.0, 0]), 70)[:, 0], "o", ms=4, color=BLUE, label="exact, 0.2 s"); plt.ylim(-60, 60); plt.xlabel("time, s"); plt.ylabel("angle, degrees"); plt.legend(loc="upper left", fontsize=10); plt.show()
''')
md(r"""
The exact steps of 0.2 s lie on the true curve. The Euler steps of the same length blow up.

## 5. Will it come back?

$$\ddot\theta=-4\sin\theta-0.4\,\dot\theta,\qquad\frac{d}{dt}\delta\mathbf x=\mathbf J\,\delta\mathbf x$$

The Jacobian by small steps works for every program that gives $\mathbf f(\mathbf x)$, also for a learned one.
""")
code(r'''
pend = lambda x: np.array([x[1], -4 * np.sin(x[0]) - 0.4 * x[1]])
def jacobian(f, x, h=1e-6): return np.array([(f(x + h * e) - f(x - h * e)) / (2 * h) for e in np.eye(len(x))]).T

for start in (0.3, 3.0): rest = fsolve(pend, [start, 0.0]); l = np.linalg.eigvals(jacobian(pend, rest)); print(f"rest at {np.degrees(rest[0]):5.0f} degrees, eigenvalues {np.round(l, 2)}:", "stable" if l.real.max() < 0 else "unstable")
a, q = np.meshgrid(np.linspace(-1.6, 7.9, 24), np.linspace(-6, 6, 17)); plt.figure(figsize=(10, 4.2)); plt.streamplot(np.degrees(a), q, np.degrees(q), -4 * np.sin(a) - 0.4 * q, color=GRAY, linewidth=0.6, arrowsize=0.8, density=1.3)
for x0 in ([-1.4, 0], [-1.4, 4.9], [np.pi - 0.01, 0], [np.pi + 0.01, 0]): y = solve_ivp(lambda t, x: pend(x), (0, 20), x0, max_step=0.02).y; plt.plot(np.degrees(y[0]), y[1], color=ORANGE)
plt.plot([0, 360], [0, 0], "o", color=BLUE); plt.plot([180], [0], "o", color=RED); plt.xlim(-90, 450); plt.ylim(-6, 6); plt.xlabel("angle, degrees"); plt.ylabel("rate, rad/s"); plt.show()
''')
md(r"""
## 6. Feedback, and a computer that looks too rarely

$$\mathbf u=-\mathbf K\,\mathbf x\quad\Rightarrow\quad\dot{\mathbf x}=(\mathbf A-\mathbf B\mathbf K)\,\mathbf x$$

Upright, with the angle from the vertical: $\ddot\theta=4\sin\theta-0.4\,\dot\theta+2u$.
""")
code(r'''
Up = np.array([[0, 1], [4, -0.4]]); goal = [-1.5 + 1j * np.sqrt(6.75), -1.5 - 1j * np.sqrt(6.75)]                # 3 rad/s, damping ratio 0.5
K = signal.place_poles(Up, B, goal).gain_matrix; print("gains", np.round(K, 3), "  eigenvalues", np.round(np.linalg.eigvals(Up - B @ K), 3))
size = lambda dt: (lambda E, F: abs(np.linalg.eigvals(E - F @ K)).max())(*exact(Up, B, dt)); print(f"a look every 0.02, 0.4, 0.6 s: largest size {size(0.02):.3f}, {size(0.4):.3f}, {size(0.6):.3f}; limit {brentq(lambda dt: size(dt) - 1, 0.3, 0.8):.3f} s")
def hold_upright(K, dt, start=5.0, T=8, push=np.inf):
    "The full pendulum. The push is calculated every dt and held."
    x, t, out = np.array([np.radians(start), 0]), 0.0, []
    while t < T and abs(x[0]) < np.pi / 2: u = np.clip(-(K @ x)[0], -push, push); s = solve_ivp(lambda t, x: [x[1], 4 * np.sin(x[0]) - 0.4 * x[1] + 2 * u], (t, t + dt), x, max_step=0.05); out.append(np.c_[s.t, np.degrees(s.y[0])]); x, t = s.y[:, -1], t + dt
    return np.vstack(out)

for dt, c in ((0.02, BLUE), (0.4, ORANGE), (0.6, RED)): plt.plot(*hold_upright(K, dt).T, color=c, label=f"a look every {dt} s")
plt.xlabel("time, s"); plt.ylabel("angle, degrees"); plt.legend(); plt.show()
for start in (25, 35): print(f"largest push 1, start at {start} degrees:", "comes back" if abs(hold_upright(K, 0.02, start, push=1.0)[-1, 1]) < 1 else "falls")
''')
md(r"""
## 7. Extension: the answer to a sine, and to noise

$$\mathbf G(i\omega)=\mathbf C\,(i\omega\mathbf I-\mathbf A)^{-1}\mathbf B,\qquad S_y(f)=\lvert G(i2\pi f)\rvert^2\,S_u(f)$$
""")
code(r'''
gain = lambda A, B, C, w: abs(C @ np.linalg.solve(1j * w * np.eye(len(A)) - A, B))[0]; C = np.array([1.0, 0])
print("pivot at 0, 2, 4 rad/s:", *(f"{gain(A, B, C, w):.3f}" for w in (0, 2, 4)))
slow = np.linalg.eigvals(J); slow = abs(slow[abs(slow.imag) < 0.1][0].imag); print(f"747: elevator of 1 degree at {slow:.4f} rad/s changes the speed by {gain(J, Bj, np.eye(4)[0], slow) * np.pi / 180:.0f} m/s in the linear model")
dt = 0.05; E, F = exact(A, B, dt); rng = np.random.default_rng(1); u = rng.normal(size=60_000); x = np.zeros(2); y = []
for v in u: x = E @ x + F[:, 0] * v; y.append(x[0])
f, S = signal.welch(np.array(y), 1 / dt, nperseg=2048); plt.semilogy(f, S, color=BLUE, label="spectrum of the simulated angle"); plt.semilogy(f[1:], [gain(A, B, C, 2 * np.pi * v)**2 * 2 * dt for v in f[1:]], color=ORANGE, label="|G|² times the input"); plt.xlim(0, 1); plt.ylim(1e-4, 2); plt.xlabel("frequency, Hz"); plt.ylabel("density, rad²/Hz"); plt.legend(); plt.show()
''')
md(r"""
## 8. Extension: what a sensor can know

$$\mathcal O=\begin{bmatrix}\mathbf C\\\mathbf C\mathbf A\\\vdots\\\mathbf C\mathbf A^{n-1}\end{bmatrix},\qquad\operatorname{rank}\mathcal O=n$$
""")
code(r'''
def seen(A, C, tol=1e-10):
    "Rank of the observability matrix, each row scaled to the length 1."
    M = [np.atleast_2d(C).astype(float)]; [M.append(M[-1] @ A) for _ in range(len(A) - 1)]; O = np.vstack(M); size = np.linalg.norm(O, axis=1, keepdims=True); return np.linalg.matrix_rank(O / np.where(size > 0, size, 1), tol=tol)

print("pivot, only the rate is measured:", seen(A, [0, 1]), "of 2;   without the restoring moment:", seen(np.array([[0, 1], [0, -0.4]]), [0, 1]), "of 2")
S5 = np.eye(5); print("747 with altitude, from speed, pitch rate and pitch angle:", seen(J5, S5[[0, 2, 3]]), "of 5;   from an altimeter alone:", seen(J5, S5[4]), "of 5")
''')
md(r"""
The altimeter alone sees everything, because every motion of this airplane changes its altitude. Whether it sees it **well** depends on the noise. That is next week.

## 9. Extension: the logistic map

$$x_{n+1}=r\,x_n(1-x_n),\qquad\lambda=\text{mean of }\ln\lvert r(1-2x_n)\rvert$$
""")
code(r'''
r = np.linspace(2.6, 4, 1200); x = np.full(r.size, 0.4)
for _ in range(1000): x = r * x * (1 - x)
keep, total = [], np.zeros(r.size)
for _ in range(1000): total += np.log(abs(r * (1 - 2 * x)) + 1e-300); x = r * x * (1 - x); keep.append(x)
fig, ax = plt.subplots(2, 1, figsize=(9, 6), sharex=True, height_ratios=[2, 1]); ax[0].plot(r, np.array(keep[-150:]).T, ",", color=BLUE); ax[0].set_ylabel("x in the long run"); ax[1].plot(r, total / 1000, color=ORANGE, lw=1); ax[1].axhline(0, color=RED, ls="--"); ax[1].set(xlabel="r", ylabel="Lyapunov exponent", ylim=(-2, 1)); plt.show()
for v in (2.8, 3.2, 3.7, 3.83, 3.999): print(f"r = {v}: exponent {total[abs(r - v).argmin()] / 1000:+.2f}")
''')
md(r"""
## 10. Extension: two double pendulums

Two rods of 0.4 m, two equal masses, no friction. From $\frac d{dt}\frac{\partial L}{\partial\dot\theta_i}=\frac{\partial L}{\partial\theta_i}$ with $\varphi=\theta_1-\theta_2$ and $g/l=24.5$ 1/s²:

$$2\,\ddot\theta_1+\cos\varphi\;\ddot\theta_2=-\dot\theta_2^2\sin\varphi-2\frac gl\sin\theta_1,\qquad\cos\varphi\;\ddot\theta_1+\ddot\theta_2=\dot\theta_1^2\sin\varphi-\frac gl\sin\theta_2$$
""")
code(r'''
l, g = 0.4, 9.81
def double(t, s):
    a, b, p, q = s; c, d = np.cos(a - b), np.sin(a - b); r1, r2 = -q * q * d - 2 * g / l * np.sin(a), p * p * d - g / l * np.sin(b); D = 2 - c * c
    return [p, q, (r1 - c * r2) / D, (2 * r2 - c * r1) / D]

def swing(degrees, T=16, tol=1e-12): t = np.arange(0, T, 0.02); s = solve_ivp(double, (0, T), [np.radians(degrees)] * 2 + [0, 0], method="DOP853", rtol=tol, atol=tol, t_eval=t).y; return t, s, l * np.array([np.sin(s[0]) + np.sin(s[1]), -np.cos(s[0]) - np.cos(s[1])])

t, s, tip = swing(90); energy = l * l * (s[2]**2 + s[3]**2 / 2 + s[2] * s[3] * np.cos(s[0] - s[1])) - g * l * (2 * np.cos(s[0]) + np.cos(s[1])); print(f"the energy per mass changes by {np.ptp(energy):.1e} m²/s²")
for e, c in ((1, GRAY), (1e-2, ORANGE), (1e-4, BLUE), (1e-6, RED)):
    d = np.linalg.norm(swing(90 + e)[2] - tip, axis=0); plt.semilogy(t, d + 1e-14, color=c, lw=1.2, label=f"{e:g}°"); print(f"start {e:g} degrees apart: 10 cm apart after {t[(d > 0.1).argmax()]:.1f} s")
plt.axhline(0.1, color="k", ls="--", lw=1); plt.ylim(1e-9, 3); plt.xlabel("time, s"); plt.ylabel("distance of the lower masses, m"); plt.legend(title="difference"); plt.show()
print("from 60 degrees, start 0.01 degrees apart: largest distance in 16 s", f"{1000 * np.linalg.norm(swing(60.01)[2] - swing(60)[2], axis=0).max():.1f} mm")
''')
md(r"""
Each start is a hundred times better than the one before. On average it buys about three seconds, once more and once less.

## 11. Exercises

1. In part 2, let the pilot pull for 10 s only and then let go. Where does the airplane end? Explain it before you run it.
2. In part 2, add the thrust as a second input that pushes only forward: a second column $(1,0,0,0)$ in $\mathbf B$, in m/s². Find elevator and thrust for a steady climb of 5 m/s at an unchanged speed. You have two conditions and two inputs.
3. In part 4, find the longest stable step of the classical Runge-Kutta method for the pivot by trying it. How many evaluations per second does it need, compared with Euler?
4. In part 6, find gains that hold the pendulum with a look every 0.6 s. Then give the pendulum a random push of its own and compare the scatter of the angle for both sets of gains.
5. In part 9, zoom into $3.82\le r\le3.86$. What do you see?
6. *Extension.* Fit a matrix $\mathbf E$ to 200 steps of the pivot by least squares, first without noise and then with noise of 1% on the angle. Compare its eigenvalues with the true ones. What does the noise do to the damping? This is where next week begins.
""")
