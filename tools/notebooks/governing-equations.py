md(r"""
# Discovering governing equations in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/governing-equations.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/find-the-law.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Sparse regression in twenty lines
2. Noise and derivatives
3. The weak form
4. Extension: how vortex shedding begins, our cylinder wake
5. Extension: which terms are certain? An ensemble
6. Extension: the Lorenz equations, the right law and a short forecast
7. Exercises
8. **Homework 12**
""")
md(r"""
## 0. Setup and data

The commented line installs the versions this notebook was tested with. The first data set is synthetic: a capsule-like model with the scaled pitch angle $x$ and its rate $y$,

$$\dot x=y,\qquad\dot y=-x+0.1\,y-x^2y$$

Small oscillations grow, large ones shrink, and the motion ends on a closed loop.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.signal import savgol_filter
from IPython.display import Math, display

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
rng = np.random.default_rng(3)


def capsule(t, u):
    x, y = u
    return [y, -x + 0.1 * y - x**2 * y]


h = 0.05
t = h * np.arange(601)
clean = solve_ivp(capsule, (0, t[-1]), [1.6, 0], t_eval=t, rtol=1e-10, atol=1e-10).y.T      # rows: times, columns: x, y
data = clean + 0.02 * rng.standard_normal(clean.shape)

fig, ax = plt.subplots(1, 2, figsize=(11, 3.8), gridspec_kw={"width_ratios": [2, 1]})
ax[0].plot(t, data[:, 0], ".", ms=3, color=ORANGE, label="angle x"); ax[0].plot(t, data[:, 1], ".", ms=3, color=BLUE, label="rate y")
ax[0].set_xlabel("time"); ax[0].legend()
ax[1].plot(*data.T, ".", ms=3, color=GRAY); ax[1].set(xlabel="x", ylabel="y", aspect="equal")
plt.tight_layout(); plt.show()
''')
md(r"""
## 1. Sparse regression in twenty lines

**Intuition first.** Write down many possible terms. Fit all of them. Throw out the small ones. Fit again.

The law is nonlinear in $x$ and $y$, but linear in the coefficients, so each fit is ordinary least squares:

$$\dot{\boldsymbol x}\approx\boldsymbol\Theta\,\boldsymbol c$$
""")
code(r'''
NAMES = ["1", "x", "y", "x^2", "x y", "y^2", "x^3", "x^2 y", "x y^2", "y^3"]


def library(u):
    x, y = u.T
    return np.column_stack([np.ones_like(x), x, y, x**2, x*y, y**2, x**3, x**2*y, x*y**2, y**3])


def sparse(Theta, rhs, cut):
    """Least squares with a threshold, for each column of rhs."""
    C = np.linalg.lstsq(Theta, rhs, rcond=None)[0]
    for _ in range(20):
        small = np.abs(C) < cut
        C[small] = 0
        for j in range(rhs.shape[1]):
            keep = ~small[:, j]
            if keep.any():
                C[keep, j] = np.linalg.lstsq(Theta[:, keep], rhs[:, j], rcond=None)[0]
        if np.array_equal(np.abs(C) < cut, small):
            break
    return C


def show(C):
    for j, name in enumerate("xy"):
        text = "".join(rf"{c:+.3f}\,{n}\;" for c, n in zip(C[:, j], NAMES) if c != 0) or "0"
        display(Math(rf"\dot {name}={text}"))


inner = data[1:-1]                                  # the two ends have no central difference
rate = (data[2:] - data[:-2]) / (2 * h)
print("all ten terms:"); show(sparse(library(inner), rate, 0.0))
print("threshold 0.05:"); show(sparse(library(inner), rate, 0.05))
''')
md(r"""
The found law is a differential equation. The real test is to solve it from a **new** start and to compare it with the truth.
""")
code(r"""
C = sparse(library(inner), rate, 0.05)
law = lambda t, u: (library(np.array([u])) @ C)[0]
new = [0.05, 0.0]                                   # a small disturbance, never seen in the data
T = np.linspace(0, 80, 1600)
a = solve_ivp(capsule, (0, 80), new, t_eval=T, rtol=1e-9).y[0]
b = solve_ivp(law, (0, 80), new, t_eval=T, rtol=1e-9).y[0]
plt.figure(figsize=(10, 3.2))
plt.plot(T, a, color="k", lw=1, label="truth"); plt.plot(T, b, "--", color=ORANGE, label="law found")
plt.xlabel("time"); plt.ylabel("x"); plt.legend(); plt.show()
""")
md(r"""
## 2. Noise and derivatives

A central difference turns noise $\sigma$ into an error of $\sigma/(\sqrt2\,h)$. A parabola through $2k+1$ points (the Savitzky-Golay filter) averages, but it also flattens the peaks. Which half width $k$ is best depends on the noise.

The first and last $k$ points have no full window around them. Their one-sided slopes are much worse, and a few bad points can decide which terms are kept. So we leave them out. Try it with them: the central differences then fail far more often.
""")
code(r"""
TRUE = np.zeros((10, 2)); TRUE[2, 0] = 1; TRUE[[1, 2, 7], 1] = -1, 0.1, -1


def with_window(u, k):
    if k == 0:
        return u[1:-1], (u[2:] - u[:-2]) / (2 * h)
    return savgol_filter(u, 2*k + 1, 2, axis=0)[k:-k], savgol_filter(u, 2*k + 1, 2, deriv=1, delta=h, axis=0)[k:-k]


widths = [0, 2, 3, 4, 5, 7, 10, 12, 15]
for sigma, color in [(0.01, BLUE), (0.05, ORANGE), (0.10, RED)]:
    err = np.zeros((30, len(widths)))
    for i in range(30):
        u = clean + sigma * rng.standard_normal(clean.shape)
        for j, k in enumerate(widths):
            v, dv = with_window(u, k)
            err[i, j] = np.linalg.norm(sparse(library(v), dv, 0.05) - TRUE)
    plt.plot(widths, np.median(err, axis=0), "o-", color=color, label=f"noise {100*sigma:.0f}%")
plt.xlabel("half width of the window k"); plt.ylabel("error of the coefficients"); plt.ylim(0, 1); plt.legend(); plt.show()
""")
md(r"""
## 3. The weak form

Multiply the law by a test function $\varphi$ that vanishes at the ends of its interval, and integrate by parts:

$$-\int\dot\varphi\,x\,dt=\sum_jc_j\int\varphi\,\theta_j(x,y)\,dt$$

The data are never differentiated. Each position of $\varphi$ gives one row of a new least-squares problem.
""")
code(r'''
def weak_system(u, w=25, every=4):
    """Rows for test functions (1 - s^2)^3 of the half width w, centered at every 4th time."""
    s = np.arange(-w, w + 1) / w
    phi, dphi = (1 - s**2)**3, -6 * s * (1 - s**2)**2 / (w * h)
    centers = np.arange(w, len(u) - w, every)
    windows = centers[:, None] + np.arange(-w, w + 1)
    return h * np.einsum("i,kij->kj", phi, library(u)[windows]), -h * np.einsum("i,kij->kj", dphi, u[windows])


noises = [0.01, 0.02, 0.03, 0.05, 0.07, 0.1]
result = {"differences": [], "smoothed, k = 5": [], "weak form": []}
for sigma in noises:
    e = {name: [] for name in result}
    for _ in range(30):
        u = clean + sigma * rng.standard_normal(clean.shape)
        for name, k in [("differences", 0), ("smoothed, k = 5", 5)]:
            v, dv = with_window(u, k)
            e[name].append(np.linalg.norm(sparse(library(v), dv, 0.05) - TRUE))
        e["weak form"].append(np.linalg.norm(sparse(*weak_system(u), 0.05) - TRUE))
    for name in result:
        result[name].append(np.median(e[name]))
for (name, v), c in zip(result.items(), [GRAY, BLUE, ORANGE]):
    plt.plot(100 * np.array(noises), v, "o-", color=c, label=name)
    print(f"{name:16}", np.round(v, 3))
plt.xlabel("noise, percent"); plt.ylabel("error of the coefficients"); plt.legend(); plt.show()
''')
md(r"""
## 4. Extension: how vortex shedding begins, our cylinder wake

The numbers below are the times and sizes of the extremes of the lift coefficient behind a cylinder at $Re=100$ that starts from rest, computed by us with a lattice Boltzmann method. The growth rate between two extremes is a function of the squared amplitude:

$$g(A^2)=\frac1A\frac{dA}{dt}=c_0+c_1A^2+c_2A^4+\dots$$

Two terms give the Landau equation.
""")
code(r"""
tp = np.array([41.52, 45.63, 49.75, 53.84, 57.96, 62.03, 66.00, 69.77, 73.32, 76.68, 79.91, 83.07,
               86.17, 89.23, 92.27, 95.29, 98.31, 101.31, 104.31, 107.30, 110.30, 113.29, 116.28, 119.26,
               122.25, 125.24, 128.23, 131.21, 134.20, 137.19, 140.17, 143.16, 146.14, 149.13])
A  = np.array([0.00141, 0.00237, 0.00402, 0.00684, 0.01162, 0.01973, 0.03319, 0.05405, 0.08253, 0.11646, 0.15275, 0.18882,
               0.22190, 0.25030, 0.27354, 0.29166, 0.30521, 0.31506, 0.32216, 0.32707, 0.33051, 0.33282, 0.33446, 0.33559,
               0.33634, 0.33688, 0.33723, 0.33748, 0.33767, 0.33781, 0.33787, 0.33798, 0.33803, 0.33805])
growth = np.diff(np.log(A)) / np.diff(tp)
A2 = A[1:] * A[:-1]

fig, ax = plt.subplots(1, 2, figsize=(12, 4))
ax[0].plot(A2, growth, "ko", ms=5); ax[1].plot(tp, A, "ko", ms=4)
s = np.linspace(0, 0.118, 100)
for n, color in [(2, BLUE), (3, GRAY), (4, ORANGE)]:
    c = np.linalg.lstsq(np.vander(A2 / 0.1, n, increasing=True), growth, rcond=None)[0] / 0.1**np.arange(n)
    g = lambda a2: np.polyval(c[::-1], a2)
    path = solve_ivp(lambda t, a: a * g(a**2), (tp[0], 150), [A[0]], t_eval=np.linspace(tp[0], 150, 400), rtol=1e-9)
    print(f"{n} terms: c0 = {c[0]:.3f}, largest error {np.abs(g(A2) - growth).max():.3f}, amplitude at t = 150: {path.y[0, -1]:.3f} (computed flow {A[-1]:.3f}), smallest growth rate up to A = 0.6: {g(np.linspace(0, 0.36, 2000)).min():.4f}")
    ax[0].plot(s, g(s), color=color, label=f"{n} terms"); ax[1].plot(path.t, path.y[0], color=color)
ax[0].set(xlabel="squared amplitude", ylabel="growth rate"); ax[0].legend(); ax[1].set(xlabel="time, D/U", ylabel="lift amplitude"); plt.tight_layout(); plt.show()
""")
md(r"""
The law with three terms fits better than the one with two, but its growth rate never reaches zero. Its amplitude at $t=150$ looks right, and later it grows without limit. A law must be integrated for much longer than the data before we trust it.
""")
md(r"""
## 5. Extension: which terms are certain? An ensemble

Repeat the fit on many random halves of the weak equations, and count how often each term survives. A term that appears in only some of them is doubtful.
""")
code(r"""
u = clean + 0.05 * rng.standard_normal(clean.shape)
Theta, rhs = weak_system(u)
fits = []
for _ in range(500):
    pick = rng.choice(len(Theta), len(Theta) // 2, replace=False)
    fits.append(sparse(Theta[pick], rhs[pick], 0.05))
fits = np.array(fits)
share = (fits != 0).mean(axis=0)
print("term     in x'   in y'")
for name, s in zip(NAMES, share):
    print(f"{name:6} {100*s[0]:5.0f}%  {100*s[1]:5.0f}%")
""")
md(r"""
## 6. Extension: the Lorenz equations, the right law and a short forecast

The classic test of the method has three variables:

$$\dot x=10\,(y-x),\qquad\dot y=28\,x-y-xz,\qquad\dot z=xy-\tfrac83\,z$$

`sparse` stays as it is. Only the library is new: all products up to order 2.
""")
code(r"""
def lorenz(t, u):
    x, y, z = u
    return [10 * (y - x), x * (28 - z) - y, x * y - 8 / 3 * z]


NAMES3 = ["1", "x", "y", "z", "x^2", "x y", "x z", "y^2", "y z", "z^2"]
library3 = lambda u: np.column_stack([np.ones(len(u)), *u.T] + [u[:, i] * u[:, j] for i in range(3) for j in range(i, 3)])
solve = lambda f, start, times: solve_ivp(f, (0, times[-1]), start, t_eval=times, rtol=1e-9, atol=1e-9).y.T

dt = 0.002
record = solve(lorenz, [-8, 8, 27], dt * np.arange(10001))
seen = record + 0.05 * np.random.default_rng(1).standard_normal(record.shape)
smooth, slope = (savgol_filter(seen, 9, 2, deriv=d, delta=dt, axis=0)[4:-4] for d in (0, 1))
C3 = sparse(library3(smooth), slope, 0.2)
for j, name in enumerate("xyz"):
    display(Math(rf"\dot {name}=" + "".join(rf"{c:+.3f}\,{n}\;" for c, n in zip(C3[:, j], NAMES3) if c != 0)))
assert np.count_nonzero(C3) == 7

found = lambda t, u: (library3(np.array([u])) @ C3)[0]
later = np.arange(0, 100, 0.01)
truth, model = solve(lorenz, record[-1], later), solve(found, record[-1], later)
nudged = solve(lorenz, record[-1] + [0.01, 0, 0], later)                       # the exact law from a start that is wrong by 0.01
fig, ax = plt.subplots(1, 2, figsize=(12, 3.6), gridspec_kw={"width_ratios": [2.4, 1]})
for u, style, name in ((truth, "k-", "exact"), (model, "--", "law found"), (nudged, ":", "exact law, start wrong by 0.01")):
    ax[0].plot(later[:1500], u[:1500, 0], style, label=name)
    if name != "exact": print(f"{name:32s} distance passes 5 at t = {later[np.argmax(np.linalg.norm(u - truth, axis=1) > 5)]:5.2f}, mean of z {u[:, 2].mean():.2f}, standard deviation of x {u[:, 0].std():.2f}")
print(f"{'exact':32s} {'':28s} mean of z {truth[:, 2].mean():.2f}, standard deviation of x {truth[:, 0].std():.2f}")
ax[0].set(xlabel="time after the record", ylabel="x"); ax[0].legend(fontsize=9)
ax[1].plot(model[:4000, 0], model[:4000, 2], color=ORANGE, lw=0.5); ax[1].set(xlabel="x", ylabel="z", title="law found"); plt.tight_layout(); plt.show()
""")
md(r"""
The seven terms are right, and the forecast still ends after a few time units. The exact law with a slightly wrong start does no better. The mean and the standard deviation stay right for as long as you like.
""")
md(r"""
## 7. Exercises

1. Start the capsule at $x=0.65$, on the closed loop, and add noise of 1%. Which law do you find? Compute the condition number of `library(data)` with scaled columns.
2. Let only the angle be measured. Compute $y$ and $\dot y$ from it by smoothing. How much noise is allowed now?
3. Combine runs from two different starts: stack their rows. Does the law improve?
4. Add $\sin x$ and $\sin2x$ to the library and use data of a pendulum, $\ddot x=-\tfrac12\sin2x-0.05\dot x$. Is the sine chosen, or the powers?
5. Fit the wake growth rate only for $A<0.2$, and predict the final amplitude.
6. Lorenz: sample every 0.01 instead of 0.002. Which coefficients become wrong first, and why?

**Sources:** S. L. Brunton, J. L. Proctor and J. N. Kutz, PNAS 113, 2016. D. A. Messenger and D. M. Bortz, Multiscale Modeling & Simulation 19, 2021. U. Fasel et al., Proc. R. Soc. A 478, 2022. B. R. Noack et al., J. Fluid Mech. 497, 2003.
""")
md(r"""
## 8. Homework 12: the law of a pendulum (short)

**Due Friday, April 9, 5:00 PM.** About 80 minutes.

A thin rod with a weight at its end swings in air. A sensor gives its angle $\theta$ from the lowest position in radians and its rate $\omega=\dot\theta$ in rad/s, 100 times per second. `my_pendulum(SEED)` gives you the record of one swing and the length $\ell$ that you measured with a ruler, good to 1%. You know gravity, 9.81 m/s². You pretend that you do not know the law.

A law from data has to pass two tests that no error of a fit can show: **units**, and **energy**.

**Core tasks**

1. **By hand (20 minutes).** Every term of $\dot\omega=\sum_jc_j\,\theta_j(\theta,\omega)$ has the unit 1/s². Which units have the coefficients of $\theta$, $\omega$, $\sin\theta$, $\theta^3$, $\omega^2$ and $\theta^2\omega$? Then take $\dot\omega=-a\sin\theta-b\,\omega$ and the energy per $m\ell^2$, $E=\tfrac12\omega^2+a\,(1-\cos\theta)$. Show that $\dot E=-b\,\omega^2$. What does this say about the sign of $b$? Hand in a photo.
2. **Two libraries (20 minutes).** Get $\dot\omega$ from the record with a method of section 2. Find the law twice: with the ten powers of `library`, and with the same powers plus $\sin\theta$ and $\cos\theta$. The coefficients have different units, so one threshold for all of them has no meaning. Scale each column to the standard deviation 1 before the threshold, as in the notes, and scale the coefficients back. Say how you chose the threshold. Give both laws with units, and their errors on the last third of the record, which you kept out of the fit.
3. **Units (10 minutes).** What does the coefficient of $\sin\theta$ mean? Calculate $\ell$ from it, and compare with your ruler. Which coefficient of the law of powers can you check in the same way, and how well does it fit?
4. **Energy (20 minutes).** Let both laws swing for 10 s from a new start, $\theta=2.8$ and $\omega=0$. Draw $\theta(t)$ and $E(t)$ of both, with $a=g/\ell$ from your ruler. If one of them runs away, stop it at $|\theta|=20$ and say so. In air $E$ can only fall. Which law breaks this rule, where, and why did the error of task 2 not warn you?
5. **Report (10 minutes).** At most four sentences: which law do you keep, for which angles, and what would you measure next?

**Extensions (choose one)**

- **A. Until it fails.** Add normal noise to both columns of the record, from 0.001 up to 0.3 (rad and rad/s), ten draws each. At which noise does the search no longer find exactly $\sin\theta$ and $\omega$ in more than half of the draws? Compare central differences, smoothing, and the weak form of section 3.
- **B. One sensor.** Only the angle is measured. Find the law of $\ddot\theta$ from it. How much smaller must the noise be?
- **C. Small swings.** Use only the part of the record with $|\theta|<0.3$, or make such a record yourself. Which terms does the search choose now? Show with the condition number of the scaled library why it cannot tell $\theta$ from $\sin\theta$.
- **D.** A record of your own project with a rate in it. Which quantity can only fall, or must stay the same? Test a fitted law with it.

**Checks before you submit:** the last third of the record is in no fit; every coefficient has a unit; $E$ is drawn for both laws from the same start; the integration did not stop early without a remark; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number

def my_pendulum(seed):
    "Times in s, columns angle in rad and rate in rad/s, and the length from the ruler in m"
    g = np.random.default_rng(120_000 + seed); ell = g.uniform(0.4, 1.2); b, start = g.uniform(0.075, 0.1) * np.sqrt(9.81 / ell), g.uniform(1.7, 2.1) * g.choice([-1, 1])
    T = np.arange(0, 10, 0.01); u = solve_ivp(lambda t, u: [u[1], -9.81 / ell * np.sin(u[0]) - b * u[1]], (0, 10), [start, 0], t_eval=T, rtol=1e-10, atol=1e-10).y.T
    return T, u + 0.002 * g.standard_normal(u.shape), round(ell * (1 + 0.004 * g.standard_normal()), 3)

T, swing, ruler = my_pendulum(SEED); print(swing.shape, f"largest angle {np.abs(swing[:, 0]).max():.2f} rad, length from the ruler {ruler} m")
fig, ax = plt.subplots(figsize=(10, 3)); ax.plot(T, swing[:, 0], color=ORANGE, label="angle, rad"); ax.plot(T, swing[:, 1], color=BLUE, label="rate, rad/s"); ax.set_xlabel("time, s"); ax.legend(); plt.show()
''')
code(r"""
# Task 1
""")
