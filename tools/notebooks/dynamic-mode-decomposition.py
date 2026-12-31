md(r"""
# Dynamic mode decomposition in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/dynamic-mode-decomposition.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/dynamic-modes.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. DMD in ten lines, and the example by hand
2. A test with a known answer: waves that travel and waves that stand
3. The wake of a cylinder: eigenvalues and forecast
4. Too few snapshots, too few sensors
5. Noise, and three remedies
6. From raw fields to frequencies
7. Extension: fit the exponentials with PyTorch
8. Exercises
9. **Homework 11**
""")
md(r"""
## 0. Setup and data

The commented line installs the versions this notebook was tested with. The data are our own two-dimensional computation of the flow behind a cylinder at $Re=100$, kept as the mean and six harmonics.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "matplotlib==@matplotlib@" "torch==@torch@"
import os, urllib.request
import numpy as np
import matplotlib.pyplot as plt
from IPython.display import Math, display

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

FILE = "cylinder-wake.npz"
for place in ("data/", "notebooks/data/", ""):
    if os.path.exists(place + FILE):
        path = place + FILE
        break
else:
    path, _ = urllib.request.urlretrieve("https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/" + FILE, FILE)
wake = np.load(path)
x, y, St = wake["x"], wake["y"], float(wake["St"])
mean, H = wake["mean"].astype(float), wake["harmonics"].astype(float)      # (33, 81, 2) and (12, 33, 81, 2): cos 1, sin 1, cos 2, ...


def fluctuation(t):
    '''(u', v') / U at the times t (in D/U), shape (len(t), 33, 81, 2).'''
    ph = 2 * np.pi * St * np.outer(np.atleast_1d(t), np.arange(1, 7))
    w = np.stack([np.cos(ph), np.sin(ph)], axis=2).reshape(len(ph), 12)
    return np.tensordot(w, H, axes=1)


def show(ax, field, title, lim=None):
    lim = lim or np.abs(field).max()
    ax.contourf(x, y, field, levels=np.linspace(-lim, lim, 12), cmap="RdBu_r", extend="both")
    ax.add_patch(plt.Circle((0, 0), 0.5, fc="white", ec="black")); ax.set_aspect("equal"); ax.grid(False); ax.set_title(title, fontsize=11)
""")
md(r"""
## 1. DMD in ten lines

**Intuition first.** We look for one matrix that takes each snapshot to the next, $\boldsymbol x_{k+1}\approx\mathbf A\boldsymbol x_k$. In the first $r$ singular vectors of $\mathbf X_1$ this is a small matrix:

$$\tilde{\mathbf A}=\mathbf U_r^{\mathsf T}\mathbf X_2\mathbf V_r\boldsymbol\Sigma_r^{-1},\qquad\tilde{\mathbf A}\boldsymbol w_j=\lambda_j\boldsymbol w_j,\qquad\omega_j=\frac{\ln\lambda_j}{\Delta t}$$
""")
code(r'''
def dmd(X1, X2, r, dt):
    """Eigenvalues, exponents omega and modes of the best linear rule from the columns of X1 to those of X2."""
    U, s, Vt = np.linalg.svd(X1, full_matrices=False)
    U, s, Vt = U[:, :r], s[:r], Vt[:r]
    A = U.T @ X2 @ Vt.T / s
    lam, W = np.linalg.eig(A)
    return lam, np.log(lam.astype(complex)) / dt, U @ W


def forecast(omega, phi, X, dt, t):
    """Amplitudes fitted to all snapshots X, then the sum of the modes at the times t."""
    k = np.arange(X.shape[1])
    M = np.vstack([phi * np.exp(omega * dt * i) for i in k])
    b = np.linalg.lstsq(M, X.T.ravel().astype(complex), rcond=None)[0]
    return np.real(phi @ (b[:, None] * np.exp(np.outer(omega, t)))), b


X = np.array([[1, 1, 0], [0, 1, 2]], float)                     # example 1
lam, omega, _ = dmd(X[:, :-1], X[:, 1:], 2, 0.1)
print("eigenvalues", lam)
display(Math(rf"g={omega[0].real:.2f}\ \mathrm{{s^{{-1}}}},\qquad f={abs(omega[0].imag)/2/np.pi:.2f}\ \mathrm{{Hz}}"))
assert np.allclose(np.sort_complex(lam), [1 - 1j, 1 + 1j])
''')
md(r"""
## 2. A test with a known answer: waves that travel and waves that stand

**Complex data first.** Two waves with chosen exponents, $\omega_1=-0.1+3i$ and $\omega_2=0.1+2i$. One decays, the other grows. A complex number holds the cosine and the sine at once, so rank two is enough.
""")
code(r"""
def dmd_complex(X, r, dt):
    "The same rule for complex data: conjugate transposes."
    U, s, Vh = np.linalg.svd(X[:, :-1], full_matrices=False)
    A = U[:, :r].conj().T @ X[:, 1:] @ Vh[:r].conj().T / s[:r]
    return np.log(np.linalg.eigvals(A).astype(complex)) / dt

xi, ts = np.linspace(-2*np.pi, 2*np.pi, 721), np.linspace(0, 2*np.pi, 361)
Xc = np.outer(np.cos(xi), np.exp((-0.1 + 3j) * ts)) + 0.5 * np.outer(np.sin(xi), np.exp((0.1 + 2j) * ts))
print("complex data, r = 2:  ", np.round(np.sort_complex(dmd_complex(Xc, 2, ts[1])), 4))
print("the real part, r = 2: ", np.round(np.sort_complex(dmd_complex(Xc.real, 2, ts[1])), 4), "  no oscillation!")
assert np.allclose(np.sort_complex(dmd_complex(Xc, 2, ts[1])), [-0.1 + 3j, 0.1 + 2j], atol=1e-6)
""")
md(r"""
A sensor gives only the real part. Example 3 of the notes has two such waves that stand:

$$X(x,t)=\frac{1}{\cosh(x+3)}\cos2.3t+\frac{2\tanh x}{\cosh x}\sin2.8t$$

The rank is two, but each oscillation needs two directions. Stacking two successive snapshots supplies them.
""")
code(r"""
xi, ts = np.linspace(-5, 5, 65), np.linspace(0, 4*np.pi, 129)
step = ts[1]
Xs = np.outer(1 / np.cosh(xi + 3), np.cos(2.3 * ts)) + np.outer(2 * np.tanh(xi) / np.cosh(xi), np.sin(2.8 * ts))
stacked = np.vstack([Xs[:, :-1], Xs[:, 1:]])
print("singular values, relative:", np.round(np.linalg.svd(Xs, compute_uv=False)[:4] / np.linalg.norm(Xs, 2), 3))
i = np.argmin(np.abs(xi - 1))
plt.plot(ts, Xs[i], "o", ms=3, color="black", label="data near x = 1")
for name, D, r, color in [("snapshots as they are", Xs, 2, RED), ("two stacked", stacked, 4, ORANGE)]:
    lam, omega, phi = dmd(D[:, :-1], D[:, 1:], r, step)
    rebuilt, _ = forecast(omega, phi, D, step, ts)
    print(f"{name:22s} r = {r}:  growth {np.round(omega.real, 3) + 0.0},  frequency {np.round(omega.imag, 3) + 0.0},  error {np.linalg.norm(rebuilt[:65] - Xs) / np.linalg.norm(Xs):.1%}")
    plt.plot(ts, rebuilt[i], color=color, label=f"{name}, r = {r}")
assert np.allclose(np.sort(np.abs(omega.imag)), [2.3, 2.3, 2.8, 2.8], atol=1e-6)
plt.xlabel("time, s"); plt.legend(); plt.show()
""")
md(r"""
## 3. The wake of a cylinder

25 snapshots, $\Delta t=0.5\,D/U$, two shedding periods. All eigenvalues lie on the unit circle, at multiples of the shedding frequency.
""")
code(r"""
dt, m, r = 0.5, 24, 6
X = fluctuation(dt * np.arange(m + 1)).reshape(m + 1, -1).T
lam, omega, phi = dmd(X[:, :-1], X[:, 1:], r, dt)
for l, w in sorted(zip(lam, omega), key=lambda q: q[1].imag):
    if w.imag > 0: print(f"St = {w.imag/2/np.pi:.4f}   growth rate = {w.real:+.4f} U/D   |lambda| = {abs(l):.4f}")
assert np.allclose(np.sort(np.abs(omega.imag) / 2 / np.pi)[::2], St * np.array([1, 2, 3]), atol=5e-4)

t = np.arange(0, 60, 0.25)
Y, b = forecast(omega, phi, X, dt, t)
true = fluctuation(t).reshape(len(t), -1).T
point = np.ravel_multi_index((16, 32, 1), (33, 81, 2))          # v at x = 3 D on the center line
print(f"error at t = 60: {100*np.linalg.norm(Y[:, -1] - true[:, -1])/np.linalg.norm(true[:, -1]):.1f}%")

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(13, 3.8), width_ratios=[2.6, 1])
ax.plot(t, true[point], color=GRAY, lw=5, label="flow"); ax.plot(t, Y[point], color=ORANGE, label="DMD"); ax.plot(dt * np.arange(m + 1), X[point], "o", color=BLUE, ms=4, label="snapshots")
ax.axvline(m * dt, color=BLUE, ls="--"); ax.set(xlabel="$tU/D$", ylabel="$v'/U$"); ax.legend(loc="upper right")
c = np.exp(1j * np.linspace(0, 2 * np.pi, 200)); ax2.plot(c.real, c.imag, color=GRAY); ax2.plot(lam.real, lam.imag, "o", color=ORANGE); ax2.set_aspect("equal"); ax2.set(xlabel=r"Re $\lambda$", ylabel=r"Im $\lambda$"); plt.show()

fig, axes = plt.subplots(1, 2, figsize=(12, 2.8))
j = np.argmin(np.abs(omega.imag - 2 * np.pi * St))
for ax, part, name in zip(axes, (phi[:, j].real, phi[:, j].imag), ("real part", "imaginary part")): show(ax, part.reshape(33, 81, 2)[..., 1], f"mode with St = {St:.4f}, {name}")
plt.show()
""")
md(r"""
## 4. Too few snapshots, too few sensors

A frequency is found only if there are more than two snapshots in its period. And one sensor needs **delay coordinates**: the vector $(x_k,x_{k-1},\dots)$ in place of the single number $x_k$.
""")
code(r"""
for step in (0.5, 2.5, 4.0, 5.0):
    Xs = fluctuation(step * np.arange(13)).reshape(13, -1).T
    w = dmd(Xs[:, :-1], Xs[:, 1:], 2, step)[1]
    print(f"time step {step}: DMD finds St = {np.abs(w.imag).max()/2/np.pi:.4f},  expected {abs(St - round(St*step)/step):.4f}")

signal = fluctuation(0.5 * np.arange(60))[:, 16, 32, 1]         # one sensor
one = dmd(signal[None, :-1], signal[None, 1:], 1, 0.5)[1]
print("one number for each snapshot:", one)
H4 = np.array([signal[i:i + 56] for i in range(4)])            # four successive values in each column
four = dmd(H4[:, :-1], H4[:, 1:], 4, 0.5)[1]
print("four delay coordinates: St =", np.round(np.abs(four.imag) / 2 / np.pi, 4), " growth", np.round(four.real, 4))
""")
md(r"""
## 5. Noise, and three remedies

Noise in $\mathbf X_1$ makes the eigenvalues too small, $\hat\lambda\approx\lambda/(1+\sigma^2/s^2)$. We test this with a point that moves around a circle, $\lambda=e^{\pm0.3i}$.
""")
code(r'''
def total_dmd(X1, X2, r, dt):
    """Total least squares: project onto the first r right singular vectors of the stacked matrix."""
    V = np.linalg.svd(np.vstack([X1, X2]), full_matrices=False)[2][:r]
    return dmd(X1 @ V.T @ V, X2 @ V.T @ V, r, dt)


def forward_backward(X1, X2, r, dt):
    """Forward and backward in time: the bias cancels. Returns eigenvalues in the space of the first r singular vectors."""
    U = np.linalg.svd(X1, full_matrices=False)[0][:, :r]
    a, b = U.T @ X1, U.T @ X2
    Af, Ab = b @ np.linalg.pinv(a), a @ np.linalg.pinv(b)
    lam2 = np.linalg.eigvals(Af @ np.linalg.inv(Ab)).astype(complex)
    f = np.linalg.eigvals(Af).astype(complex)
    lam = np.array([min((s * np.sqrt(z) for z in lam2 for s in (1, -1)), key=lambda q: abs(q / abs(q) - w / abs(w))) for w in f])
    return lam, np.log(lam) / dt, U


rng = np.random.default_rng(0)
k = np.arange(401)
circle = np.array([np.cos(0.3 * k), np.sin(0.3 * k)])
levels = np.linspace(0, 0.5, 11)
out = []
for s in levels:
    trial = []
    for _ in range(20):
        Z = circle + s * rng.standard_normal(circle.shape)
        trial.append([np.abs(f(Z[:, :-1], Z[:, 1:], 2, 1)[0]).mean() for f in (dmd, total_dmd, forward_backward)])
    out.append(np.mean(trial, axis=0))
out = np.array(out)
q = levels**2 / 0.5
plt.plot(q, 1 / (1 + q), color=GRAY, lw=5, label=r"$1/(1+\sigma^2/s^2)$")
for i, (c, name) in enumerate([(BLUE, "DMD"), (ORANGE, "total least squares"), (RED, "forward and backward")]): plt.plot(q, out[:, i], "o-", color=c, ms=4, label=name)
plt.xlabel(r"noise / signal, $\sigma^2/s^2$"); plt.ylabel(r"$|\lambda|$"); plt.legend(); plt.show()
assert np.allclose(out[:, 0], 1 / (1 + q), atol=0.01) and np.allclose(out[:, 1:], 1, atol=0.01)
''')
md(r"""
## 6. From raw fields to frequencies

A record as it comes from a laboratory: meters and seconds, noise, a hole where the cylinder is, and two snapshots that went wrong. POD can leave out a bad snapshot. DMD must also leave out **the pair before and the pair after it**, because it learns from steps.
""")
code(r'''
def raw_wake(seed, noise=0.05):
    """A made-up measurement: t in s, x and y in m, u and v in m/s with the shape (time, y, x)."""
    g = np.random.default_rng(20_000 + seed); D, U, M = 0.05, round(g.uniform(0.4, 0.9), 2), 48
    s = np.arange(M) * g.uniform(0.42, 0.5)                      # times in D/U
    q = mean + fluctuation(s + g.uniform(0, 6)); q = U * (q + noise * g.normal(size=q.shape))
    q[:, np.hypot(*np.meshgrid(x, y)) < 0.5] = np.nan            # no data inside the cylinder
    k = np.r_[0:33, 35:81:3]; q = q[:, :, k]                     # a coarser grid downstream
    a, b = g.choice(np.arange(3, M - 3), 2, replace=False); q[a] = np.where(np.isnan(q[a]), np.nan, 0); q[b] *= 100   # two failures
    return s * D / U, x[k] * D, y * D, q[..., 0].astype(np.float32), q[..., 1].astype(np.float32)

t, xm, ym, u, v = raw_wake(0); dt = t[1] - t[0]
size = np.sqrt(np.nanmean(u**2 + v**2, axis=(1, 2))); ok = np.abs(size / np.median(size) - 1) < 0.3
good = np.isfinite(u[ok]).all(axis=0) & np.isfinite(v[ok]).all(axis=0)
area = np.outer(np.gradient(ym), np.gradient(xm)); w = np.sqrt(np.concatenate([area[good], area[good]]))
q = np.concatenate([u[:, good], v[:, good]], axis=1).T.astype(float)
X = w[:, None] * (q - q[:, ok].mean(axis=1, keepdims=True))      # weighted, without the mean of the good snapshots

pair = ok[:-1] & ok[1:]                                          # steps from a good snapshot to a good one
X1, X2 = X[:, :-1][:, pair], X[:, 1:][:, pair]
print(f"{ok.sum()} of {len(ok)} snapshots are good, but only {pair.sum()} of {len(pair)} steps")

V = np.linalg.svd(np.vstack([X1, X2]), full_matrices=False)[2][:6]            # total least squares, rank 6
lam, omega, _ = dmd(X1 @ V.T, X2 @ V.T, 6, dt)
lam0, omega0, _ = dmd(X1, X2, 6, dt)
D = 0.05
print("            frequency, Hz   growth rate, 1/s (plain)   growth rate, 1/s (total least squares)")
for f in (1, 2, 3):
    a, b = (z[z.imag > 0][np.argsort(z[z.imag > 0].imag)][f - 1] for z in (omega0, omega))
    print(f"harmonic {f}: {b.imag/2/np.pi:9.3f} {a.real:22.3f} {b.real:30.3f}")
f1 = np.sort(omega.imag[omega.imag > 0])[0] / 2 / np.pi
print(f"with St = {St:.4f} the speed is {f1 * D / St:.2f} m/s")
assert np.allclose(np.sort(omega.imag[omega.imag > 0]) / 2 / np.pi / f1, [1, 2, 3], atol=0.02)
''')
md(r"""
Without the mean, DMD needs no mode for the steady part. This is safe here because the rank is far below the number of snapshots. See the warning in the notes about the mean and the full rank.
""")
md(r"""
## 7. Extension: fit the exponentials with PyTorch

DMD compares neighbors only. **Optimized DMD** compares the whole series with a sum of exponentials and adjusts the exponents:

$$\min_{g,\,f}\ \min_{\boldsymbol c,\boldsymbol d}\ \sum_k\left\lVert\boldsymbol x_k-e^{gt_k}\left(\boldsymbol c\cos2\pi ft_k+\boldsymbol d\sin2\pi ft_k\right)\right\rVert^2$$

For fixed $g$ and $f$ the coefficients $\boldsymbol c$, $\boldsymbol d$ follow from linear least squares. So only two numbers are left for the optimizer (variable projection), and PyTorch differentiates through the linear solve. The data are eight noisy probes in the wake.
""")
code(r"""
import torch
torch.set_default_dtype(torch.float64)
rows, cols = np.meshgrid([12, 20], [24, 40, 56, 72], indexing="ij")
t = 0.5 * np.arange(41)
clean = fluctuation(t)[:, rows, cols].reshape(41, -1)           # 16 numbers for each snapshot
noise = 0.5 * np.sqrt(np.mean(np.sum(H**2, axis=0) / 2))        # half of the rms fluctuation


def fit_exponentials(X, t, steps=30):
    X, t = torch.tensor(X), torch.tensor(t)
    p = torch.tensor([0.0, 0.16], requires_grad=True)           # growth rate and frequency, first guess
    opt = torch.optim.LBFGS([p], lr=1, max_iter=steps, line_search_fn="strong_wolfe")

    def loss():
        opt.zero_grad()
        g, f = p[0], p[1]
        B = torch.stack([torch.exp(g * t) * torch.cos(2 * np.pi * f * t), torch.exp(g * t) * torch.sin(2 * np.pi * f * t)], dim=1)
        c = torch.linalg.solve(B.T @ B, B.T @ X)
        L = ((X - B @ c)**2).mean()
        L.backward()
        return L
    opt.step(loss)
    return p.detach().numpy()


def pick(w):
    w = w[np.argmax(w.imag)]
    return w.real, w.imag / 2 / np.pi


res = []
for trial in range(100):
    Z = (clean + noise * rng.standard_normal(clean.shape)).T
    res.append([pick(dmd(Z[:, :-1], Z[:, 1:], 2, 0.5)[1]), pick(total_dmd(Z[:, :-1], Z[:, 1:], 2, 0.5)[1]), fit_exponentials(Z.T, t)])
res = np.array(res)
for i, (c, name) in enumerate([(BLUE, "DMD"), (ORANGE, "total least squares"), (RED, "fitted exponentials")]):
    plt.plot(res[:, i, 0], res[:, i, 1], "o", ms=4, color=c, alpha=0.6, label=name)
    print(f"{name:20s} growth rate {res[:, i, 0].mean():+.4f} +- {res[:, i, 0].std():.4f},  St {res[:, i, 1].mean():.4f} +- {res[:, i, 1].std():.4f}")
plt.plot(0, St, "+", color="black", ms=18, mew=2, label="exact"); plt.xlabel("growth rate, U/D"); plt.ylabel("St"); plt.legend(); plt.show()
assert abs(res[:, 2, 0].mean()) < 0.005 and res[:, 2, 0].std() < res[:, 1, 0].std()
""")
md(r"""
The fitted exponentials scatter least, because they use the whole series and not only neighbors.

## 8. Exercises

**1.** Take snapshots of the wake with $\Delta t=0.5$ and rank 5. What happens to the third pair, and why?

**2.** Add the mean flow to the snapshots. Which eigenvalue appears? Then take 7 snapshots of a **decaying** signal in ten or more dimensions, subtract their mean, and use the full rank 6. Where are the eigenvalues, and what happened to the decay?

**3.** Use pairs of snapshots at random times, $\boldsymbol x(t_k)$ and $\boldsymbol x(t_k+0.5)$. Does DMD still find the frequencies?

**4. An unknown record.** The cell below loads a table of 96 points and 140 times from last year's class. Plot it first. How many modes does it have? Find their frequencies and growth rates, and say how sure you are: repeat the analysis with half of the snapshots. Compare with the truth, which is in the same file, only at the end: `unknown["f1"]`, `unknown["sigma1"]`, `unknown["sigma3"]`.

**5. Extension.** Integrate $\dot x_1=-0.5x_1$, $\dot x_2=-2(x_2-x_1^2)$ from many initial values. Apply DMD to $(x_1,x_2)$ and to $(x_1,x_2,x_1^2)$. Which eigenvalues do you find?

**6. Extension.** Extend section 7 to three frequencies that are free, with the whole field reduced to six POD coefficients as data.
""")
code(r"""
name = "mae5020_dmd_unknown_case_generated.npz"
if not os.path.exists(name):
    urllib.request.urlretrieve("https://raw.githubusercontent.com/kursatkara/MAE_5020_Spring_2026/master/data/" + name, name)
unknown = np.load(name)
X_unknown, t_unknown, x_unknown, dt_unknown = unknown["X"], unknown["t"], unknown["x"], float(unknown["dt"])
print(X_unknown.shape, "points and times, time step", dt_unknown)

# Your work
""")
md(r"""
## 9. Homework 11

DMD is given in this notebook. The work is to use it on noisy data, and to know which of its numbers you can believe.

### Core tasks (about 2 hours and 20 minutes, longer if programs are new to you)

1. **A Kalman filter by hand (15 minutes).** `my_climb(SEED)` gives you an altitude with its variance, the climb in each step, $Q$, $R$, and three readings. Make two full steps: forecast $x^-$ and $P^-$, gain $K$, then $x$ and $P$. For all three readings, also the third, compare the innovation $y-x^-$ with what the filter expects, $\sqrt{P^-+R}$. Is one of them suspicious? What would you do with such a reading, and what does the filter do? Hand in a photo.
2. **The whole field.** `my_wake(SEED)` gives you a wake with noise: 90 snapshots of the velocity without its mean, in m/s, with times in s. The flow is periodic, but do not use this yet. Draw one snapshot. Take the first 60 snapshots, plot their singular values, and choose the rank. Say why. Then list the frequencies and growth rates that DMD finds. The cylinder has a diameter of 0.05 m and $St=0.1675$: how fast is the wind?
3. **Four probes.** Now use only the four points in `probes`, both velocity components, so eight numbers in each snapshot. Find the frequency and the growth rate of the shedding with rank 2 by all three methods: `dmd`, `total_dmd` and `forward_backward`. Put the six results, field and probes, into one table, with the growth rate in units of *per period*. By which factor does the wave change in one period according to each of them?
4. **Forecast.** Fit the amplitudes to the first 60 snapshots of the probes (`forecast` does it) and forecast the last 30, with `dmd` and with one other method. Plot one probe. Compare the RMS errors with two simple rivals: always zero, and a copy of the last period before snapshot 60. The last 30 snapshots contain noise too, so no method reaches zero. If a forecast is poor, look at the plot: is it the size or the phase?
5. **Report.** Six sentences: what is the growth rate of this flow, and how do you know? Why is the plain method wrong with four probes and nearly right with the whole field, although the noise is the same? What would you do with data for which nobody can tell you the truth?

Hint for task 5: read the page on noise in the notes again, and compare the singular values of the probes with those of the noise alone.

### Extensions (choose one)

- **A.** DMD of data from your own project, with a rival that is as simple as possible. If your data have no time, say why DMD does not fit and which method does.
- **B.** A Kalman filter for the probes. Take $\mathbf E$ from the better DMD of task 3, one probe as the only sensor, and estimate the other seven numbers. Choose $\mathbf Q$ and $\mathbf R$ by the innovations of the first 60 snapshots, and test on the last 30. The function `kalman` is in the notebook on the Kalman filter.
- **C.** How sure is the frequency? Repeat task 3 with 200 random draws of 59 pairs, taken with replacement. Is the truth inside the scatter? Which error does the scatter not show?
- **D.** DMD by hand. `my_snapshots(SEED)` gives you three snapshots of two sensors and their time step. Find the matrix $\mathbf A$ with $\boldsymbol x_2=\mathbf A\boldsymbol x_1$ and $\boldsymbol x_3=\mathbf A\boldsymbol x_2$, its eigenvalues, the growth rate, and the frequency in Hz. By which factor does the signal change in one period? Then check it with `dmd`.

**Checks before you submit:** the photo is readable; frequencies in Hz; the rank and the reason for it are given; the last 30 snapshots were not used for any choice; the errors stand beside those of the two rivals; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number
def my_climb(seed):
    "Altitude in m and its variance, climb in m in each step, Q and R in m², three readings in m."
    g = np.random.default_rng(112_000 + seed); x, P, u, Q, R = 100 * int(g.integers(5, 20)), int(g.integers(2, 10)), int(g.integers(3, 9)), int(g.integers(1, 5)), int(g.integers(4, 17)); y = x + P**0.5 * g.normal() + np.cumsum(u + Q**0.5 * g.normal(size=3)) + R**0.5 * g.normal(size=3)
    if g.random() < 0.5: y[g.integers(1, 3)] += g.choice([-1, 1]) * 4.5 * (P + 3 * Q + R)**0.5
    return {"altitude": x, "variance": P, "climb": u, "Q": Q, "R": R, "readings": y.round(0).tolist()}

def my_snapshots(seed):
    "Three snapshots of two sensors, one in each column, and the time step in s."
    g = np.random.default_rng(111_000 + seed)
    while True:
        A, a = g.integers(-3, 4, (2, 2)), g.integers(-3, 4, 2); d, s = round(np.linalg.det(A)), np.trace(A); S = np.c_[a, A @ a, A @ A @ a]
        if s**2 < 4 * d and d > 1 and s and abs(round(np.linalg.det(S[:, :2]))) in (1, 2) and abs(S).max() < 20:
            q = int(g.choice([1, 2, 3])); size, angle = np.sqrt(d) / q, np.arccos(s / 2 / np.sqrt(d))       # the matrix A / q
            if size != 1 and 0.05 < size**(2 * np.pi / angle) < 20: return S * [q**2, q, 1], float(g.choice([0.05, 0.1, 0.2]))

def my_wake(seed):
    "Times in s, velocity without its mean in m/s with the shape (time, y, x, component), and the indices (y, x) of four probes."
    g = np.random.default_rng(110_000 + seed); U = g.uniform(0.4, 0.9); s = np.arange(90) * g.uniform(0.42, 0.58); noise = g.uniform(0.15, 0.25)
    q = fluctuation(s + g.uniform(0, 6)); q = U * (q + noise * g.normal(size=q.shape))
    return s * 0.05 / U, q, list(zip(g.integers(8, 25, 4).tolist(), np.sort(g.choice(np.arange(24, 80), 4, replace=False)).tolist()))

print("climb:", my_climb(SEED)); S, dt = my_snapshots(SEED); print("snapshots in the columns:\n", S, "\ntime step", dt, "s")
t, q, probes = my_wake(SEED); print("field:", q.shape, " time step %.4f s" % (t[1] - t[0]), " probes at x/D, y/D:", [(round(float(x[j]), 1), round(float(y[i]), 1)) for i, j in probes])
''')
code(r"""
# Task 1
""")
code(r"""
# Task 2
""")
