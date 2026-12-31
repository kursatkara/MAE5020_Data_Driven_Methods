md(r"""
# Proper orthogonal decomposition in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/proper-orthogonal-decomposition.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/wake-modes.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. The wake of a cylinder: snapshots
2. POD in five lines, and by the method of snapshots
3. Pairs of modes
4. The weights matter
5. From raw fields to modes
6. Extension: a Galerkin model
7. Extension: spectral POD
8. Exercises
9. Homework 5
""")
md(r"""
## 0. Setup and data

The commented line installs the versions this notebook was tested with. The data are our own two-dimensional computation of the flow behind a cylinder at $Re=100$, kept as the mean and six harmonics of the shedding frequency, so the flow is known at any time.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "matplotlib==@matplotlib@"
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


up = fluctuation(1.0)[0]
fig, axes = plt.subplots(1, 3, figsize=(14, 2.6))
show(axes[0], 1 - mean[..., 0], r"mean, $1-\overline{u}/U$"); show(axes[1], up[..., 0], "$u'/U$"); show(axes[2], up[..., 1], "$v'/U$"); plt.show()
""")
md(r"""
## 2. POD in five lines

**Intuition first.** We look for fixed velocity fields that catch as much kinetic energy as possible. With the size of the cells in $\mathbf W$, this is the SVD of $\mathbf W^{1/2}\mathbf X$:

$$\mathbf W^{1/2}\mathbf X=\mathbf U\boldsymbol\Sigma\mathbf V^{\mathsf T},\qquad\boldsymbol\phi_j=\mathbf W^{-1/2}\boldsymbol u_j,\qquad\lambda_j=\frac{\sigma_j^2}M,\qquad a_j(t_k)=\sigma_jV_{kj}$$
""")
code(r"""
M = 36
t = np.arange(M) * 2 / St / M                                   # two shedding periods
X = fluctuation(t).reshape(M, -1).T                             # one snapshot in each column
w = np.full(X.shape[0], (x[1] - x[0]) * (y[1] - y[0]))          # all cells have the same size here

U, s, Vt = np.linalg.svd(np.sqrt(w)[:, None] * X, full_matrices=False)
phi, lam, a = U / np.sqrt(w)[:, None], s**2 / M, s[:, None] * Vt

# the method of snapshots: a small matrix
mu, psi = np.linalg.eigh(X.T @ (w[:, None] * X) / M)
mu, psi = mu[::-1], psi[:, ::-1]
phi2 = X @ psi[:, :6] / np.sqrt(M * mu[:6])
assert np.allclose(mu[:6], lam[:6]) and np.allclose(np.abs(np.sum(phi2 * w[:, None] * phi[:, :6], axis=0)), 1)

print(f"matrix of all points {X.shape[0]} x {X.shape[0]}, of the snapshots {M} x {M}")
print("share of the energy, %:", np.round(100 * lam[:8] / lam.sum(), 2))
print(f"two modes {100*lam[:2].sum()/lam.sum():.1f}%, six modes {100*lam[:6].sum()/lam.sum():.1f}%")
assert np.allclose(np.mean(a[:6]**2, axis=1), lam[:6])          # lambda is the mean square of the coefficient

fig, axes = plt.subplots(2, 2, figsize=(12, 5.6))
for j, ax in enumerate(axes.flat):
    show(ax, phi[:, j].reshape(33, 81, 2)[..., 1], f"mode {j+1}, $v$: {100*lam[j]/lam.sum():.1f}%")
plt.tight_layout(); plt.show()
""")
md(r"""
## 3. Pairs of modes

A wave that travels is $\sin(kx-\omega t)=\sin kx\cos\omega t-\cos kx\sin\omega t$: two patterns and two coefficients. The point $(a_1,a_2)$ goes around a circle. The order of the snapshots plays no role for the modes, which we test by shuffling.
""")
code(r"""
fig, (ax, ax2, ax3) = plt.subplots(1, 3, figsize=(14, 3.8))
ax.semilogy(np.arange(1, 13), lam[:12] / lam.sum(), "o", color=ORANGE); ax.set(xlabel="mode j", ylabel="share of the energy")
ax2.plot(t, a[0], color=ORANGE, label="$a_1$"); ax2.plot(t, a[1], color=BLUE, label="$a_2$"); ax2.plot(t, a[2], color=RED, label="$a_3$"); ax2.set(xlabel="$tU/D$"); ax2.legend()
ax3.plot(a[0], a[1], "o", color=ORANGE); ax3.set(xlabel="$a_1$", ylabel="$a_2$"); ax3.set_aspect("equal"); plt.show()

shuffled = np.random.default_rng(0).permutation(M)
lam_s = np.linalg.svd(np.sqrt(w)[:, None] * X[:, shuffled], compute_uv=False)**2 / M
assert np.allclose(lam_s[:12], lam[:12])
print("shuffled snapshots: the same eigenvalues")

for r in (1, 2, 4, 6):
    e = np.linalg.norm(X - phi[:, :r] @ a[:r]) / np.linalg.norm(X)
    print(f"r = {r}: error {100*e:5.1f}%,  sqrt(1 - E_r) = {100*np.sqrt(1 - lam[:r].sum()/lam.sum()):5.1f}%")
""")
md(r"""
## 4. The weights matter

We put the same flow on a grid with cells that are 20 times narrower near the cylinder, for $0\le x/D\le1.5$. Without the weights this region counts 20 times as much. In this wake each pair of modes belongs to one frequency, so the pairs hardly change. The energy does: its place moves to the fine cells, and every share, error and choice of $r$ is then a statement about the grid. Where two motions share no frequency, the modes change too, as in Example 1 of the notes.
""")
code(r"""
near = (x >= 0) & (x <= 1.5)
cols = np.repeat(np.arange(81), np.where(near, 20, 1))                              # narrow cells: each column counted 20 times
wc = np.repeat(np.where(near, 1 / 20, 1.0), np.where(near, 20, 1))                  # with a twentieth of the area each
XR = X.reshape(33, 81, 2, M)[:, cols].reshape(-1, M)
weights = np.tile(np.repeat(wc, 2), 33) * w[0]
right = np.linalg.svd(np.sqrt(weights)[:, None] * XR, compute_uv=False)**2 / M
wrong = np.linalg.svd(np.sqrt(w[0]) * XR, compute_uv=False)**2 / M
print("share of modes 1 to 4 on the first grid  ", np.round(100 * lam[:4] / lam.sum(), 2))
print("refined grid, with weights               ", np.round(100 * right[:4] / right.sum(), 2))
print("refined grid, weights forgotten          ", np.round(100 * wrong[:4] / wrong.sum(), 2))
assert np.allclose(right[:6], lam[:6])
""")
md(r"""
## 5. From raw fields to modes

Until here the data were clean: no mean, no gaps, equal cells. Real files are not. The function below makes a measurement as it comes from a laboratory: meters and seconds, noise, no data inside the cylinder, a grid that is coarser downstream, and two snapshots that went wrong.

**Work in this order, and look after each step.**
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

t, xm, ym, u, v = raw_wake(0)
print("u:", u.shape, u.dtype, "  missing:", np.isnan(u).sum(), "values")

# 1  bad snapshots: one number for each time shows them
size = np.sqrt(np.nanmean(u**2 + v**2, axis=(1, 2)))
keep = np.abs(size / np.median(size) - 1) < 0.3
print("left out, snapshots", np.flatnonzero(~keep)); u, v, t = u[keep], v[keep], t[keep]

# 2  points that have data at all times
good = np.isfinite(u).all(axis=0) & np.isfinite(v).all(axis=0)

# 3  the area of each cell, from the grid
area = np.outer(np.gradient(ym), np.gradient(xm)); w = np.concatenate([area[good], area[good]])

# 4  one snapshot in each column: first all u, then all v; then take off the mean in time
q = np.concatenate([u[:, good], v[:, good]], axis=1).T.astype(float)
q_mean = q.mean(axis=1, keepdims=True); X = q - q_mean
print("X:", X.shape, "= values x snapshots")

# 5  the SVD with weights
U, s, Vt = np.linalg.svd(np.sqrt(w)[:, None] * X, full_matrices=False)
phi, lam, a = U / np.sqrt(w)[:, None], s**2 / X.shape[1], s[:, None] * Vt
''')
md(r"""
**Checks.** They cost nothing, and each one catches a common mistake: a mean along the wrong axis, a weight forgotten in one place, a wrong factor $M$, a grid without weights, a failed snapshot. Then put the modes back on the grid and look at them.
""")
code(r'''
assert np.allclose(X.mean(axis=1), 0, atol=1e-6)                                   # the mean of each row is zero
assert np.allclose((phi[:, :6] * w[:, None]).T @ phi[:, :6], np.eye(6), atol=1e-8)   # modes are perpendicular, with the weights
assert np.isclose(lam.sum(), np.mean(np.sum(w[:, None] * X**2, axis=0)))             # the energy is complete
assert np.isclose(w.sum(), 2 * area[good].sum())                                   # w holds the areas, once for u and once for v
assert lam[0] < 0.9 * lam.sum(), "one mode holds nearly everything: look at the size of each snapshot"
print("share of the energy, %:", np.round(100 * lam[:8] / lam.sum(), 1))


def to_grid(mode):
    """A column of X or of phi as two fields u, v on the grid, with gaps where no data were."""
    f = np.full((2, *good.shape), np.nan); f[0][good], f[1][good] = np.split(mode, 2); return f


fig, axes = plt.subplots(1, 2, figsize=(12, 2.8))
for j, ax in enumerate(axes):
    f = to_grid(phi[:, j])[1]; c = np.nanmax(np.abs(f)); ax.pcolormesh(xm, ym, f, cmap="RdBu_r", vmin=-c, vmax=c); ax.set_aspect("equal"); ax.grid(False)
    ax.set(title=f"mode {j+1}, v: {100*lam[j]/lam.sum():.0f}%", xlabel="x, m", ylabel="y, m")
plt.show()
''')
md(r"""
### How many modes?

A second measurement would tell. We have none, but we can make a fair test from one record. Compute the modes **without** some snapshots. For these, find the coefficients from half of the points, chosen at random, and predict the **other half**. Noise cannot be predicted, so modes that hold only noise do not help.

It is not enough to project the snapshots that were left out on the modes. This error always falls when modes are added, because the modes then see the same values that they should predict.
""")
code(r'''
def left_out(q, w, rmax=20, seed=0):
    """Relative error at points that were not used, for 1 ... rmax modes. The mean comes from the training snapshots only."""
    rng = np.random.default_rng(seed); test = np.arange(q.shape[1]) % 4 == 3; half = rng.random(q.shape[0]) < 0.5
    Y = np.sqrt(w)[:, None] * (q - q[:, ~test].mean(axis=1, keepdims=True))
    U = np.linalg.svd(Y[:, ~test], full_matrices=False)[0]; out = []
    for r in range(1, rmax + 1):
        c = np.linalg.lstsq(U[half, :r], Y[half][:, test], rcond=None)[0]
        out.append(np.linalg.norm(Y[~half][:, test] - U[~half, :r] @ c) / np.linalg.norm(Y[~half][:, test]))
    return np.array(out)


e = left_out(q, w); rule = np.searchsorted(np.cumsum(lam) / lam.sum(), 0.99) + 1; best = np.flatnonzero(e < 1.01 * e.min())[0] + 1
print(f"the 99% rule keeps {rule} modes. The smallest number within 1% of the best prediction is {best}.")
assert best == 6 and rule > 25
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 3.6))
ax.semilogy(np.arange(1, len(lam)), lam[:-1] / lam.sum(), "o", color=ORANGE, ms=4); ax.set(xlabel="mode j", ylabel="share of the energy")
ax2.plot(np.arange(1, 21), e, "o-", color=BLUE); ax2.set(xlabel="modes kept r", ylabel="error at points left out"); plt.show()
''')
md(r"""
Six modes are three pairs: the shedding frequency and two harmonics. The tail in the left figure is noise.

## 6. Extension: a Galerkin model

Burgers' equation $u_t+uu_x=\nu u_{xx}$ on a periodic line has the same kind of nonlinearity as the Navier–Stokes equations. We compute it once, find its POD modes, and project:

$$\frac{da_i}{dt}=C_i+\sum_jL_{ij}a_j+\sum_{j,k}Q_{ijk}a_ja_k$$

How many modes does the model need?
""")
code(r"""
n, nu = 256, 0.01
xb = 2 * np.pi * np.arange(n) / n
k = 1j * np.fft.fftfreq(n, 1 / n)
d = lambda f, order=1: np.real(np.fft.ifft(np.fft.fft(f, axis=0) * (k**order).reshape(-1, *[1] * (f.ndim - 1)), axis=0))
rhs = lambda u: -u * d(u) + nu * d(u, 2)


def rk4(f, z, dt, steps, every):
    out = [z]
    for i in range(steps):
        k1 = f(z); k2 = f(z + dt/2*k1); k3 = f(z + dt/2*k2); k4 = f(z + dt*k3)
        z = z + dt/6 * (k1 + 2*k2 + 2*k3 + k4)
        if (i + 1) % every == 0: out.append(z)
    return np.array(out)


dt = 0.002
UB = rk4(rhs, 1 + 0.5 * np.sin(xb), dt, 2000, 20).T             # t = 0 ... 4: a wave that steepens while it travels
ub = UB.mean(axis=1, keepdims=True)
P, sb, _ = np.linalg.svd(UB - ub, full_matrices=False)


def galerkin(r):
    p, m = P[:, :r], ub[:, 0]
    dp, ddp = d(p), d(p, 2)
    C = p.T @ rhs(m)
    L = p.T @ (-m[:, None] * dp - d(m)[:, None] * p + nu * ddp)
    Q = -np.einsum("ni,nj,nk->ijk", p, p, dp)
    f = lambda a: C + L @ a + np.einsum("ijk,j,k->i", Q, a, a)
    return ub + p @ rk4(f, p.T @ (UB[:, 0] - m), dt, 2000, 20).T


print("  r   energy left out   error by projection   error of the model")
for r in (2, 4, 8, 12, 16):
    best = np.linalg.norm(UB - ub - P[:, :r] @ (P[:, :r].T @ (UB - ub))) / np.linalg.norm(UB - ub)
    model = np.linalg.norm(UB - galerkin(r)) / np.linalg.norm(UB - ub)
    print(f"{r:3d} {1 - np.sum(sb[:r]**2)/np.sum(sb**2):15.1e} {best:18.4f} {model:20.4f}")

for r, c in [(4, BLUE), (12, ORANGE)]: plt.plot(xb, galerkin(r)[:, -1], color=c, label=f"model with {r} modes")
plt.plot(xb, UB[:, -1], "--", color="black", label="full solution"); plt.xlabel("x"); plt.ylabel("u at t = 4"); plt.legend(); plt.show()
""")
md(r"""
The model can never be better than the projection, and with few modes it is clearly worse: the modes that were cut off no longer take up energy.

## 7. Extension: spectral POD

Two traveling waves with different frequencies and equal energy, in noise. Ordinary POD mixes them. Spectral POD treats each frequency by itself.
""")
code(r"""
rng = np.random.default_rng(3)
N, Lx, Nf = 4096, 32, 64
xs = np.arange(Lx) / Lx
f1, f2 = 6 / 64, 14 / 64


def slow(N, keep=0.97):                                         # a complex amplitude that changes slowly
    z = np.zeros(N + 200, complex); g = rng.standard_normal((N + 200, 2)) @ [1, 1j] * np.sqrt((1 - keep**2) / 2)
    for i in range(1, N + 200): z[i] = keep * z[i-1] + g[i]
    return z[200:]


tt = np.arange(N)
q = sum(np.sqrt(2) * np.real(slow(N) * np.exp(2j*np.pi*(kk * xs[:, None] - ff * tt))) for ff, kk in [(f1, 1), (f2, 1.7)]) + 0.3 * rng.standard_normal((Lx, N))


def spectral_pod(q, Nf, overlap=0.5):
    step = int(Nf * (1 - overlap)); win = np.sin(np.pi * (np.arange(Nf) + 0.5) / Nf)**2
    blocks = np.stack([q[:, i:i + Nf] for i in range(0, q.shape[1] - Nf + 1, step)])          # (blocks, points, Nf)
    Qh = np.fft.rfft(blocks * win, axis=2) / np.sqrt(np.sum(win**2))
    Qh[:, :, 1:(Nf + 1) // 2] *= np.sqrt(2)                     # these frequencies stand for a positive and a negative one; zero and Nf/2 occur once
    lam, modes = [], []
    for m in range(Qh.shape[2]):
        u, s, _ = np.linalg.svd(Qh[:, :, m].T / np.sqrt(len(blocks)), full_matrices=False)
        lam.append(s**2); modes.append(u)
    return np.fft.rfftfreq(Nf), np.array(lam), modes, len(blocks)


for r in [np.ones(256), (-1.0)**np.arange(256), np.sqrt(2) * np.cos(np.pi * np.arange(256) / 8)]:      # each has the mean square 1
    assert abs(spectral_pod(r[None], Nf)[1].sum() / Nf - 1) < 1e-9

freq, lamf, modes, Nb = spectral_pod(q, Nf)
u, s, vt = np.linalg.svd(q, full_matrices=False)
_, a1, _, _ = spectral_pod((s[:, None] * vt)[:1], Nf)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4))
ax.semilogy(freq[1:-1], a1[1:-1, 0], color=GRAY); ax.set(xlabel="frequency", title="spectrum of $a_1$, ordinary POD")
ax2.semilogy(freq[1:-1], lamf[1:-1, 0], color=ORANGE, label="first"); ax2.semilogy(freq[1:-1], lamf[1:-1, 1], color=BLUE, label="second"); ax2.set(xlabel="frequency", title=f"spectral POD, {Nb} blocks"); ax2.legend(); plt.show()

for ff, kk in [(f1, 1), (f2, 1.7)]:                             # the mode against the wave that was put in
    m = int(round(ff * Nf)); wave = np.exp(-2j*np.pi*kk*xs) / np.sqrt(Lx)
    print(f"f = {ff:.3f}: first/second eigenvalue = {lamf[m,0]/lamf[m,1]:.0f}, agreement with the true wave {abs(np.vdot(wave, modes[m][:,0])):.3f}")
    assert abs(np.vdot(wave, modes[m][:, 0])) > 0.97
""")
md(r"""
## 8. Exercises

**1.** Find the modes from the $u$ component alone. Which modes are symmetric about the center line? Compare with the $v$ component.

**2.** Add noise with the rms of the fluctuation to the snapshots. How well do the first two modes agree with the clean ones for $M=10$, 40 and 160 snapshots?

**3.** Take 40 snapshots from a single quarter of a period. Which modes do you find, and why is this not the POD of the wake?

**4. Extension.** Add an eddy viscosity to the Galerkin model with four modes and find the value with the smallest error. Does the same value work for $\nu=0.005$?

**5. Extension.** In section 7 change the length of the blocks to 32, 128 and 512. What happens to the height of the peaks, to the second eigenvalue, and to the agreement with the true waves?
""")
code("# Your work")
md(r"""
## 9. Homework 5

`raw_wake(SEED)` from section 5 gives your own record of a cylinder wake: another speed, other times, other noise and other failures. The cylinder has a diameter of 0.05 m, and the kinematic viscosity is unknown. Write your own code first. Then compare with section 5.

### Core tasks (about 3 hours)

1. **Look first.** Report the shapes, the units, the number of missing values and the time step. Plot one field and the size of each snapshot against time. Which snapshots do you leave out, and by which rule? Do not repair them by hand.
2. **Prepare.** Build $\mathbf X$ and the weights $\mathbf W$. Say what a row and a column of $\mathbf X$ are, and how large the matrix $\mathbf X\mathbf X^{\mathsf T}$ would be. Your code must pass the five checks of section 5.
3. **Modes.** Plot the first four modes and the coefficients $a_1$ to $a_4$ against time. Which modes form pairs, and what does a pair mean? Read the shedding frequency in Hz from $a_1$. With the Strouhal number 0.168 for this flow, which speed do you find?
4. **Weights.** Repeat without $\mathbf W$, that is with the same weight for every value. Compare the share of the pairs 1+2, 3+4 and 5+6 and of all other modes, and the share of the energy that lies at $x>4D$. Which cells count too much now? Then compare modes 1 and 2 one by one: why can they change, although their sum hardly does?
5. **How many modes?** Give $r$ from the 99% rule and from the points left out. Report for both, in a small table: $r$, the rule, the energy kept, the error of one rebuilt snapshot against the same noisy snapshot, and the error at the points left out (`left_out`). The two errors disagree about the better $r$. Which one do you believe, and why?
6. **Report.** Four sentences: what the flow does, how many modes describe it, how you know, and one thing that POD cannot tell from these data.

### Extensions (choose one)

- **A.** Raise the noise to 0.1, 0.2 and 0.4. When do the third pair and the second pair disappear? Compare with the threshold of Gavish and Donoho from the section on the SVD.
- **B.** Use only every tenth snapshot, then only the first quarter of a period. Compare the planes that the first two modes span with those of all data. What matters more, the number of snapshots or the time that they cover?
- **C.** Replace the kinetic energy by a product that counts only the region $x>4D$. Which modes change, and for which question would this be right?
- **D.** Your project: describe your data as a matrix $\mathbf X$ with a mean, weights and a test. If you have them, compute the first modes.

**Checks before you submit:** the mean of every row of $\mathbf X$ is zero; the modes are perpendicular with the weights; the sum of all $\lambda_j$ is the mean square of the data; every number has a unit or is named a share; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r"""
SEED = 1                                                # your number
t, xm, ym, u, v = raw_wake(SEED)
print(u.shape, "time step", round(t[1] - t[0], 4), "s")
""")
code(r"""
# Task 1
""")
