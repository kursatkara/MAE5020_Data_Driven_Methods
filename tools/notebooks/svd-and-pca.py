md(r"""
# SVD and PCA in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/svd-and-pca.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/pressure-modes.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. The example by hand, checked
2. Airfoil pressures: how many patterns?
3. PCA: subtract the mean
4. Noise and the best threshold
5. A moving front, and a picture that is turned
6. Another field: a bearing that fails
7. Another field: blood samples of 216 people
8. Extension: faces
9. Extension: a photograph of Jupiter and the randomized SVD
10. Exercises
11. Homework 4
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import os, time, urllib.request
import numpy as np
import matplotlib.pyplot as plt
from IPython.display import Math, display

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
""")
md(r"""
## 1. The example by hand

**Intuition first.** A matrix maps the unit circle to an ellipse. The SVD finds the two perpendicular directions that become the axes of the ellipse:

$$\mathbf X=\mathbf U\boldsymbol\Sigma\mathbf V^{\mathsf T}=\sum_j\sigma_j\boldsymbol u_j\boldsymbol v_j^{\mathsf T}$$
""")
code(r"""
X = np.array([[4.0, 0.0], [3.0, 5.0]])
U, s, Vt = np.linalg.svd(X)
X1 = s[0] * np.outer(U[:, 0], Vt[0])
print("singular values", s, " by hand:", np.sqrt([40, 10]))
print("rank-1 approximation\n", X1)
print("relative error", np.linalg.norm(X - X1) / np.linalg.norm(X), "=", s[1] / np.linalg.norm(X))
assert np.allclose(X1, [[2, 2], [4, 4]])

t = np.linspace(0, 2 * np.pi, 200)
circle = np.array([np.cos(t), np.sin(t)])
fig, axes = plt.subplots(1, 2, figsize=(9, 4))
axes[0].plot(*circle, color=GRAY); axes[1].plot(*(X @ circle), color=GRAY)
for j, c in enumerate([ORANGE, BLUE]):
    axes[0].annotate("", Vt[j], (0, 0), arrowprops=dict(color=c, width=2)); axes[1].annotate("", s[j] * U[:, j], (0, 0), arrowprops=dict(color=c, width=2))
axes[0].set_title(r"$\mathbf{v}_1,\ \mathbf{v}_2$"); axes[1].set_title(r"$\sigma_1\mathbf{u}_1,\ \sigma_2\mathbf{u}_2$")
for a in axes: a.set_aspect("equal")
plt.show()
""")
md(r"""
## 2. Airfoil pressures: how many patterns?

We need the pressure on an airfoil at many angles of attack. The function below is a panel method with vortex strengths that vary linearly along each panel. The Kutta condition closes the system. It solves the flow for $\alpha=0^\circ$ and $\alpha=90^\circ$ only. Every other angle is a combination of the two:

$$\frac{V(s,\alpha)}{V_\infty}=a(s)\cos\alpha+b(s)\sin\alpha,\qquad C_p=1-\left(\frac V{V_\infty}\right)^2$$
""")
code(r'''
def naca4(m, p, t, n=100):
    """Points around a NACA 4-digit airfoil, from the trailing edge along the lower side to the nose and back."""
    x = (1 + np.cos(np.linspace(0, np.pi, n // 2 + 1))) / 2
    yt = 5 * t * (0.2969 * np.sqrt(x) - 0.126 * x - 0.3516 * x**2 + 0.2843 * x**3 - 0.1036 * x**4)
    yc = np.where(x < p, m / p**2 * (2*p*x - x**2), m / (1-p)**2 * (1 - 2*p + 2*p*x - x**2)) if m else 0 * x
    dy = np.where(x < p, 2*m / p**2 * (p - x), 2*m / (1-p)**2 * (p - x)) if m else 0 * x
    a = np.arctan(dy)
    low, up = np.array([x + yt*np.sin(a), yc - yt*np.cos(a)]), np.array([x - yt*np.sin(a), yc + yt*np.cos(a)])
    return np.hstack([low, up[:, -2::-1]])


def panel_speeds(P):
    """Speed along each panel for a stream along x (first column) and along y (second column)."""
    d = np.diff(P, axis=1); S = np.hypot(*d); tau = d / S; n = np.array([-tau[1], tau[0]]); mid = (P[:, 1:] + P[:, :-1]) / 2
    N = S.size
    # middle of panel i in the axes of panel j
    r = mid[:, :, None] - P[:, None, :-1]
    x, y = np.einsum("kij,kj->ij", r, tau), np.einsum("kij,kj->ij", r, n)
    y[np.diag_indices(N)] = 1e-14                               # the outer side of the panel itself
    F = 0.5 * np.log((x**2 + y**2) / ((x - S)**2 + y**2))
    G = np.arctan2(y, x - S) - np.arctan2(y, x)
    # velocity (u, v) in the axes of the panel, times 2 pi, for a clockwise vortex sheet of strength 1 and of strength x/S
    u0, v0 = G, -F
    u1, v1 = (x * G - y * F) / S, (S - x * F - y * G) / S
    parts = [(u0 - u1, v0 - v1), (u1, v1)]                      # strength 1 at the first end, at the second end
    An, At = np.zeros((N, N + 1)), np.zeros((N, N + 1))
    for k in (0, 1):
        u, v = parts[k]
        vel = (u * tau[:, None, :] + v * n[:, None, :]) / (2 * np.pi)
        An[:, k:N + k] += np.einsum("kij,ki->ij", vel, n); At[:, k:N + k] += np.einsum("kij,ki->ij", vel, tau)
    kutta = np.zeros(N + 1); kutta[[0, -1]] = 1
    g = np.linalg.solve(np.vstack([An, kutta]), np.vstack([-n.T, [0, 0]]))
    return mid, At @ g + tau.T, g, S


P = naca4(0.02, 0.4, 0.12)
mid, V, g, S = panel_speeds(P)
alpha = np.deg2rad(np.arange(-4, 13))
Cp = 1 - (V @ np.array([np.cos(alpha), np.sin(alpha)]))**2                         # 100 points x 17 angles
gamma = g @ np.array([np.cos(alpha), np.sin(alpha)])
cl = 2 * np.sum(S[:, None] * (gamma[1:] + gamma[:-1]) / 2, axis=0)
print(f"matrix {Cp.shape},  c_l at 4 degrees = {cl[8]:.3f}  (thin airfoil theory 0.667, thickness adds about 9%)")
''')
code(r"""
U, s, Vt = np.linalg.svd(Cp, full_matrices=False)
print("singular values", np.round(s[:5], 6))
print("share of the squares, %", np.round(100 * s[:3]**2 / np.sum(s**2), 2))
assert s[3] < 1e-10 * s[0]                                     # the rank is three

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4))
j = 14                                                         # 10 degrees
for r, c in [(1, GRAY), (2, BLUE), (3, ORANGE)]:
    ax.plot(mid[0], (U[:, :r] * s[:r]) @ Vt[:r, j], color=c, label=f"r = {r}")
ax.plot(mid[0], Cp[:, j], "k.", ms=4, label="data"); ax.invert_yaxis(); ax.set(xlabel="x/c", ylabel="$C_p$", title="NACA 2412 at 10 degrees"); ax.legend()
ax2.semilogy(np.arange(1, 18), s, "o", color=ORANGE); ax2.set(xlabel="number j", ylabel=r"$\sigma_j$"); plt.show()
""")
md(r"""
Three patterns, because

$$C_p=\left(1-\frac{a^2+b^2}2\right)-\frac{a^2-b^2}2\cos2\alpha-ab\sin2\alpha$$

We check that the rows of $\mathbf V^{\mathsf T}$ are combinations of $1$, $\cos2\alpha$ and $\sin2\alpha$.
""")
code(r"""
B = np.column_stack([np.ones_like(alpha), np.cos(2*alpha), np.sin(2*alpha)])
fit, *_ = np.linalg.lstsq(B, Vt[:3].T, rcond=None)
print("largest difference", np.abs(B @ fit - Vt[:3].T).max())
assert np.allclose(B @ fit, Vt[:3].T, atol=1e-8)
""")
md(r"""
## 3. PCA: subtract the mean

PCA is the SVD of $\mathbf X'=\mathbf X-\bar{\boldsymbol x}\boldsymbol 1^{\mathsf T}$. The variances are $\sigma_j^2/(n-1)$, the eigenvalues of the covariance matrix. The scores $\sigma_j\boldsymbol v_j^{\mathsf T}$ are the coordinates of each case.
""")
code(r"""
mean = Cp.mean(axis=1, keepdims=True)
Up, sp, Vp = np.linalg.svd(Cp - mean, full_matrices=False)
mu = np.linalg.eigvalsh(np.cov(Cp))[::-1]
print("variances", np.round(sp[:3]**2 / (len(alpha) - 1), 4), " eigenvalues of the covariance matrix", np.round(mu[:3], 4))
print("share of the variance, %", np.round(100 * sp[:2]**2 / np.sum(sp**2), 1))
assert np.allclose(sp[:2]**2 / 16, mu[:2])

scores = sp[:2, None] * Vp[:2]
plt.plot(*scores, "o-", color=ORANGE)
for k in range(0, 17, 4): plt.annotate(f"{np.rad2deg(alpha[k]):.0f}°", scores[:, k], textcoords="offset points", xytext=(6, 6))
plt.xlabel("score 1"); plt.ylabel("score 2"); plt.title("17 pressure curves as 17 points on an arc of an ellipse"); plt.show()

# principal axes of velocity fluctuations (example 2)
w, Q = np.linalg.eigh(np.array([[4, -1.2], [-1.2, 1]]))
theta = np.rad2deg(np.arctan(Q[1, 1] / Q[0, 1]))
display(Math(rf"\lambda_1={w[1]:.2f},\quad\lambda_2={w[0]:.2f},\quad\theta={theta:.1f}^\circ"))
""")
md(r"""
## 4. Noise and the best threshold

Noise is spread over all patterns, the signal over three. For independent errors of the standard deviation $s$ the best threshold (Gavish and Donoho, 2014) is

$$\tau=\omega(\beta)\sqrt m\,s,\qquad\omega(\beta)=\sqrt{2(\beta+1)+\frac{8\beta}{\beta+1+\sqrt{\beta^2+14\beta+1}}},\qquad\beta=\frac nm$$
""")
code(r"""
def threshold(m, n, noise):
    b = n / m
    return np.sqrt(2*(b+1) + 8*b / (b + 1 + np.sqrt(b*b + 14*b + 1))) * np.sqrt(m) * noise

rng = np.random.default_rng(0)
m, n = Cp.shape
noise = 0.2
errors, kept = [], []
for trial in range(200):
    U, s, Vt = np.linalg.svd(Cp + noise * rng.standard_normal((m, n)), full_matrices=False)
    errors.append([np.sqrt(np.mean(((U[:, :r] * s[:r]) @ Vt[:r] - Cp)**2)) for r in range(1, n + 1)])
    kept.append(np.sum(s > threshold(m, n, noise)))
errors = np.mean(errors, axis=0)
print(f"threshold {threshold(m, n, noise):.2f}, largest singular value of pure noise about {noise*(np.sqrt(m)+np.sqrt(n)):.2f}")
print("rank found in 200 trials:", dict(zip(*[a.tolist() for a in np.unique(kept, return_counts=True)])))
print(f"error: data {errors[-1]:.3f}, three modes {errors[2]:.3f}")
assert errors.argmin() == 2

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4))
ax.semilogy(np.arange(1, n+1), s, "o", color="black"); ax.axhline(threshold(m, n, noise), color=RED, ls="--", label="threshold"); ax.set(xlabel="number j", ylabel=r"$\sigma_j$"); ax.legend()
ax2.plot(np.arange(1, n+1), errors, "o-", color=ORANGE); ax2.axhline(noise, color=GRAY, ls="--", label="noise"); ax2.set(xlabel="rank r", ylabel="error against the true pressure"); ax2.legend(); plt.show()
""")
md(r"""
### How many modes, if the truth is not known?

In section 4 we compared with the true pressures. In an experiment nobody has them. So measure **twice**, rebuild the first data with $r$ terms, and compare with the second. The rule “keep 99% of the energy” is the usual rival.
""")
code(r"""
first, second = (Cp + noise * rng.standard_normal((m, n)) for _ in range(2))
U, s, Vt = np.linalg.svd(first, full_matrices=False)
again = [np.sqrt(np.mean(((U[:, :r] * s[:r]) @ Vt[:r] - second)**2)) for r in range(1, n + 1)]
rule = np.searchsorted(np.cumsum(s**2) / np.sum(s**2), 0.99) + 1
print(f"the 99% rule keeps {rule}, the second measurement asks for {np.argmin(again) + 1}")
assert np.argmin(again) + 1 == 3
plt.plot(np.arange(1, n + 1), again, "o-", color=ORANGE); plt.axvline(rule, color=GRAY, ls="--", label="99% rule")
plt.axhline(noise, color=BLUE, ls=":", label="noise of the second measurement"); plt.xlabel("rank r"); plt.ylabel("error against the second measurement"); plt.legend(); plt.show()
""")
md(r"""
## 5. A moving front

One shape at many positions. The thinner the front, the more modes.
""")
code(r"""
x = (np.arange(200) + 0.5) / 200
c = 0.2 + 0.6 * np.arange(60) / 59
for w, color in [(0.1, BLUE), (0.03, ORANGE), (0.003, RED)]:
    F = 0.5 * (1 + np.tanh((x[:, None] - c) / w))
    s = np.linalg.svd(F - F.mean(axis=1, keepdims=True), compute_uv=False)
    need = np.searchsorted(np.cumsum(s**2) / np.sum(s**2), 0.99) + 1
    plt.semilogy(np.arange(1, 31), s[:30] / s[0], color=color, label=f"width {w}: {need} modes for 99%")
plt.ylim(1e-6, 2); plt.xlabel("number j"); plt.ylabel(r"$\sigma_j/\sigma_1$"); plt.legend(); plt.show()

# shifted into a common frame, one pattern is left
w = 0.03
xi = np.linspace(-0.2, 0.2, 100)
aligned = np.array([np.interp(ck + xi, x, 0.5 * (1 + np.tanh((x - ck) / w))) for ck in c]).T
s = np.linalg.svd(aligned, compute_uv=False)
print("after the shift, sigma_2/sigma_1 =", f"{s[1]/s[0]:.1e}")
""")
md(r"""
### A rectangle, straight and turned

A white rectangle on black is one pattern: rank one. Turn it by 30°, and the same picture needs many.
""")
code(r"""
box = np.zeros((150, 200)); box[60:90, 70:130] = 1
rows_, cols_ = np.mgrid[0:150, 0:200] - np.array([74.5, 99.5])[:, None, None]
a = np.deg2rad(30)
turned = ((np.abs(cols_*np.cos(a) + rows_*np.sin(a)) < 30) & (np.abs(rows_*np.cos(a) - cols_*np.sin(a)) < 15)).astype(float)
fig, ax = plt.subplots(1, 3, figsize=(12, 3.2))
for k, (picture, name, color) in enumerate([(box, "straight", BLUE), (turned, "turned by 30°", ORANGE)]):
    s = np.linalg.svd(picture, compute_uv=False)
    need = np.searchsorted(np.cumsum(s**2) / np.sum(s**2), 0.99) + 1
    ax[k].imshow(picture, cmap="gray"); ax[k].set_title(f"{name}: {need} for 99%"); ax[k].axis("off")
    ax[2].semilogy(np.arange(1, 41), np.maximum(s[:40] / s[0], 1e-6), "o-", ms=3, color=color, label=name)
ax[2].set(xlabel="number j", ylabel=r"$\sigma_j/\sigma_1$", ylim=(1e-4, 2)); ax[2].legend(); plt.tight_layout(); plt.show()
""")
md(r"""
## 6. Another field: a bearing that fails

Four bearings on one shaft, 2000 revolutions per minute, 6000 lb. Every ten minutes the mean size of the vibration was stored, until bearing 1 failed. **A row is now one time, a column one sensor**, so the directions are in $\mathbf V$.

Data: Center for Intelligent Maintenance Systems, University of Cincinnati, [IMS Bearings](https://catalog.data.gov/dataset/ims-bearings), NASA Prognostics Center of Excellence; reduced to one value for each sensor and time by [J. Prosise](https://github.com/jeffprosise/Machine-Learning).
""")
code(r"""
RAW = "https://raw.githubusercontent.com/kursatkara/"
def fetch(name, url):
    "Path of a data file: beside the notebook, or downloaded once."
    for folder in ("data/", "notebooks/data/", ""):
        if os.path.exists(folder + name): return folder + name
    return urllib.request.urlretrieve(url, name)[0]

table = np.genfromtxt(fetch("bearings.csv", RAW + "MAE5020_Data_Driven_Methods/main/notebooks/data/bearings.csv"), delimiter=",", skip_header=1, usecols=(1, 2, 3, 4))
days = np.arange(len(table)) / 144
H = 500                                                  # the first 500 rows count as healthy
m0, s0 = table[:H].mean(axis=0), table[:H].std(axis=0)   # scale with healthy rows only
Z = (table - m0) / s0
U, s, Vt = np.linalg.svd(Z[:H], full_matrices=False)
print("rows, sensors:", Z.shape, "  share of the variance, %:", np.round(100 * s**2 / np.sum(s**2), 0))
print("first direction:", np.round(Vt[0] * np.sign(Vt[0, 0]), 2), " all signs equal: the sensors rise together")

distance = np.linalg.norm(Z - np.outer(Z @ Vt[0], Vt[0]), axis=1)      # what one component cannot rebuild

def alarm(q, readings=6):
    "First of so many readings in a row above the largest healthy one."
    above = q > q[:H].max()
    return next(i for i in range(len(q)) if above[i:i + readings].all())

i_pca, i_one = alarm(distance), alarm(np.abs(Z[:, 0]))
print(f"alarm with PCA: reading {i_pca}, {days[-1] - days[i_pca]:.1f} days before the end;  bearing 1 alone: reading {i_one}")
assert i_pca == i_one                                    # here one sensor does the same work
fig, ax = plt.subplots(1, 2, figsize=(12, 3.8))
ax[0].plot(days, table); ax[0].legend([f"bearing {k}" for k in range(1, 5)]); ax[0].set(xlabel="days", ylabel="vibration")
ax[1].semilogy(days, distance, color=ORANGE, lw=1); ax[1].axhline(distance[:H].max(), color=RED, ls="--", label="largest healthy value")
ax[1].axvline(days[i_pca], color=BLUE, label="alarm"); ax[1].set(xlabel="days", ylabel="distance from the healthy pattern"); ax[1].legend(); plt.show()
""")
md(r"""
**When is PCA worth it?** Make a fault that no single sensor shows. In this synthetic test the load of the machine changes all day, so every sensor moves a lot. Then sensor 1 drifts by less than its usual range.
""")
code(r"""
g = np.random.default_rng(5)
load = np.sin(np.arange(984) / 25) + 0.3 * g.normal(size=984)
W = load[:, None] * np.array([1, 0.9, 1.1, 0.8]) + 0.1 * g.normal(size=(984, 4))
W[600:, 0] += 0.8                                        # the fault
Zw = (W - W[:H].mean(axis=0)) / W[:H].std(axis=0)
v = np.linalg.svd(Zw[:H], full_matrices=False)[2][0]
far = np.linalg.norm(Zw - np.outer(Zw @ v, v), axis=1)
found = lambda q: int(np.sum(q[600:] > q[:H].max()))
print(f"faulty readings above the limit, of 384:  sensor 1 alone {found(np.abs(Zw[:, 0]))},  PCA {found(far)}")
""")
md(r"""
## 7. Another field: blood samples of 216 people

Each row is a mass spectrum of blood serum with 4000 intensities; 121 of the 216 people had ovarian cancer. Data: FDA-NCI Clinical Proteomics Program Databank, in the form used by S. L. Brunton and J. N. Kutz, *Data-Driven Science and Engineering*.
""")
code(r"""
S24 = RAW + "MAE_5020_S24/master/Data/"
spectra = np.loadtxt(fetch("ovariancancer_obs.csv", S24 + "ovariancancer_obs.csv"), delimiter=",")
ill = np.loadtxt(fetch("ovariancancer_grp.csv", S24 + "ovariancancer_grp.csv"), dtype=str) == "Cancer"
print("people, values:", spectra.shape, "  with cancer:", ill.sum())

for name, Q in [("mean kept", spectra), ("mean subtracted", spectra - spectra.mean(axis=0))]:
    U, s, Vt = np.linalg.svd(Q, full_matrices=False)
    share = s**2 / np.sum(s**2)
    print(f"{name:16s} first four shares, %: {np.round(100 * share[:4], 1)},  components for 90%: {np.searchsorted(np.cumsum(share), 0.9) + 1}")

scores = U * s
scores *= np.sign(scores[ill].mean(axis=0) - scores[~ill].mean(axis=0))      # the signs are free: cancer to the right
fig, ax = plt.subplots(figsize=(6.5, 4.5))
for group, color, mark, name in [(ill, ORANGE, "x", "cancer"), (~ill, BLUE, "o", "no cancer")]:
    ax.scatter(*scores[group, :2].T, color=color, marker=mark, alpha=0.6, label=name)
ax.set(xlabel="score 1", ylabel="score 2"); ax.legend(); plt.show()
""")
md(r"""
How well does a straight limit on the first $k$ scores separate the groups? Each person is left out once, **before** the mean and the SVD are computed.
""")
code(r"""
def right(k):
    "Share of people put into the right group, each one left out of the whole fit."
    ok = 0
    for i in range(len(spectra)):
        keep = np.arange(len(spectra)) != i
        mu = spectra[keep].mean(axis=0); Q = spectra[keep] - mu
        w, V = np.linalg.eigh(Q @ Q.T)                   # the small matrix, 215 x 215
        D = Q.T @ (V[:, -k:] / np.sqrt(w[-k:]))          # directions
        A = np.column_stack([np.ones(len(Q)), Q @ D])
        c = np.linalg.lstsq(A, np.where(ill[keep], 1.0, -1.0), rcond=None)[0]
        ok += (c[0] + (spectra[i] - mu) @ D @ c[1:] > 0) == ill[i]
    return ok / len(spectra)

print(f"everybody ill: {ill.mean():.0%};   one score: {right(1):.0%};   ten scores: {right(10):.0%}")
""")
md(r"""
**Is this a test for cancer? Not yet.** Baggerly, Morris and Coombes ([2004](https://doi.org/10.1093/bioinformatics/btg484)) studied serum data of this kind and showed that much of the structure could come from the way in which the samples were processed. Leaving people out does not protect from this, because everybody in a group shares the same processing. Only new samples, measured in mixed order, can tell.
""")
md(r"""
## 8. Extension: faces

The first example of many books. The photos of 36 people are the training set, and we rebuild a person who is **not** in it. This is also the paper of week 5, by Turk and Pentland.

The Extended Yale Face Database B may be used for research (Georghiades, Belhumeur and Kriegman, 2001; Lee, Ho and Kriegman, 2005). So this notebook does not contain the photos: set `FACES = True` to download them (57 MB) and to see the figures. It takes about a minute.
""")
code(r"""
FACES = False
if FACES:
    import scipy.io
    F = scipy.io.loadmat(fetch("allFaces.mat", RAW + "databook_python/master/DATA/allFaces.mat"))
    faces, count, h, w = F["faces"].astype(np.float32), F["nfaces"].ravel().astype(int), int(F["m"][0, 0]), int(F["n"][0, 0])
    train = faces[:, :count[:36].sum()]                  # a column is one photo
    face0 = train.mean(axis=1, keepdims=True)
    U, s, _ = np.linalg.svd(train - face0, full_matrices=False)
    old, new = faces[:, :1] - face0, faces[:, [count[:36].sum()]] - face0      # person 1 and person 37
    picture = lambda q: np.reshape(q, (w, h)).T
    fig, ax = plt.subplots(1, 7, figsize=(15, 3))
    ax[0].imshow(picture(face0), cmap="gray"); ax[0].set_title("mean")
    ax[1].imshow(picture(U[:, 0]), cmap="gray"); ax[1].set_title("first eigenface")
    for a, r in zip(ax[2:6], (25, 100, 400, 1600)):
        a.imshow(picture(face0 + U[:, :r] @ (U[:, :r].T @ new)), cmap="gray"); a.set_title(f"r = {r}")
        lost = [np.linalg.norm(q - U[:, :r] @ (U[:, :r].T @ q)) / np.linalg.norm(q) for q in (old, new)]
        print(f"r = {r:4d}: error for a person in the training set {lost[0]:.0%}, for a new person {lost[1]:.0%}")
    ax[6].imshow(picture(face0 + new), cmap="gray"); ax[6].set_title("person 37")
    for a in ax: a.axis("off")
    plt.show()
""")
md(r"""
## 9. Extension: a photograph of Jupiter and the randomized SVD

If only $r$ terms are wanted, a few random mixes of the columns are enough:

$$\mathbf Y=\mathbf X\boldsymbol\Omega=\mathbf Q\mathbf R,\qquad\mathbf B=\mathbf Q^{\mathsf T}\mathbf X=\hat{\mathbf U}\boldsymbol\Sigma\mathbf V^{\mathsf T},\qquad\mathbf U=\mathbf Q\hat{\mathbf U}$$

Photograph: Cassini, [PIA04866](https://images.nasa.gov/details/PIA04866), NASA/JPL/Space Science Institute.
""")
code(r"""
from PIL import Image
J = np.asarray(Image.open(fetch("jupiter.jpg", S24 + "jupiter.jpg")), float).mean(axis=2)

def rsvd(X, r, power=0, extra=10, seed=0):
    "The first r terms of the SVD from r + extra random mixes of the columns."
    Q = np.linalg.qr(X @ np.random.default_rng(seed).normal(size=(X.shape[1], r + extra)))[0]
    for _ in range(power):
        Q = np.linalg.qr(X @ np.linalg.qr(X.T @ Q)[0])[0]      # QR after each step: rounding would make all columns alike
    Uh, s, Vt = np.linalg.svd(Q.T @ X, full_matrices=False)
    return Q @ Uh[:, :r], s[:r], Vt[:r]

start = time.perf_counter(); U, s, Vt = np.linalg.svd(J, full_matrices=False); full = time.perf_counter() - start
size, r = np.linalg.norm(J), 50
print(f"{J.shape[0]} x {J.shape[1]} numbers, r = {r}: best possible error {np.linalg.norm(s[r:]) / size:.2%}")
pictures = [("photograph", J), (f"full SVD, r = {r}", (U[:, :r] * s[:r]) @ Vt[:r])]
faster = []
for power in (0, 1, 2):
    start = time.perf_counter(); u, q, vt = rsvd(J, r, power); faster.append(full / (time.perf_counter() - start))
    copy = (u * q) @ vt
    print(f"  randomized, {power} power iterations: error {np.linalg.norm(J - copy) / size:.2%}")
    if power == 1: pictures.append((f"randomized, r = {r}", copy))
assert min(faster) > 2                                   # print(faster) shows how many times faster it was on this computer
fig, ax = plt.subplots(1, 3, figsize=(7.5, 3.8))
for a, (name, P) in zip(ax, pictures): a.imshow(P[::10, ::10], cmap="gray", vmin=0, vmax=255); a.set_title(name); a.axis("off")
plt.show()
""")
md(r"""
## 10. Exercises

**1.** Repeat section 2 for a NACA 0012 with angles that are symmetric about zero. Which modes are the same on the upper and the lower side, and which have opposite signs?

**2.** Keep the lower half of the angles for the SVD and rebuild the pressures of the upper half with these modes. How large is the error with three modes, and why? What would happen in a real flow with stall?

**3.** Add a constant error to one column only, as if the reference pressure had been wrong in one run. Which singular value shows it?

**4. Extension.** Replace the independent noise by noise with a correlation between neighboring points (filter it along the chord). Compare the largest singular value of the noise with $s(\sqrt m+\sqrt n)$.

**5. Extension.** Let the singular values of the front for $w\to0$ fall as $\sigma_j\propto j^{-q}$. Find $q$ from a fit, with 1000 points and 500 positions, and compare it with the coefficients of the Fourier series of a step.
""")
code("# Your work")
md(r"""
## 11. Homework 4

This is a short homework. The image is a photograph of shock waves. NASA took it in flight in December 2018, with two T-38 aircraft at Mach 1.02. We use a small version in gray.

Image: NASA, J. T. Heineck and N. Smith, [ACD21-0016-003](https://images.nasa.gov/details/ACD21-0016-003_F4_P4_4-15_12Hprint). Colors changed to gray, 400 × 320 pixels.

### Core tasks (about 2 hours)

1. **By hand.** `matrix(SEED)` gives your symmetric matrix $\mathbf C$. Find both eigenvalues from $\det(\mathbf C-\lambda\mathbf I)=0$ and both eigenvectors of length one, on paper. Show that they are perpendicular. Check with `np.linalg.eigh`. In one sentence: what does $\mathbf C$ do to a vector along the first eigenvector?
2. **From the file to a matrix.** Load the raw file with the cell below. State what a row is, what a column is, the type of the numbers, their smallest and largest value, and the memory in kB. Change them to `float` between 0 and 1. Why would a subtraction of two `uint8` images go wrong?
3. **Compress.** Compute the SVD. Plot all $\sigma_j$ on a logarithmic axis. Show the image rebuilt with $r=5$, 20 and 60. For which $r$ is the relative error below 5%? Calculate the error twice: from the images, and from the $\sigma_j$ that you left out. How many numbers must you store, compared with the whole image?
4. **How many terms?** `two_photos(SEED)` gives two photos of the same scene with different noise. Use only the first for the SVD. Find $r$ with the 99% rule and with the second photo. Show both rebuilt images next to each other, and report $r$, the rule and the error for each.
5. **Report.** Three sentences for a colleague: how many terms you would keep, how you know, and what is lost first when $r$ is too small.

### Extensions (choose one)

- **A.** Turn the image by 20° (`scipy.ndimage.rotate`) and repeat task 3. Why does the same picture need another number of terms? Compare with the moving front of section 5.
- **B.** PCA of the five inputs of the airfoil noise table, with and without scaling. Keep samples in rows. What do the first two directions mean, and what would you lose if you used only them to predict the level?
- **C.** Apply the randomized SVD of section 9 to the shock waves with $r=20$. Use 20 values of `seed`, and give the median and the worst error for 0, 5 and 10 extra columns and 0, 1 and 2 power iterations. Which choice comes within 2% of the best possible error every time? Explain from the $\sigma_j$ why this photo is easier or harder than Jupiter.
- **D.** A photo or field from your own research that you may share: what does the decay of $\sigma_j$ tell you?

**Checks before you submit:** the error from the images equals the error from the singular values; you say for each matrix what a row and a column are; every number has a unit or is named a share; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r"""
SEED = 1                                                # your number
def matrix(seed):
    g = np.random.default_rng(40_000 + seed)
    a, d = g.choice(np.arange(2, 9), 2, replace=False); return np.array([[a, 2], [2, d]], float)

FILE = "t38-shocks.png"
for place in ("data/", "notebooks/data/", ""):
    if os.path.exists(place + FILE): path = place + FILE; break
else:
    path, _ = urllib.request.urlretrieve("https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/" + FILE, FILE)

from PIL import Image
raw = np.asarray(Image.open(path))                      # as it comes from the file
def two_photos(seed, noise=0.1):
    g = np.random.default_rng(41_000 + seed); clean = raw / 255
    return clean + noise * g.normal(size=raw.shape), clean + noise * g.normal(size=raw.shape)

print("C =", matrix(SEED).tolist()); plt.imshow(raw, cmap="gray"); plt.grid(False); plt.axis("off"); plt.show()
""")
code(r"""
# Task 1
""")
