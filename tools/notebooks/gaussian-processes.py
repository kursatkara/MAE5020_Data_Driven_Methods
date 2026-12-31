md(r"""
# Gaussian processes and multifidelity models in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/gaussian-processes.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/next-run.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A Gaussian process in twenty lines
2. The likelihood, maximized with PyTorch
3. Averaging over the length scale
4. The best angle of attack in a few runs
5. Several inputs, unknown noise
6. Extension: two levels of data
7. Extension: two dimensions
8. Exercises
9. **Homework 9**

Data of the homework: T. Brooks, D. Pope and M. Marcolini, *Airfoil self-noise*, NASA, from the [UCI Machine Learning Repository](https://doi.org/10.24432/C5VW2C), CC BY 4.0.
""")
md(r"""
## 0. Setup and data

The commented line installs the versions this notebook was tested with. The data are lift-to-drag ratios of the NACA 4412 with free transition, computed by us with a panel method coupled to boundary layers. $Re=6$ million plays the expensive source, $Re=3$ million the cheap one.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@" "torch==@torch@" "scikit-learn==@scikit-learn@"
import numpy as np
import matplotlib.pyplot as plt
import torch
from scipy.interpolate import CubicSpline
from scipy.linalg import cho_factor, cho_solve
from scipy.stats import norm
from IPython.display import Math, display

torch.set_default_dtype(torch.float64)
plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

alpha = np.arange(-6, 13)                                       # degrees
dear = np.array([-29.4, -12.6, 5.5, 24.4, 43.8, 63.6, 83.9, 104, 122.9, 141.4, 155.5, 151.4, 139.5, 132.9, 129.7, 127, 124, 120.5, 116.4])
alpha_c = np.arange(-8, 16)
cheap = np.array([-49.8, -38.7, -25.9, -11, 5.5, 22.8, 40.6, 58.9, 77, 97.4, 118.6, 147.1, 153.4, 146.6, 133.5, 121, 114.7, 111.3, 107.9, 104.2, 100, 93.3, 89.3, 81])
low = CubicSpline(alpha_c, cheap)                               # the cheap source as a function
SIGMA = 1.0                                                     # scatter of the runs
""")
md(r"""
## 1. A Gaussian process in twenty lines

**Intuition first.** Nearby points have similar values. The covariance $k(x,x')=s^2e^{-(x-x')^2/2l^2}$ says how similar. The estimate is then a weighted sum of the data, and the variance tells how far away they are:

$$m(x)=m_0+\boldsymbol k^{\mathsf T}\mathbf K^{-1}(\boldsymbol y-m_0),\qquad v(x)=s^2-\boldsymbol k^{\mathsf T}\mathbf K^{-1}\boldsymbol k$$
""")
code(r'''
def kernel(a, b, l, s):
    return s**2 * np.exp(-(np.subtract.outer(a, b))**2 / (2 * l**2))


def gp(x, y, t, l, s, sigma=SIGMA, m0=None):
    """Mean and standard deviation at the points t."""
    m0 = np.mean(y) if m0 is None else m0
    K = cho_factor(kernel(x, x, l, s) + sigma**2 * np.eye(len(x)))
    k = kernel(x, t, l, s)
    return m0 + k.T @ cho_solve(K, y - m0), np.sqrt(np.maximum(s**2 - np.sum(k * cho_solve(K, k), axis=0), 0))


m, sd = gp(np.array([0.0]), np.array([6.0]), np.array([2.0]), 2, 10, 0, 0)      # example 1
print(f"example 1: {m[0]:.2f} +- {sd[0]:.2f}")

y_of = dict(zip(alpha, dear))
X = np.array([-4, 1, 7, 11]); Y = np.array([y_of[a] for a in X])
t = np.linspace(-6, 12, 200)


def picture(ax, X, m, sd, title=""):
    ax.fill_between(t, m - 2 * sd, m + 2 * sd, color=ORANGE, alpha=0.2); ax.plot(t, m, color=ORANGE)
    ax.plot(alpha, dear, "o", mfc="white", mec=GRAY, ms=5); ax.plot(X, [y_of[a] for a in X], "ko", ms=7)
    ax.set(xlabel=r"$\alpha$, degrees", ylabel="$L/D$", ylim=(-80, 200), title=title)


fig, axes = plt.subplots(1, 3, figsize=(15, 3.8), sharey=True)
for ax, l in zip(axes, (1.5, 4.6, 15)): picture(ax, X, *gp(X, Y, t, l, 59), f"l = {l}°")
plt.show()
''')
md(r"""
## 2. The likelihood, maximized with PyTorch

$$\ln p(\boldsymbol y)=-\tfrac12\boldsymbol d^{\mathsf T}\mathbf K^{-1}\boldsymbol d-\tfrac12\ln\det\mathbf K-\tfrac n2\ln2\pi$$

PyTorch differentiates through the Cholesky factorization, so no gradient has to be derived by hand. The logarithms of $l$ and $s$ are the unknowns, which keeps both positive.
""")
code(r"""
def log_likelihood(p, x, d, sigma=SIGMA):
    l, s = torch.exp(p[0]), torch.exp(p[1])
    K = s**2 * torch.exp(-(x[:, None] - x[None, :])**2 / (2 * l**2)) + (sigma**2 + 1e-10) * torch.eye(len(x))
    L = torch.linalg.cholesky(K)
    w = torch.cholesky_solve(d[:, None], L)[:, 0]
    return -0.5 * d @ w - torch.log(torch.diag(L)).sum() - 0.5 * len(x) * np.log(2 * np.pi)


def fit(X, Y, bounds=((1.5, 15), (10, 200))):
    x, d = torch.tensor(np.array(X, float)), torch.tensor(np.array(Y) - np.mean(Y))
    lo, hi = torch.log(torch.tensor(bounds, dtype=torch.float64)).T
    best = None
    for start in (0.3, 0.7):                                    # two starts, since there can be two maxima
        q = torch.logit(torch.tensor([start, start])).requires_grad_()
        opt = torch.optim.LBFGS([q], lr=0.5, max_iter=100, line_search_fn="strong_wolfe")

        def loss():
            opt.zero_grad(); L = -log_likelihood(lo + (hi - lo) * torch.sigmoid(q), x, d); L.backward(); return L
        opt.step(loss)
        with torch.no_grad():
            p = lo + (hi - lo) * torch.sigmoid(q); v = log_likelihood(p, x, d).item()
        if best is None or v > best[2]: best = (*torch.exp(p).tolist(), v)
    return best


l, s, top = fit(X, Y)
print(f"l = {l:.2f} degrees, s = {s:.0f}, log likelihood {top:.2f}")
assert abs(l - 4.6) < 0.2
""")
md(r"""
## 3. Averaging over the length scale

Four runs do not fix $l$. In place of the best value we can take all values, each weighted with its likelihood. The mixture has the mean $\sum w_im_i$ and the variance $\sum w_i(v_i+m_i^2)-m^2$. The band becomes wider, and it now depends on what we thought possible before the runs: here $l$ from 1.5° to 15° and $s$ from 10 to 200, evenly in their logarithms.
""")
code(r"""
grid = [(a, b) for a in np.geomspace(1.5, 15, 40) for b in np.geomspace(10, 200, 40)]     # all equally likely before the data
d = torch.tensor(Y - Y.mean()); x = torch.tensor(X.astype(float))
logp = np.array([log_likelihood(torch.log(torch.tensor(q)), x, d).item() for q in grid])
w = np.exp(logp - logp.max()); w /= w.sum()
M = np.array([gp(X, Y, t, *q) for q in grid])                   # (1600, 2, 200)
mean = w @ M[:, 0]
sd = np.sqrt(w @ (M[:, 1]**2 + M[:, 0]**2) - mean**2)
fig, axes = plt.subplots(1, 2, figsize=(13, 4), sharey=True)
picture(axes[0], X, *gp(X, Y, t, l, s), "best l and s"); picture(axes[1], X, mean, sd, "average over l and s"); plt.show()
print(f"mean width of the band: {np.mean(gp(X, Y, t, l, s)[1]):.1f} and {sd.mean():.1f}")
""")
md(r"""
## 4. The best angle of attack in a few runs

The expected improvement over the best value $y^*$ is $G=(m-y^*)\,\Phi(z)+\sqrt v\,\varphi(z)$ with $z=(m-y^*)/\sqrt v$. We run where it is largest, fit again, and repeat.
""")
code(r"""
def expected_gain(m, sd, best):
    z = (m - best) / np.maximum(sd, 1e-9)
    return (m - best) * norm.cdf(z) + sd * norm.pdf(z)


runs = [-4, 1, 7, 11]
for k in range(4):
    values = [y_of[a] for a in runs]
    l, s, _ = fit(runs, values)
    free = np.array([a for a in alpha if a not in runs])
    G = expected_gain(*gp(np.array(runs), np.array(values), free, l, s), max(values))
    print(f"{len(runs)} runs, best {max(values):.1f}; next {free[G.argmax()]:3d} deg with expected gain {G.max():.2f}")
    if G.max() < 0.1: break
    runs.append(int(free[G.argmax()]))
print("best angle:", max(runs, key=y_of.get), " maximum of all runs at", alpha[dear.argmax()])
assert max(runs, key=y_of.get) == alpha[dear.argmax()]
""")
md(r"""
## 5. Several inputs, unknown noise

One length for each input, and the noise as one more unknown. This is the program of the notes, with scikit-learn. We test it on synthetic data for which we know the truth: 40 groups with 8 rows each. The output depends strongly on $x_1$, weakly on $x_2$ and not at all on $x_3$. The noise of a row is 0.30.
""")
code(r"""
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import ConstantKernel, RBF, WhiteKernel

def fit_gp(X, y, known):
    "Gaussian process with one length for each input and unknown noise."
    m, s = X[known].mean(0), X[known].std(0)
    m0, sy = y[known].mean(), y[known].std()
    lengths = RBF(np.ones(X.shape[1]), (0.05, 100))
    kernel = ConstantKernel(4, (0.1, 1e3)) * lengths + WhiteKernel(0.05, (1e-5, 2))
    gp = GaussianProcessRegressor(kernel, n_restarts_optimizer=2, random_state=0)
    gp.fit((X[known] - m) / s, (y[known] - m0) / sy)
    def predict(X):
        mean, sd = gp.predict((X - m) / s, return_std=True)
        return m0 + sy * mean, sy * sd      # sd contains the noise
    return gp, predict

def score(y, mean, sd):
    e = y - mean
    return {"RMSE": np.sqrt(np.mean(e**2)), "inside": np.mean(np.abs(e) < 2 * sd)}

def table(offset, seed=0, groups=40, rows=8):
    "Inputs, output and group. x1 changes within a group, x2 and x3 only between groups. Each group has its own error of size `offset`."
    r = np.random.default_rng(seed); group = np.repeat(np.arange(groups), rows)
    X = np.column_stack([r.uniform(0, 6, groups * rows), r.uniform(0, 5, groups)[group], r.uniform(0, 5, groups)[group]])
    return X, 3 * np.sin(X[:, 0]) + X[:, 1] + 0.30 * r.normal(size=len(X)) + offset * r.normal(size=groups)[group], group

for offset in (0, 0.6):
    X, y, group = table(offset); r = np.random.default_rng(1)
    for name, held in [("single rows ", r.random(len(X)) < 0.25), ("whole groups", np.isin(group, r.permutation(40)[:10]))]:
        model, predict = fit_gp(X, y, ~held); s = score(y[held], *predict(X[held])); k = model.kernel_
        print(f"group error {offset}, {name} held out: RMSE {s['RMSE']:.2f}, inside {100 * s['inside']:.0f}%, noise {np.sqrt(k.k2.noise_level) * y[~held].std():.2f}, lengths {k.k1.k2.length_scale.round(1)}")
""")
md(r"""
Without a group error the process finds the noise of 0.30, and the input $x_3$ gets a very long length, up to the end of its range, as the warning says: it does not matter. Now every group has an error of its own, as in a wind tunnel where each run has a small error of the angle. With single rows held out the band looks right. With whole groups held out it is far too narrow, because the model takes the error of a group for a true effect of $x_2$ and $x_3$. **Only the second test shows it.** In week 9 you do this with the airfoil noise.
""")
md(r"""
## 6. Extension: two levels of data

$$y_{\text{exp}}(x)=\rho\,y_{\text{cheap}}(x)+d(x)$$

With a very uncertain $\rho$ this is again one Gaussian process, with the covariance $B\,y_{\text{cheap}}(x)\,y_{\text{cheap}}(x')+k_d(x,x')$ and a large $B$. So the code of section 1 needs one more term.
""")
code(r"""
def gp_two(x, y, t, l, s, sigma=SIGMA, B=1e3):
    cov = lambda a, b: B * np.outer(low(a), low(b)) + kernel(a, b, l, s)
    K = cov(x, x) + sigma**2 * np.eye(len(x)); k = cov(x, t)
    w = np.linalg.solve(K, k)
    v = np.diag(cov(t, t)) - np.sum(k * w, axis=0)
    return w.T @ y, np.sqrt(np.maximum(v, 0)), -0.5 * y @ np.linalg.solve(K, y) - 0.5 * np.linalg.slogdet(K)[1]


def test(X, m, sd):
    keep = ~np.isin(alpha, X)
    e, r = m[keep] - dear[keep], np.sqrt(sd[keep]**2 + SIGMA**2)
    return f"error {np.sqrt(np.mean(e**2)):.1f}, {np.sum(np.abs(e) < 2 * r)} of {keep.sum()} inside the band"


X5 = np.array([-6, -1, 4, 8, 12]); Y5 = np.array([y_of[a] for a in X5])
l1, s1, _ = fit(X5, Y5)
l2, s2 = max(((a, b) for a in np.geomspace(1.5, 15, 30) for b in np.geomspace(2, 40, 30)), key=lambda q: gp_two(X5, Y5, t[:1], *q)[2])
rho = np.linalg.solve(kernel(X5, X5, l2, s2) + np.eye(5), low(X5)) @ Y5 / (np.linalg.solve(kernel(X5, X5, l2, s2) + np.eye(5), low(X5)) @ low(X5))
print("expensive runs alone:", test(X5, *gp(X5, Y5, alpha, l1, s1)))
print("with the cheap curve:", test(X5, *gp_two(X5, Y5, alpha, l2, s2)[:2]), f"   rho = {rho:.2f}, l = {l2:.1f}, s = {s2:.1f}")
fig, axes = plt.subplots(1, 2, figsize=(13, 4), sharey=True)
picture(axes[0], X5, *gp(X5, Y5, t, l1, s1), "five expensive runs"); picture(axes[1], X5, *gp_two(X5, Y5, t, l2, s2)[:2], "with the cheap curve")
axes[1].plot(t, low(t), "--", color=BLUE); plt.show()
""")
md(r"""
## 7. Extension: two dimensions

The covariance of two inputs is a product with one length scale for each. A long length scale means that the output hardly depends on this input, so the likelihood also tells which inputs matter. The test function is the lift slope of an elliptic wing with the Prandtl–Glauert correction, $a=2\pi\Lambda/(2+\Lambda\sqrt{1-M^2})$, in the aspect ratio $\Lambda$ and the Mach number $M$.
""")
code(r"""
rng = np.random.default_rng(0)
f = lambda u: 2 * np.pi * u[:, 0] / (2 + u[:, 0] * np.sqrt(1 - u[:, 1]**2))
box = np.array([[3, 15], [0, 0.7]])
U = box[:, 0] + np.ptp(box, axis=1) * (np.stack([rng.permutation(16), rng.permutation(16)], axis=1) + 0.5) / 16      # Latin hypercube
Z = torch.tensor((U - box[:, 0]) / np.ptp(box, axis=1)); d = torch.tensor(f(U)); mu = d.mean()
q = torch.zeros(3, requires_grad=True)
cov = lambda a, b: torch.exp(2 * q[2]) * torch.exp(-0.5 * (((a[:, None] - b[None]) / torch.exp(q[:2]))**2).sum(-1))
opt = torch.optim.LBFGS([q], lr=0.5, max_iter=200, line_search_fn="strong_wolfe")


def loss():
    opt.zero_grad()
    L = torch.linalg.cholesky(cov(Z, Z) + 1e-6 * torch.eye(16))
    v = torch.linalg.solve_triangular(L, (d - mu)[:, None], upper=False)
    J = 0.5 * (v**2).sum() + torch.log(torch.diag(L)).sum(); J.backward(); return J


opt.step(loss)
T = rng.uniform(size=(2000, 2))
with torch.no_grad():
    pred = mu + cov(torch.tensor(T), Z) @ torch.linalg.solve(cov(Z, Z) + 1e-6 * torch.eye(16), d - mu)
err = pred.numpy() - f(box[:, 0] + np.ptp(box, axis=1) * T)
print(f"16 runs: length scales {np.exp(q.detach().numpy()[:2]).round(2)} of the range, error {np.sqrt(np.mean(err**2)):.3f} (spread of the function {f(U).std():.2f})")
assert np.sqrt(np.mean(err**2)) < 0.1 * f(U).std()
""")
md(r"""
## 8. Exercises

**1.** Replace the covariance by the Matérn covariance $s^2(1+\sqrt3\,r/l)\,e^{-\sqrt3\,r/l}$, $r=|x-x'|$. How do the band and the likelihood change?

**2.** Write a loop that leaves out each of the five runs in turn, and compare with the formula in the notes.

**3.** Start the search of section 4 from only two runs, −6° and 12°. How many runs does it need? Can you find a start for which it fails?

**4. Extension.** Use the cheap curve in the search of section 4. Where does the first new run go?

**5. Extension.** Give the cheap source gaps: use only every third point of it. Then both levels are Gaussian processes. Build the covariance matrix of all data together and fit it.
""")
code("# Your work")
md(r"""
## 9. Homework 9: honest error bars, and the sealed tests

**Due Friday, March 12, 5:00 PM.** About two hours.

Since week 1 you have worked with the airfoil noise, and 21 of its 106 tests were sealed. Today you open them, **once**. Before that you build a Gaussian process, check what its error bars promise, and repair them where needed.

Your laboratory measured only 44 of the 64 training tests. `my_tests(SEED)` says which. All models learn from these 44. The 21 tuning tests are for all choices.

### Core tasks

1. **By hand (25 minutes).** `my_two(SEED)` gives you two readings, a length, a size, a noise, and a place $x$. Calculate the $2\times2$ matrix $\mathbf K$ with the noise on its diagonal, its inverse, the weights $\mathbf K^{-1}\boldsymbol k$, the estimate $m(x)$ with $m_0=0$, and the two standard deviations: of the curve, and of a new reading. Hand in a photo. Then check it with `gp` of section 1.
2. **A Gaussian process (35 minutes).** Fit `fit_gp` to your 44 tests. Give the five lengths in the units of the inputs, and the noise in dB. Then test it twice: on single rows of your 44 tests that you held out, and on the tuning tests. For both, give the RMSE and the share of rows within two standard deviations. Which of the two tests answers the question of a customer who has a new airfoil?
3. **Check the promise, and repair it (20 minutes).** On the tuning tests, look at two shares: rows within one and within two standard deviations. Normal errors would give 68% and 95%. If yours are smaller, choose **one** remedy and set its number there: multiply all standard deviations by a factor, or add a standard deviation $b$ that a whole test has in common, $\sqrt{v+b^2}$. Can one number repair both shares? If yours already fit: how sure can you be from 21 tests? In how many of them do most rows lie on the same side of the estimate?
4. **Open the seal (30 minutes).** First write a table with at least four models: the mean, the polynomial of week 3, one model of your choice from weeks 6 to 8 (network or forest), and your Gaussian process. All learn from your 44 tests only. Give the tuning error of each, and **your forecast** of the sealed error and of the order. Then call `open_sealed` once, with all models together, and add its numbers.
5. **Report (10 minutes).** At most six sentences: did your order hold? Is the difference between the two best models larger than its standard error? Use the last line of `open_sealed`: both models meet the same tests, so the scatter of their difference is not the sum of the two single ones. Do the error bars hold what they promise on the sealed tests? Which model, with which bar, do you give to the customer?

After this, the sealed tests are used up. Whoever changes a model now and tests it on them again has made them tuning data.

### Extensions (choose one)

- **A. A better covariance.** Rows of the same test share an error. Add $b^2$ to $\mathbf K$ wherever two rows belong to the same test, and find $b$ with the likelihood (section 2). A new test then has the variance $v+b^2+\sigma^2$. Do the bars still need a repair?
- **B. All levels.** Compare the promised and the observed share for ten levels from 10% to 95%, in one figure with the diagonal, before and after your repair, on the tuning tests.
- **C. How many tests?** Fit with 11, 22, 33 and 44 of your tests, three draws each, and draw the tuning error over the number of tests, for the Gaussian process and for the polynomial. Is it worth measuring 20 more?
- **D.** A Gaussian process for a table of your own project, with whole groups held out. If there are more than 2000 rows, say how you reduced them.

**Checks before you submit:** the photo is readable; no row of a tuning or sealed test was used in a fit or in a scale; `open_sealed` ran once, after the forecast; each error stands beside that of the mean; units on every axis; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
import os, urllib.request
from sklearn.linear_model import Ridge
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler

SEED = 1                                                # your number

def find(name, url="https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/"):
    "Path of a data file: beside the notebook, or downloaded once."
    for place in ("data/", "notebooks/data/", ""):
        if os.path.exists(place + name): return place + name
    return urllib.request.urlretrieve(url + name, name)[0]

D = np.loadtxt(find("airfoil_self_noise.dat")); f, angle, chord, speed, thick, level = D.T
XN = np.c_[np.log10(f), angle, chord, speed, np.log10(thick)]                       # log Hz, degrees, m, m/s, log m
test = np.unique(D[:, 1:5], axis=0, return_inverse=True)[1].ravel()                 # rows of one test stay together
part = np.loadtxt(find("airfoil_noise_split.csv"), str, delimiter=",", skiprows=1)[test, -1]; tune = part == "tuning"

def my_two(seed):
    "Two readings and a place, by hand"
    g = np.random.default_rng(90_000 + seed); a = int(g.integers(0, 3)); return {"x": [a, a + int(g.integers(2, 4))], "y": [int(v) for v in g.integers(-8, 9, 2)], "length": 2, "size": 5, "noise": 1, "at": a + 1}

def my_tests(seed):
    "The rows of your 44 training tests"
    g = np.random.default_rng(91_000 + seed); return np.isin(test, g.choice(np.unique(test[part == "training"]), 44, replace=False))

opened = 0
def open_sealed(models):
    "models: {name: function of the inputs that gives the level, or level and standard deviation}. Opens the 21 sealed tests."
    global opened; opened += 1; s = part == "sealed"; ids = np.unique(test[s]); print(f"opened {opened} time{'s' * (opened > 1)}" + (": these are no sealed tests any more" if opened > 1 else "")); squares = {}
    for name, model in models.items():
        out = model(XN[s]); m, sd = out if isinstance(out, tuple) else (out, None); e = np.broadcast_to(m, s.sum()) - level[s]; q = np.array([np.mean(e[test[s] == i]**2) for i in ids]); n = np.array([np.sum(test[s] == i) for i in ids]); squares[name] = q
        total = np.sum(q * n) / n.sum(); error = np.sqrt(np.sum((n * (q - total))**2)) / n.sum() / (2 * np.sqrt(total))              # standard error over whole tests
        print(f"{name:24} RMSE {np.sqrt(total):4.1f} ± {error:.1f} dB" + ("" if sd is None else f"   within 1 sd {np.mean(np.abs(e) < sd):4.0%}, within 2 sd {np.mean(np.abs(e) < 2 * sd):4.0%}"))
    rmse = lambda name, w: np.sqrt(np.sum(w * n * squares[name]) / np.sum(w * n)); one = np.ones(len(ids)); order = sorted(squares, key=lambda name: rmse(name, one)); g = np.random.default_rng(0)
    if len(order) > 1:                                   # both models meet the same tests, so compare them test by test: draw 2000 times 21 tests with replacement
        draws = [rmse(order[1], w) - rmse(order[0], w) for w in g.multinomial(len(ids), one / len(ids), 2000)]; print(f"{order[1]} minus {order[0]}: {rmse(order[1], one) - rmse(order[0], one):.1f} ± {np.std(draws):.1f} dB")

mine = my_tests(SEED); print("by hand:", my_two(SEED)); print(f"{mine.sum()} rows from {len(set(test[mine]))} tests for training, {tune.sum()} rows from {len(set(test[tune]))} tests for tuning")

# two models as a start; the others are yours
average = level[mine].mean(); cubic = make_pipeline(StandardScaler(), PolynomialFeatures(3), StandardScaler(), Ridge(1.0)).fit(XN[mine], level[mine])
models = {"mean": lambda X: np.full(len(X), average), "polynomial, degree 3": cubic.predict}
for name, model in models.items(): print(f"{name:24} tuning error {np.sqrt(np.mean((model(XN[tune]) - level[tune])**2)):.1f} dB")
# open_sealed(models)                                  # only at the end of task 4, once, with all your models
''')
code(r"""
# Task 1
""")
