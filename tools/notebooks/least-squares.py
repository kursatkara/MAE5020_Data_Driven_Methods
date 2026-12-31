md(r"""
# Least squares in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/least-squares.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/curve-fitting.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Calibration of a thrust stand: by hand, with matrices, by library
2. One bad reading, three lines
3. Extension: how uncertain is it?
4. Condition numbers: why nobody solves the normal equations
5. Extension: columns that say the same, the heat of cement
6. A drag polar: which degree?
7. Ridge regression
8. A fair test: whole groups held out
9. Training, tuning, sealed
10. Extension: fewer equations than unknowns
11. Homework 3
""")
md(r"""
## 0. Setup and data

Colab already has these packages. The commented line installs the versions this notebook was tested with. The data are the NACA 0012 at a Reynolds number of 6 million (C. L. Ladson, NASA TM 4074, 1988), as given by NASA's [Turbulence Modeling Resource](https://tmbwg.github.io/turbmodels/naca0012_val.html), and the *Airfoil Self-Noise* set of T. F. Brooks, D. S. Pope and M. A. Marcolini ([UCI, doi 10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), CC BY 4.0). The calibration is synthetic.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import os, itertools, urllib.request, urllib.error, zipfile
import numpy as np
import matplotlib.pyplot as plt
from scipy import stats

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

# angle of attack in degrees, c_l, c_d
ladson = np.array([[-4.01, -0.4466, 0.00843], [-2.12, -0.2425, 0.00789], [-0.01, -0.0120, 0.00811], [2.15, 0.2236, 0.00823],
                   [4.11, 0.4397, 0.00879], [6.01, 0.6487, 0.00842], [8.08, 0.8701, 0.00995], [10.10, 1.0775, 0.01175],
                   [11.23, 1.1849, 0.01248], [12.13, 1.2720, 0.01282], [13.26, 1.3699, 0.01408], [14.30, 1.4571, 0.01628],
                   [15.27, 1.5280, 0.01790], [16.16, 1.5838, 0.02093], [17.24, 1.6347, 0.02519]])
alpha, cl, cd = ladson.T
counts = 1e4 * cd                    # one drag count is 0.0001

def find(name):
    "Path of the data file: beside the notebook, or downloaded from the course repository or from UCI."
    for folder in ("data", "notebooks/data", "."):
        if os.path.exists(os.path.join(folder, name)):
            return os.path.join(folder, name)
    try:
        url = "https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/"
        return urllib.request.urlretrieve(url + name, name)[0]
    except urllib.error.HTTPError:
        url = "https://archive.ics.uci.edu/static/public/291/airfoil+self+noise.zip"
        zipfile.ZipFile(urllib.request.urlretrieve(url, "noise.zip")[0]).extract(name)
        return name
""")
md(r"""
## 1. Calibration of a thrust stand

Known weights of 0, 2, 4 and 6 N, and the signal of the load cell in mV. Each measurement is one equation, $c_0+c_1x_i=y_i$. Two unknowns cannot satisfy four equations, so we ask for the smallest sum of squared residuals. First by hand, with the result of the two derivatives.
""")
code(r"""
x = np.array([0, 2, 4, 6.0])                     # load, N
y = np.array([0.21, 0.44, 0.64, 0.87])           # signal, mV
c1 = ((x - x.mean()) * (y - y.mean())).sum() / ((x - x.mean())**2).sum()
c0 = y.mean() - c1 * x.mean()
print(f"sensitivity {c1:.3f} mV/N   zero offset {c0:.3f} mV   thrust at 0.50 mV: {(0.50 - c0)/c1:.2f} N")
""")
md(r"""
The same with matrices. At the minimum the residual vector is perpendicular to the columns of $\mathbf A$:

$$\mathbf A^{\mathsf T}(\boldsymbol y-\mathbf A\hat{\boldsymbol c})=\boldsymbol 0\quad\Rightarrow\quad\mathbf A^{\mathsf T}\mathbf A\,\hat{\boldsymbol c}=\mathbf A^{\mathsf T}\boldsymbol y$$
""")
code(r"""
A = np.column_stack([np.ones_like(x), x])
c_normal = np.linalg.solve(A.T @ A, A.T @ y)          # the normal equations
Q, R = np.linalg.qr(A)
c_qr = np.linalg.solve(R, Q.T @ y)                    # the QR factorization
c_lib, *_ = np.linalg.lstsq(A, y, rcond=None)         # the library: SVD
r = y - A @ c_lib
print("normal equations", c_normal, "\nQR              ", c_qr, "\nlstsq           ", c_lib)
print("A^T r =", A.T @ r, " (zero up to rounding)")
assert np.allclose(c_normal, [c0, c1]) and np.allclose(c_qr, c_lib) and np.allclose(c_normal, c_lib)
""")
code(r"""
def sizes(r):
    "Four sizes of an error, in the unit of y."
    r = np.asarray(r)
    return dict(MAE=np.abs(r).mean(), RMSE=np.sqrt((r**2).mean()), largest=np.abs(r).max(), bias=r.mean())

print("calibration, mV:", {k: round(float(v), 4) for k, v in sizes(r).items()})
print("model A, N:     ", {k: round(float(v), 3) for k, v in sizes([0.1, -0.1, 0.1, -0.1, 0.1]).items()})
print("model B, N:     ", {k: round(float(v), 3) for k, v in sizes([0, 0, 0, 0, 0.5]).items()})

fig, ax = plt.subplots(1, 2, figsize=(10, 3.6))
g = np.linspace(-0.5, 6.5, 2)
ax[0].plot(g, c0 + c1 * g, color=ORANGE); ax[0].plot(x, y, "o", color="black"); ax[0].set(xlabel="load, N", ylabel="signal, mV", title="Calibration")
ax[1].stem(x, 1000 * r, basefmt="k-"); ax[1].set(xlabel="load, N", ylabel="residual, 0.001 mV", title="Look at the residuals, always"); plt.tight_layout(); plt.show()
""")
md(r"""
## 2. One bad reading, three lines

The fourth of ten readings is a mistake. A line can make the squares small, the absolute errors, or the largest error. The first has a formula. The other two are problems of **linear optimization**: with $e_i\ge|r_i|$ as extra unknowns, minimize $\sum e_i$, or one common bound $e$ for all.
""")
code(r"""
from scipy.optimize import linprog

load = np.arange(1, 11.0)
signal = np.array([0.2, 0.5, 0.3, 3.5, 1.0, 1.5, 1.8, 2.0, 2.3, 2.2])     # mV; the fourth is wrong

def three_lines(x, y):
    "Offset and slope that minimize the absolute errors, the squares, and the largest error."
    A, m = np.column_stack([np.ones_like(x), x]), len(x)
    free, positive = (None, None), (0, None)
    one = linprog(np.r_[0, 0, np.ones(m)], np.block([[A, -np.eye(m)], [-A, -np.eye(m)]]), np.r_[y, -y], bounds=[free]*2 + [positive]*m).x[:2]
    big = linprog([0, 0, 1], np.block([[A, -np.ones((m, 1))], [-A, -np.ones((m, 1))]]), np.r_[y, -y], bounds=[free]*2 + [positive]).x[:2]
    return {"absolute errors": one, "least squares": np.linalg.lstsq(A, y, rcond=None)[0], "largest error": big}

good = np.arange(10) != 3
g = np.array([0, 11])
print("slope, mV/N        all ten   without the fourth")
for (name, (a, b)), (_, (a2, b2)), color in zip(three_lines(load, signal).items(), three_lines(load[good], signal[good]).items(), (BLUE, ORANGE, RED)):
    print(f"{name:16s} {b:9.3f} {b2:16.3f}")
    plt.plot(g, a + b * g, color=color, label=name)
plt.plot(load[good], signal[good], "o", color="black"); plt.plot(load[3], signal[3], "x", color=RED, ms=10, mew=2)
plt.xlabel("load, N"); plt.ylabel("signal, mV"); plt.legend(); plt.show()
""")
md(r"""
**Why not always absolute errors?** With good data they waste information. We repeat an experiment with normal errors and compare the scatter of the two slopes.
""")
code(r"""
g_ = np.random.default_rng(2)
xs = np.linspace(-1, 1, 101)
slopes = np.array([[three_lines(xs, 0.3 * xs + 0.1 * g_.normal(size=101))[k][1] for k in ("least squares", "absolute errors")] for _ in range(400)])
ratio = (slopes[:, 0].std() / slopes[:, 1].std())**2
print(f"(scatter of least squares / scatter of absolute errors)^2 = {ratio:.2f},   for many readings 2/pi = {2/np.pi:.2f}")
assert 0.5 < ratio < 0.8
""")
md(r"""
## 3. Extension: how uncertain is it?

$$s^2=\frac{\lVert\boldsymbol r\rVert^2}{m-p},\qquad\operatorname{cov}(\hat{\boldsymbol c})=s^2(\mathbf A^{\mathsf T}\mathbf A)^{-1}$$

We test the formula with an experiment that no laboratory can offer: 20,000 repeated calibrations with known random errors.
""")
code(r"""
m, p = A.shape
s = np.sqrt(r @ r / (m - p))
cov = s**2 * np.linalg.inv(A.T @ A)
se = np.sqrt(np.diag(cov))
t95 = stats.t.ppf(0.975, m - p)
print(f"sensitivity = {c_lib[1]:.3f} +- {t95*se[1]:.3f} mV/N (95%),  s = {s:.4f} mV")

rng = np.random.default_rng(1)
repeats = A @ c_lib + s * rng.standard_normal((20000, m))        # the same calibration, 20,000 times
slopes = np.linalg.lstsq(A, repeats.T, rcond=None)[0][1]
print(f"standard deviation of 20,000 slopes: {slopes.std():.6f},  formula: {se[1]:.6f}")
assert abs(slopes.std() / se[1] - 1) < 0.03

plt.hist(slopes, bins=60, density=True, color=BLUE, alpha=0.5, label="repeated calibrations")
g = np.linspace(slopes.min(), slopes.max(), 200)
plt.plot(g, stats.norm.pdf(g, c_lib[1], se[1]), color=ORANGE, lw=2.5, label="formula")
plt.xlabel("sensitivity, mV/N"); plt.legend(); plt.show()
""")
md(r"""
## 4. Condition numbers

$\kappa(\mathbf A^{\mathsf T}\mathbf A)=\kappa(\mathbf A)^2$. We fit a polynomial to data that come from a polynomial, so the exact coefficients are known, and see how many digits survive.
""")
code(r"""
xx = np.linspace(8, 12, 60)                                    # angles from 8 to 12 degrees, not centered
print("degree   kappa(A)    error, normal equations    error, QR    kappa with x mapped to [-1, 1]")
for d in range(1, 7):
    V = np.vander(xx, d + 1, increasing=True)
    exact = np.ones(d + 1)
    yy = V @ exact
    q, r_ = np.linalg.qr(V)
    e1 = np.abs(np.linalg.solve(V.T @ V, V.T @ yy) - 1).max()
    e2 = np.abs(np.linalg.solve(r_, q.T @ yy) - 1).max()
    print(f"{d:4d} {np.linalg.cond(V):12.1e} {e1:18.1e} {e2:18.1e} {np.linalg.cond(np.vander((xx-10)/2, d+1)):20.1f}")
""")
md(r"""
## 5. Extension: columns that say the same

Thirteen mixtures of cement, the percentages of four ingredients, and the heat when they harden (H. Woods, H. H. Steinour and H. R. Starke, 1932). A classic table for one reason: the four percentages always add up to almost the same number.
""")
code(r"""
cement = np.array([[7, 26, 6, 60, 78.5], [1, 29, 15, 52, 74.3], [11, 56, 8, 20, 104.3], [11, 31, 8, 47, 87.6], [7, 52, 6, 33, 95.9],
                   [11, 55, 9, 22, 109.2], [3, 71, 17, 6, 102.7], [1, 31, 22, 44, 72.5], [2, 54, 18, 22, 93.1], [21, 47, 4, 26, 115.9],
                   [1, 40, 23, 34, 83.8], [11, 66, 9, 12, 113.3], [10, 68, 8, 12, 109.4]])
heat, parts = cement[:, 4], cement[:, :4]
print("sums of the four percentages:", parts.sum(axis=1).astype(int))

def study(columns, rows=slice(None)):
    A = np.column_stack([np.ones(13), parts[:, columns]])[rows]; h = heat[rows]
    c = np.linalg.lstsq(A, h, rcond=None)[0]; r = h - A @ c
    C = np.linalg.inv(A.T @ A); leverage = np.einsum("ij,jk,ik->i", A, C, A)
    return c[1:], np.sqrt(r @ r / (len(h) - A.shape[1]) * np.diag(C))[1:], np.sqrt(np.mean((r / (1 - leverage))**2)), np.linalg.cond(A)

with np.printoptions(precision=2, suppress=True):
    for name, args in [("all four", ([0, 1, 2, 3],)), ("without mixture 3", ([0, 1, 2, 3], np.arange(13) != 2)), ("ingredients 1 and 2", ([0, 1],))]:
        c, se, loo, kappa = study(*args)
        print(f"{name:20s} coefficients {c}\n{'':20s} standard err. {se}   leave-one-out {loo:.2f} cal/g, condition number {kappa:.0f}")
""")
md(r"""
The coefficients of the full model change their signs when one mixture is left out, and yet it predicts well. **Good predictions do not make good coefficients.**
""")
md(r"""
## 6. A drag polar: which degree?

A polynomial of a higher degree always comes closer to the points it was fitted to. **Leave one out** asks the better question: how well does it predict a point that it has not seen?
""")
code(r'''
def fit(x, y, degree, lam=0.0):
    """Polynomial in z in [-1, 1]. Returns a prediction function, both errors and the coefficients. lam penalizes all but the constant."""
    a, b = (x.max() + x.min()) / 2, (x.max() - x.min()) / 2
    V = lambda x: np.vander((np.asarray(x) - a) / b, degree + 1, increasing=True)
    A, P = V(x), np.diag([0.0] + [lam] * degree)
    M = np.linalg.solve(A.T @ A + P, A.T)
    c = M @ y
    r, h = y - A @ c, np.einsum("ij,ji->i", A, M)               # residuals and leverages
    return (lambda x: V(x) @ c), np.sqrt(np.mean(r**2)), np.sqrt(np.mean((r / (1 - h))**2)), c


def leave_one_out(x, y, degree):
    """The same error by really leaving out each point (same scaling of x)."""
    a, b = (x.max() + x.min()) / 2, (x.max() - x.min()) / 2
    e = []
    for i in range(len(x)):
        keep = np.arange(len(x)) != i
        c = np.linalg.lstsq(np.vander((x[keep] - a) / b, degree + 1), y[keep], rcond=None)[0]
        e.append(y[i] - np.vander([(x[i] - a) / b], degree + 1) @ c)
    return np.sqrt(np.mean(np.square(e)))


use = alpha < 12.5
x, y = cl[use], counts[use]
degrees = np.arange(8)
errors = np.array([fit(x, y, d)[1:3] for d in degrees])
print("degree   at the points   leave one out   (really left out)")
for d in degrees:
    print(f"{d:4d} {errors[d,0]:13.1f} {errors[d,1]:15.1f} {leave_one_out(x, y, d):15.1f}")
assert np.allclose(errors[:, 1], [leave_one_out(x, y, d) for d in degrees], rtol=1e-5)

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4))
g = np.linspace(-0.55, 1.6, 300)
for d, color in [(1, GRAY), (2, ORANGE), (7, BLUE)]:
    ax.plot(g, fit(x, y, d)[0](g), color=color, lw=2, label=f"degree {d}")
ax.plot(x, y, "o", color="black", label="used"); ax.plot(cl[~use], counts[~use], "o", color="black", mfc="white", label="left out")
ax.set(xlabel="$c_l$", ylabel="drag, counts", ylim=(60, 220)); ax.legend()
ax2.semilogy(degrees, errors[:, 0], "o-", color=BLUE, label="at the points"); ax2.semilogy(degrees, errors[:, 1], "s--", color=RED, label="leave one out")
ax2.set(xlabel="degree", ylabel="error, counts"); ax2.legend(); plt.show()
''')
md(r"""
## 7. Ridge regression

$$\min_{\boldsymbol c}\lVert\boldsymbol y-\mathbf A\boldsymbol c\rVert^2+\lambda\lVert\boldsymbol c\rVert^2$$

A price on large coefficients calms the polynomial of degree 7.
""")
code(r"""
lams = np.logspace(-6, 2, 81)
E = np.array([fit(x, y, 7, l)[1:3] for l in lams])
best = lams[E[:, 1].argmin()]
print(f"best lambda = {best:.1e}: leave-one-out error {E[:,1].min():.1f} counts (degree 7 without penalty {errors[7,1]:.0f}, parabola {errors[2,1]:.1f})")

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4))
ax.loglog(lams, E[:, 0], color=BLUE, label="at the points"); ax.loglog(lams, E[:, 1], "--", color=RED, label="leave one out"); ax.axvline(best, color=GRAY, ls=":")
ax.set(xlabel=r"$\lambda$", ylabel="error, counts"); ax.legend()
for l, color, name in [(0, GRAY, "no penalty"), (best, ORANGE, "best penalty"), (100, BLUE, r"$\lambda=100$")]:
    ax2.plot(g, fit(x, y, 7, l)[0](g), color=color, label=name)
ax2.plot(x, y, "o", color="black"); ax2.set(xlabel="$c_l$", ylabel="drag, counts", ylim=(60, 160)); ax2.legend(); plt.show()
""")
md(r"""
## 8. A fair test: whole groups held out

The {1503 rows} of the airfoil noise came from 106 tests. The 21 tests that were sealed in week 1 stay closed until week 9, so the first cell removes them, and 85 tests remain. One test is one spectrum: the rows of a test differ only in frequency. We predict the level with a linear and a quadratic model and leave out single rows, whole tests, or all tests of one chord.
""".replace("{1503 rows}", "1,503 rows"))
code(r"""
air = np.loadtxt(find("airfoil_self_noise.dat"))
number = np.unique(air[:, 1:5], axis=0, return_inverse=True)[1].ravel()
week1 = np.loadtxt(find("airfoil_noise_split.csv"), str, delimiter=",", skiprows=1)[:, -1]     # the part of each test
air = air[week1[number] != "sealed"]
level = air[:, 5]                                                        # dB
X = np.column_stack([np.log10(air[:, 0]), air[:, 1:4], np.log10(air[:, 4])])   # log f, angle, chord, speed, log thickness
_, first, test = np.unique(air[:, 1:5], axis=0, return_index=True, return_inverse=True)
test = np.argsort(np.argsort(first))[test.ravel()]                       # number of the test, in the order of the file
print(len(level), "rows,", test.max() + 1, "tests,", len(np.unique(air[:, 2])), "chords")

def monomials(Z, degree):
    "All products of up to `degree` columns of Z, without the constant."
    return np.column_stack([np.prod(Z[:, list(c)], axis=1) for d in range(1, degree + 1) for c in itertools.combinations_with_replacement(range(Z.shape[1]), d)])

def left_out(degree, group):
    "RMSE when each group is left out once. Means and scales come from the rows that remain."
    e = np.empty(len(level))
    for g in np.unique(group):
        out = group == g
        m, s = X[~out].mean(0), X[~out].std(0)
        F = np.column_stack([np.ones(len(X)), monomials((X - m) / s, degree)]) if degree else np.ones((len(X), 1))
        c = np.linalg.lstsq(F[~out], level[~out], rcond=None)[0]
        e[out] = level[out] - F[out] @ c
    return np.sqrt(np.mean(e**2))

chord = np.unique(air[:, 2], return_inverse=True)[1]
fold = np.random.default_rng(0).permutation(len(level)) % 100             # 100 parts of 15 random rows: nearly the same as single rows, but faster
print("RMSE, dB           random rows   whole tests   whole chords")
for d, name in enumerate(["mean of all", "linear", "quadratic"]):
    print(f"{name:16s} {left_out(d, fold):13.2f} {left_out(d, test):13.2f} {left_out(d, chord):14.2f}")
""")
md(r"""
Every model is worse for a new chord than for a new row. The number that belongs in a report is the one for the use that you plan.

## 9. Training, tuning, sealed

To practice the whole procedure we divide the 85 open tests once more. Of five tests in a row, three go to training, the fourth to tuning and the fifth is sealed, for this exercise only. The penalty is chosen on the tuning part.
""")
code(r"""
def ridge(degree, part, lam):
    "Ridge fit on part 0, 1, 2. Returns the residuals of all rows."
    tr = part < 3
    Z = (X - X[tr].mean(0)) / X[tr].std(0)
    F = monomials(Z, degree); F = (F - F[tr].mean(0)) / F[tr].std(0)
    y0 = level[tr].mean(); p = F.shape[1]
    # the penalty as p more rows: no normal equations are needed
    c = np.linalg.lstsq(np.vstack([F[tr], np.sqrt(lam) * np.eye(p)]), np.concatenate([level[tr] - y0, np.zeros(p)]), rcond=None)[0]
    return level - y0 - F @ c

rmse = lambda e: np.sqrt(np.mean(e**2))
lams = 10 ** np.arange(-4, 4.1, 0.5)
by_test, by_row = test % 5, np.arange(len(level)) % 5
fig, ax = plt.subplots(1, 2, figsize=(11, 4), sharey=True)
best = {}
for a, part, name in [(ax[0], by_test, "whole tests apart"), (ax[1], by_row, "single rows apart")]:
    for d, color in zip([1, 2, 3, 4], [GRAY, BLUE, ORANGE, RED]):
        tuning = [rmse(ridge(d, part, l)[part == 3]) for l in lams]
        best[name, d] = (min(tuning), lams[int(np.argmin(tuning))])
        a.semilogx(lams, tuning, color=color, label=f"degree {d}")
    a.set(title=name, xlabel=r"$\lambda$"); a.legend()
ax[0].set_ylabel("tuning error, dB"); plt.show()
for k, v in best.items():
    print(f"{k[0]}, degree {k[1]}: tuning error {v[0]:.2f} dB at lambda = {v[1]:g}")
""")
code(r"""
# the choice is made: degree 3 with its best lambda. Now, and only once, the sealed part
e = ridge(3, by_test, best["whole tests apart", 3][1]); sealed = by_test == 4
print(f"sealed: {rmse(e[sealed]):.2f} dB   baseline (mean of the training rows): {rmse(level[sealed] - level[by_test < 3].mean()):.2f} dB")
each = np.array([[np.sum(e[test == k]**2), np.sum(test == k)] for k in np.unique(test[sealed])])   # squared error and rows of each sealed test
draws = np.random.default_rng(0).integers(len(each), size=(5000, len(each)))
b = np.sqrt(each[draws, 0].sum(1) / each[draws, 1].sum(1))
print(f"{len(each)} sealed tests, drawn again 5000 times: standard error {b.std():.1f} dB")

# the leak: degree 4 with a tiny penalty looks best if single rows are held out
print(f"degree 4, lambda = 1e-4: sealed rows {rmse(ridge(4, by_row, 1e-4)[by_row == 4]):.1f} dB, sealed tests {rmse(ridge(4, by_test, 1e-4)[sealed]):.1f} dB")
""")
md(r"""
## 10. Extension: fewer equations than unknowns

Twenty readings, one hundred unknowns: infinitely many solutions fit exactly. `lstsq` returns the shortest one, with the smallest $\sum c_j^2$. It spreads the answer over all unknowns. The smallest $\sum|c_j|$ prefers solutions with **few** nonzero entries. If the truth is like this, it can find it. The lasso, the paper of week 4, uses the same penalty.
""")
code(r"""
g_ = np.random.default_rng(4)
M = g_.normal(size=(20, 100))
truth = np.zeros(100); truth[[12, 47, 80]] = [1.5, -2.0, 1.0]           # only three are not zero
reading = M @ truth
short = np.linalg.lstsq(M, reading, rcond=None)[0]
halves = linprog(np.ones(200), A_eq=np.hstack([M, -M]), b_eq=reading, bounds=(0, None)).x        # c = positive part - negative part
few = halves[:100] - halves[100:]
for name, c in [("smallest squares", short), ("smallest absolute values", few)]:
    print(f"{name:25s} misfit {np.linalg.norm(M @ c - reading):.1e},  entries above 0.01: {np.sum(np.abs(c) > 0.01):3d},  distance from the truth {np.linalg.norm(c - truth):.2f}")
assert np.allclose(few, truth, atol=1e-6)
fig, ax = plt.subplots(1, 2, figsize=(11, 3.2), sharey=True)
for a, c, name, color in zip(ax, (short, few), ("smallest squares", "smallest absolute values"), (ORANGE, BLUE)):
    a.plot(truth, "o", mfc="none", color="black", label="truth"); a.plot(c, ".", color=color, label=name); a.set_xlabel("number of the unknown"); a.legend()
plt.show()
""")
md(r"""
## 11. Homework 3

### Core tasks (about 3 hours)

1. **Calibration.** `stand(SEED)` gives you ten loads and signals of your own thrust stand. Derive both coefficients on paper. Code them without `lstsq`, then check with `lstsq` and with $\mathbf A^{\mathsf T}\boldsymbol r=\boldsymbol 0$. Give both coefficients with their units, the RMSE with its unit, and a plot of the residuals. Which thrust belongs to a signal of 0.45 mV?
2. **Airfoil noise.** Choose at most ten terms for a linear least-squares model of the level, and say why you chose them. Use the dimensionless groups of week 1 if you like. Compare RMSE and MAE with the mean of all, once with random rows held out and once with whole tests held out. Then do the same with a polynomial of degree 4 in the five inputs. Why does the small model hardly care which rows are held out, and the large one a lot?
3. **Three parts.** Divide the 85 open tests with your own `SEED` into 60% training, 20% tuning and 20% sealed. Choose the penalty $\lambda$ for a polynomial of degree 3 on the tuning part. Open the sealed part once. Report the result like the notes: error, uncertainty, number of tests, baseline.
4. **Find the leak.** The function `too_good` below reports a small error. It has **three** leaks. Name them, repair them one at a time, and give after each repair the mean error over 20 values of `seed`, because one draw scatters more than a repair changes. One of them changes nothing here. Which one, and why is it still a bad habit?

### Extensions (choose one)

- **A.** Lasso: use `sklearn.linear_model.Lasso` on the polynomial of degree 3. Choose the penalty on the tuning part. How many of the 55 terms remain, and do they make sense? The paper by Tibshirani (1996), listed at the end of the notes, is about this method; reading it is optional.
- **B.** Repeat task 3 for 20 seeds. How much do the chosen penalty and the sealed error scatter? What does this say about one sealed result?
- **C.** Give each load in task 1 a random error of 0.3 N and fit 5,000 times. Is the mean sensitivity right? Compare with the factor $1/(1+\sigma_x^2/s_x^2)$ of the notes.
- **D.** Your project: what is a group in your data? Which of the six leaks of the notes threatens you most, and how will you close it?

**Checks before you submit:** the columns are scaled with training rows only; every error has a unit and a baseline; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r"""
SEED = 1                                                # your number
def stand(seed):
    g = np.random.default_rng(20_000 + seed)
    load = np.sort(g.uniform(0, 8, 10)).round(2)
    return load, (g.uniform(0.1, 0.3) + g.uniform(0.09, 0.13) * load + 0.008 * g.normal(size=10)).round(3)

def too_good(seed):
    "Quadratic model of the level in dB. There are three leaks."
    mean_of_test = np.array([level[test == k].mean() for k in test])
    F = np.column_stack([np.ones(len(X)), monomials((X - X.mean(0)) / X.std(0), 2), mean_of_test])
    held = np.random.default_rng(seed).random(len(X)) < 0.2
    c = np.linalg.lstsq(F[~held], level[~held], rcond=None)[0]
    return rmse(level[held] - F[held] @ c)

print(stand(SEED)); print(f"too good: {too_good(SEED):.2f} dB")
""")
code(r"""
# Task 1
""")
