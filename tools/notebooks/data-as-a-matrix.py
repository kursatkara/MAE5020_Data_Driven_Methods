md(r"""
# Data as a matrix in Python

**MAE 5020** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/data-as-a-matrix.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/airfoil-noise.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Load a table and give it names and units
2. First checks
3. Rows that belong together
4. Whole columns at once, and a baseline
5. Codes for missing values
6. Extension: all distances without loops
7. Homework 1, part A
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. The data are the *Airfoil Self-Noise* set of T. F. Brooks, D. S. Pope and M. A. Marcolini ([UCI, doi 10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), CC BY 4.0), measured by NASA on NACA 0012 airfoils.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "pandas==@pandas@" "matplotlib==@matplotlib@"
import os, time, urllib.request, urllib.error, zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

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
## 1. A table with names and units

The file has six columns without any title. The names come from the data page, and we write the unit into each name. A program cannot check units, but a reader can.
""")
code(r"""
names = ["f_Hz", "alpha_deg", "chord_m", "speed_m_s", "delta_m", "level_dB"]
df = pd.read_csv(find("airfoil_self_noise.dat"), sep=r"\s+", header=None, names=names)
print(df.shape)
df.head()
""")
md(r"""
One row is one sample, $\boldsymbol x_i^{\mathsf T}$ with its output $y_i$. All rows together are the matrix $\mathbf X\in\mathbb R^{m\times n}$ and the vector $\boldsymbol y\in\mathbb R^m$.
""")
code(r"""
X = df[names[:5]].to_numpy()
y = df["level_dB"].to_numpy()
m, n = X.shape
print("X:", X.shape, " y:", y.shape, f" memory of X: {X.nbytes / 1000:.0f} kB")
""")
md(r"""
## 2. First checks

**Predict first:** which smallest and largest values are possible for each column?
""")
code(r"""
print("empty cells:", int(df.isna().sum().sum()), "  rows that appear twice:", int(df.duplicated().sum()))
df.describe().loc[["min", "mean", "50%", "max", "std"]].round(4)
""")
code(r"""
for name in names[1:4]:
    print(f"{name:10s}", np.unique(df[name]))
""")
md(r"""
The chords are 1, 2, 4, 6, 9 and 12 inches. The angles are not round numbers. A table often shows how the experiment was planned, and where someone corrected the values.

## 3. Rows that belong together

The microphones record a whole spectrum at once. All rows with the same angle, chord, speed and thickness belong to one test.
""")
code(r"""
key = ["alpha_deg", "chord_m", "speed_m_s", "delta_m"]
df["test"] = df.groupby(key).ngroup()
size = df.groupby("test").size()
print(f"{len(df)} rows, {size.size} tests, {size.min()} to {size.max()} rows in a test")

fig, ax = plt.subplots()
for (c, U), color in zip([(0.3048, 71.3), (0.1016, 71.3), (0.0254, 71.3)], [BLUE, ORANGE, RED]):
    t = df[(df.alpha_deg == 0) & (df.chord_m == c) & (df.speed_m_s == U)].sort_values("f_Hz")
    ax.semilogx(t.f_Hz, t.level_dB, "o-", color=color, label=f"chord {c * 100:.1f} cm")
ax.set(xlabel="frequency (Hz)", ylabel="scaled level (dB)", title="Three tests at 71.3 m/s and zero angle")
ax.legend(); plt.show()
assert size.size == 106
""")
md(r"""
Each curve is smooth. If one point of a test is in the training data, its neighbor is nearly known. A fair test of a model holds out **whole tests**. We only prepare it here and use it in week 3:
""")
code(r"""
rng = np.random.default_rng(0)
held = rng.choice(size.size, 21, replace=False)            # about 20% of the tests
test = df["test"].isin(held).to_numpy()
print(f"training: {(~test).sum()} rows of {size.size - 21} tests,  sealed: {test.sum()} rows of 21 tests")
assert not set(df["test"][test]) & set(df["test"][~test])   # no test is on both sides
""")
md(r"""
## 4. Whole columns at once, and a baseline

$$\bar{\boldsymbol x}=\frac1m\mathbf X^{\mathsf T}\boldsymbol 1,\qquad Z_{ij}=\frac{X_{ij}-\bar x_j}{s_j}$$

Mean and standard deviation come from the **training rows only**.
""")
code(r"""
one = np.ones(m)
assert np.allclose(X.T @ one / m, X.mean(axis=0))          # the equation and the function agree

mean, std = X[~test].mean(axis=0), X[~test].std(axis=0, ddof=1)
Z = (X - mean) / std                                       # one mean and one factor for each column
print("training rows: mean", Z[~test].mean(axis=0).round(3), " std", Z[~test].std(axis=0, ddof=1).round(3))
print("sealed rows:   mean", Z[test].mean(axis=0).round(3), " (close to zero, but not zero)")

guess = y[~test].mean()
rms = np.sqrt(np.mean((y[test] - guess)**2))
print(f"baseline: always {guess:.1f} dB, typical error on the sealed tests {rms:.1f} dB")
""")
md(r"""
## 5. Codes for missing values

Many loggers write $-999$ if a sensor does not answer. We put two such codes into 40 synthetic temperatures.
""")
code(r"""
T = 300 + 2 * np.random.default_rng(3).standard_normal(40)   # synthetic, in K
bad = T.copy(); bad[[7, 21]] = -999
fixed = np.where(bad == -999, np.nan, bad)
for name, v in [("true", T), ("with codes", bad), ("codes removed", fixed)]:
    print(f"{name:14s} mean {np.nanmean(v):7.1f} K   std {np.nanstd(v, ddof=1):6.1f} K   median {np.nanmedian(v):6.1f} K")
print("missing:", np.isnan(fixed).sum(), "of", len(fixed))
""")
md(r"""
The median hardly moves, so comparing mean and median is a quick test. The best test is a plot.

## 6. Extension: all distances without loops

$$D_{ij}^2=\boldsymbol z_i^{\mathsf T}\boldsymbol z_i+\boldsymbol z_j^{\mathsf T}\boldsymbol z_j-2\,\boldsymbol z_i^{\mathsf T}\boldsymbol z_j$$
""")
code(r"""
W = np.column_stack([np.log10(X[:, 0]), X[:, 1:]])         # the logarithm of the frequency
W = (W - W.mean(axis=0)) / W.std(axis=0, ddof=1)

def loops(Z):
    D = np.empty((len(Z), len(Z)))
    for i in range(len(Z)):
        for j in range(len(Z)):
            D[i, j] = np.sum((Z[i] - Z[j])**2)
    return D

def product(Z):
    g = np.sum(Z**2, axis=1)
    return np.maximum(g[:, None] + g[None, :] - 2 * Z @ Z.T, 0)

k = 300                                                    # the loops are slow, so only a part
t0 = time.perf_counter(); A = loops(W[:k]); t1 = time.perf_counter()
for _ in range(20): Bk = product(W[:k])
t2 = time.perf_counter()
print(f"loops {1e3 * (t1 - t0):.0f} ms, product {1e3 * (t2 - t1) / 20:.2f} ms, for {k} rows")
assert np.allclose(A, Bk)

D2 = product(W); np.fill_diagonal(D2, np.inf)
near = D2.argmin(axis=1)
label = df["test"].to_numpy()
print(f"the nearest neighbor is a row of the same test for {100 * np.mean(label[near] == label):.0f}% of the rows")
""")
md(r"""
This number shows why a random split of the rows is no fair test: nearly every row that you hold out has a close relative in the training data.

## 7. Homework 1, part A

Write your answers into new cells. Add the statement “How I used AI” at the end.

1. **Data table.** Make a table with name, unit, meaning, smallest and largest value of each column. What does the data page not tell you?
2. **Groups.** For how many tests does the table have at each speed? Is each chord tested at each speed and angle? What follows for a model?
3. **A trap.** Compute the mean level of all rows, and then the mean of the 106 means of the tests. Why do they differ? Which one would you report?
4. **A baseline that uses one column.** For each chord, answer the mean level of the training rows with this chord. Is the error on the sealed tests smaller than that of the first baseline?
5. **Your own data.** Load one data set that could fit your project. State what a row is and which rows belong together, and run the first checks.
6. **Extension.** Find the memory that `product` needs for 100,000 rows. Write a version that finds the nearest neighbors in blocks of 1000 rows.
""")
