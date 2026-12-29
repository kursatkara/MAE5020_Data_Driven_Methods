md(r"""
# Averages, scatter and noise in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/averages-and-noise.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/how-sure-is-the-mean.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Mean, variance and one bad reading
2. Covariance: the scatter was the battery
3. The correlations of the airfoil noise table
4. Propagation of errors, by formula and by random draws
5. How sure is a mean? Readings that remember
6. Extension: the bootstrap
7. Homework 2
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. The thrust data are **synthetic**: we make them, so we know the true values. Part 3 uses the *Airfoil Self-Noise* set of T. F. Brooks, D. S. Pope and M. A. Marcolini ([UCI, doi 10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), CC BY 4.0).
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "pandas==@pandas@" "matplotlib==@matplotlib@"
import os, urllib.request, urllib.error, zipfile
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy import stats
from scipy.signal import lfilter
from IPython.display import Math, display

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
## 1. Mean, variance and one bad reading

Five runs of a motor at the same command. First by the definition, then with NumPy.
""")
code(r"""
T = np.array([4.9, 5.3, 5.1, 5.0, 5.2])          # thrust, N
N = len(T)
mean = T.sum() / N
var = ((T - mean)**2).sum() / (N - 1)
print(f"mean {mean:.2f} N   variance {var:.3f} N^2   standard deviation {np.sqrt(var):.3f} N")
print(f"NumPy, ddof=1: {T.std(ddof=1):.3f} N   without ddof: {T.std():.3f} N")
assert np.isclose(np.sqrt(var), T.std(ddof=1))

bad = T.copy(); bad[-1] = 52                       # a typing error
print(f"with one bad reading: mean {bad.mean():.2f} N, median {np.median(bad):.2f} N")
""")
md(r"""
**Why $N-1$?** Draw many samples of five readings with a known variance of 1, and average the two versions.
""")
code(r"""
rng = np.random.default_rng(0)
many = rng.normal(size=(100_000, 5))
print(f"divide by N:     {many.var(axis=1).mean():.3f}")
print(f"divide by N - 1: {many.var(axis=1, ddof=1).mean():.3f}   (true value 1)")
""")
md(r"""
Pandas divides by $N-1$ and NumPy by $N$, if you do not say otherwise. Write `ddof=1` always, and nobody has to guess.

## 2. Covariance: the scatter was the battery

The voltage of the battery was written down with each run.
""")
code(r"""
V = np.array([11.8, 12.4, 12.1, 12.0, 12.2])     # battery voltage, V
X = np.column_stack([T, V])                       # samples in rows
Xc = X - X.mean(axis=0)                           # take the mean off every column
C = Xc.T @ Xc / (N - 1)
assert np.allclose(C, np.cov(X, rowvar=False))    # np.cov expects samples in COLUMNS, if rowvar is not False
r = C[0, 1] / np.sqrt(C[0, 0] * C[1, 1])
slope = C[0, 1] / C[1, 1]
left = T - mean - slope * (V - V.mean())
display(Math(r"\mathbf{C} = \begin{bmatrix} %.3f & %.3f \\ %.3f & %.3f \end{bmatrix}" % tuple(C.ravel())))
print(f"r = {r:.3f}   slope {slope:.2f} N/V")
print(f"scatter before {T.std(ddof=1):.3f} N, after the correction to {V.mean():.1f} V {left.std(ddof=1):.3f} N")
""")
code(r"""
fig, ax = plt.subplots(1, 2, figsize=(9, 3.6))
ax[0].plot(V, T, "o", color=ORANGE); v = np.array([11.75, 12.45]); ax[0].plot(v, mean + slope * (v - V.mean()), color=GRAY)
ax[0].set(xlabel="voltage, V", ylabel="thrust, N", title="The scatter follows the voltage")
ax[1].plot(range(1, 6), T - mean, "o", color=ORANGE, label="as measured"); ax[1].plot(range(1, 6), left, "s", color=BLUE, label="corrected")
ax[1].set(xlabel="run", ylabel="deviation, N", title="What is left"); ax[1].legend(); plt.tight_layout(); plt.show()
""")
md(r"""
## 3. The correlations of the airfoil noise table

Before you run the next cell: which two input columns do you expect to move together?
""")
code(r"""
COL = ["f_Hz", "alpha_deg", "chord_m", "speed_m_s", "delta_m", "level_dB"]
air = pd.read_csv(find("airfoil_self_noise.dat"), sep=r"\s+", header=None, names=COL)
R = air.corr()
fig, ax = plt.subplots(figsize=(6, 4.6)); im = ax.imshow(R, cmap="RdBu", vmin=-1, vmax=1); ax.grid(False)
ax.set_xticks(range(6), COL, rotation=35); ax.set_yticks(range(6), COL)
for i in range(6):
    for j in range(6):
        ax.text(j, i, f"{R.iloc[i, j]:.2f}", ha="center", va="center", color="white" if abs(R.iloc[i, j]) > 0.6 else "black", fontsize=10)
plt.colorbar(im, label="correlation"); plt.show()
""")
md(r"""
The angle and the chord have $r=-0.50$. No physics connects them. Look at the test plan: which angles were tested for each chord?
""")
code(r"""
tests = air.drop_duplicates(["alpha_deg", "chord_m", "speed_m_s", "delta_m"])
print(tests.groupby("chord_m")["alpha_deg"].agg(["count", "min", "max"]))
""")
md(r"""
## 4. Propagation of errors, by formula and by random draws

$C_T = T/(\rho n^2 D^4)$ with standard uncertainties of 1% for $T$, 0.3% for $\rho$, 0.5% for $n$ and 0.2% for $D$.
""")
code(r"""
rel = np.array([1.0, 0.3, 0.5, 0.2]) / 100
power = np.array([1, -1, -2, -4])
formula = np.sqrt(((power * rel)**2).sum())
draws = 1 + rng.normal(size=(200_000, 4)) * rel        # each input, divided by its own mean
CT = np.prod(draws**power, axis=1)
print(f"formula {100*formula:.2f} %   200,000 random draws {100*CT.std(ddof=1)/CT.mean():.2f} %")
assert abs(formula - CT.std(ddof=1) / CT.mean()) < 2e-4
for name, share in zip(["T", "rho", "n", "D"], (power * rel)**2 / formula**2):
    print(f"  {name:>3s}: {100*share:4.0f} % of the variance")
""")
md(r"""
The random draws need no derivative and also work for large errors. The formula tells at once which input to improve.

## 5. How sure is a mean? Readings that remember

A record of 20 s at 1000 readings per second. Its standard deviation is 0.30 N, and its correlation falls as $e^{-\tau/\mathcal T}$ with $\mathcal T=0.05$ s.
""")
code(r"""
def record(N, dt, memory, rng, M=1):
    "M records with mean 0, standard deviation 1 and the correlation exp(-t/memory)."
    a = np.exp(-dt / memory)
    e = rng.normal(size=(M, N)) * np.sqrt(1 - a**2)
    e[:, 0] = rng.normal(size=M)
    return lfilter([1], [1, -a], e, axis=1)            # x[i] = a x[i-1] + e[i]

def block_error(x, b):
    "Standard error of the mean from the means of blocks of b readings."
    k = len(x) // b
    return x[:k * b].reshape(k, b).mean(axis=1).std(ddof=1) / np.sqrt(k)

N, dt, memory, s = 20_000, 0.001, 0.05, 0.30
x = 5.10 + s * record(N, dt, memory, rng)[0]
N_eff = N * dt / (2 * memory)
print(f"every reading counted:  {s/np.sqrt(N):.4f} N")
print(f"N_eff = {N_eff:.0f} counted:      {s/np.sqrt(N_eff):.4f} N")

again = s * record(N, dt, memory, rng, M=400).mean(axis=1)      # 400 repeated experiments: the real scatter of the mean
print(f"scatter of 400 records: {again.std(ddof=1):.4f} N")
assert abs(again.std(ddof=1) / (s / np.sqrt(N_eff)) - 1) < 0.15
""")
code(r"""
b = np.array([1, 2, 5, 10, 20, 50, 100, 200, 500, 1000])
fig, ax = plt.subplots(1, 2, figsize=(10, 3.8)); t = np.arange(2000) * dt
ax[0].plot(t, x[:2000], color=BLUE, lw=0.8); ax[0].set(xlabel="time, s", ylabel="thrust, N", title="The first two seconds")
ax[1].loglog(b * dt, [block_error(x, k) for k in b], "o-", color=ORANGE, label="from block means")
ax[1].axhline(s / np.sqrt(N_eff), color=RED, ls="--", label="true error"); ax[1].set(xlabel="length of a block, s", ylabel="standard error, N"); ax[1].legend()
plt.tight_layout(); plt.show()
""")
md(r"""
The curve rises and becomes level near the true error. Take the value of the level part. With very long blocks only a few are left, and the result scatters.

**Drift.** If the sensor warms up, the curve never becomes level. No formula repairs this. Look at the record.
""")
code(r"""
drift = x + 0.3 * np.arange(N) / N                      # 0.3 N in 20 s
for k in (100, 200, 500, 1000):
    print(f"blocks of {k*dt:4.1f} s:  steady {block_error(x, k):.4f} N   with drift {block_error(drift, k):.4f} N")
""")
md(r"""
## 6. Extension: the bootstrap

Twelve runs of another motor. We want the error of the mean, where a formula exists, and of the median.
""")
code(r"""
runs = np.array([5.02, 5.17, 4.95, 5.11, 5.24, 5.08, 4.89, 5.13, 5.06, 5.19, 5.01, 5.41])
new = rng.choice(runs, size=(20_000, len(runs)))        # with replacement
B_mean, B_med = new.mean(axis=1), np.median(new, axis=1)
print(f"mean   {runs.mean():.3f} N   formula {runs.std(ddof=1)/np.sqrt(12):.3f} N   bootstrap {B_mean.std(ddof=1):.3f} N")
print(f"median {np.median(runs):.3f} N   bootstrap {B_med.std(ddof=1):.3f} N")
lo, hi = np.percentile(B_mean, [2.5, 97.5])
t = stats.t.ppf(0.975, 11) * runs.std(ddof=1) / np.sqrt(12)
print(f"95% interval of the mean: bootstrap {lo:.2f} to {hi:.2f} N, Student {runs.mean()-t:.2f} to {runs.mean()+t:.2f} N")
""")
md(r"""
With twelve readings the bootstrap interval is a little too short. For records with a memory, draw whole blocks and not single readings.

## 7. Homework 2

Your own thrust stand. Choose a number for `SEED` that is not 0, and keep it. Everybody gets other data. The function below makes them, so you do not know the true values, unless you look inside. Do so at the end.

### Core tasks (about 2 hours)

1. **Average and scatter.** From `runs_table` calculate the mean, the standard deviation and the standard error of the thrust, by the definitions and with NumPy. Give the 95% interval with the factor of Student (`stats.t.ppf`).
2. **Covariance.** Calculate the covariance matrix and the correlation matrix of the three columns, with $\mathbf X'^{\mathsf T}\mathbf X'/(N-1)$. Which column explains the scatter of the thrust? Remove its part as in section 2. How large is the scatter now? State the voltage or the temperature to which your corrected mean belongs.
3. **A long record.** Plot `long_record` (500 readings per second). Find the standard error of its mean with block means, and show the plot from which you chose the block length. By which factor is $s/\sqrt N$ wrong? Calculate the memory $\mathcal T$ from your result.
4. **A plan.** How long must a record of this signal be for a standard error of 0.01 N? How many readings per second do you need?
5. **Report.** Two or three sentences for a colleague: the value, its uncertainty, how you found it, and one error that your data cannot show.

### Extensions (choose one)

- **A.** Make 300 records with `record` for a memory of your choice. How many of the intervals $\bar x\pm2s_{\bar x}$ hold the true mean, if $s_{\bar x}$ comes from every reading, and if it comes from blocks?
- **B.** Bootstrap the correlation of angle and level in the airfoil noise table, once by rows and once by whole tests. Which interval is wider, and which one is honest?
- **C.** Your own research: name one repeated measurement or one long record, its likely memory, and its bias. Estimate its standard error from data or from numbers in a paper.

**Checks before you submit:** the diagonal of the covariance matrix holds the variances; every number has a unit; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r"""
SEED = 1                                                # your number
def thrust_stand(seed):
    g = np.random.default_rng(10_000 + seed)
    V = 12 + 0.25 * g.normal(size=20); temp = 21 + 1.5 * g.normal(size=20)
    T = 5 + 0.3 * g.uniform() + 0.7 * (V - 12) + 0.03 * g.normal(size=20)
    table = pd.DataFrame({"T_N": T, "V_V": V, "temp_C": temp}).round(3)
    long = T.mean() + 0.25 * record(30_000, 1 / 500, g.uniform(0.04, 0.12), g)[0]
    return table, long

runs_table, long_record = thrust_stand(SEED)
print(runs_table.head()); print(len(long_record), "readings,", len(long_record) / 500, "s")
""")
code(r"""
# Task 1
""")
