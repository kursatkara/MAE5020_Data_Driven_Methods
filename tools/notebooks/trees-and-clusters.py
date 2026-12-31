md(r"""
# Trees, forests and clusters in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/trees-and-clusters.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/find-the-groups.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. The best first question, by hand
2. A tree in twenty lines
3. When to stop
4. A forest from your own trees
5. How good is it really? Five answers
6. A column from dimensional analysis
7. Outside of the data
8. Which column matters?
9. Extension: boosting
10. k-means in ten lines
11. Units, and groups that are not there
12. Four bearings without a clock
13. Extension: a share in each group
14. Exercises
15. **Homework 8**

Data: O-ring flights from the Presidential Commission on the Space Shuttle Challenger Accident, 1986. Airfoil self-noise: Brooks, Pope and Marcolini, NASA RP-1218, 1989, [UCI Repository](https://doi.org/10.24432/C5VW2C), CC BY 4.0. Bearings: Center for Intelligent Maintenance Systems, University of Cincinnati, [NASA Prognostics Center of Excellence](https://catalog.data.gov/dataset/ims-bearings), reduced by [J. Prosise](https://github.com/jeffprosise/Machine-Learning).
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scikit-learn==@scikit-learn@" "matplotlib==@matplotlib@"
import os, urllib.request
import numpy as np
import matplotlib.pyplot as plt
from sklearn.cluster import KMeans
from sklearn.ensemble import HistGradientBoostingRegressor, RandomForestRegressor
from sklearn.inspection import permutation_importance
from sklearn.linear_model import LinearRegression, Ridge
from sklearn.metrics import silhouette_score
from sklearn.mixture import GaussianMixture
from sklearn.model_selection import GroupKFold, KFold, cross_val_predict
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler
from sklearn.tree import DecisionTreeClassifier, DecisionTreeRegressor, plot_tree

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"

def find(name):
    "Path of a data file: beside the notebook, or downloaded once."
    for place in ("data/", "notebooks/data/", ""):
        if os.path.exists(place + name): return place + name
    return urllib.request.urlretrieve("https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/" + name, name)[0]
''')
md(r"""
## 1. The best first question, by hand

$$G=2p(1-p),\qquad G_\text{after}=\frac{n_1G_1+n_2G_2}{n_1+n_2}$$

**Intuition first.** A good question leaves two groups in which nearly all answers are alike. We try every limit between two neighboring temperatures.
""")
code(r'''
T = np.array([53, 57, 58, 63, 66, 67, 67, 67, 68, 69, 70, 70, 70, 70, 72, 73, 75, 75, 76, 76, 78, 79, 81.0])     # degrees F
y = np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0])                                # 1 = distress of an O-ring
gini = lambda y: 2 * y.mean() * (1 - y.mean())

def after(limit): cold = T < limit; return (cold.sum() * gini(y[cold]) + (~cold).sum() * gini(y[~cold])) / len(y)

t = np.unique(T); limits = (t[1:] + t[:-1]) / 2; G = np.array([after(q) for q in limits]); best = limits[G.argmin()]
print(f"before: {gini(y):.3f};  {len(limits)} limits; best: {best} °F with {G.min():.3f}")
stump = DecisionTreeClassifier(max_depth=1).fit(T[:, None], y); print("scikit-learn:", stump.tree_.threshold[0])
assert best == 64.5 and stump.tree_.threshold[0] == 64.5
plt.plot(limits, G, "o-", color=ORANGE); plt.axhline(gini(y), color=GRAY, ls="--"); plt.xlabel("limit in the question, °F"); plt.ylabel("mean impurity after it"); plt.show()
''')
md(r"""
## 2. A tree in twenty lines

For numbers the best question lowers the sum of squares most:

$$S-S_1-S_2=\frac{n_1n_2}{n_1+n_2}\,(\bar y_1-\bar y_2)^2$$

We sort each column once. Then the sums over the left group are cumulative sums, and all limits of a column are tested without a loop.
""")
code(r'''
def grow(X, y, depth=99, leaf=1, tries=None, rng=None):
    "A tree for numbers: (column, limit, left tree, right tree), or a mean at the end of a branch."
    n = len(y)
    if depth == 0 or n < 2 * leaf or np.ptp(y) < 1e-12: return float(y.mean())
    columns = np.flatnonzero(np.ptp(X, axis=0) > 1e-12)                        # a constant column has no question
    if tries: columns = rng.permutation(columns)[:tries]
    best = (1e-12, None, None)
    for j in columns:
        i = np.argsort(X[:, j], kind="stable"); x, s = X[i, j], np.cumsum(y[i])
        n1 = np.arange(1, n); fall = n1 * (n - n1) / n * (s[:-1] / n1 - (s[-1] - s[:-1]) / (n - n1))**2
        fall[(np.diff(x) < 1e-12) | (n1 < leaf) | (n - n1 < leaf)] = 0          # no limit between equal values
        k = fall.argmax()
        if fall[k] > best[0]: best = (fall[k], j, (x[k] + x[k + 1]) / 2)
    _, j, limit = best
    if j is None: return float(y.mean())
    a = X[:, j] <= limit
    return int(j), float(limit), grow(X[a], y[a], depth - 1, leaf, tries, rng), grow(X[~a], y[~a], depth - 1, leaf, tries, rng)

def ask(tree, X):
    if not isinstance(tree, tuple): return np.full(len(X), tree)
    j, limit, left, right = tree; a = X[:, j] <= limit; out = np.empty(len(X)); out[a], out[~a] = ask(left, X[a]), ask(right, X[~a]); return out

x6, y6 = np.arange(1.0, 7)[:, None], np.array([10, 12, 11, 20, 22, 21.0]); print("example 2 of the notes:", grow(x6, y6, depth=1), " at x = 100:", ask(grow(x6, y6, depth=1), np.array([[100.0]])))
''')
md(r"""
Now the airfoil noise: 1,503 rows from 106 tests, five columns, and the division that all notebooks use. The 21 sealed tests stay closed until next week.
""")
code(r'''
D = np.loadtxt(find("airfoil_self_noise.dat")); f, angle, chord, U, delta, L = D.T
X = np.c_[np.log10(f), angle, chord, U, np.log10(delta)]; names = ["frequency", "angle", "chord", "speed", "thickness"]
test = np.unique(D[:, 1:5], axis=0, return_inverse=True)[1].ravel()                # rows of one test stay together
part = np.loadtxt(find("airfoil_noise_split.csv"), str, delimiter=",", skiprows=1)[test, -1]
tr, tu, open_ = part == "training", part == "tuning", part != "sealed"
rms = lambda e: np.sqrt(np.mean(e**2)); print(f"{tr.sum()} training rows from {len(set(test[tr]))} tests, {tu.sum()} tuning rows from {len(set(test[tu]))} tests; always the mean: {rms(L[tu] - L[tr].mean()):.1f} dB")

own = grow(X[tr], L[tr]); ready = DecisionTreeRegressor(random_state=0).fit(X[tr], L[tr])
print(f"full tree, our program : training {rms(ask(own, X[tr]) - L[tr]):.2f}, tuning {rms(ask(own, X[tu]) - L[tu]):.2f} dB")
print(f"full tree, scikit-learn: training {rms(ready.predict(X[tr]) - L[tr]):.2f}, tuning {rms(ready.predict(X[tu]) - L[tu]):.2f} dB, {ready.get_n_leaves()} leaves")
three = [rms(q - L[tu]) for q in (ask(grow(X[tr], L[tr], depth=3), X[tu]), DecisionTreeRegressor(max_depth=3, random_state=0).fit(X[tr], L[tr]).predict(X[tu]))]; print("depth 3, both:", np.round(three, 3)); assert abs(three[0] - three[1]) < 0.02

one = test == test[(chord == 0.3048) & (U == 39.6) & (angle == 0)][0]; q = np.linspace(2.2, 4.4, 600)[:, None]
fig, ax = plt.subplots(1, 3, figsize=(13, 3.4), sharey=True)
for a, d in zip(ax, (1, 3, 99)): a.plot(f[one], L[one], "k."); a.semilogx(10**q, ask(grow(X[one][:, :1], L[one], depth=d), q), color=ORANGE); a.set(title=f"depth {d if d < 99 else 'without limit'}", xlabel="frequency, Hz")
ax[0].set_ylabel("sound level, dB"); plt.show()
''')
md(r"""
When several questions are equally good, the program has to choose, so two full trees may differ a little.

## 3. When to stop

With the 23 flights the full tree finds "islands of danger" at 70 °F and 75 °F. We leave out one flight at a time and compare the squared errors of the predicted probability.
""")
code(r'''
def leave_one(model):
    p = [model.fit(T[np.arange(23) != i, None], y[np.arange(23) != i]).predict_proba([[T[i]]])[0, 1] for i in range(23)]
    return np.mean((np.array(p) - y)**2)

for name, d in (("one question", 1), ("full tree", None)): print(f"{name:13s}: {leave_one(DecisionTreeClassifier(max_depth=d, random_state=0)):.3f}")
print(f"always the share of the others: {np.mean([(np.delete(y, i).mean() - y[i])**2 for i in range(23)]):.3f}")

full = DecisionTreeClassifier(random_state=0).fit(T[:, None], y); plt.figure(figsize=(10, 5)); plot_tree(full, feature_names=["T"], class_names=["fine", "distress"], filled=False, impurity=False, fontsize=9); plt.show()

leaves = np.unique(np.geomspace(2, 890, 22).astype(int)); trees = [DecisionTreeRegressor(max_leaf_nodes=n, random_state=0).fit(X[tr], L[tr]) for n in leaves]
plt.semilogx(leaves, [rms(t.predict(X[tr]) - L[tr]) for t in trees], "o-", color=ORANGE, label="training rows"); plt.semilogx(leaves, [rms(t.predict(X[tu]) - L[tu]) for t in trees], "o--", color=BLUE, label="tuning tests")
plt.xlabel("leaves"); plt.ylabel("error, dB"); plt.legend(); plt.show()
''')
md(r"""
## 4. A forest from your own trees

$$\hat y(\boldsymbol x)=\frac1B\sum_{b=1}^{B}T_b(\boldsymbol x),\qquad\operatorname{Var}\hat y=\rho\sigma^2+\frac{1-\rho}{B}\sigma^2$$

Each tree gets rows drawn with repetition, and at each question only a few columns.
""")
code(r'''
def forest(X, y, B=60, tries=None, seed=0):
    rng = np.random.default_rng(seed); out = []
    for _ in range(B):
        i = rng.integers(0, len(y), len(y)); out.append(grow(X[i], y[i], tries=tries, rng=rng))
    return out

for tries in (None, 2):
    P = np.array([ask(t, X[tu]) for t in forest(X[tr], L[tr], tries=tries)]); e = P - L[tu]
    single = np.sqrt((e**2).mean(1)).mean(); s2 = (e**2).mean(); C = e @ e.T / tu.sum(); rho = (C.sum() - np.trace(C)) / (60 * 59) / s2
    print(f"{tries or 5} of 5 columns: one tree {single:.2f} dB, correlation of the errors {rho:.2f}, 60 trees {rms(P.mean(0) - L[tu]):.2f} dB, the formula {np.sqrt(rho * s2 + (1 - rho) / 60 * s2):.2f} dB")
''')
md(r"""
Here $\sigma^2$ is the mean square of the error of one tree, and $\rho$ the mean product of the errors of two trees, divided by $\sigma^2$. Then the formula is exact. The single trees are about equally good in both forests. **The second forest is better because its trees differ more.**

From here on we use scikit-learn, which is much faster.
""")
code(r'''
def wood(X, y, columns=1.0, seed=0, B=300, **options): return RandomForestRegressor(B, max_features=columns, random_state=seed, n_jobs=-1, **options).fit(X, y)

for columns in (1.0, 2):
    m = [wood(X[tr], L[tr], columns, seed) for seed in range(3)]; print(f"max_features = {columns}: tuning tests", np.round([rms(q.predict(X[tu]) - L[tu]) for q in m], 2), "dB for three seeds")
''')
md(r"""
## 5. How good is it really? Five answers

The same forest, five numbers. Read each one as an answer to a different question.
""")
code(r'''
m = wood(X[tr], L[tr], oob_score=True); shape = RandomForestRegressor(300, random_state=0, n_jobs=-1)
answers = {"training rows": rms(m.predict(X[tr]) - L[tr]), "rows left out of the sample": rms(m.oob_prediction_ - L[tr]),
           "5 parts of random rows": rms(cross_val_predict(shape, X[tr], L[tr], cv=KFold(5, shuffle=True, random_state=0)) - L[tr]),
           "5 parts of whole tests": rms(cross_val_predict(shape, X[tr], L[tr], cv=GroupKFold(5), groups=test[tr]) - L[tr]), "the tuning tests": rms(m.predict(X[tu]) - L[tu])}
for name, e in answers.items(): print(f"{name:29s} {e:.2f} dB")
print(f"\na row is missing in a sample of {tr.sum()} rows with the probability {(1 - 1 / tr.sum())**tr.sum():.3f}")
assert answers["rows left out of the sample"] < 0.75 * answers["the tuning tests"]
''')
md(r"""
A row that was left out has neighbors in the sample: the same airfoil, one frequency lower and one higher. So the second and the third number answer "can the forest fill a gap in a known spectrum?" We want to know what it does with a **new** airfoil.

## 6. A column from dimensional analysis

$$St=\frac{f\,\delta}{U}\qquad\text{and}\qquad St_c=\frac{f\,c}{U}$$

A question looks at one column only. So we give the tree the combination that matters.
""")
code(r'''
S = np.log10(f * delta / U); Sc = np.log10(f * chord / U)
sets = {"5 columns": X, "+ f delta / U": np.c_[X, S], "+ f c / U too": np.c_[X, S, Sc]}
cubic = lambda: make_pipeline(StandardScaler(), PolynomialFeatures(3, include_bias=False), StandardScaler(), Ridge(alpha=1.0))
print(f"line {rms(LinearRegression().fit(X[tr], L[tr]).predict(X[tu]) - L[tu]):.2f}, cubic with ridge {rms(cubic().fit(X[tr], L[tr]).predict(X[tu]) - L[tu]):.2f} dB")
for name, V in sets.items(): print(f"forest, {name:14s} {rms(wood(V[tr], L[tr]).predict(V[tu]) - L[tu]):.2f} dB;  line {rms(LinearRegression().fit(V[tr], L[tr]).predict(V[tu]) - L[tu]):.2f} dB")

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8), sharey=True)
for c, u, k in ((0.3048, 39.6, BLUE), (0.2286, 39.6, GRAY), (0.0508, 55.5, ORANGE), (0.0254, 39.6, RED)):
    r = (chord == c) & (U == u) & (angle == 0) & open_; ax[0].semilogx(f[r], L[r], ".-", color=k, label=f"{1000 * c:.0f} mm"); ax[1].semilogx(10**S[r], L[r], ".-", color=k)
ax[0].set(xlabel="f, Hz", ylabel="sound level, dB"); ax[1].set_xlabel("f delta / U"); ax[0].legend(); plt.show()
''')
md(r"""
The line hardly profits: a sum of logarithms is already a line in the logarithms. The peak over the Strouhal number is what a tree can now cut out with two questions.

## 7. Outside of the data

We hold out one of the four speeds, in the tests that are open.
""")
code(r'''
print("speed held out    mean   line   cubic  forest   forest minus measured")
for u in np.unique(U):
    a, b = open_ & (U != u), open_ & (U == u); F = wood(X[a], L[a], B=200); P = F.predict(X[b])
    print(f"{u:5.1f} m/s        {rms(L[b] - L[a].mean()):6.1f} {rms(LinearRegression().fit(X[a], L[a]).predict(X[b]) - L[b]):6.1f} {rms(cubic().fit(X[a], L[a]).predict(X[b]) - L[b]):7.1f} {rms(P - L[b]):7.1f}   {np.mean(P - L[b]):+.1f} dB")

far = X[b].copy(); far[:, 3] = 500; near = X[b].copy(); near[:, 3] = 60
print(f"\nthe same rows at 60 and at 500 m/s: largest difference {np.abs(F.predict(far) - F.predict(near)).max():.1e} dB")
assert np.allclose(F.predict(far), F.predict(near))
''')
md(r"""
The last forest has seen speeds up to 55.5 m/s. For 60 and for 500 m/s it says **exactly** the same. No error message, no wide band. You must check yourself whether a new row lies inside the data.

## 8. Which column matters?
""")
code(r'''
m = wood(X[tr], L[tr]); mixed = permutation_importance(m, X[tu], L[tu], scoring="neg_root_mean_squared_error", n_repeats=10, random_state=0).importances_mean
less = wood(X[tr][:, :4], L[tr]); print("column      share in training   mixed, + dB   share without the thickness")
for j, n in enumerate(names): print(f"{n:10s} {100 * m.feature_importances_[j]:12.0f} % {mixed[j]:14.1f} " + (f"{100 * less.feature_importances_[j]:16.0f} %" if j < 4 else ""))
print(f"error without the thickness: {rms(less.predict(X[tu][:, :4]) - L[tu]):.2f} dB, with it {rms(m.predict(X[tu]) - L[tu]):.2f} dB")
''')
md(r"""
The angle of attack looks useless, because the thickness of the boundary layer already tells it. Without the thickness the angle becomes important, and the error does not grow. **An importance belongs to a model and its columns, not to nature.**

## 9. Extension: boosting

$$F_b=F_{b-1}+\nu\,T_b,\qquad T_b\text{ fitted to }y-F_{b-1}$$

Our own trees do it in five lines.
""")
code(r'''
def boost(X, y, others, steps=300, rate=0.1, depth=3):
    F, Fo, log = np.full(len(y), y.mean()), np.full(len(others), y.mean()), []
    for _ in range(steps):
        t = grow(X, y - F, depth=depth); F = F + rate * ask(t, X); Fo = Fo + rate * ask(t, others); log.append([rms(F - y), rms(Fo - L[tu])])
    return np.array(log)

log = boost(X[tr], L[tr], X[tu]); plt.loglog(log[:, 0], color=ORANGE, label="training rows"); plt.loglog(log[:, 1], "--", color=BLUE, label="tuning tests"); plt.xlabel("small trees"); plt.ylabel("error, dB"); plt.legend(); plt.show()
print("after 30, 100, 300 trees, tuning tests:", np.round(log[[29, 99, 299], 1], 2), "dB")
for name, V in sets.items(): print(f"HistGradientBoosting, {name:14s} {rms(HistGradientBoostingRegressor(learning_rate=0.1, max_iter=1000, early_stopping=False, random_state=0).fit(V[tr], L[tr]).predict(V[tu]) - L[tu]):.2f} dB")
''')
md(r"""
## 10. k-means in ten lines

$$g_i=\arg\min_k\lVert\boldsymbol x_i-\boldsymbol c_k\rVert,\qquad\boldsymbol c_k=\frac{1}{n_k}\sum_{g_i=k}\boldsymbol x_i,\qquad J=\sum_i\lVert\boldsymbol x_i-\boldsymbol c_{g_i}\rVert^2$$
""")
code(r'''
def kmeans(X, C, show=False):
    C = np.array(C, float)
    for step in range(200):
        d2 = ((X[:, None] - C[None])**2).sum(2); g = d2.argmin(1); J = d2.min(1).sum()          # rows x centers by broadcasting
        if show: print(f"  centers {np.round(C.ravel(), 2)}, J = {J:.2f}")
        new = np.array([X[g == k].mean(0) if (g == k).any() else C[k] for k in range(len(C))])
        if np.allclose(new, C): return g, C, J
        C = new

print("example 4 of the notes:"); kmeans(np.array([[1.0], [2], [3], [8], [10]]), [[1], [2]], show=True)
R = np.array([[0, 0], [0, 1], [4, 0], [4, 1.0]]); print("rectangle: J =", kmeans(R, R[[0, 1]])[2], "or", kmeans(R, R[[0, 2]])[2], ", it depends on the start")
''')
md(r"""
## 11. Units, and groups that are not there
""")
code(r'''
rng = np.random.default_rng(3); cloud = lambda h, v: np.c_[rng.normal(h, 600, 60), rng.normal(v, 10, 60)]
flights = np.vstack([cloud(2300, 80), cloud(2500, 210), cloud(9500, 225)]); truth = np.repeat([0, 1, 2], 60)               # altitude in m, speed in m/s, made up
for name, V in (("m and m/s", flights), ("km and m/s", flights / [1000, 1]), ("each column scaled", StandardScaler().fit_transform(flights))):
    g = KMeans(3, n_init=20, random_state=0).fit_predict(V); print(f"{name:19s} rows of each true cloud in the three groups:", [np.bincount(g[truth == k], minlength=3).tolist() for k in range(3)])

flat = rng.uniform(0, 1, (180, 2)); Z = StandardScaler().fit_transform(flights); score3 = lambda V: silhouette_score(V, KMeans(3, n_init=20, random_state=0).fit_predict(V))
print(f"three clouds {score3(Z):.2f},   no groups at all {score3(flat):.2f}")
empty = [score3(rng.uniform(Z.min(axis=0), Z.max(axis=0), Z.shape)) for _ in range(20)]                                      # the same size and the same ranges, but no groups
print(f"20 data sets without groups, in the ranges of the clouds: {np.mean(empty):.2f}, the largest {max(empty):.2f}")
square = StandardScaler().fit_transform(np.vstack([rng.normal(m, 0.05, (45, 2)) for m in ((0, 0), (0, 1), (1, 0), (1, 1))]))      # four sharp clouds
mixed = np.c_[rng.permutation(square[:, 0]), rng.permutation(square[:, 1])]; four = lambda V: silhouette_score(V, KMeans(4, n_init=20, random_state=0).fit_predict(V))
print(f"four sharp clouds {four(square):.2f},   the same with its columns mixed one by one {four(mixed):.2f}")
''')
md(r"""
Another unit gives other groups, so the scaling is part of your answer. Before you name groups, compare with data of the same size and the same ranges that have none. The last line is a trap: a copy whose columns are mixed one by one is **not** free of groups. Each column alone still falls into two parts, so the four clouds come back, and they are as sharp as before.

## 12. Four bearings without a clock
""")
code(r'''
table = np.genfromtxt(find("bearings.csv"), delimiter=",", skip_header=1, usecols=(1, 2, 3, 4)); days = np.arange(len(table)) / 144; Z = StandardScaler().fit_transform(table)
print(" k   J/m   silhouette"); [print(f"{k:2d}  {(q := KMeans(k, n_init=20, random_state=0).fit(Z)).inertia_ / len(Z):.2f}   {silhouette_score(Z, q.labels_):.2f}") for k in range(2, 8)]
q = KMeans(4, n_init=20, random_state=0).fit(Z); order = np.argsort([np.median(days[q.labels_ == k]) for k in range(4)]); g = np.argsort(order)[q.labels_]         # number the groups by their time
for k in range(4): r = g == k; print(f"group {k + 1}: {r.sum():4d} rows, first at {days[r][0]:.1f} days, mean vibration of bearing 1: {table[r, 0].mean():.2f}")
print("groups of the last four rows:", g[-4:] + 1, " their readings:", table[-4:, 0])
one_start = [KMeans(4, n_init=1, init="random", random_state=s).fit(Z).inertia_ / len(Z) for s in range(30)]; print(f"30 single random starts: J/m from {min(one_start):.2f} to {max(one_start):.2f}")
fig, ax = plt.subplots(2, 1, figsize=(9, 5), sharex=True, height_ratios=[3, 1]); ax[0].plot(days, table); ax[0].set_ylabel("vibration"); ax[1].scatter(days, g + 1, c=g, s=6, cmap="viridis"); ax[1].set(xlabel="days", ylabel="group", yticks=[1, 2, 3, 4]); plt.show()
''')
md(r"""
Nobody told the method about time, but the groups follow each other. Two warnings: the machine stood still in the last two rows, and they are called "normal". And the centers were found with all rows, also with the last day, so this looks back and is no alarm.

## 13. Extension: a share in each group

$$r_k(\boldsymbol x)=\frac{w_k\,\mathcal N(\boldsymbol x;\boldsymbol\mu_k,\mathbf\Sigma_k)}{\sum_jw_j\,\mathcal N(\boldsymbol x;\boldsymbol\mu_j,\mathbf\Sigma_j)}$$
""")
code(r'''
N = lambda x, m: np.exp(-(x - m)**2 / 2) / np.sqrt(2 * np.pi); share = lambda x: 0.3 * N(x, 3) / (0.7 * N(x, 0) + 0.3 * N(x, 3))
print(f"example 5: share {share(1.5):.2f} at 1.5, one half at {1.5 + np.log(0.7 / 0.3) / 3:.2f}: {share(1.5 + np.log(0.7 / 0.3) / 3):.2f}")

a = np.pi / 4; turn = np.array([[np.cos(a), np.sin(a)], [-np.sin(a), np.cos(a)]]); long_ = np.vstack([rng.normal([0, s], [2, 0.3], (150, 2)) for s in (-1, 1)]) @ turn; who = np.repeat([0, 1], 150)
same = lambda g: max(np.mean(g == who), np.mean(g != who))
print(f"two long groups: k-means finds {100 * same(KMeans(2, n_init=20, random_state=0).fit_predict(long_)):.0f}% of the rows, the mixture {100 * same(GaussianMixture(2, n_init=30, init_params="random_from_data", random_state=0).fit(long_).predict(long_)):.0f}%")
for k in (1, 2, 3, 4): print(f"  {k} groups: BIC {GaussianMixture(k, n_init=30, init_params="random_from_data", random_state=0).fit(long_).bic(long_):.0f}")
''')
md(r"""
The mixture knows widths and directions. But it has local minima too: started from the groups of k-means, which is the default, it stays at the wrong answer here. So we start from random rows, 30 times. The mixture also gives a likelihood, so the number of groups can be compared: the lowest BIC is the best balance of fit and number of unknowns, **if** the groups are normal distributions.

## 14. Exercises

1. In part 1, move the flight at 63 °F to "no distress". Does the first question change? What does a forest of 300 trees say at 60 °F?
2. In part 4, set `tries=1`. How do the error of one tree, the correlation and the error of the forest change?
3. In part 6, use **only** the two Strouhal numbers, the angle and the speed. How far do you get with four columns?
4. In part 11, find the altitude unit from which on k-means finds the three clouds.
5. In part 12, find the centers with the first 500 rows only and watch the distance to the nearest center. When would this alarm ring? Compare with PCA in week 5.
6. *Extension.* Write the two steps of the mixture for one column, and check them with `GaussianMixture`.

## 15. Homework 8

A short one, because the final proposal is due on Wednesday, March 3.

### Core tasks (about 1.5 hours)

1. **By hand (25 minutes).** `my_flights(SEED)` gives you ten flights with a temperature and an answer. Find the best first question with the Gini impurity: write down the impurity before, and after at least three limits. If two questions are equally good, say so and take the lower one. `my_balance(SEED)` gives an older estimate of a drag force with its standard deviation, and two new readings with theirs. Give the estimate and its standard deviation after the first reading and after both. Before you use the second reading: how many standard deviations is it from what you now expect, $\sqrt{v+\sigma^2}$? Hand in a photo. Then check the first part with the program above, and the second in three lines of your own.
2. **A new size.** `my_chord(SEED)` gives you one of the six chords. Hold out **all** open tests with this chord and train with the others: a line, a forest with the five columns, and a forest with both Strouhal numbers. For the best one also give the error with `GroupKFold` over whole tests among the training chords. Make one table with all errors in dB, and always the mean beside them. Is your chord inside or outside of the others? A chord can be outside while the thickness and the frequency are still inside, so check the range of each column.
3. **Report.** Four sentences: which error would you tell a colleague who wants the noise of a blade with another chord, and why not the other one? Did the dimensionless columns help, and what did you expect? One chord is one trial: do not conclude from it that forests are safe outside of the data.

The sealed tests stay closed. We open them next week.

### Extensions (choose one)

- **A.** All six chords, one after another. Draw the error against the chord for the three models. Where does a forest fail, and does the cubic polynomial fail in the same places?
- **B.** Error bars from a forest: use the scatter between the trees (`m.estimators_`) as an uncertainty. For how many tuning rows does the measured level lie within two of these scatters? And for your held-out chord? Keep the result for next week.
- **C.** k-means on your own project data, or on the snapshots of a flow. Reasons for the scales and for the number of groups, several starts, and a comparison with 20 data sets without groups, as in part 11.

**Checks before you submit:** the photo is readable; all rows of your chord are out of the training, also out of the scales; whole tests in `GroupKFold`; the simple models stand in the same table; units on every axis; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number
def my_flights(seed):
    "Ten flights: temperature in °F and 1 for distress."
    g = np.random.default_rng(80_000 + seed)
    while True:
        T = np.sort(g.choice(np.arange(50, 84), 10, replace=False)); y = (g.random(10) < 1 / (1 + np.exp(0.25 * (T - 65)))).astype(int)
        if 3 <= y.sum() <= 6 and np.any(np.diff(y) > 0): return T, y             # both answers, and no perfect question

def my_balance(seed):
    "Older estimate and its standard deviation, two readings and their standard deviation, all in N."
    g = np.random.default_rng(81_000 + seed); m, s, q = int(g.integers(15, 40)), int(g.integers(2, 5)), int(g.integers(1, 4)); truth = m + s * g.normal(); return m, s, (truth + q * g.normal(size=2)).round(1), q

def my_chord(seed):
    "The chord in m that you hold out."
    return np.unique(chord)[np.random.default_rng(82_000 + seed).integers(6)]

print("flights:", *(a.tolist() for a in my_flights(SEED))); print("balance: older estimate %d ± %d N, readings %s N, each ± %d N" % (*my_balance(SEED)[:2], my_balance(SEED)[2].tolist(), my_balance(SEED)[3]))
c = my_chord(SEED); print(f"chord {c} m: {np.sum(open_ & (chord == c))} open rows from {len(set(test[open_ & (chord == c)]))} tests")
''')
code(r"""
# Task 1
""")
code(r"""
# Task 2
""")
