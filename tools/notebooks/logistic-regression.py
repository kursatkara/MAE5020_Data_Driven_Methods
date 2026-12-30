md(r"""
# Logistic regression and measures of error in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/logistic-regression.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/where-to-draw-the-line.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. The 23 flights before Challenger: a line and a curve
2. The loss and its gradient, checked with differences
3. Newton's method in ten lines, and scikit-learn
4. A prediction at 31 °F, with its band
5. What was left out
6. A gearbox: counts, precision and recall
7. The threshold from the costs
8. A curved limit: a small network
9. Three classes and softmax
10. Extension: are the probabilities true?
11. Exercises

The flights: temperature of the joint at launch and thermal distress of an O-ring (erosion or blow-by), from the report of the Presidential Commission on the Space Shuttle Challenger Accident, 1986, as published by S. R. Dalal, E. B. Fowlkes and B. Hoadley, *Journal of the American Statistical Association* 84, 1989. The gearbox is made up.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "torch==@torch@" "scikit-learn==@scikit-learn@" "matplotlib==@matplotlib@"
import numpy as np
import torch
from torch import nn
import matplotlib.pyplot as plt
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import confusion_matrix, log_loss, precision_recall_curve, roc_auc_score, roc_curve

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
sigma = lambda z: 1 / (1 + np.exp(-z))

def logistic(alpha=0.0, **options):
    "Logistic regression with the price alpha. From scikit-learn 1.10 on the option is alpha, before it was C = 1 / alpha."
    price = {"alpha": alpha} if "alpha" in LogisticRegression().get_params() else {"C": 1 / alpha if alpha else np.inf}
    return LogisticRegression(**price, **options)
''')
md(r"""
## 1. The 23 flights before Challenger: a line and a curve

$$\ln\frac{p}{1-p}=b+wT\qquad\Leftrightarrow\qquad p=\frac{1}{1+e^{-(b+wT)}}$$

**Intuition first.** A probability has two walls, 0 and 1. The logarithm of the odds has none, so a straight line may describe it.
""")
code(r'''
T = np.array([53, 57, 58, 63, 66, 67, 67, 67, 68, 69, 70, 70, 70, 70, 72, 73, 75, 75, 76, 76, 78, 79, 81.0])     # degrees F
y = np.array([1, 1, 1, 1, 0, 0, 0, 0, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0])                                # 1 = distress
slope, start = np.polyfit(T, y, 1)
print(f"{len(T)} flights, {y.sum()} with distress; below 65 °F: {y[T < 65].sum()} of {(T < 65).sum()}, above: {y[T > 65].sum()} of {(T > 65).sum()}")
print(f"straight line at 31 °F: {start + 31 * slope:.2f}, at 81 °F: {start + 81 * slope:.2f}")
plt.plot(T, y + 0.02 * np.random.default_rng(0).standard_normal(23), "o", color=RED, alpha=0.6)
t = np.linspace(28, 84, 200); plt.plot(t, start + slope * t, "--", color=GRAY); plt.xlabel("temperature of the joint at launch, °F"); plt.ylabel("distress"); plt.show()
''')
md(r"""
## 2. The loss and its gradient, checked with differences

$$J=-\frac1m\sum_i\left[y_i\ln p_i+(1-y_i)\ln(1-p_i)\right],\qquad\nabla J=\frac1m\,\mathbf X^{\mathsf T}(\boldsymbol p-\boldsymbol y)$$

We calculate $J$ from $z$ and not from $p$. So nothing is lost when $p$ rounds to 0 or 1.
""")
code(r'''
X = np.c_[np.ones(len(T)), T]                                   # a column of ones for b

def J(beta, X=X, y=y):
    z = X @ beta
    return np.mean(np.logaddexp(0, z) - y * z)                  # ln(1 + e^z) without overflow

def grad(beta, X=X, y=y):
    return X.T @ (sigma(X @ beta) - y) / len(y)

beta = np.array([10.0, -0.15]); h = np.array([1e-5, 1e-7])
print("formula    :", grad(beta)); print("differences:", np.array([(J(beta + d) - J(beta - d)) / (2 * d.max()) for d in np.diag(h)]))

p3 = np.array([0.939, 0.230, 0.0855]); print("example 2 of the notes:", np.round([-np.log(p3[0]), -np.log(p3[1]), -np.log(1 - p3[2])], 2),
                                             " mean", round(-np.log([p3[0], p3[1], 1 - p3[2]]).mean(), 2))
print(f"always 7/23: J = {J(np.array([np.log(7 / 16), 0])):.3f},  a coin: {np.log(2):.3f}")
''')
md(r"""
## 3. Newton's method in ten lines, and scikit-learn

$$\mathbf H=\frac1m\,\mathbf X^{\mathsf T}\mathbf S\,\mathbf X,\quad S_{ii}=p_i(1-p_i),\qquad\boldsymbol\beta\leftarrow\boldsymbol\beta-\mathbf H^{-1}\nabla J$$

Every step is a weighted least-squares problem. There is one valley, so the answer does not depend on the start. But Newton's method can jump too far: from $b=0$, $w=0.05$ per °F the matrix can no longer be inverted after one step. So start at zero.
""")
code(r'''
def newton(X, y, steps=25, price=0.0):
    beta = np.zeros(X.shape[1]); R = price * np.eye(X.shape[1]); R[0, 0] = 0            # no price on b
    for k in range(steps):
        p = sigma(X @ beta); g = X.T @ (p - y) / len(y) + R @ beta
        if np.abs(g).max() < 1e-10: break
        H = (X * (p * (1 - p))[:, None]).T @ X / len(y) + R
        beta = beta - np.linalg.solve(H, g)
    return beta, H * len(y), k

beta, H, k = newton(X, y); b, w = beta
print(f"b = {b:.4f}, w = {w:.5f} per °F after {k} steps, J = {J(beta):.4f}; the gradient there: {grad(beta)}")
print(f"p = 0.5 at {-b / w:.1f} °F; 10 °F colder multiply the odds by {np.exp(-10 * w):.1f}")
for q in (53, 65, 70, 75, 81): print(f"  {q} °F: z = {b + w * q:5.2f}, p = {sigma(b + w * q):.3f}")

plain = logistic(tol=1e-10, max_iter=10_000).fit(T[:, None], y)
priced = LogisticRegression().fit(T[:, None], y)                                       # a price is inside: alpha = 1
scaled = LogisticRegression().fit((T[:, None] - T.mean()) / T.std(), y)
print(f"scikit-learn, no price: b = {plain.intercept_[0]:.4f}, w = {plain.coef_[0, 0]:.5f}")
print(f"scikit-learn, default : w = {priced.coef_[0, 0]:.5f} per °F; with scaled temperature {scaled.coef_[0, 0] / T.std():.5f} per °F")
assert abs(plain.coef_[0, 0] - w) < 1e-4 and abs(b - 15.0429) < 1e-3 and abs(w + 0.23216) < 1e-4
''')
md(r"""
The price inside scikit-learn changes the scaled problem visibly and the problem in °F hardly, because a coefficient per °F is small anyway. The size of the price depends on your units. **So scale first, and say which price you used.**

What happens if a line separates the two classes? We leave out the three warm flights with distress:
""")
code(r'''
cold = ~((T > 65) & (y == 1)); beta_s = np.zeros(2); u = np.c_[np.ones(cold.sum()), (T[cold] - 65) / 5]
for n in range(1, 100_001):
    beta_s -= 1.0 * grad(beta_s, u, y[cold])
    if n in (100, 1000, 10_000, 100_000): print(f"step {n:6d}: slope {beta_s[1] / 5:7.3f} per °F, J = {J(beta_s, u, y[cold]):.6f}")
print("with a small price:", np.round(newton(u, y[cold], price=1e-3)[0], 2))
''')
md(r"""
The loss still falls, and the slope still grows. There is no minimum. A small price gives one.

## 4. A prediction at 31 °F, with its band

The inverse of the second derivatives of the sum is an estimate of the covariance of $b$ and $w$. So $z$ has the scatter $s=\sqrt{\boldsymbol x^{\mathsf T}\mathbf H^{-1}\boldsymbol x}$. We send $z\pm1.96\,s$ through the logistic function. The **bootstrap** is a second way: draw 23 flights with repetition, fit again, and do this many times.
""")
code(r'''
C = np.linalg.inv(H)
def band(q):
    v = np.c_[np.ones(np.size(q)), np.ravel(q)]; z = v @ beta; s = np.sqrt(np.sum(v @ C * v, axis=1))
    return sigma(z - 1.96 * s), sigma(z), sigma(z + 1.96 * s)

for q in (31, 53, 65, 75): print(q, "°F:", " ".join(f"{e[0]:.3f}" for e in band(q)))
gen = np.random.default_rng(0); many = []
for _ in range(2000):
    i = gen.integers(0, 23, 23)
    if 0 < y[i].sum() < 23: many.append(sigma(np.c_[np.ones(200), t] @ newton(X[i], y[i], price=1e-6)[0]))
low, high = np.percentile(many, [2.5, 97.5], axis=0); print(f"bootstrap at 31 °F: {np.interp(31, t, low):.2f} to {np.interp(31, t, high):.2f}")

lo, mid, hi = band(t); plt.fill_between(t, lo, hi, color=ORANGE, alpha=0.15); plt.plot(t, mid, color=ORANGE, lw=2.5, label="fit and 95% band")
plt.plot(t, low, ":", color=BLUE, label="bootstrap, 95%"); plt.plot(t, high, ":", color=BLUE); plt.plot(T, y, "ko", ms=5); plt.axvline(31, color=GRAY, ls="--")
plt.xlabel("temperature of the joint at launch, °F"); plt.ylabel("probability of distress"); plt.legend(loc="center left"); plt.show()
assert abs(band(31)[0][0] - 0.48) < 0.01
''')
md(r"""
Two honest methods, two bands. The formula says 0.48 to 1 at 31 °F, the bootstrap 0.90 to 1. The formula takes the loss for a parabola near its minimum. The bootstrap has many samples in which the two classes can almost be separated, and then the curve is a step. With 23 flights neither is exact. **Outside the data the band depends on the method.** So report above all that no flight was colder than 53 °F.

## 5. What was left out

Only the flights with distress were compared in the discussion before the launch. What can a model learn from them?
""")
code(r'''
only = y == 1
print("flights with distress:", T[only]); print("all of them have y = 1, so the best model is p = 1 at every temperature. It has learned nothing.")
rng = np.random.default_rng(1); below = np.array([rng.permutation(y)[T < 65].sum() for _ in range(100_000)])
print(f"all flights: 4 of 4 below 65 °F. By chance, with the results shuffled, this happens in {100 * np.mean(below == 4):.2f}% of the cases")
''')
md(r"""
## 6. A gearbox: counts, precision and recall

Two sensors, vibration and oil temperature, in units of their scatter. 3% of the hours have a fault. **The data are made up.** Both classes are normal with the same covariance, and then the true limit is a straight line. We fit with 2000 hours and test with 4000.
""")
code(r'''
def gearbox(n, share, seed):
    g = np.random.default_rng(seed); y = (np.arange(n) < n * share).astype(int)
    X = g.multivariate_normal([0, 0], [[1, 0.3], [0.3, 1]], n) + y[:, None] * np.array([1.8, 1.4])
    return X, y

(A, a), (B, c) = gearbox(2000, 0.03, 1), gearbox(4000, 0.03, 2)
model = logistic().fit(A, a); p = model.predict_proba(B)[:, 1]

def report(y, alarm):
    (TN, FP), (FN, TP) = confusion_matrix(y, alarm)
    return {"TP": TP, "FN": FN, "FP": FP, "TN": TN, "accuracy": (TP + TN) / len(y), "recall": TP / (TP + FN), "precision": TP / max(TP + FP, 1), "false alarm rate": FP / (FP + TN)}

for name, alarm in (("never an alarm", p > 2), ("threshold 0.5", p >= 0.5), ("threshold 1/51", p >= 1 / 51)):
    print(f"{name:15s}", ", ".join(f"{k} {v:.3f}" if v % 1 else f"{k} {v:.0f}" for k, v in report(c, alarm).items()))

fig, ax = plt.subplots(1, 3, figsize=(14, 4)); ax[0].plot(*B[c == 0].T, ".", ms=2, color=GRAY); ax[0].plot(*B[c == 1].T, "o", ms=4, color=RED)
g = np.linspace(-3, 5, 2)
for th, col in ((0.5, ORANGE), (1 / 51, BLUE)): ax[0].plot(g, (np.log(th / (1 - th)) - model.intercept_ - model.coef_[0, 0] * g) / model.coef_[0, 1], color=col, lw=2.5, label=f"p = {th:.2g}")
ax[0].set(xlabel="vibration", ylabel="oil temperature", ylim=(-4, 5)); ax[0].legend()
f, r, _ = roc_curve(c, p); ax[1].plot(f, r, color=ORANGE, lw=2.5); ax[1].plot([0, 1], [0, 1], "--", color=GRAY); ax[1].set(xlabel="false alarm rate", ylabel="recall", title=f"ROC, area {roc_auc_score(c, p):.3f}")
P, R, _ = precision_recall_curve(c, p); ax[2].plot(R, P, color=ORANGE, lw=2.5); ax[2].axhline(0.03, ls="--", color=GRAY); ax[2].set(xlabel="recall", ylabel="precision"); plt.tight_layout(); plt.show()

pairs = (p[c == 1][:, None] > p[c == 0][None, :]).mean(); print(f"share of pairs in the right order: {pairs:.4f}, roc_auc_score: {roc_auc_score(c, p):.4f}")
assert abs(pairs - roc_auc_score(c, p)) < 1e-3
''')
md(r"""
The counts differ a little from those of the notes, because the random numbers are others. The conclusion is the same: the accuracy is highest for the devices that find the least.

## 7. The threshold from the costs

A missed fault costs 50 times as much as a false alarm:

$$t=\frac{C_\text{false}}{C_\text{false}+C_\text{miss}}=\frac1{51}$$

We compare the formula with a search. **The search uses the training hours and not the test hours.**
""")
code(r'''
def cost(y, p, t, miss=50): return np.sum((p >= t) & (y == 0)) + miss * np.sum((p < t) & (y == 1))
grid = np.logspace(-4, -0.01, 200); q = model.predict_proba(A)[:, 1]
found = grid[np.argmin([cost(a, q, s) for s in grid])]
for name, th in (("0.5", 0.5), ("formula", 1 / 51), ("search on the training hours", found)): print(f"{name:30s} t = {th:.4f}, cost of the 4000 test hours {cost(c, p, th)}")
plt.semilogx(grid, [cost(c, p, s) / 4 for s in grid], color=ORANGE, lw=2.5); plt.axvline(1 / 51, color=BLUE, ls="--"); plt.axvline(found, color=GRAY, ls=":")
plt.xlabel("threshold"); plt.ylabel("cost per 1000 hours, in false alarms"); plt.show()
assert cost(c, p, 1 / 51) < 0.6 * cost(c, p, 0.5)

print(f"\na rare fault: P(crack | alarm) = {0.95 * 0.01 / (0.95 * 0.01 + 0.05 * 0.99):.3f}")
''')
md(r"""
## 8. A curved limit: a small network

Now the healthy state is a ring around the origin, for example because both high and low values are unusual. A straight limit cannot work. The network has one hidden layer, and its output is $z$, not $p$. `BCEWithLogitsLoss` applies the logistic function itself.
""")
code(r'''
def ring(n, seed):
    g = np.random.default_rng(seed); X = g.standard_normal((n, 2)) * 1.3; r = np.hypot(*X.T)
    return X, (g.random(n) < sigma(6 * (r - 2))).astype(int)

(A2, a2), (B2, c2) = ring(1500, 3), ring(3000, 4); print(f"share of ones: {a2.mean():.2f}")
line = logistic().fit(A2, a2); squares = lambda X: np.c_[X, X**2, X[:, 0] * X[:, 1]]; better = logistic(max_iter=2000).fit(squares(A2), a2)
F = lambda v: torch.tensor(np.asarray(v), dtype=torch.float32)
torch.manual_seed(0); net = nn.Sequential(nn.Linear(2, 16), nn.Tanh(), nn.Linear(16, 1)); opt = torch.optim.Adam(net.parameters(), lr=0.01); loss = nn.BCEWithLogitsLoss()
for _ in range(1500):
    opt.zero_grad(); loss(net(F(A2)), F(a2)[:, None]).backward(); opt.step()
prob = lambda X: torch.sigmoid(net(F(X))).detach().numpy().ravel()
print(f"{'':28s}{'loss':>7s}{'AUC':>7s}")
for name, q in (("straight limit", line.predict_proba(B2)[:, 1]), ("with squares, 6 weights", better.predict_proba(squares(B2))[:, 1]), ("network, 65 weights", prob(B2)), ("the truth", sigma(6 * (np.hypot(*B2.T) - 2)))):
    print(f"{name:28s}{log_loss(c2, q):7.3f}{roc_auc_score(c2, q):7.3f}")
G = np.stack(np.meshgrid(np.linspace(-4, 4, 120), np.linspace(-4, 4, 120)), -1); plt.figure(figsize=(5, 4.6)); plt.plot(*B2[c2 == 0][:600].T, ".", color=GRAY, ms=3); plt.plot(*B2[c2 == 1][:300].T, ".", color=RED, ms=4)
plt.contour(G[..., 0], G[..., 1], prob(G.reshape(-1, 2)).reshape(120, 120), [0.5], colors=ORANGE, linewidths=2.5); plt.xlabel("$x_1$"); plt.ylabel("$x_2$"); plt.show()

twice = nn.functional.binary_cross_entropy_with_logits(torch.sigmoid(torch.tensor([20.0])), torch.tensor([1.0])).item()
print(f"a sigmoid before BCEWithLogitsLoss: the loss of a perfect answer is {twice:.3f} and not 0")
''')
md(r"""
Three new columns, the squares and the product, do what the network does. This is the cubic model of week 3 again: a better basis may replace a network.

## 9. Three classes and softmax

$$p_k=\frac{e^{z_k}}{\sum_je^{z_j}},\qquad J=-\ln p_c,\qquad\frac{\partial J}{\partial z_k}=p_k-y_k$$
""")
code(r'''
z = torch.tensor([[2.0, 1.0, 0.0]], requires_grad=True); J3 = nn.CrossEntropyLoss()(z, torch.tensor([1])); J3.backward()
e = np.exp([2, 1, 0]); q = e / e.sum(); print("by hand :", np.round(q, 3), round(-np.log(q[1]), 3), np.round(q - [0, 1, 0], 3)); print("PyTorch :", round(J3.item(), 3), np.round(z.grad.numpy(), 3))
assert np.allclose(q - [0, 1, 0], z.grad.numpy(), atol=1e-6)

# a made-up phase of flight from two numbers: climb rate and change of speed
g = np.random.default_rng(5); names = ["cruise", "climb", "descent"]; mid = np.array([[0, 0], [2.2, 0.8], [-2.0, 0.6]])
k = g.integers(0, 3, 1800); V = mid[k] + g.standard_normal((1800, 2)); phase = logistic().fit(V[:900], k[:900]); M = confusion_matrix(k[900:], phase.predict(V[900:]))
print("\nrows: truth, columns: prediction"); print(" " * 9 + "".join(f"{n:>9s}" for n in names)); [print(f"{n:9s}" + "".join(f"{v:9d}" for v in row)) for n, row in zip(names, M)];
''')
md(r"""
Climb and descent are almost never mixed up with each other, only with cruise. The confusion matrix shows this, a single number cannot.

## 10. Extension: are the probabilities true?

We sort the predictions, form groups, and compare. Then we do the same with a model that was trained with balanced classes, and with its corrected version:

$$z_\text{true}=z-\ln\frac{\pi_\text{train}}{1-\pi_\text{train}}+\ln\frac{\pi_\text{true}}{1-\pi_\text{true}}$$
""")
code(r'''
big, cb = gearbox(100_000, 0.03, 7)                                                 # many hours, so that the groups are full
bal = logistic(class_weight="balanced").fit(A, a)
z_plain, z_bal = model.decision_function(big), bal.decision_function(big); z_fix = z_bal + np.log(0.03 / 0.97)
plt.figure(figsize=(5.4, 5)); plt.plot([0, 1], [0, 1], "--", color=GRAY)
for name, zz, col in (("as measured", z_plain, ORANGE), ("balanced", z_bal, BLUE), ("balanced, corrected", z_fix, RED)):
    q = sigma(zz); i = np.digitize(q, np.linspace(0, 1, 11)[1:-1]); ok = [j for j in range(10) if np.sum(i == j) > 50]
    plt.plot([q[i == j].mean() for j in ok], [cb[i == j].mean() for j in ok], "o-", color=col, label=name)
    print(f"{name:20s} mean p {q.mean():.3f}, loss {log_loss(cb, q):.4f}, AUC {roc_auc_score(cb, q):.4f}")
plt.xlabel("predicted probability"); plt.ylabel("share with a fault"); plt.legend(); plt.show()
''')
md(r"""
The AUC does not notice the difference, the loss does. The correction brings the balanced model back near the diagonal.

## 11. Exercises

1. The temperature in °C: predict $b$ and $w$ from the values above, then fit. What happens to the probabilities?
2. Move the flight at 53 °F from "distress" to "no distress". How much does the probability at 31 °F change? One flight of 23!
3. The gearbox with 0.3% faults and 20 000 hours. Which of the measures change, and which stay?
4. A missed fault costs 500 false alarms. Give the threshold with the formula, and the cost on the test hours.
5. *Extension.* The rows of part 6 are independent. Make a gearbox in which every fault lasts 20 hours, and compare a random division of the hours with one that holds out whole faults.
6. *Extension.* Write the gradient of the softmax loss for a linear model with three classes, and check it with differences.

The homework of this week is in the notebook [Training networks in PyTorch](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/training-in-pytorch.html).
""")
