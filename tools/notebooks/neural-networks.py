md(r"""
# Neural networks in PyTorch

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/neural-networks.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/two-neurons.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A lift curve with a stall
2. Backpropagation by hand, checked with autograd
3. Training: the random start matters
4. Why we scale the inputs
5. Training points and test points
6. A complete training program: airfoil noise
7. Extension: long waves first
8. Exercises
""")
md(r"""
## 0. Setup

The commented line installs the versions this notebook was tested with. A CPU is enough.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "torch==@torch@" "matplotlib==@matplotlib@"
import numpy as np
import torch
from torch import nn
import matplotlib.pyplot as plt
from IPython.display import Math, display

torch.set_default_dtype(torch.float64)
plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
''')
md(r"""
## 1. A lift curve with a stall

NACA 0012 at $Re=6\cdot10^6$, measured by C. L. Ladson (NASA TM 4074, 1988). Before the stall the curve is almost a line. Near 18° it breaks.

**Intuition first.** A polynomial has terms that act everywhere, so it cannot break in one place only. A sum of bends can:

$$c_l(\alpha)\approx b_0+\sum_{i=1}^{h}v_i\tanh\left(k_i(\alpha-c_i)\right)$$
""")
code(r'''
alpha = np.array([-4.01, -2.12, -0.01, 2.15, 4.11, 6.01, 8.08, 10.10, 11.23, 12.13, 13.26, 14.30, 15.27, 16.16, 17.24, 18.18, 19.25])
cl = np.array([-0.4466, -0.2425, -0.0120, 0.2236, 0.4397, 0.6487, 0.8701, 1.0775, 1.1849, 1.2720, 1.3699, 1.4571, 1.5280, 1.5838, 1.6347, 1.1886, 1.1888])


def scale(a):
    """Angles in degrees to numbers between about -1 and 1."""
    return (np.asarray(a) - 7.5) / 12


X, Y = torch.tensor(scale(alpha))[:, None], torch.tensor(cl)[:, None]
for degree in (1, 3, 6):
    c = np.polyfit(scale(alpha), cl, degree)
    print(f"polynomial with {degree + 1} coefficients: rms error {np.sqrt(np.mean((np.polyval(c, scale(alpha)) - cl)**2)):.4f}")
''')
md(r"""
## 2. Backpropagation by hand, checked with autograd

The example of the notes: $\hat y=v\tanh(wx+b)$ with $v=2$, $w=0.5$, $b=0$, $x=1$, and the target $1.5$. The chain rule from the output back gives

$$\frac{\partial J}{\partial v}=2(\hat y-y)\,a,\qquad\frac{\partial J}{\partial w}=2(\hat y-y)\,v\,(1-a^2)\,x,\qquad a=\tanh(wx+b)$$

PyTorch records every operation of the pass forward and does the same.
""")
code(r'''
v, w, b = (torch.tensor(q, requires_grad=True) for q in (2.0, 0.5, 0.0))
a = torch.tanh(w * 1 + b)
J = (v * a - 1.5)**2
J.backward()

A = np.tanh(0.5); E = 2 * (2 * A - 1.5)
print(f"by hand:  dJ/dv = {E * A:.4f}, dJ/dw = {E * 2 * (1 - A**2):.4f}")
print(f"autograd: dJ/dv = {v.grad:.4f}, dJ/dw = {w.grad:.4f}")
assert abs(E * A - v.grad) < 1e-12 and abs(E * 2 * (1 - A**2) - w.grad) < 1e-12
''')
md(r"""
### The same with matrices: a 2-3-2 network

Example 3 of the notes: logistic function in both layers, zero biases, $J=\tfrac12\sum_i(\hat y_i-y_i)^2$ and $\eta=0.3$. Four lines are the whole method:

$$\boldsymbol\delta_2=(\hat{\boldsymbol y}-\boldsymbol y)\odot\hat{\boldsymbol y}\odot(1-\hat{\boldsymbol y}),\qquad\boldsymbol\delta_1=\boldsymbol a\odot(1-\boldsymbol a)\odot\mathbf W_2^{\mathsf T}\boldsymbol\delta_2,\qquad\frac{\partial J}{\partial\mathbf W_\ell}=\boldsymbol\delta_\ell\,\boldsymbol a_{\ell-1}^{\mathsf T},\qquad\frac{\partial J}{\partial\boldsymbol b_\ell}=\boldsymbol\delta_\ell$$
""")
code(r'''
x, y = np.array([0.85, 0.25]), np.array([1.0, 0.0])
W = [np.array([[0.1, 0.4], [0.2, 0.5], [0.3, 0.6]]), np.array([[0.25, 0.1, 0.3], [0.5, 0.2, 0.4]])]
b = [np.zeros(3), np.zeros(2)]
sigma = lambda z: 1 / (1 + np.exp(-z))


def forward_and_back(W, b):
    a = sigma(W[0] @ x + b[0]); out = sigma(W[1] @ a + b[1])
    d2 = (out - y) * out * (1 - out)
    d1 = a * (1 - a) * (W[1].T @ d2)
    return out, 0.5 * np.sum((out - y)**2), [np.outer(d1, x), np.outer(d2, a)], [d1, d2]


out, J, dW, db = forward_and_back(W, b)
print("output", np.round(out, 6), "  J =", round(J, 6))
print("dJ/dW1 =\n", np.round(dW[0], 6), "\ndJ/dW2 =\n", np.round(dW[1], 6))

# the same with autograd
Wt = [torch.tensor(q, requires_grad=True) for q in W]; bt = [torch.tensor(q, requires_grad=True) for q in b]
o = torch.sigmoid(Wt[1] @ torch.sigmoid(Wt[0] @ torch.tensor(x) + bt[0]) + bt[1])
(0.5 * ((o - torch.tensor(y))**2).sum()).backward()
assert all(np.allclose(m, t.grad) for m, t in zip(dW + db, Wt + bt))

for step in range(1, 2001):
    out, J, dW, db = forward_and_back(W, b)
    W = [w - 0.3 * g for w, g in zip(W, dW)]; b = [q - 0.3 * g for q, g in zip(b, db)]
    if step in (1, 10, 100, 2000):
        out, J, _, _ = forward_and_back(W, b); print(f"step {step:4d}: output {np.round(out, 4)}, J = {J:.5f}")
''')
md(r"""
## 3. Training: the random start matters

We train the network with two hidden units (7 weights) from nine random starts. L-BFGS estimates the curvature of the loss and suits small problems. The random numbers differ from those of the notes, so the count of good runs may differ too.
""")
code(r'''
def network(h, seed, wide=2.0):
    """One hidden layer; the first weights are drawn wide enough for sharp bends."""
    torch.manual_seed(seed)
    net = nn.Sequential(nn.Linear(1, h), nn.Tanh(), nn.Linear(h, 1))
    with torch.no_grad():
        net[0].weight.normal_(0, wide); net[0].bias.normal_(0, wide)
        net[2].weight.normal_(0, h**-0.5); net[2].bias.zero_()
    return net


def train(net, X, Y, steps=3000, decay=1e-7):
    opt = torch.optim.LBFGS(net.parameters(), max_iter=steps, history_size=50, line_search_fn="strong_wolfe",
                            tolerance_grad=1e-10, tolerance_change=1e-14)

    def closure():
        opt.zero_grad()
        loss = ((net(X) - Y)**2).mean() + decay * sum((p**2).sum() for p in net.parameters())
        loss.backward()
        return loss

    opt.step(closure)
    return rms(net, X, Y)


def rms(net, X, Y):
    with torch.no_grad():
        return float(((net(X) - Y)**2).mean().sqrt())


nets = [network(2, seed) for seed in range(9)]
errors = np.array([train(net, X, Y) for net in nets])
print("errors:", np.round(np.sort(errors), 4))
best, worst = nets[errors.argmin()], nets[errors.argmax()]

fine = np.linspace(-4.5, 19.6, 400)
curve = lambda net: net(torch.tensor(scale(fine))[:, None]).detach().numpy().ravel()
fig, ax = plt.subplots(1, 2, figsize=(11, 3.8))
ax[0].plot(fine, curve(worst), "--", color=BLUE, label=f"poor minimum, {errors.max():.3f}")
ax[0].plot(fine, curve(best), color=ORANGE, lw=2.5, label=f"good minimum, {errors.min():.4f}")
ax[0].plot(alpha, cl, "ko", ms=5); ax[0].legend(); ax[0].set(xlabel="angle of attack, degrees", ylabel="$c_l$")
W, B = best[0].weight.detach().numpy().ravel(), best[0].bias.detach().numpy(); V = best[2].weight.detach().numpy().ravel()
for i in range(2):
    ax[1].plot(fine, V[i] * np.tanh(W[i] * scale(fine) + B[i]), label=f"neuron at {7.5 - 12 * B[i] / W[i]:.1f}°")
ax[1].legend(); ax[1].set(xlabel="angle of attack, degrees", title="the two neurons"); plt.tight_layout(); plt.show()
assert errors.min() < 0.01
''')
md(r"""
One neuron is the straight part, the other one is the stall. Its angle lies between two measured points, and nothing in the data fixes it better than that.

## 4. Why we scale the inputs

For a straight line $c_l=w\alpha+b$ the loss is a parabola with the second derivatives given by the eigenvalues of

$$\mathbf H=2\begin{pmatrix}\overline{\alpha^2}&\overline\alpha\\\overline\alpha&1\end{pmatrix}$$

Gradient descent converges for $\eta<2/\lambda_\text{max}$, and with $\eta=1/\lambda_\text{max}$ the slowest direction improves by the factor $1-\lambda_\text{min}/\lambda_\text{max}$ per step.
""")
code(r'''
def descend(x, y, steps):
    """Gradient descent for a line from w = b = 1; returns the distance from the best line after each step."""
    A = np.c_[x, np.ones(len(x))]
    H = 2 * A.T @ A / len(x); lam = np.linalg.eigvalsh(H)
    exact = np.linalg.lstsq(A, y, rcond=None)[0]; p = np.ones(2); out = []
    for _ in range(steps):
        out.append(np.linalg.norm(A @ (p - exact)) / np.sqrt(len(x)))
        p = p - 2 * A.T @ (A @ p - y) / len(x) / lam[-1]
    return np.array(out), lam


a, y = alpha[:15], cl[:15]                                           # the points before the stall
for name, x, c in (("degrees", a, BLUE), ("scaled to mean 0, variance 1", (a - a.mean()) / a.std(), ORANGE)):
    d, lam = descend(x, y, 1500)
    print(f"{name}: second derivatives {lam[0]:.3f} and {lam[1]:.1f}, largest step {2 / lam[1]:.4f}")
    plt.semilogy(np.maximum(d, 1e-8), color=c, label=name)
print(f"steps to 1% in the slowest direction, degrees: {np.log(0.01) / np.log(1 - 0.78506 / 226.6295):.0f}")
plt.xlabel("step"); plt.ylabel("distance from the best line"); plt.legend(); plt.show()
''')
md(r"""
## 5. Training points and test points

A network with four hidden units sees every second point. The others are for the test.
""")
code(r'''
i, j = np.arange(0, 17, 2), np.arange(1, 17, 2)
for seed in range(4):
    net = network(4, seed); e = train(net, X[i], Y[i])
    miss = (net(X[j]) - Y[j]).detach().numpy().ravel()
    print(f"start {seed}: training {e:.4f}, test {np.sqrt((miss**2).mean()):.3f}, test without the point at 18°: {np.sqrt((miss[:-1]**2).mean()):.3f}")
    plt.plot(fine, curve(net), color=ORANGE, lw=1.2, alpha=0.8)
line = np.interp(alpha[j], alpha[i], cl[i]) - cl[j]
print(f"straight lines: test {np.sqrt((line**2).mean()):.3f}, without 18°: {np.sqrt((line[:-1]**2).mean()):.3f}")
plt.plot(alpha[i], cl[i], "ko", label="training"); plt.plot(alpha[j], cl[j], "o", mfc="none", color=RED, label="test")
plt.ylim(-0.8, 2); plt.xlabel("angle of attack, degrees"); plt.ylabel("$c_l$"); plt.legend(); plt.show()
''')
md(r"""
The runs agree where there are data on both sides, and disagree in the gap. The **spread between several trainings** is a cheap warning. It is not a guarantee: all of them can be wrong together.

### Inside and outside the data: a pitching moment

Here we know the truth: a made-up moment curve $C_m=-0.8\,\alpha+4\,\alpha^3$ ($\alpha$ in radians) with noise of 0.01. The models see 28 of 41 points between $-20°$ and $20°$. Which one would you use at $30°$?
""")
code(r'''
moment = lambda deg: -0.8 * np.radians(deg) + 4 * np.radians(deg)**3
gen = np.random.default_rng(42)
deg = np.linspace(-20, 20, 41); cm = moment(deg) + 0.01 * gen.standard_normal(41)
pick = gen.permutation(41); tr, te = pick[:28], pick[28:]
mu, sd, size = deg[tr].mean(), deg[tr].std(), cm[tr].std()                  # scales from the training points only
u = lambda q: torch.tensor((np.asarray(q, float) - mu) / sd)[:, None]
wide = np.linspace(-35, 35, 281); inside = np.abs(wide) <= 20
models = {"straight line": lambda q: np.polyval(np.polyfit(deg[tr], cm[tr], 1), q), "cubic": lambda q: np.polyval(np.polyfit(deg[tr], cm[tr], 3), q)}
for seed in range(3):
    net = network(8, seed, wide=1.0); train(net, u(deg[tr]), torch.tensor(cm[tr] / size)[:, None], decay=1e-5)
    models[f"network {seed}"] = lambda q, net=net: size * net(u(q)).detach().numpy().ravel()
error = lambda g, q, truth: np.sqrt(np.mean((g(q) - truth)**2))
print("rms error        test points   -20..20    beyond 20 degrees")
for name, g in models.items():
    print(f"{name:15s} {error(g, deg[te], cm[te]):10.4f} {error(g, wide[inside], moment(wide[inside])):10.4f} {error(g, wide[~inside], moment(wide[~inside])):12.3f}")
    plt.plot(wide, g(wide), "--" if "net" not in name else "-", lw=1.5, label=name)
plt.plot(wide, moment(wide), "k", lw=1, label="truth"); plt.plot(deg[tr], cm[tr], "ko", ms=4); plt.axvspan(-20, 20, color=GRAY, alpha=0.12)
plt.ylim(-0.6, 0.6); plt.xlabel("angle of attack, degrees"); plt.ylabel("$C_m$"); plt.legend(fontsize=9); plt.show()
''')
md(r"""
Inside the data the line is poor and the networks are good. Outside, the networks leave the truth although their test errors were small. All three trainings end at the same curve, so here the spread between them gives **no** warning. The cubic is right there **only because the truth is a cubic**: it carries knowledge that the data do not contain. A random test split says nothing about points outside the range.

## 6. A complete training program: airfoil noise

Now a problem with five inputs and 1,503 rows from 106 tests, with everything that training needs in practice: the division of week 1, scales from the training rows only, mini-batches, a tuning set, early stopping, several seeds, and **simple models beside the network**. The 21 sealed tests stay closed until week 9.
""")
code(r'''
import copy, os, urllib.request
from torch.utils.data import DataLoader, TensorDataset
from sklearn.linear_model import Ridge
from sklearn.model_selection import GridSearchCV, GroupKFold
from sklearn.neighbors import KNeighborsRegressor
from sklearn.pipeline import make_pipeline
from sklearn.preprocessing import PolynomialFeatures, StandardScaler


def find(name):
    for place in ("data/", "notebooks/data/", ""):
        if os.path.exists(place + name): return place + name
    return urllib.request.urlretrieve("https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/" + name, name)[0]


D = np.loadtxt(find("airfoil_self_noise.dat")); XA, yA = D[:, :5].copy(), D[:, 5]
XA[:, 0], XA[:, 4] = np.log10(XA[:, 0]), np.log10(XA[:, 4])
test = np.unique(D[:, 1:5], axis=0, return_inverse=True)[1].ravel()                # rows of one test stay together
part = np.loadtxt(find("airfoil_noise_split.csv"), str, delimiter=",", skiprows=1)[test, -1]
tr, tu = part == "training", part == "tuning"
print(tr.sum(), "training rows from", len(set(test[tr])), "tests,", tu.sum(), "tuning rows from", len(set(test[tu])), "tests")
rms = lambda p: np.sqrt(np.mean((p - yA[tu])**2))

# simple models first. The penalty is chosen inside the training tests
score = {"always the mean": rms(yA[tr].mean())}
for d in (1, 3):
    m = GridSearchCV(make_pipeline(StandardScaler(), PolynomialFeatures(d, include_bias=False), StandardScaler(), Ridge()),
                     {"ridge__alpha": 10.0**np.arange(-4, 4)}, cv=GroupKFold(5), scoring="neg_mean_squared_error").fit(XA[tr], yA[tr], groups=test[tr])
    score[f"ridge, degree {d}"] = rms(m.predict(XA[tu])); cv = np.sqrt(-m.best_score_)
score["the most similar row"] = rms(make_pipeline(StandardScaler(), KNeighborsRegressor(1)).fit(XA[tr], yA[tr]).predict(XA[tu]))
print(f"cubic ridge, error over five groups of the training tests: {cv:.1f} dB")
''')
code(r'''
m, s, my, sy = XA[tr].mean(0), XA[tr].std(0), yA[tr].mean(), yA[tr].std()          # scales from the training rows only
put = lambda rows: TensorDataset(torch.tensor((XA[rows] - m) / s, dtype=torch.float32), torch.tensor((yA[rows] - my) / sy, dtype=torch.float32)[:, None])
Xt, yt = put(tu).tensors; loss = nn.MSELoss()


def fit(seed, lr=1e-3, batch=64, patience=100):
    torch.manual_seed(seed); batches = DataLoader(put(tr), batch_size=batch, shuffle=True)
    net = nn.Sequential(nn.Linear(5, 32), nn.Tanh(), nn.Linear(32, 32), nn.Tanh(), nn.Linear(32, 1)).float()
    opt = torch.optim.Adam(net.parameters(), lr=lr); best, kept, wait, log = np.inf, None, 0, []
    for epoch in range(2000):
        net.train(); total = 0
        for xb, yb in batches:
            opt.zero_grad(); e = loss(net(xb), yb); e.backward(); opt.step(); total += e.item() * len(xb)
        net.eval()
        with torch.no_grad(): e = loss(net(Xt), yt).item()
        log.append([np.sqrt(total / tr.sum()) * sy, np.sqrt(e) * sy])
        if e < best: best, kept, wait = e, copy.deepcopy(net.state_dict()), 0
        else: wait += 1
        if wait == patience: break
    net.load_state_dict(kept)
    return net, np.sqrt(best) * sy, np.array(log)


runs = [fit(seed) for seed in range(3)]                                             # use five or more in a report
score["network, median of 3 seeds"] = np.median([r[1] for r in runs])
for name, e in score.items(): print(f"{name:28s} {e:5.1f} dB")
assert score["network, median of 3 seeds"] < score["ridge, degree 3"] < 3 < score["ridge, degree 1"]
log = runs[0][2]; plt.semilogy(log[:, 0], color=BLUE, label="training"); plt.semilogy(log[:, 1], color=ORANGE, label="tuning")
plt.axvline(log[:, 1].argmin(), color=GRAY, ls="--", label="kept"); plt.xlabel("epoch"); plt.ylabel("error, dB"); plt.legend(); plt.show()
''')
md(r"""
The network wins, but by less than the plot suggests: a cubic model that trains in a second comes close. The tuning error chose the time to stop, so it is a little too good. Try `lr=1e-1` and `lr=1e-5`, and read the two curves with the table in the notes.

## 7. Extension: long waves first

The function $\sin\pi x+0.5\sin4\pi x+0.3\sin8\pi x$ on 64 points, 40 hidden units, Adam with the step size 0.01. We watch how much of each wave is still missing.
""")
code(r'''
x = -1 + (2 * np.arange(64) + 1) / 64
waves = {1: 1.0, 4: 0.5, 8: 0.3}
target = sum(s * np.sin(k * np.pi * x) for k, s in waves.items())
net = network(40, 0, wide=3.0); opt = torch.optim.Adam(net.parameters(), lr=0.01)
Xw, Yw = torch.tensor(x)[:, None], torch.tensor(target)[:, None]
steps, missing = np.unique(np.logspace(0, 4, 60).astype(int)), []
for n in range(1, steps[-1] + 1):
    opt.zero_grad(); ((net(Xw) - Yw)**2).mean().backward(); opt.step()
    if n in steps:
        r = net(Xw).detach().numpy().ravel() - target
        missing.append([abs(2 * np.mean(r * np.sin(k * np.pi * x))) / s for k, s in waves.items()])
for (k, _), m, c in zip(waves.items(), np.array(missing).T, (ORANGE, GRAY, BLUE)):
    plt.semilogx(steps, m, color=c, label=f"{k} wave{'s' if k > 1 else ''}")
plt.xlabel("training step"); plt.ylabel("part still missing"); plt.legend(); plt.show()
''')
md(r"""
## 8. Exercises

1. Train the network with 1, 3 and 6 hidden units from nine starts each. How does the share of good runs change?
2. Begin with a neuron at 17.5° (`net[0].weight`, `net[0].bias`). Is every run good now?
3. Add noise with the standard deviation 0.02 to the lift. From how many hidden units on does the network learn the noise?
4. Replace $\tanh$ by `nn.ReLU()`. How many straight pieces do you count for $h=4$?
5. *Extension.* In part 7, give the network the inputs $\sin2^j\pi x$ and $\cos2^j\pi x$, $j=0\dots3$, in place of $x$. What happens to the slow wave?
6. *Extension.* Write the backpropagation for two hidden layers in NumPy, and compare it with autograd.
""")
