md(r"""
# Training networks in PyTorch

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/training-in-pytorch.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/through-the-layers.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. One step by hand and by machine
2. A line that is easy to forget
3. A noisy parabola: size, learning rate, activation
4. When to stop, and a price on the weights
5. Where the weights start
6. A complete training program: airfoil noise
7. A program with six faults
8. Save, load, repeat
9. Exercises
10. **Homework 7**

Part 3 uses the noisy parabola of the class notebooks of 2025 and 2026.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. A CPU is enough: these networks are so small that a GPU would not make them faster.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "torch==@torch@" "scikit-learn==@scikit-learn@" "matplotlib==@matplotlib@"
import numpy as np
import torch
from torch import nn
import matplotlib.pyplot as plt

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#7d8894"
print("PyTorch", torch.__version__)
""")
md(r"""
## 1. One step by hand and by machine

$$\hat y=wx+b,\qquad J=(\hat y-y)^2,\qquad\frac{\partial J}{\partial w}=2(\hat y-y)\,x,\qquad\frac{\partial J}{\partial b}=2(\hat y-y)$$

With $x=3$, $y=2$, $w=1$ and $b=0$ this gives 6 and 2. **Intuition first:** PyTorch writes down every operation while it calculates $J$. `backward()` reads this list from its end and multiplies the derivatives.
""")
code(r"""
w = torch.tensor(1.0, requires_grad=True)
b = torch.tensor(0.0, requires_grad=True)
J = (w * 3 + b - 2)**2
print("the last entry of the record:", J.grad_fn, " before it:", J.grad_fn.next_functions[0][0])
J.backward()
print("autograd:", w.grad.item(), b.grad.item())
assert (w.grad.item(), b.grad.item()) == (6.0, 2.0)

h, f = 1e-4, lambda w, b: (w * 3 + b - 2)**2                    # the test with differences: slow, but it needs no chain rule
print("differences:", (f(1 + h, 0) - f(1 - h, 0)) / 2 / h, (f(1, h) - f(1, -h)) / 2 / h)

with torch.no_grad():                                           # the step itself is not recorded
    w -= 0.01 * w.grad; b -= 0.01 * b.grad
print(f"after one step: w = {w:.2f}, b = {b:.2f}, J = {(w * 3 + b - 2)**2:.2f}")
""")
md(r"""
## 2. A line that is easy to forget

`backward()` **adds** to `.grad`. If `zero_grad()` is missing, each step uses the sum of all gradients so far:

$$\boldsymbol p_{k+1}=\boldsymbol p_k-\eta\sum_{j=0}^{k}\nabla J(\boldsymbol p_j)$$
""")
code(r"""
def walk(zero, steps=60, lr=0.01):
    line = nn.Linear(1, 1)
    with torch.no_grad(): line.weight.fill_(1.0); line.bias.fill_(0.0)
    opt = torch.optim.SGD(line.parameters(), lr=lr); x, y = torch.tensor([[3.0]]), torch.tensor([[2.0]]); J = []
    for _ in range(steps + 1):
        if zero: opt.zero_grad()
        e = ((line(x) - y)**2).mean(); e.backward(); opt.step(); J.append(e.item())
    return J

good, bad = walk(True), walk(False)
print("with zero_grad   :", np.round(good[:6], 2)); print("without zero_grad:", np.round(bad[:6], 2))
plt.plot(good, color=ORANGE, lw=2.5, label="with zero_grad"); plt.plot(bad, "--", color=BLUE, label="forgotten")
plt.xlabel("steps"); plt.ylabel("loss J"); plt.legend(); plt.show()
assert np.allclose(good[:3], [1, 0.64, 0.4096], atol=1e-4) and np.allclose(bad[2], 0.1936, atol=1e-4)
""")
md(r"""
The sum behaves like momentum without friction: the loss swings forever. At first it even looks better.

## 3. A noisy parabola: size, learning rate, activation

$y=x^2$ plus noise of size 0.15 at 24 points. Twelve of them train the network, twelve test it.
""")
code(r"""
gen = np.random.default_rng(4)
x = np.linspace(-1.2, 1.2, 24); y = x**2 + 0.15 * gen.standard_normal(24); order = gen.permutation(24)
a, c = np.sort(order[:12]), np.sort(order[12:])
T = lambda v: torch.tensor(np.asarray(v), dtype=torch.float32)[:, None]
fine = np.linspace(-1.3, 1.3, 200)

def network(h, act=nn.Tanh, seed=0):
    torch.manual_seed(seed); return nn.Sequential(nn.Linear(1, h), act(), nn.Linear(h, 1))

def train(net, steps=4000, lr=0.02, price=0.0):
    "Adam on all training points. Returns the RMS errors on training and test points after every step."
    opt = torch.optim.Adam(net.parameters(), lr=lr); X, Y, U, V = T(x[a]), T(y[a]), T(x[c]), T(y[c]); log = []
    for _ in range(steps):
        opt.zero_grad()
        J = ((net(X) - Y)**2).mean()
        with torch.no_grad(): log.append([J.item()**0.5, ((net(U) - V)**2).mean().item()**0.5])
        (J + price * sum((p**2).sum() for p in net.parameters())).backward()
        opt.step()
    return np.array(log)

def draw(ax, net, title):
    ax.plot(fine, fine**2, "--", color=GRAY); ax.plot(fine, net(T(fine)).detach(), color=ORANGE, lw=2.5)
    ax.plot(x[a], y[a], "ko", ms=5); ax.plot(x[c], y[c], "o", mfc="none", color=BLUE); ax.set(title=title, xlabel="x", ylim=(-0.6, 2))

fig, ax = plt.subplots(1, 3, figsize=(13, 3.8)); logs = {}
for q, h in zip(ax, (1, 5, 50)):
    net = network(h); logs[h] = train(net); draw(q, net, f"{h} units: training {logs[h][-1, 0]:.2f}, test {logs[h][-1, 1]:.2f}")
plt.tight_layout(); plt.show()
q = np.polyfit(x[a], y[a], 2)
print(f"least-squares parabola, 3 coefficients: training {np.std(np.polyval(q, x[a]) - y[a]):.2f}, test {np.sqrt(np.mean((np.polyval(q, x[c]) - y[c])**2)):.2f}")
assert logs[1][-1, 0] > 0.2 and logs[50][-1, 0] < 0.1
""")
md(r"""
One unit is too simple. Fifty units come far below the noise of 0.15 on the training points, and this is a warning. The numbers differ from those of the notes, because the noise and the start are others. Change the seed of `gen` a few times before you believe a rule.

**The learning rate** of Adam for the network with 5 units:
""")
code(r"""
for lr, color in ((1e-4, GRAY), (1e-2, ORANGE), (1.0, BLUE)):
    log = train(network(5), lr=lr); plt.semilogy(log[:, 0], color=color, label=f"rate {lr:g}: {log[-1, 0]:.2f} at the end")
plt.xlabel("step"); plt.ylabel("training error"); plt.legend(); plt.show()
""")
md(r"""
**The activation.** Three networks with 20 units and the same number of steps. Look at the shape between the points, not only at the errors. How many straight pieces does ReLU use?
""")
code(r"""
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8))
for q, act in zip(ax, (nn.Tanh, nn.ReLU, nn.Sigmoid)):
    net = network(20, act); log = train(net); draw(q, net, f"{act.__name__}: training {log[-1, 0]:.2f}, test {log[-1, 1]:.2f}")
plt.tight_layout(); plt.show()
""")
md(r"""
## 4. When to stop, and a price on the weights

The network with 50 units again. First both errors fall. Then only the training error does.
""")
code(r"""
log = logs[50]; k = log[:, 1].argmin()
plt.plot(log[:, 0], color=ORANGE, label="training"); plt.plot(log[:, 1], "--", color=BLUE, label="test")
plt.axvline(k, color=RED, ls=":", label=f"smallest test error {log[k, 1]:.2f} at step {k}"); plt.ylim(0, 0.5)
plt.xlabel("step"); plt.ylabel("RMS error"); plt.legend(); plt.show()

print("price    training   test")
for price in (0, 1e-5, 1e-4, 1e-3, 1e-2, 1e-1):
    e = train(network(50), price=price)[-1]; print(f"{price:7.0e} {e[0]:8.3f} {e[1]:8.3f}")
""")
md(r"""
The points that choose the step or the price are **tuning** points. For an honest final number you need a third group.

The same price inside the optimizer: `torch.optim.Adam(..., weight_decay=2 * price)`. `AdamW` shrinks the weights directly, and its number has another meaning.

## 5. Where the weights start

For a layer $\boldsymbol z=\mathbf W\boldsymbol a$ with $n$ inputs and weights of the variance $\sigma_w^2$, the mean square is multiplied by $n\sigma_w^2=\gamma^2$. We send random numbers through ten layers and look at the size after each. No training yet.
""")
code(r"""
def sizes(start, act=torch.tanh, depth=10, n=100, seed=0):
    torch.manual_seed(seed); v = torch.randn(1000, n); out = [1.0]
    for _ in range(depth):
        layer = nn.Linear(n, n, bias=False); start(layer.weight); v = act(layer(v)); out.append(v.pow(2).mean().sqrt().item())
    return np.array(out)

cases = {"tanh, default of nn.Linear": sizes(lambda w: None), "tanh, Glorot": sizes(nn.init.xavier_normal_),
         "ReLU, default": sizes(lambda w: None, torch.relu), "ReLU, He": sizes(lambda w: nn.init.kaiming_normal_(w, nonlinearity="relu"), torch.relu)}
for (name, s), style in zip(cases.items(), ("-", "--", "-", "--")):
    plt.semilogy(s, style, color=ORANGE if "tanh" in name else BLUE, label=name); print(f"{name:28s} after 10 layers {s[-1]:.4f}")
plt.xlabel("layer"); plt.ylabel("size of the values"); plt.legend(); plt.show()

w = nn.Linear(1000, 1000).weight
print(f"default: scatter times root of n = {w.std() * 1000**0.5:.3f}, 1/sqrt(3) = {3**-0.5:.3f}, largest {w.abs().max() * 1000**0.5:.3f}")
assert abs(w.std().item() * 1000**0.5 - 3**-0.5) < 0.005 and 0.002 < cases["tanh, default of nn.Linear"][-1] < 0.005
""")
md(r"""
Does it matter for the training? The noisy parabola with **eight** hidden layers of 20 units and plain gradient descent:
""")
code(r"""
def deep(start, depth=8, h=20):
    torch.manual_seed(0); layers, n = [], 1
    for _ in range(depth): layers += [nn.Linear(n, h), nn.Tanh()]; n = h
    net = nn.Sequential(*layers, nn.Linear(h, 1))
    for m in net:
        if isinstance(m, nn.Linear) and start: start(m.weight); nn.init.zeros_(m.bias)
    return net

for name, start, color in (("default", None, BLUE), ("Glorot", nn.init.xavier_normal_, ORANGE)):
    net = deep(start); opt = torch.optim.SGD(net.parameters(), lr=0.05); J = []
    for step in range(3000):
        opt.zero_grad(); e = ((net(T(x[a])) - T(y[a]))**2).mean(); e.backward()
        if step == 0: print(f"{name:8s} size of the first gradient: first layer {net[0].weight.grad.norm():.1e}, last layer {net[-1].weight.grad.norm():.1e}")
        opt.step(); J.append(e.item()**0.5)
    plt.semilogy(J, color=color, label=f"{name}: {J[-1]:.2f}")
plt.xlabel("step of plain gradient descent"); plt.ylabel("training error"); plt.legend(); plt.show()
""")
md(r"""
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
score_of = lambda p: np.sqrt(np.mean((p - yA[tu])**2))

# simple models first. The penalty is chosen inside the training tests
score = {"always the mean": score_of(yA[tr].mean())}
for d in (1, 3):
    m = GridSearchCV(make_pipeline(StandardScaler(), PolynomialFeatures(d, include_bias=False), StandardScaler(), Ridge()),
                     {"ridge__alpha": 10.0**np.arange(-4, 4)}, cv=GroupKFold(5), scoring="neg_mean_squared_error").fit(XA[tr], yA[tr], groups=test[tr])
    score[f"ridge, degree {d}"] = score_of(m.predict(XA[tu])); cv = np.sqrt(-m.best_score_)
score["the most similar row"] = score_of(make_pipeline(StandardScaler(), KNeighborsRegressor(1)).fit(XA[tr], yA[tr]).predict(XA[tu]))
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

## 7. A program with six faults

It runs, it prints numbers, and it is useless. Find the faults before you read on. The error is measured on the tuning tests.
""")
code(r"""
def poor(epochs=500):
    X = (XA - XA.mean(0)) / XA.std(0)
    batches = DataLoader(TensorDataset(torch.tensor(X[tr], dtype=torch.float32), torch.tensor(yA[tr], dtype=torch.float32)[:, None]), batch_size=64, shuffle=True)
    torch.manual_seed(0)
    net = nn.Sequential(nn.Linear(5, 32), nn.Linear(32, 32), nn.Linear(32, 1))
    opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    for epoch in range(epochs):
        for xb, yb in batches:
            pred = net(xb)
            J = ((pred - yb.squeeze())**2).mean()
            J.backward()
            opt.step()
        if epoch % 100 == 99: print(epoch + 1, round(J.item(), 1))
    with torch.no_grad(): return net(torch.tensor(X[tu], dtype=torch.float32)).numpy().ravel()

p = poor(); print(f"error on the tuning tests: {score_of(p):.0f} dB. The mean of the training rows has {score['always the mean']:.1f} dB")
xb, yb = torch.zeros(64, 1), torch.zeros(64, 1); print("shape of pred - yb.squeeze():", tuple((xb - yb.squeeze()).shape))
""")
md(r"""
The faults: scales from all rows; no activation, so three layers are one straight line; the levels near 125 dB are not scaled; `squeeze()` makes a 64 × 64 table of differences; `zero_grad()` is missing; and the printed number is the loss of one batch of the training rows.

The next cell repairs them **one at a time**, in an order that you can change. Which repair helps most depends on the ones before it.
""")
code(r"""
def program(scale_y=False, act=False, column=False, zero=False, train_scales=False, epochs=500, seed=0):
    "The same program with a switch for each fault. Returns the error on the tuning tests in dB."
    rows = tr if train_scales else np.ones(len(yA), bool)
    X = torch.tensor((XA - XA[rows].mean(0)) / XA[rows].std(0), dtype=torch.float32); m, s = (yA[rows].mean(), yA[rows].std()) if scale_y else (0, 1)
    Y = torch.tensor((yA - m) / s, dtype=torch.float32)[:, None]; torch.manual_seed(seed)
    batches = DataLoader(TensorDataset(X[tr], Y[tr]), batch_size=64, shuffle=True)
    layers = [nn.Linear(5, 32), nn.Tanh(), nn.Linear(32, 32), nn.Tanh(), nn.Linear(32, 1)]
    net = nn.Sequential(*[q for q in layers if act or not isinstance(q, nn.Tanh)]); opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    for _ in range(epochs):
        for xb, yb in batches:
            if zero: opt.zero_grad()
            ((net(xb) - (yb if column else yb.squeeze()))**2).mean().backward(); opt.step()
    with torch.no_grad(): return score_of(net(X[tu]).numpy().ravel() * s + m)

on = {}; print(f"{'all six faults':34s} {program():6.1f} dB")
for key, text in (("zero", "+ zero_grad"), ("column", "+ yb stays a column"), ("scale_y", "+ levels scaled"), ("act", "+ tanh between the layers"), ("train_scales", "+ scales from the training rows")):
    on[key] = True; last = program(**on); print(f"{text:34s} {last:6.1f} dB")
short = [program(**{**on, "scale_y": q}, epochs=20) for q in (False, True)]; print(f"after 20 epochs: levels not scaled {short[0]:.0f} dB, scaled {short[1]:.1f} dB")
assert last < 3
""")
md(r"""
The scales from all rows change the number very little here. The fault is still real: with few rows or strange test tests it can be large, and nobody can tell you in advance. The sixth fault, the printed number, changes nothing in the network. It only hides all the others.

**The quick test:** can the program fit ten rows exactly?
""")
code(r"""
ten = np.random.default_rng(0).permutation(np.flatnonzero(tr))[:10]
X10, Y10 = torch.tensor((XA[ten] - m) / s, dtype=torch.float32), torch.tensor((yA[ten] - my) / sy, dtype=torch.float32)[:, None]
for name, act, column in (("good program", True, True), ("without tanh", False, True), ("with squeeze()", True, False)):
    torch.manual_seed(0); layers = [nn.Linear(5, 32), nn.Tanh(), nn.Linear(32, 32), nn.Tanh(), nn.Linear(32, 1)]
    net = nn.Sequential(*[q for q in layers if act or not isinstance(q, nn.Tanh)]); opt = torch.optim.Adam(net.parameters(), lr=1e-3)
    for _ in range(3000):
        opt.zero_grad(); ((net(X10) - (Y10 if column else Y10.squeeze()))**2).mean().backward(); opt.step()
    print(f"{name:15s} error on ten rows {((net(X10) - Y10)**2).mean().sqrt().item() * sy:.4f} dB")
""")
md(r"""
## 8. Save, load, repeat

The scales belong to the weights. A network without them is useless.
""")
code(r"""
net = runs[0][0]
torch.save({"weights": net.state_dict(), "seed": 0, "mean": torch.tensor(m), "scale": torch.tensor(s), "ymean": float(my), "yscale": float(sy)}, "noise_net.pt")

c = torch.load("noise_net.pt")
again = nn.Sequential(nn.Linear(5, 32), nn.Tanh(), nn.Linear(32, 32), nn.Tanh(), nn.Linear(32, 1))
again.load_state_dict(c["weights"]); again.eval()
with torch.no_grad(): L = again(((torch.tensor(XA[tu]) - c["mean"]) / c["scale"]).float()) * c["yscale"] + c["ymean"]
print(f"loaded network: {score_of(L.numpy().ravel()):.2f} dB, before saving {runs[0][1]:.2f} dB")
assert abs(score_of(L.numpy().ravel()) - runs[0][1]) < 1e-3
os.remove("noise_net.pt")

e = [fit(3)[1] for _ in range(2)]; print("the same seed twice:", np.round(e, 4))
""")
md(r"""
## 9. Exercises

1. In part 2, add momentum 0.9 to the correct program and compare it with the program that has the mistake.
2. In part 3, draw the noise five times. How often is the network with 5 units better on the test points than the one with 50?
3. In part 5, use `sizes` with 30 layers. Which gain keeps tanh between 0.3 and 1? Check it in the playground.
4. In part 6, replace early stopping by a price. Is the tuning error as good?
5. *Extension.* Write a layer that adds its result to its input, `class Residual(nn.Module)`, and repeat the deep network of part 5 with the default start.
6. *Extension.* Write `backward` for a chain of three functions yourself: a list of the operations, and a loop over it from the end.

## 10. Homework 7

### Core tasks (about 2 hours, longer if programs are new to you)

1. **Backpropagation by hand.** `my_net(SEED)` gives you a 2-2-1 network with tanh in the hidden layer, one input, one target and $J=(\hat y-y)^2$. Calculate the output, $J$ and all nine derivatives on paper, four digits are enough. Hand in a photo of the page. Then check them with autograd **and** with differences. Take one step with $\eta=0.05$ and give the new $J$.
2. **A network for the airfoil noise.** `my_groups(SEED)` divides the 85 open tests into your own training and tuning tests. Write the training program yourself. You may look at part 6, but type it, and say in a comment what each block does. First show that it fits ten rows. Then report the tuning error of five seeds, their mean and range, next to always the mean, a linear model and the cubic with ridge, all on **your** groups.
3. **An alarm, by hand (10 minutes).** `my_alarm(SEED)` gives you the four counts of a monitor over a year, the costs of a false alarm and of a missed fault, and the probabilities that it calculates for five new hours. Find the recall, the precision, and the cost of the year. Which threshold follows from the costs? Which of the five hours then give an alarm? Would always “no fault” have cost less in this year?
4. **Report.** Five sentences: which model you would use for this problem and why, how many weights it has for how many independent tests, and what would change your mind.

The sealed tests stay closed. We open them in week 9.

### Extensions (choose one)

- **A.** The effect of the start: a network with eight hidden layers for the airfoil noise, with the default start, with Glorot and with a gain of 3. Show the size of the first gradients in each layer and the training curves. Then add a way around each layer.
- **B.** Three batch sizes, 16, 64 and 893, with the same number of epochs and then with the same number of steps. Which comparison is fair, and for which question?
- **C.** Dropout with 0.1 and 0.3 between the layers of your network. Does it help with 893 rows? What does the prediction do if you forget `net.eval()`?
- **D.** Your project: train the smallest network that makes sense beside your baseline, or explain in half a page why a network makes no sense for your data yet.
- **E.** One question about the design. Choose one: the number of units (8, 32, 128), the price on the weights (three values), or the activation (tanh, ReLU, SiLU). Write down what you expect. Then test it with three seeds for each value, and draw the results with the scatter of the seeds. Is the difference larger than this scatter?

**Checks before you submit:** the photos of tasks 1 and 3 are readable; whole tests are held out; the scales come from the training rows; five seeds, not the best one; the simple models stand in the same table; every axis has a unit; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer. Task 1 is for your own hand: the short check on March 10 has one derivative by the chain rule.
""")
code(r"""
SEED = 1                                                # your number
def my_net(seed):
    "W1 (2 x 2), b1 (2), w2 (2), b2, the input x (2) and the target y."
    g = np.random.default_rng(70_000 + seed); pick = lambda *n: g.choice([-0.8, -0.5, -0.3, 0.2, 0.4, 0.6, 0.9], n)
    return {"W1": pick(2, 2), "b1": pick(2), "w2": pick(2), "b2": pick(1)[0], "x": g.choice([-1.0, 0.5, 1.0, 1.5], 2), "y": g.choice([-1.0, 1.0])}

def my_alarm(seed):
    "Hours of a year: faults found, faults missed, false alarms, quiet healthy hours. Costs of a false alarm and of a missed fault. Probabilities of a fault in five new hours."
    g = np.random.default_rng(71_000 + seed); faults = int(g.integers(2, 7)) * 10; found = int(g.integers(faults // 2, faults)); false = int(g.integers(20, 300)); a = int(g.integers(1, 5)); r = int(g.choice([10, 20, 40, 60, 100]))
    t = 1 / (1 + r); k = int(g.integers(1, 4)); p = np.r_[t * g.uniform(0.2, 0.8, 4 - k), t * g.uniform(1.3, 3, k), g.uniform(0.35, 0.6)].round(4)
    return {"found": found, "missed": faults - found, "false alarms": false, "quiet hours": 8000 - faults - false, "cost of a false alarm": a, "cost of a missed fault": a * r, "probabilities": g.permutation(p).tolist()}

def my_groups(seed):
    "Rows for training and for tuning, from the 85 open tests. Rows of one test stay together."
    tests = np.unique(test[tr | tu]); tune = np.random.default_rng(70_000 + seed).permutation(tests)[:17]
    return np.isin(test, tests) & ~np.isin(test, tune), np.isin(test, tune)

for name, value in my_net(SEED).items(): print(name, "=", np.round(value, 2).tolist())
print("alarm:", my_alarm(SEED)); mine = my_groups(SEED); print("training rows", mine[0].sum(), " tuning rows", mine[1].sum()); assert not (mine[0] | mine[1])[part == "sealed"].any()
""")
code(r"""
# Task 1
""")
code(r"""
# Task 2
""")
code(r"""
# Task 3
""")
