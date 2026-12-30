md(r"""
# Gradient descent and stochastic optimization in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/gradient-descent.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/the-way-down.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A surface, its gradient, and the first walk
2. How long should a step be? Fixed steps, the best step, one unknown at a time
3. Two hollows: the end depends on the start
4. Training as a dynamical system
5. A curved valley: momentum, Adam and BFGS
6. Mini-batches on measured data, and the noise floor
7. Extension: more unknowns than data
8. Exercises
9. **Homework 6**, a short one

The surfaces of parts 1 to 4 are those of the course in 2024 to 2026. Those of parts 1 and 3 follow S. L. Brunton and J. N. Kutz, *Data-Driven Science and Engineering*, chapter 4.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import os, urllib.error, urllib.request, zipfile
import numpy as np
import matplotlib.pyplot as plt
from scipy.integrate import solve_ivp
from scipy.optimize import fmin, minimize, minimize_scalar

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
''')
md(r"""
## 1. A surface, its gradient, and the first walk

$$J(x,y)=1.5-e^{-0.03\,(3x^2+y^2)},\qquad \boldsymbol p_{k+1}=\boldsymbol p_k-\eta\,\nabla J(\boldsymbol p_k)$$

**Intuition first.** You stand on a hill in fog. You feel the slope under your feet, take a step downhill, and feel again.

Often there is no formula for the gradient. Then two values of $J$ for each unknown give it nearly as well:

$$\frac{\partial J}{\partial x}\approx\frac{J(x+h,y)-J(x-h,y)}{2h}$$
""")
code(r'''
def one(p):   x, y = p; return 1.5 - np.exp(-0.03 * (3 * x**2 + y**2))
def d_one(p): x, y = p; e = 0.03 * np.exp(-0.03 * (3 * x**2 + y**2)); return np.array([6 * x * e, 2 * y * e])

def by_differences(J, h=1e-5):
    "The gradient of J from two values for each unknown."
    def g(p):
        p = np.asarray(p, float); I = h * np.eye(len(p))
        return np.array([(J(p + e) - J(p - e)) / (2 * h) for e in I])
    return g

p = np.array([1.5, -2.0])
print("formula    :", d_one(p)); print("differences:", by_differences(one)(p))
for h in (1e-1, 1e-3, 1e-5, 1e-7, 1e-9, 1e-11):
    print(f"h = {h:.0e}: error {np.linalg.norm(by_differences(one, h)(p) - d_one(p)):.1e}")
''')
md(r"""
A large $h$ does not see the tangent, and a very small one loses digits in the subtraction. About $10^{-5}$ is a good choice for numbers of the order of 1. **Use this test for every gradient that you write.** With $n$ unknowns the differences cost $2n$ evaluations, so they are a test, not a method for a network.

Now the walk. One function holds the three methods of the notes.
""")
code(r'''
def walk(grad, p0, eta, steps, method="plain", beta=0.9, beta2=0.999):
    "The places of a walk downhill: an array with steps + 1 rows."
    p = np.array(p0, float); path = [p.copy()]; v = np.zeros_like(p); m, s = np.zeros_like(p), np.zeros_like(p)
    for k in range(1, steps + 1):
        g = grad(p)
        if method == "plain":
            p = p - eta * g
        elif method == "momentum":
            v = beta * v - eta * g; p = p + v
        elif method == "adam":
            m = beta * m + (1 - beta) * g; s = beta2 * s + (1 - beta2) * g**2
            p = p - eta * (m / (1 - beta**k)) / (np.sqrt(s / (1 - beta2**k)) + 1e-8)
        path.append(p.copy())
    return np.array(path)

def contours(J, ax, box, levels=16):
    "Lines of equal error."
    X, Y = np.meshgrid(np.linspace(*box[0], 161), np.linspace(*box[1], 161))
    ax.contour(X, Y, J((X, Y)), levels, colors=GRAY, linewidths=0.8); ax.set(xlim=box[0], ylim=box[1], aspect="equal", xlabel="x", ylabel="y"); ax.grid(False)
    return X, Y

box = [(-6, 10), (-6, 6)]; fig = plt.figure(figsize=(12, 4.6))
ax = fig.add_subplot(1, 2, 1); X, Y = contours(one, ax, box)
a3 = fig.add_subplot(1, 2, 2, projection="3d"); a3.plot_surface(X[::4, ::4], Y[::4, ::4], one((X, Y))[::4, ::4], color=GRAY, alpha=0.35, linewidth=0)
for p0, c in (((3, 2), ORANGE), ((9, 1), BLUE)):
    P = walk(d_one, p0, eta=2, steps=60); ax.plot(*P.T, "o-", color=c, ms=3.5, label=f"start {p0}"); a3.plot(*P.T, [one(q) for q in P], "o-", color=c, ms=3, zorder=5)
    print(f"start {p0}: after 60 steps {P[-1].round(4)}, J = {one(P[-1]):.4f}, first step {np.linalg.norm(P[1] - P[0]):.4f}")
ax.legend(); a3.set(xlabel="x", ylabel="y", zlabel="J"); plt.tight_layout(); plt.show()
''')
md(r"""
Both walks have the same rule and the same surface with a single minimum, but the second one hardly moves: far out the surface is flat. A function with one minimum need not be **convex**. We test it with the second derivatives. Convex means that no eigenvalue of $\mathbf H$ is negative anywhere.
""")
code(r'''
def hessian(grad, p, h=1e-5):
    H = np.array([(grad(np.asarray(p, float) + e) - grad(np.asarray(p, float) - e)) / (2 * h) for e in h * np.eye(len(p))])
    return (H + H.T) / 2

for p in [(0, 0), (1, 1), (3, 2), (9, 1)]:
    print(p, "eigenvalues of H:", np.linalg.eigvalsh(hessian(d_one, p)).round(4))
''')
md(r"""
## 2. How long should a step be?

$$J(x,y)=x^2+3y^2,\qquad\mathbf H=\begin{pmatrix}2&0\\0&6\end{pmatrix}$$

For such a bowl the error in each eigenvector direction is multiplied by $1-\eta\lambda_j$ in every step. So the limit is $\eta<2/\lambda_\text{max}=1/3$.
""")
code(r'''
def bowl(p):   x, y = p; return x**2 + 3 * y**2
def d_bowl(p): return np.array([2 * p[0], 6 * p[1]])

lam = np.linalg.eigvalsh(hessian(d_bowl, (1, 1))); print("eigenvalues:", lam.round(6), "  limit:", round(2 / lam.max(), 4), "  best fixed rate:", round(2 / lam.sum(), 4))
fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4.6)); contours(bowl, ax, [(-3.5, 3.5), (-3, 3)])
for eta, c in ((0.03, BLUE), (0.25, ORANGE), (0.35, RED)):
    P = walk(d_bowl, (3, 2), eta, 25); J = [bowl(q) for q in P]
    ax.plot(*P.T, "o-", color=c, ms=3); ax2.semilogy(J, "o-", color=c, ms=3, label=rf"$\eta={eta}$")
    k = np.arange(26)[:, None]; assert np.allclose(P, (1 - eta * lam)**k * [3, 2])      # the formula of the notes
ax2.set(xlabel="step", ylabel="J"); ax2.legend(); plt.show()
''')
md(r"""
### The best length for every step

A search along the line $\boldsymbol p-\eta\boldsymbol g$ finds the lowest place on it. For the bowl a formula exists, $\eta=\boldsymbol g^{\mathsf T}\boldsymbol g/\boldsymbol g^{\mathsf T}\mathbf H\boldsymbol g$. In general a program such as `fmin` or `minimize_scalar` does the search.
""")
code(r'''
def steepest(J, grad, p0, steps, search):
    p = np.array(p0, float); path, rates = [p], []
    for _ in range(steps):
        g = grad(p); eta = search(J, p, g); p = p - eta * g; path.append(p); rates.append(eta)
    return np.array(path), np.array(rates)

H = np.diag([2.0, 6.0])
formula = lambda J, p, g: g @ g / (g @ H @ g)
simplex = lambda J, p, g: fmin(lambda e: J(p - e[0] * g), 0.1, disp=False, xtol=1e-10, ftol=1e-14)[0]
scalar  = lambda J, p, g: minimize_scalar(lambda e: J(p - e * g)).x
for name, s in (("formula", formula), ("fmin", simplex), ("minimize_scalar", scalar)):
    P, r = steepest(bowl, d_bowl, (3, 2), 5, s); print(f"{name:16s} rates {r.round(4)}   J", *[f"{bowl(q):.4f}" for q in P])
d = np.diff(P, axis=0); print("angles between the steps:", [round(float(np.degrees(np.arccos(a @ b / np.linalg.norm(a) / np.linalg.norm(b)))), 2) for a, b in zip(d, d[1:])])
''')
md(r"""
At the lowest place of the line the new gradient is perpendicular to it. So the walk turns by 90° each time and zigzags.

### One unknown at a time

Another old idea: keep all unknowns but one, minimize over this one, then take the next. This is **alternating** or coordinate descent. It needs no gradient. It is good when each partial problem is easy, for example linear, and it is slow when the unknowns depend on each other.
""")
code(r'''
def alternate(J, p0, rounds):
    p = np.array(p0, float); path = [p.copy()]
    for _ in range(rounds):
        for j in range(len(p)):
            def along(z): q = p.copy(); q[j] = z; return J(q)
            p[j] = minimize_scalar(along).x; path.append(p.copy())
    return np.array(path)

turned = lambda p: 2.0 * p[0]**2 + 2.0 * p[1]**2 + 3.2 * p[0] * p[1]      # the axes of this bowl lie at 45 degrees
fig, ax = plt.subplots(1, 2, figsize=(11, 4.4))
for a, J, name in ((ax[0], bowl, "independent unknowns"), (ax[1], turned, "dependent unknowns")):
    contours(J, a, [(-3.5, 3.5), (-3, 3)]); P = alternate(J, (3, 2), 8); a.plot(*P.T, "o-", color=ORANGE, ms=4); a.set_title(name)
    print(f"{name:22s} J after 1, 2, 4, 8 rounds:", [f"{J(P[2 * k]):.1e}" for k in (1, 2, 4, 8)])
plt.tight_layout(); plt.show()
''')
md(r"""
## 3. Two hollows: the end depends on the start

$$J=2-1.6\,e^{-0.05\,(3(x+3)^2+(y+3)^2)}-e^{-0.1\,(3(x-3)^2+(y-3)^2)}$$

The three starts are $(4,0)$, $(0,-5)$ and $(-5,2)$. Then we start from every point of the map at once and color it by the place where the walk ends.
""")
code(r'''
def two(p):
    x, y = p; return 2 - 1.6 * np.exp(-0.05 * (3 * (x + 3)**2 + (y + 3)**2)) - np.exp(-0.1 * (3 * (x - 3)**2 + (y - 3)**2))
def d_two(p):
    x, y = p; a = 0.16 * np.exp(-0.05 * (3 * (x + 3)**2 + (y + 3)**2)); b = 0.2 * np.exp(-0.1 * (3 * (x - 3)**2 + (y - 3)**2))
    return np.array([3 * (x + 3) * a + 3 * (x - 3) * b, (y + 3) * a + (y - 3) * b])
assert np.allclose(d_two((1.0, -2.0)), by_differences(two)((1.0, -2.0)))

fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 5)); X, Y = contours(two, ax, [(-6, 6), (-6, 6)])
end = np.array([X, Y])
for _ in range(20000): end = end - 1.0 * d_two(end)                         # all 25 921 starts together
ax.pcolormesh(X, Y, np.where(two(end) < 0.7, 0.0, np.where(two(end) < 1.2, 1.0, np.nan)), cmap="coolwarm", alpha=0.25, shading="nearest")
for p0, c in (((4, 0), ORANGE), ((0, -5), BLUE), ((-5, 2), RED)):
    P = walk(d_two, p0, 1.0, 80); ax.plot(*P.T, "o-", color=c, ms=3); ax2.plot([two(q) for q in P], color=c, label=f"start {p0}")
    print(f"start {p0}: end {P[-1].round(3)}, J = {two(P[-1]):.4f}")
ax2.set(xlabel="step", ylabel="J", ylim=(0, 2)); ax2.legend(); plt.tight_layout(); plt.show()
print(f"share of the starts that end in the lower hollow: {np.mean(two(end) < 0.7):.2f}")
''')
md(r"""
Report how many starts you tried and all their results. The best of ten starts, called "the result", hides nine failures.

## 4. Training as a dynamical system

Make the steps shorter and shorter. The walk becomes a curve, the solution of

$$\dot{\boldsymbol p}=-\nabla J(\boldsymbol p),\qquad \boldsymbol p(0)=\boldsymbol p_0,\qquad t=k\,\eta .$$

This is the **gradient flow**. Along it $\dot J=-\lVert\nabla J\rVert^2\le0$, and its fixed points are the places without slope. Minima are stable ones and saddles are unstable ones. Gradient descent is the explicit Euler method for this equation, with $\eta$ as the time step. You know the consequences: a truncation error in proportion to $\eta$, and a stability limit.
""")
code(r'''
T = 16.0; start = (4.0, 0.0)
flow = solve_ivp(lambda t, p: -d_two(p), (0, T), start, rtol=1e-10, atol=1e-12).y[:, -1]
print("eta    steps   distance to the flow at the time 16"); old = None
for eta in (2.0, 1.0, 0.5, 0.25, 0.125):
    e = np.linalg.norm(walk(d_two, start, eta, int(T / eta))[-1] - flow)
    print(f"{eta:5.3f}  {int(T / eta):4d}    {e:.5f}" + (f"   ratio {old / e:.2f}" if old else "")); old = e
''')
md(r"""
Half the step, half the error: first order in time, as it should be. For training we do not care about the accuracy on the way, only about the end. So we take steps close to the stability limit.

**Momentum** adds a mass. A ball with friction follows $m\ddot{\boldsymbol p}+c\,\dot{\boldsymbol p}=-\nabla J$. In a bowl each direction is an oscillator, and its two numbers $z$ per step are eigenvalues, as in week 4:

$$\begin{pmatrix}e_{k+1}\\e_k\end{pmatrix}=\begin{pmatrix}1+\beta-\eta\lambda&-\beta\\1&0\end{pmatrix}\begin{pmatrix}e_k\\e_{k-1}\end{pmatrix}$$
""")
code(r'''
def factor(lam, eta, beta):
    "The slowest factor per step along a direction with the curvature lam."
    return np.abs(np.linalg.eigvals([[1 + beta - eta * lam, -beta], [1, 0]])).max()

kappa = 100; q = np.sqrt(kappa); rates = np.linspace(0.01, 4.2, 400)
for beta, c in ((0, BLUE), (0.5, GRAY), (((q - 1) / (q + 1))**2, ORANGE), (0.95, RED)):
    r = [max(factor(1, e, beta), factor(1 / kappa, e, beta)) for e in rates]; j = int(np.argmin(r))
    plt.plot(rates, r, color=c, label=rf"$\beta={beta:.2f}$"); print(f"beta = {beta:.2f}: best rate {rates[j]:.2f}, factor {r[j]:.4f}, steps to 1%: {np.log(0.01) / np.log(r[j]):.0f}, limit of the rate {2 * (1 + beta):.2f}")
plt.axhline(1, color="k", lw=0.8); plt.ylim(0.8, 1.05); plt.xlabel(r"learning rate, with $\lambda_{max}=1$"); plt.ylabel("factor per step"); plt.legend(); plt.show()
print("the best possible factor, from the notes:", round((q - 1) / (q + 1), 4))
''')
md(r"""
## 5. A curved valley: momentum, Adam and BFGS

$$J=\frac{(1-x)^2+10\,(y-x^2)^2}{100}$$

This is the function of Rosenbrock with a smaller factor. BFGS estimates the second derivatives from the change of the gradient, and it searches along each line. It is the standard for smooth problems without noise.
""")
code(r'''
def valley(p):   x, y = p; return ((1 - x)**2 + 10 * (y - x**2)**2) / 100
def d_valley(p): x, y = p; return np.array([-2 * (1 - x) - 40 * x * (y - x**2), 20 * (y - x**2)]) / 100

p0 = (-1.5, 2.0); fig, (ax, ax2) = plt.subplots(1, 2, figsize=(12, 4.8)); contours(valley, ax, [(-2, 2), (-1, 3)], np.geomspace(2e-3, 2, 10))
runs = {"plain": (BLUE, walk(d_valley, p0, 0.3, 2000)), "momentum": (ORANGE, walk(d_valley, p0, 0.3, 2000, "momentum")), "Adam": (RED, walk(d_valley, p0, 0.1, 2000, "adam"))}
seen = [np.array(p0)]; best = minimize(valley, p0, jac=d_valley, method="BFGS", callback=lambda p: seen.append(p.copy()), options={"gtol": 1e-8}); runs["BFGS"] = ("k", np.array(seen))
for name, (c, P) in runs.items():
    J = np.array([valley(q) for q in P]); ax.plot(*P[:400].T, color=c, lw=1.5); ax2.loglog(np.arange(1, len(J) + 1), J + 1e-16, color=c, label=name)
    print(f"{name:9s} steps until J < 1e-4: {np.argmax(J < 1e-4) if (J < 1e-4).any() else 'never'}")
print(f"BFGS used {best.njev} gradients in {best.nit} steps, end {best.x.round(6)}")
ax2.set(xlabel="step + 1", ylabel="J", ylim=(1e-12, 1)); ax2.legend(); plt.show()
''')
md(r"""
For two unknowns and an exact gradient BFGS wins by far. With mini-batches the gradient is noisy, the differences of gradients are mostly noise, and BFGS fails. This is why networks are trained with simpler methods.

## 6. Mini-batches on measured data

The airfoil noise of week 1, training tests only: 893 rows. The scaled level is a sum of two scaled inputs, $\log f$ and $\log\delta^*$. We do not predict anything here. We only watch how the two weights are found.
""")
code(r'''
air = np.loadtxt(find("airfoil_self_noise.dat"))
number = np.unique(air[:, 1:5], axis=0, return_inverse=True)[1].ravel()
part = np.loadtxt(find("airfoil_noise_split.csv"), str, delimiter=",", skiprows=1)[:, -1]      # the part of each test
air = air[part[number] == "training"]
scaled = lambda a: (a - a.mean(0)) / a.std(0)
Z, y = scaled(np.column_stack([np.log10(air[:, 0]), np.log10(air[:, 4])])), scaled(air[:, 5]); m = len(y)

def loss(p, X, y): return np.mean((X @ p - y)**2)
def grad(p, X, y): return 2 / len(y) * X.T @ (X @ p - y)

def train(X, y, eta=0.1, batch=64, epochs=20, beta=0.0, seed=0, p0=None):
    "Mini-batch gradient descent. Returns the weights and the loss of all rows after each step."
    rng = np.random.default_rng(seed); p = np.zeros(X.shape[1]) if p0 is None else np.array(p0, float); v = 0.0; history = [loss(p, X, y)]; k = 0
    for epoch in range(epochs):
        order = rng.permutation(len(y))                    # a new order in every epoch
        for i in range(0, len(y), batch):
            rate = eta(k) if callable(eta) else eta; rows = order[i:i + batch]
            v = beta * v - rate * grad(p, X[rows], y[rows]); p = p + v; k += 1; history.append(loss(p, X, y))
    return p, np.array(history)

best_p = np.linalg.lstsq(Z, y, rcond=None)[0]; low = loss(best_p, Z, y)
assert np.allclose(grad(np.array([0.3, -0.2]), Z, y), by_differences(lambda p: loss(p, Z, y))([0.3, -0.2]))      # the test of part 1
print(m, "rows; least squares:", best_p.round(4), f" lowest loss {low:.4f}")

for batch, eta, c, name in ((m, 0.1, ORANGE, "all rows"), (64, 0.1, BLUE, "64 rows"), (1, 0.1, RED, "single rows"), (1, lambda k: 0.1 / (1 + k / 300), GRAY, "single rows, falling rate")):
    p, h = train(Z, y, eta, batch, 12, p0=(0.9, 0.9)); per = int(np.ceil(m / batch)); x = np.arange(len(h)) / per
    if batch == 1: h, x = np.convolve(h, np.ones(50) / 50, "valid"), x[49:]                # a running mean, to see more
    plt.semilogy(x, h - low, color=c, label=name, lw=1.5); print(f"{name:26s} mean loss above the lowest, last three epochs: {np.mean((h - low)[x > 9]):.5f}")
plt.xlabel("epochs"); plt.ylabel("loss above its minimum"); plt.legend(); plt.show()
''')
md(r"""
The formula of the notes for the floor is $\eta\sigma^2/(4B)$, where $\sigma^2$ is the scatter of the gradients of single rows at the minimum. It assumes that each batch is drawn at random from all rows. Shuffled epochs use every row once, and part of the errors cancels. We measure both.
""")
code(r'''
G = 2 * Z * (Z @ best_p - y)[:, None]; sigma2 = np.sum(G**2, axis=1).mean(); print(f"sigma^2 = {sigma2:.2f}")

def floor(batch, eta, shuffled, steps=20000, seed=1):
    rng = np.random.default_rng(seed); p = best_p.copy(); total = 0; order = []
    H = 2 * Z.T @ Z / m
    for k in range(steps):
        if shuffled:
            if len(order) == 0: order = rng.permutation(m)
            rows, order = order[:batch], order[batch:]
        else: rows = rng.integers(0, m, batch)
        p = p - eta * grad(p, Z[rows], y[rows]); e = p - best_p; total += 0.5 * e @ H @ e
    return total / steps

print("rows  rate   formula    drawn at random   shuffled")
for B, eta in ((1, 0.1), (1, 0.01), (64, 0.1), (64, 0.02)):
    print(f"{B:4d}  {eta:4.2f}   {eta * sigma2 / 4 / B:.5f}    {floor(B, eta, False):.5f}           {floor(B, eta, True):.5f}")
''')
md(r"""
The formula is good for small rates. For single rows with $\eta=0.1$ the true floor is higher, since the step is no longer small. Shuffling makes the floor lower at no cost, so all programs do it.

## 7. Extension: more unknowns than data

With 40 unknowns and 30 rows, infinitely many solutions fit exactly. Which one does gradient descent choose?
""")
code(r'''
rng = np.random.default_rng(8); A = rng.normal(size=(30, 40)); truth = np.zeros(40); truth[:5] = 1; b = A @ truth + rng.normal(size=30); H = 2 / 30 * A.T @ A
eta = 1 / np.linalg.eigvalsh(H).max(); p = np.zeros(40); path = [p]
for k in range(30000): p = p - eta * grad(p, A, b); path.append(p)
pinv = np.linalg.pinv(A) @ b
print(f"loss {loss(p, A, b):.1e}, distance to the solution with the smallest norm {np.linalg.norm(p - pinv):.1e}")
other = pinv + (np.eye(40) - np.linalg.pinv(A) @ A) @ rng.normal(size=40); print(f"another exact solution: loss {loss(other, A, b):.1e}, norm {np.linalg.norm(other):.2f} in place of {np.linalg.norm(pinv):.2f}")

error = lambda p: np.sum((p - truth)**2, axis=-1)                         # the mean over new inputs that are random like A
test = error(np.array(path)); ks = np.unique(np.geomspace(1, 30000, 80).astype(int))
ridge = error(np.array([np.linalg.solve(H + np.eye(40) / (eta * k), 2 / 30 * A.T @ b) for k in ks]))
plt.semilogx(ks, test[ks], color=ORANGE, label="gradient descent, stopped after k steps"); plt.semilogx(ks, ridge, "--", color=BLUE, label=r"ridge regression with $\alpha=1/(\eta k)$")
plt.xlabel("steps k"); plt.ylabel("error for new inputs"); plt.legend(); plt.show()
print(f"best number of steps: {test.argmin()}, error {test.min():.2f}; at the end {test[-1]:.2f}")
''')
md(r"""
The walk from zero never leaves the space of the rows of $\mathbf A$. So it ends at the solution with the smallest norm, the one of the pseudoinverse. The two curves of the error for new inputs have the same shape and nearly the same minimum: **stopping early acts like a price on the weights.** How much an early stop helps depends on the noise. With little noise it helps hardly at all. In a real problem the truth is unknown, and the tuning part of the data chooses $k$.

## 8. Exercises

1. By hand, then with `walk`: two steps on $J=2x^2+y^2$ from $(1,4)$ with $\eta=0.2$.
2. In part 1, start at $(9,1)$ and find a rate that arrives in fewer than 100 steps. Does the same rate work from $(1,1)$? What does Adam do from $(9,1)$?
3. In part 3, use momentum with $\beta=0.9$ and color the map again. Do more starts reach the lower hollow? Is the border still smooth?
4. In part 6, train with the unscaled inputs $f$ in Hz and $\delta^*$ in m. Compute $\kappa$ first and predict what will happen.
5. Remove `rng.permutation` in part 6, so that the batches follow the order of the file. What happens to the curve for 64 rows, and why?
""")
code(r"""
# your work
""")
md(r"""
## 9. Homework 6

This is a short homework, since revision 1 of your proposal is due in the same week.

### Core tasks (about 1.5 hours)

1. **By hand.** `my_bowl(SEED)` gives you a matrix $\mathbf H$, a start $\boldsymbol p_0$ and a rate $\eta$ for $J=\tfrac12\boldsymbol p^{\mathsf T}\mathbf H\boldsymbol p$. Do two steps on paper and give $J$ after each. Find the eigenvalues of $\mathbf H$, the limit of the rate and the best fixed rate. Then check everything with the program, the gradient included.
2. **Three learning rates.** `my_rows(SEED)` gives you a linear model for the airfoil noise with five scaled inputs. Compute the eigenvalues of $\mathbf H=\tfrac2m\mathbf X^{\mathsf T}\mathbf X$ **before** you train. Predict the limit, the best rate, and the number of steps that reduce the slowest error to 1%. Now train with all rows and with three rates: one tenth of the best, the best, and 5% above the limit. Plot the three curves in one figure. Compare your predictions and the final weights with `lstsq`.
3. **Mini-batches.** The same model with batches of 32 rows and the rate 0.05. How far above the lowest loss does the training settle? Then change one thing so that this distance becomes at least ten times smaller, and show that it does. Use the same number of epochs in both cases, or say why you did not.
4. **Report.** Three sentences: which rate you would choose for these data, how you know that the training has arrived, and what you would do if no formula for the limit existed.

### Extensions (choose one)

- **A.** Repeat task 2 with momentum and with Adam. Which is the largest rate that works for each? Is the comparison fair, and what did you do to make it fair?
- **B.** Use the inputs with their units, without scaling. Compute $\kappa$ and predict the number of steps. Do not run them all.
- **C.** Write a surface of your own with at least two minima and a saddle, and color the map of the starts as in part 3. Prove the saddle with the eigenvalues of $\mathbf H$.
- **D.** Your project: which loss will you minimize, how many unknowns does it have, is it convex, and which line of the table "Which method for which problem?" fits?

**Checks before you submit:** the gradient agrees with differences; every curve has a labeled axis and says if the steps or the epochs are counted; predictions stand before results; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number
def my_bowl(seed):
    g = np.random.default_rng(60_000 + seed); a, b = g.integers(3, 7), g.integers(1, 3)
    return np.array([[a, b], [b, a]], float), g.choice([1.0, 2.0, 3.0], 2, replace=False) * g.choice([-1, 1], 2), 0.1

def my_rows(seed):
    "Five scaled inputs (log f, angle, chord, speed, log thickness) and the scaled level, from 40 of the training tests."
    tests = np.unique(air[:, 1:5], axis=0); mine = tests[np.random.default_rng(60_000 + seed).permutation(len(tests))[:40]]
    a = air[[any(np.array_equal(r, t) for t in mine) for r in air[:, 1:5]]]
    return scaled(np.column_stack([np.log10(a[:, 0]), a[:, 1:4], np.log10(a[:, 4])])), scaled(a[:, 5])

print(my_bowl(SEED)); X5, y5 = my_rows(SEED); print(X5.shape, y5.shape)
''')
code(r"""
# Task 1
""")
