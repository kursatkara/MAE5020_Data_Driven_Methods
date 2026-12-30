md(r"""
# The Kalman filter in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/kalman-filter.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/which-way-is-up.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A forecast and a reading
2. A climb, step by step
3. How much of the past?
4. The filter for a whole state
5. A measured motion sensor
6. Is the filter honest?
7. A sensor is gone, and a finger taps
8. Extension: use the future too
9. Extension: two angles and three offsets, not linear
10. Exercises

Homework 11 is in the notebook on dynamic mode decomposition. Data: D. Laidig, M. Caruso, A. Cereatti and T. Seel, [BROAD, *Data* 6, 2021](https://doi.org/10.3390/data6070072), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Trials 12 and 25, 140 s each, means of ten readings.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@"
import os, urllib.request
import numpy as np
import matplotlib.pyplot as plt
from scipy.linalg import solve_discrete_are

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
## 1. A forecast and a reading

$$K=\frac{P^-}{P^-+R},\qquad x=x^-+K\,(y-x^-),\qquad P=(1-K)\,P^-$$

We test the formula by brute force: draw a million forecasts and readings, mix them with every $K$, and look which mix has the smallest error.
""")
code(r'''
def update(xf, Pf, y, R): K = Pf / (Pf + R); return xf + K * (y - xf), (1 - K) * Pf, K

x, P, K = update(1000, 3**2, 1006, 4**2); print(f"gain {K:.2f}, altitude {x:.2f} m, standard deviation {np.sqrt(P):.2f} m")
rng = np.random.default_rng(0); truth = 1000.0; forecast, reading = truth + 3 * rng.normal(size=1_000_000), truth + 4 * rng.normal(size=1_000_000)
part = np.linspace(0, 1, 26); error = [np.std((1 - k) * forecast + k * reading) for k in part]
plt.plot(part, error, "o", color=BLUE, ms=4, label="a million trials"); plt.plot(part, np.sqrt((1 - part)**2 * 9 + part**2 * 16), color=GRAY, label="formula"); plt.axvline(K, color=ORANGE, ls="--", label="Kalman gain"); plt.xlabel("part K of the way to the reading"); plt.ylabel("error, m"); plt.legend(); plt.show()
''')
md(r"""
## 2. A climb, step by step

The forecast adds the known climb and the variance $Q$:

$$x_k^-=x_{k-1}+u_k,\qquad P_k^-=P_{k-1}+Q$$
""")
code(r'''
x, P = 100.0, 7.0
for k, y in enumerate((108.0, 111.0), 1):
    xf, Pf = x + 5, P + 1; x, P, K = update(xf, Pf, y, 2.0); print(f"{k} s: forecast {xf:.2f} m, variance {Pf:.2f};  gain {K:.3f};  estimate {x:.2f} m, variance {P:.2f} m²")

n = 200; z = 100 + np.cumsum(5 + rng.normal(size=n)); y = z + np.sqrt(2) * rng.normal(size=n)             # a climb in gusty air, Q = 1 m², R = 2 m²
def track(y, Q, R, x=100.0, P=7.0, u=5.0):
    "Estimates and their standard deviations."
    out = []
    for v in y: x, P, _ = update(x + u, P + Q, v, R); out.append((x, np.sqrt(P)))
    return np.array(out).T

for Q in (0, 0.01, 1, 100): e, s = track(y, Q, 2.0); print(f"Q = {Q:6}: error {np.sqrt(np.mean((e - z)**2)):6.2f} m, the filter claims {s[-1]:.2f} m")
print(f"readings alone: error {np.sqrt(np.mean((y - z)**2)):.2f} m")
''')
md(r"""
Only $Q=1$, the true value, gives the smallest error **and** an honest claim. With $Q=0$ the filter goes deaf and is far off, but it claims to know the altitude to 10 cm.

## 3. How much of the past?

$$P^-=\frac{Q+\sqrt{Q^2+4QR}}2,\qquad\text{weight of a reading that is }j\text{ steps old}=K(1-K)^j$$
""")
code(r'''
Q, R = 1.0, 2.0; Pf = (Q + np.sqrt(Q**2 + 4 * Q * R)) / 2; print(f"long run: before {Pf}, gain {Pf / (Pf + R)}, after {Pf * R / (Pf + R)}")
print("the same from the Riccati equation of scipy:", solve_discrete_are([[1.0]], [[1.0]], [[Q]], [[R]])[0, 0])
r = np.logspace(-4, 2, 200); p = (r + np.sqrt(r**2 + 4 * r)) / 2; fig, ax = plt.subplots(1, 2, figsize=(11, 3.6)); ax[0].semilogx(r, p / (p + 1), color=ORANGE); ax[0].set(xlabel="Q / R", ylabel="gain in the long run")
j = np.arange(15)
for K, c, d in ((0.5, ORANGE, -0.2), (0.1, BLUE, 0.2)): ax[1].bar(j + d, K * (1 - K)**j, 0.4, color=c, label=f"K = {K}")
ax[1].set(xlabel="age of the reading, steps", ylabel="weight"); ax[1].legend(); plt.show()
''')
md(r"""
## 4. The filter for a whole state

$$\hat{\mathbf x}^-=\mathbf E\hat{\mathbf x}+\mathbf F\mathbf u,\quad\mathbf P^-=\mathbf E\mathbf P\mathbf E^{\mathsf T}+\mathbf Q,\qquad\mathbf S=\mathbf C\mathbf P^-\mathbf C^{\mathsf T}+\mathbf R,\quad\mathbf K=\mathbf P^-\mathbf C^{\mathsf T}\mathbf S^{-1},\qquad\hat{\mathbf x}=\hat{\mathbf x}^-+\mathbf K\,(\mathbf y-\mathbf C\hat{\mathbf x}^-)$$

The covariance is updated in the long form of Joseph, $\mathbf P=(\mathbf I-\mathbf K\mathbf C)\mathbf P^-(\mathbf I-\mathbf K\mathbf C)^{\mathsf T}+\mathbf K\mathbf R\mathbf K^{\mathsf T}$. It stays symmetric. A reading that is `nan` is left out, and so is one that lies more than `gate` standard deviations from its forecast.
""")
code(r'''
def kalman(y, u, E, F, C, Q, R, x, P, gate=np.inf):
    "y: readings (times, sensors), u: inputs (times, inputs). Returns a dictionary with one row for each time."
    out = {k: [] for k in ("x", "P", "xf", "Pf", "d", "S", "used")}
    for yk, uk in zip(y, u):
        xf, Pf = E @ x + F @ uk, E @ P @ E.T + Q                                   # forecast
        d, S = yk - C @ xf, C @ Pf @ C.T + R                                       # innovation and its covariance
        use = np.all(np.isfinite(d)) and d @ np.linalg.solve(S, d) <= gate**2 * len(d)
        if use: K = np.linalg.solve(S, C @ Pf).T; I = np.eye(len(xf)) - K @ C; x, P = xf + K @ d, I @ Pf @ I.T + K @ R @ K.T
        else: x, P = xf, Pf
        for k, v in zip(out, (x, P, xf, Pf, d, S, use)): out[k].append(v)
    return {k: np.array(v) for k, v in out.items()}

# example 4: angle and offset, one step of 1 s
E, F, C = np.array([[1, -1.0], [0, 1]]), np.array([[1.0], [0]]), np.array([[1.0, 0]])
o = kalman([[4.0]], [[0.0]], E, F, C, np.diag([1.0, 0]), np.array([[6.0]]), np.zeros(2), np.diag([4.0, 1]))
print("covariance of the forecast\n", o["Pf"][0], "\nangle and offset", np.round(o["x"][0], 4), "\ncovariance after the reading\n", np.round(o["P"][0], 4))
print("rank of [C; CE]:", np.linalg.matrix_rank(np.vstack([C, C @ E])), " so the offset can be found")
''')
md(r"""
## 5. A measured motion sensor

A small sensor was carried through a room. The gyro gives a rate, the accelerometer the direction of gravity, and eight cameras the true angle. State: roll angle $\theta$ and offset $b$ of the gyro $g$.

$$\begin{bmatrix}\theta\\b\end{bmatrix}_k=\begin{bmatrix}1&-\Delta t\\0&1\end{bmatrix}\begin{bmatrix}\theta\\b\end{bmatrix}_{k-1}+\begin{bmatrix}\Delta t\\0\end{bmatrix}g_k$$
""")
code(r'''
data = np.load(find("attitude.npz")); dt = float(data["dt"]); t = dt * np.arange(1, 4001); late = t >= 8              # the first seconds belong to the start of the filter
run = lambda name: (data[name + "_rate"].astype(float), data[name + "_acc"].astype(float), data[name + "_true"][:, 0].astype(float))      # degrees per second, degrees, degrees
rate, acc, true = run("hand"); alone = true[0] + np.r_[0, np.cumsum(rate[1:]) * dt]
print(f"gyro alone: {alone[-1] - true[-1]:.0f} degrees off after 140 s, that is {(alone[-1] - true[-1]) / t[-1]:.2f} °/s;  accelerometer alone: error {np.sqrt(np.mean((acc - true)[late]**2)):.1f}, at most {abs(acc - true).max():.0f} degrees")

def attitude(rate, acc, r=4.0, q=0.05, w=0.0005, offset=True, **more):
    "r: noise of the accelerometer angle, q: error of the angle by the gyro after 1 s, w: change of the offset in 1 s. All standard deviations, in degrees and seconds."
    E, F, C = np.array([[1, -dt], [0, 1.0]]), np.array([[dt], [0.0]]), np.array([[1.0, 0]])
    return kalman(acc[:, None], rate[:, None], E, F, C, np.diag([q**2, w**2 * offset]) * dt, np.array([[r**2]]), np.array([acc[0], 0.0]), np.diag([4.0, 1.0 * offset]), **more)

o = attitude(rate, acc); show = (t > 60) & (t < 80); fig, ax = plt.subplots(1, 2, figsize=(13, 4))
ax[0].plot(t, alone, color=RED, label="gyro alone"); ax[0].plot(t, true, color=BLUE, label="cameras"); ax[0].set(xlabel="time, s", ylabel="roll angle, degrees"); ax[0].legend()
ax[1].plot(t[show], acc[show], color=GRAY, lw=0.8, label="accelerometer"); ax[1].plot(t[show], true[show], color=BLUE, lw=4, label="cameras"); ax[1].plot(t[show], o["x"][show, 0], color=ORANGE, label="filter"); ax[1].set_xlabel("time, s"); ax[1].legend(); plt.show()
print(f"filter: error {np.sqrt(np.mean((o['x'][late, 0] - true[late])**2)):.2f} degrees, offset {o['x'][-1, 1]:.2f} °/s")
''')
md(r"""
## 6. Is the filter honest?

For an honest filter the innovations $d$ have the mean square $S$, the mean 0, and one says nothing about the next. None of these checks needs a camera.
""")
code(r'''
def checks(o, true, when=late):
    "Error, claim, share of the time inside two standard deviations, size of the innovations, correlation with the next one."
    e, s = o["x"][when, 0] - true[when], np.sqrt(o["P"][when, 0, 0]); z = (o["d"][:, 0] / np.sqrt(o["S"][:, 0, 0]))[when & o["used"]]
    return np.sqrt(np.mean(e**2)), s.mean(), np.mean(abs(e) < 2 * s), np.sqrt(np.mean(z**2)), np.mean(z[1:] * z[:-1]) / np.mean(z**2)

line = lambda name, c: print(f"{name:34s} {c[0]:6.2f} {c[1]:7.2f} {c[2]:7.0%} {c[3]:9.2f} {c[4]:11.2f}"); head = " " * 36 + "error   claim  inside  innov. size  correlation"
print(head); line("noise at rest, 0.08 and 0.006", checks(attitude(rate, acc, r=0.08, q=0.006), true))
for r in (0.08, 1, 4, 10, 30): line(f"accelerometer {r}, gyro 0.05", checks(attitude(rate, acc, r=r), true))
line("without the offset", checks(attitude(rate, acc, offset=False), true))
''')
code(r'''
fig, ax = plt.subplots(1, 2, figsize=(13, 3.8), sharey=True)
for a, kw, name in ((ax[0], dict(r=0.08, q=0.006), "noise at rest"), (ax[1], {}, "noise in use")): o = attitude(rate, acc, **kw); s = np.sqrt(o["P"][:, 0, 0]); a.fill_between(t, -2 * s, 2 * s, color=GRAY, alpha=0.4); a.plot(t, o["x"][:, 0] - true, color=ORANGE, lw=1); a.set(title=name, xlabel="time, s", ylim=(-2, 2))
ax[0].set_ylabel("error, degrees"); plt.show()
''')
md(r"""
The innovations of the good filter have the right size but are strongly correlated: a push of the hand lasts for many readings. So the filter is a little too sure of itself. A larger $R$ makes it cautious.

## 7. A sensor is gone, and a finger taps

A missing reading is `nan`. The filter forecasts and waits.
""")
code(r'''
gone = acc.copy(); gap = (t >= 60) & (t < 120); gone[gap] = np.nan; fig, ax = plt.subplots(figsize=(10, 3.8))
for offset, c, name in ((True, ORANGE, "with the offset"), (False, RED, "without")): o = attitude(rate, gone, offset=offset); e = o["x"][:, 0] - true; ax.plot(t, e, color=c, label=name); print(f"{name:16s} largest error in the gap {abs(e[gap]).max():.1f} degrees")
ax.axvspan(60, 120, color=GRAY, alpha=0.2); ax.set(xlabel="time, s", ylabel="error, degrees"); ax.legend(); plt.show()

rate2, acc2, true2 = run("taps"); print("\nthe record with taps\n" + head)
for r, gate in ((4, np.inf), (4, 2), (10, np.inf), (10, 3)): o = attitude(rate2, acc2, r=r, gate=gate); line(f"noise {r}, limit {gate}, {1 - o['used'].mean():.0%} left out", checks(o, true2))
''')
md(r"""
## 8. Extension: use the future too

$$\hat{\mathbf x}_k^{\,s}=\hat{\mathbf x}_k+\mathbf J_k\,(\hat{\mathbf x}_{k+1}^{\,s}-\hat{\mathbf x}_{k+1}^-),\qquad\mathbf J_k=\mathbf P_k\mathbf E^{\mathsf T}(\mathbf P_{k+1}^-)^{-1}$$
""")
code(r'''
def smooth(o, E):
    "The way back of Rauch, Tung and Striebel."
    x, P = o["x"].copy(), o["P"].copy()
    for k in range(len(x) - 2, -1, -1): J = np.linalg.solve(o["Pf"][k + 1], E @ o["P"][k]).T; x[k] += J @ (x[k + 1] - o["xf"][k + 1]); P[k] += J @ (P[k + 1] - o["Pf"][k + 1]) @ J.T
    return x, P

E = np.array([[1, -dt], [0, 1.0]]); fig, ax = plt.subplots(1, 2, figsize=(13, 3.8), sharey=True)
for y, name in ((acc, "full record"), (gone, "with the gap")): o = attitude(rate, y); xs, Ps = smooth(o, E); print(f"{name:13s} error of the filter {np.sqrt(np.mean((o['x'][late, 0] - true[late])**2)):.2f}, of the smoother {np.sqrt(np.mean((xs[late, 0] - true[late])**2)):.2f} degrees")
for a, x, P, name in ((ax[0], o["x"], o["P"], "filter"), (ax[1], xs, Ps, "smoother")): s = np.sqrt(P[:, 0, 0]); a.fill_between(t, -2 * s, 2 * s, color=GRAY, alpha=0.4); a.plot(t, x[:, 0] - true, color=ORANGE, lw=1); a.set(title=name, xlabel="time, s", ylim=(-2.5, 2.5))
ax[0].set_ylabel("error, degrees"); plt.show()
''')
md(r"""
## 9. Extension: two angles and three offsets, not linear

Now the raw sensors, without any preparation. The state is the direction **up**, seen from the sensor, a unit vector $\mathbf s$, and the offsets $\mathbf b$ of the three gyros $\boldsymbol\omega$:

$$\dot{\mathbf s}=-(\boldsymbol\omega-\mathbf b)\times\mathbf s,\qquad\mathbf y=g\,\mathbf s+\text{noise}$$

The product of $\mathbf b$ and $\mathbf s$ is not linear. The **extended** Kalman filter takes the forecast from the equation and the covariance from its Jacobian. With $[\mathbf a]_\times\mathbf c=\mathbf a\times\mathbf c$ this is

$$\mathbf E_k=\begin{bmatrix}\mathbf I-\Delta t\,[\boldsymbol\omega-\mathbf b]_\times&-\Delta t\,[\mathbf s]_\times\\\mathbf 0&\mathbf I\end{bmatrix}$$
""")
code(r'''
cross = lambda a: np.array([[0, -a[2], a[1]], [a[2], 0, -a[0]], [-a[1], a[0], 0]])

def extended(gyro, force, r=0.7, q=0.05, w=0.0005):
    "gyro in degrees per second, force in m/s². r in m/s², q and w as before. Returns roll and pitch in degrees and the offsets in degrees per second."
    g = np.radians(gyro); s = force[0] / np.linalg.norm(force[0]); x = np.r_[s, np.zeros(3)]; P = np.diag([0.03**2] * 3 + [np.radians(1)**2] * 3); H = np.hstack([9.81 * np.eye(3), np.zeros((3, 3))])
    Q = np.diag([np.radians(q)**2] * 3 + [np.radians(w)**2] * 3) * dt; out = []
    for gk, fk in zip(g, force):
        turn = gk - x[3:]; E = np.block([[np.eye(3) - dt * cross(turn), -dt * cross(x[:3])], [np.zeros((3, 3)), np.eye(3)]])
        s = x[:3] - dt * np.cross(turn, x[:3]) + dt**2 / 2 * np.cross(turn, np.cross(turn, x[:3])); x = np.r_[s / np.linalg.norm(s), x[3:]]; P = E @ P @ E.T + Q
        K = np.linalg.solve(H @ P @ H.T + r**2 * np.eye(3), H @ P).T; x = x + K @ (fk - H @ x); x[:3] /= np.linalg.norm(x[:3]); P = (np.eye(6) - K @ H) @ P; P = (P + P.T) / 2
        out.append(np.r_[np.degrees([np.arctan2(x[1], x[2]), np.arcsin(-x[0])]), np.degrees(x[3:])])
    return np.array(out)

for name in ("hand", "taps"):
    a = extended(data[name + "_gyro"].astype(float), data[name + "_force"].astype(float)); e = a[late, :2] - data[name + "_true"][late]; print(f"{name}: error of roll {np.sqrt(np.mean(e[:, 0]**2)):.2f} and pitch {np.sqrt(np.mean(e[:, 1]**2)):.2f} degrees, offsets {np.round(a[-1, 2:], 2)} °/s")
''')
md(r"""
The offset about the vertical axis is found only as well as the sensor tilts: turning about the vertical does not change the direction up. A compass or satellites must help there.

## 10. Exercises

1. In part 2, let the airplane stop climbing after 100 s, but do not tell the filter. How large are the errors for $Q=0.01$, 1 and 100? Which check of the innovations shows it first?
2. In part 2, make the vertical speed a second state in place of a known input. Which $\mathbf E$, $\mathbf Q$ and rank do you get? Compare with exercise 1.
3. In part 5, use only every tenth reading, so $\Delta t=0.35$ s. What must happen to $\mathbf Q$? What to $R$?
4. In part 6, choose $r$ and $q$ on the first 70 s and test them on the last 70 s. Then test them on the record with taps. How much worse is the error on data that the choice has not seen?
5. In part 7, give the filter $r=0.08$ and a limit of 3 standard deviations. How many readings does it leave out? Why does it take good readings for bad ones?
6. *Extension.* In part 6, model the push of the hand as a third state that dies out, $p_{k+1}=e^{-\Delta t/\tau}p_k+\text{noise}$, with $y=\theta+p+\text{noise}$. Try $\tau=0.2$ s. Are the innovations white now? Is the claim honest?
""")
