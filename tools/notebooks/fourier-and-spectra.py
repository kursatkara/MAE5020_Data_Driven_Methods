md(r"""
# Fourier analysis and spectra in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/fourier-and-spectra.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/find-the-broken-part.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Four readings by hand
2. The axis: record length and sampling rate
3. A frequency that is not there
4. A wave that does not fit
5. A line in the noise, and Parseval
6. A bearing: the vibration
7. The spectrum of the envelope
8. An F-16: the response function of a wing
9. Extension: averages over blocks
10. Exercises
11. **Homework 10**

Data: IMS bearing tests, Center for Intelligent Maintenance Systems, University of Cincinnati, [NASA Prognostics Center of Excellence](https://catalog.data.gov/dataset/ims-bearings). Three records of one second, in mV. F-16: J. P. Noël and M. Schoukens, [4TU.ResearchData](https://doi.org/10.4121/12954911), [CC BY-SA 4.0](https://creativecommons.org/licenses/by-sa/4.0/), means of eight periods, rounded. The figures of part 8 have the same license.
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
from scipy import signal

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
## 1. Four readings by hand

$$X_k=\sum_{n=0}^{N-1}x_n\,e^{-i2\pi kn/N},\qquad x_n=\frac1N\sum_{k=0}^{N-1}X_k\,e^{i2\pi kn/N}$$

Both sums are products with a matrix. Divided by $\sqrt N$ this matrix is unitary: its columns are perpendicular and have the length 1.
""")
code(r'''
def waves(N): n = np.arange(N); return np.exp(-2j * np.pi * np.outer(n, n) / N)

x = np.array([3.0, 1, -1, 1]); W = waves(4); X = W @ x
print("X =", np.round(X, 12)); print("the same from np.fft.fft:", np.allclose(X, np.fft.fft(x)))
print("unitary:", np.allclose(W @ W.conj().T / 4, np.eye(4)), "  back again:", np.round((W.conj().T @ X / 4).real, 12))
print(f"mean {X[0].real / 4:.0f}, amplitude of the wave with one period {2 * abs(X[1]) / 4:.0f}, frequency {1 / (4 * 0.1):.1f} Hz")
''')
md(r"""
## 2. The axis: record length and sampling rate

$$\Delta f=\frac1T=\frac{f_s}N,\qquad f_\text{max}=\frac{f_s}2$$

One function does all that we need: it takes out the mean, multiplies by a window, and gives frequencies in Hz and amplitudes in the unit of the signal.
""")
code(r'''
def spectrum(x, fs, window=True):
    "Frequencies in Hz and amplitudes in the unit of x."
    N = len(x); w = np.hanning(N + 1)[:-1] if window else np.ones(N)
    return np.fft.rfftfreq(N, d=1 / fs), 2 * np.abs(np.fft.rfft(w * (x - np.mean(x)))) / w.sum()

two = lambda t: np.sin(2 * np.pi * 233.33 * t) + 0.8 * np.sin(2 * np.pi * 236.4 * t + 1)
fig, ax = plt.subplots(1, 3, figsize=(12, 3.4), sharey=True)
for a, (T, fs) in zip(ax, ((0.25, 2048), (0.25, 20480), (1.0, 2048))):
    f, A = spectrum(two(np.arange(int(T * fs)) / fs), fs); near = (f > 210) & (f < 260); a.plot(f[near], A[near], "o-", color=ORANGE); a.set(title=f"T = {T} s, {fs} Hz", xlabel="frequency, Hz")
ax[0].set_ylabel("amplitude"); plt.show()
''')
md(r"""
Ten times more readings per second change nothing between 210 and 260 Hz. Four times more **time** separates the two waves.

## 3. A frequency that is not there

$$f_\text{seen}=\lvert f-mf_s\rvert,\qquad m=\text{the integer nearest to }f/f_s$$
""")
code(r'''
seen = lambda f, fs: abs(f - fs * np.round(f / fs))
t = np.arange(10) / 10; print("9 Hz and 1 Hz, read ten times a second, give the same readings:", np.allclose(np.cos(18 * np.pi * t), np.cos(2 * np.pi * t)))

data = np.load(find("bearing-vibration.npz")); fs = int(data["fs"]); first, late = data["first_day"] / 1000, data["day_4_9"] / 1000          # V
print("readings per second:", fs, "  lines of the damaged bearing at", [4475, 4490, 4711], "Hz appear at", [int(seen(f, fs / 8)) for f in (4475, 4490, 4711)], "Hz")
low = signal.sosfiltfilt(signal.butter(10, 1200, fs=fs, output="sos"), late)                 # take the high frequencies out BEFORE
fig, ax = plt.subplots(1, 2, figsize=(12, 3.6), sharey=True)
for a, y, name in ((ax[0], late, "every 8th reading"), (ax[1], low, "filter first, then every 8th")): f, A = spectrum(y[::8], fs / 8); a.plot(f, 1000 * A, color=ORANGE, lw=1); a.set(title=name, xlabel="frequency, Hz")
ax[0].set_ylabel("amplitude, mV"); plt.show()
''')
md(r"""
On the left nothing tells you that three groups of lines are false. `scipy.signal.decimate` filters for you. `x[::8]` does not.

## 4. A wave that does not fit

$$w_n=\tfrac12-\tfrac12\cos\frac{2\pi n}N,\qquad a_k=\frac2{\sum w_n}\Big\lvert\sum_nw_nx_n\,e^{-i2\pi kn/N}\Big\rvert$$
""")
code(r'''
n = np.arange(256) / 256; fig, ax = plt.subplots(1, 3, figsize=(12, 3.4), sharey=True)
for a, (p, win) in zip(ax, ((20, False), (20.5, False), (20.5, True))):
    k, A = spectrum(np.sin(2 * np.pi * p * n) + 0.01 * np.sin(2 * np.pi * 40 * n), 256, win); a.plot(k, 20 * np.log10(A + 1e-6), color=ORANGE); a.set(title=f"{p} periods, " + ("Hann window" if win else "no window"), xlabel="periods in the record", xlim=(0, 70), ylim=(-100, 5))
ax[0].set_ylabel("amplitude, dB"); plt.show()
half = np.sin(2 * np.pi * 60.5 * n + 0.8); print(f"a peak just between two lines is too low by {100 * (1 - spectrum(half, 256)[1].max()):.0f}% with and {100 * (1 - spectrum(half, 256, False)[1].max()):.0f}% without the window")
''')
md(r"""
The small wave at 40 has a hundredth of the amplitude (−40 dB). Without a window it disappears behind the foot of the large one.

## 5. A line in the noise, and Parseval

$$\overline{x^2}=\frac1{N^2}\sum_k\lvert X_k\rvert^2=\int_0^{f_s/2}S(f)\,df,\qquad S(f_k)=\frac{2\,\lvert X_k\rvert^2}{f_sN}$$
""")
code(r'''
rng = np.random.default_rng(0); rate = 1000
for T in (0.5, 8, 128):
    t = np.arange(int(T * rate)) / rate; f, A = spectrum(0.2 * np.sin(2 * np.pi * 100 * t) + rng.normal(size=len(t)), rate, window=False); k = round(100 * T)
    print(f"{T:5} s: line at 100 Hz {A[k]:.3f}, mean of the noise lines {np.delete(A, [0, k]).mean():.3f}, by the formula {np.sqrt(np.pi / len(t)):.3f}")
y = rng.normal(size=8000); y -= y.mean(); X = np.fft.rfft(y); S = 2 * abs(X)**2 / (rate * len(y)); S[-1] /= 2                # the last line has no partner
print(f"mean square {np.mean(y**2):.4f}, area under S {S.sum() * rate / len(y):.4f};  S of white noise should be 2/fs = {2 / rate}, its mean is {S[1:-1].mean():.4f}")
''')
md(r"""
## 6. A bearing: the vibration

$$f_\text{outer}=\frac z2f_r\Big(1-\frac dD\cos\alpha\Big),\qquad f_\text{inner}=\frac z2f_r\Big(1+\frac dD\cos\alpha\Big)$$

The machine makes 2000 revolutions per minute. The bearing has 16 rollers.
""")
code(r'''
def rhythms(rpm=2000, z=16, d=0.331, D=2.815, angle=15.17):
    r, g = rpm / 60, d / D * np.cos(np.radians(angle)); return {"shaft": r, "cage": r / 2 * (1 - g), "roller turns": r * D / d / 2 * (1 - g**2), "pit on a roller": r * D / d * (1 - g**2), "outer race": z / 2 * r * (1 - g), "inner race": z / 2 * r * (1 + g)}

for part, f0 in rhythms().items(): print(f"{part:15s} {f0:6.1f} Hz")
fig, ax = plt.subplots(2, 1, figsize=(10, 5.5), sharex=True, sharey=True)
for a, y, name, c in ((ax[0], first, "first day", BLUE), (ax[1], late, "after 4.9 days", ORANGE)): f, A = spectrum(y, fs); a.plot(f, 1000 * A, color=c, lw=0.8); a.set(ylabel="amplitude, mV", title=name, xlim=(0, 7000))
ax[1].set_xlabel("frequency, Hz"); plt.show(); f, A = spectrum(late, fs)
print("highest lines after 4.9 days:", [(int(k), round(float(1000 * A[k]), 1)) for k in np.sort(np.argsort(A)[-8:])]); print(f"at 236 Hz only {1000 * A[236]:.1f} mV")
''')
md(r"""
The new lines are near 4500 Hz, not at 236 Hz. But many of them are 236 Hz apart. Each hit makes the metal ring.

## 7. The spectrum of the envelope
""")
code(r'''
def envelope(x, fs, lo, hi):
    "Size of the part of x between lo and hi Hz."
    Z = np.fft.fft(x - np.mean(x)); F = np.fft.fftfreq(len(x), d=1 / fs); Z[(F < lo) | (F > hi)] = 0                            # also takes out the negative frequencies
    return np.abs(np.fft.ifft(2 * Z))

fig, ax = plt.subplots(1, 2, figsize=(12, 3.8), width_ratios=[1, 1.4]); ms = np.arange(600) / fs * 1000; ax[0].plot(ms, late[:600], color=GRAY, lw=0.7); ax[0].plot(ms, envelope(late, fs, 3000, 6000)[:600], color=ORANGE); ax[0].set(xlabel="time, ms", ylabel="V")
for y, c, name in ((late, ORANGE, "after 4.9 days"), (first, BLUE, "first day")): f, A = spectrum(envelope(y, fs, 3000, 6000), fs); ax[1].plot(f[:800], 1000 * A[:800], color=c, lw=1, label=name)
for m in (1, 2, 3): ax[1].axvline(m * rhythms()["outer race"], color=RED, ls=":", lw=1)
ax[1].set(xlabel="frequency, Hz", ylabel="amplitude of the envelope, mV"); ax[1].legend(); plt.show()
for lo, hi in ((3000, 6000), (4000, 5000), (2000, 9000), (500, 1500)): f, A = spectrum(envelope(late, fs, lo, hi), fs); k = 5 + A[5:800].argmax(); print(f"band {lo}-{hi} Hz: highest line at {f[k]:.0f} Hz, {1000 * A[k]:.0f} mV")
''')
md(r"""
The envelope says **236 Hz: the outer race**. When the test was over, the outer race of this bearing was broken. The last band shows that the choice matters: where nothing rings, there is no rhythm.

## 8. An F-16: the response function of a wing

A shaker under the right wing pushes with a sum of waves from 2 to 15 Hz. The sum repeats after 8192 readings at 400 Hz, so all its waves fit into one round, and no window is needed. The file holds one round (the mean of eight) for seven sizes of the force.

$$H(f_k)=\frac{A_k}{F_k}$$
""")
code(r'''
f16 = np.load(find("f16-vibration.npz")); rate = float(f16["fs"]); force = f16["force"] * float(f16["force_unit"])              # 7 tests x 8192 readings, N
wing, tip = (f16[k] * float(f16["acceleration_unit"]) for k in ("wing", "payload"))                                        # m/s^2, wing beside the mount, load at the wing tip
N = force.shape[1]; f = np.fft.rfftfreq(N, 1 / rate); F, A, B = (2 / N * np.fft.rfft(x) for x in (force, wing, tip))           # no window, all waves fit
band = (f >= 2) & (f <= 15); H = A[:, band] / F[:, band]; g = f[band]; size = np.sqrt(np.mean(force**2, axis=1))
fig, ax = plt.subplots(1, 2, figsize=(13, 4))
for l, c in ((0, GRAY), (3, BLUE), (6, ORANGE)): ax[0].semilogy(g, abs(H[l]), color=c, lw=1.3, label=f"{size[l]:.0f} N"); ax[1].semilogy(f[1:1230], abs(B[l, 1:1230]), color=c, lw=0.6)
ax[0].set(xlabel="frequency, Hz", ylabel="|H|, m/s² per N"); ax[0].legend(title="RMS force"); ax[1].axvline(15, color=RED, ls=":"); ax[1].set(xlabel="frequency, Hz", ylabel="load at the wing tip, m/s²"); plt.show()
out = f > 15.3; twist = (g > 7) & (g < 7.6)
for l in range(7): k = np.flatnonzero(twist)[abs(H[l, twist]).argmax()]; print(f"{size[l]:5.1f} N: hill at {g[k]:.2f} Hz, {abs(H[l, k]):.3f} m/s² per N;  above 15 Hz: force {np.sqrt((abs(F[l, out])**2).sum() / 2):.2f} N, load {np.sqrt((abs(B[l, out])**2).sum() / 2):.3f} m/s²")
''')
md(r"""
With more force the hill gets lower and moves, and the load vibrates at frequencies where nothing pushes. A linear system can do neither. The load hangs in a rail with a little play.

**How sharp is the hill?** Close to one resonance the response function is

$$H(f)\approx\frac{-c\,f^2}{f_0^2-f^2+2i\zeta f_0f}+a+ib$$

with the damping ratio $\zeta$. A fit to the lines near the twist gives a better answer than the highest line, because the hill is hardly wider than the distance of the lines.
""")
code(r'''
from scipy.optimize import least_squares

def near(p, h, q, parts=False):
    "Difference between the lines h at the frequencies q and the best curve with f0 and zeta. c, a and b follow from linear least squares."
    M = np.stack([-q**2 / (p[0]**2 - q**2 + 2j * p[1] * p[0] * q), np.ones(len(q)), 1j * np.ones(len(q))], axis=1); R = np.vstack([M.real, M.imag]); y = np.r_[h.real, h.imag]
    c = np.linalg.lstsq(R, y, rcond=None)[0]; return (R @ c - y, M, c) if parts else R @ c - y

here = (g > 7) & (g < 7.7)
for l in (0, 1, 2, 6):
    fit = least_squares(near, [7.25, 0.005], args=(H[l, here], g[here])); r = near(fit.x, H[l, here], g[here], True)[0]
    print(f"{size[l]:5.1f} N: f0 = {fit.x[0]:.2f} Hz, damping ratio {100 * fit.x[1]:.1f}%, width {2 * fit.x[0] * fit.x[1]:.3f} Hz, lines {g[1] - g[0]:.3f} Hz apart, misfit {np.linalg.norm(r) / np.linalg.norm(H[l, here]):.0%}")
''')
md(r"""
The misfit of more than 10% says that the numbers are rough. Even the weakest test is not perfectly linear, and only one or two lines lie on the hill.

## 9. Extension: averages over blocks

$$\hat S(f_k)=\frac1K\sum_{j=1}^KS_j(f_k),\qquad\frac{\text{scatter}}S\approx\frac1{\sqrt K}$$
""")
code(r'''
y = rng.normal(size=20480)
for M in (20480, 2048, 256):
    f, S = signal.welch(y, fs, nperseg=M, noverlap=0); K = len(y) // M; print(f"{K:3d} blocks: lines {fs / M:4.0f} Hz apart, scatter / mean {S[2:-2].std() / S[2:-2].mean():.2f}, by the formula {1 / np.sqrt(K):.2f}")
for M, c in ((20480, GRAY), (2048, ORANGE), (256, BLUE)): f, S = signal.welch(late, fs, nperseg=M); plt.semilogy(f / 1000, S, color=c, lw=1, label=f"{fs / M:.0f} Hz apart")
plt.xlabel("frequency, kHz"); plt.ylabel("density, V²/Hz"); plt.ylim(1e-10, 1e-3); plt.legend(); plt.show()
''')
md(r"""
## 10. Exercises

1. In part 1, take $x=(5,1,-1,-1)$ by hand first. Then check. Why does the wave with two periods not get the factor 2?
2. In part 2, how short can the record be before the two waves become one peak? Try it with and without the window.
3. In part 3, keep every fifth reading. Where do the three lines go now? A true line stays, an alias moves.
4. In part 7, try all bands that are 1000 Hz wide from 0 to 10 kHz. In which ones is the outer race the highest line? Compare with the raw spectrum of both days.
5. In part 8, compare the seven tests between 2 and 4 Hz, where the airplane moves as a whole. Does the response function change there as much as at the twist? Why?
6. *Extension.* The kurtosis (mean fourth power over the squared mean square) is 3 for noise and larger for single strokes. Calculate it for the filtered vibration in every band. Does it find the band by itself?

## 11. Homework 10

A short one, because progress report 1 is due on Wednesday, March 24.

### Core tasks (about 1.5 hours)

1. **By hand (25 minutes).** `my_readings(SEED)` gives you four readings and their time step. Find all $X_k$, the mean, all amplitudes and their frequencies, and write the readings as a sum of waves. `my_system(SEED)` gives you the matrix of a system $\dot{\mathbf x}=\mathbf A\,\mathbf x$ from Wednesday’s class, with times in seconds. Find its eigenvalues, the time of one swing, and the factor by which the swing changes in one period. Does the system come back to rest? If yes, how long may an Euler step be? If no, is there an Euler step that makes it come back? Hand in a photo. Then check the first part with the programs above, and the second with `np.linalg.eigvals`.
2. **An unknown bearing.** `my_record(SEED)` gives you half a second of vibration of another bearing. It is of the same kind, with the same speed. One of its parts is damaged. Before you calculate: how far apart are your lines, and up to which frequency do they reach? Then draw the spectrum of the vibration, choose a band, and draw the spectrum of the envelope up to 800 Hz with the rhythms of all parts. Make a table of the eight highest **separate** peaks above 5 Hz (at least 5 Hz apart, because one peak covers two or three lines), and write beside each the nearest calculated rhythm, or the sum or difference of two rhythms that is nearest.
3. **Report.** Five sentences: which part is damaged, and which lines tell you so? How large is the difference to the calculated value? What could you say with more certainty if you had a record of this bearing from its first day?

Hint for task 2: the highest line need not be the rhythm itself. Look at the **distances** between the lines, and read practice problem 5 of the notes again.

### Extensions (choose one)

- **A.** The spectrum of one signal of your own project, with all three choices explained: sampling rate, record length, window. Show that a line you name is no alias.
- **B.** The velocity behind the cylinder (`cylinder-wake.npz`, see the notebook on dynamic mode decomposition) at one point over the time. Find the frequency of the vortices from its spectrum. How exact can it be with this record length?
- **C.** A tone that rises from 50 to 400 Hz in 4 s (`signal.chirp`). Why does its spectrum not tell the story? Draw a spectrogram (`signal.ShortTimeFFT`) with two block lengths. What do you win and lose?

**Checks before you submit:** the photo is readable; frequencies in Hz and amplitudes with a unit on every axis; the mean was taken out; the band and the reason for it are given; the rhythms are marked in the figure; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number
def my_readings(seed):
    "Four readings and the time step in s."
    g = np.random.default_rng(100_000 + seed)
    while True:
        x = g.integers(-5, 6, 4)
        if x.sum() and x[0] != x[2] and x[1] != x[3] and x[0] - x[1] + x[2] - x[3]: return x, float(g.choice([0.02, 0.05, 0.1, 0.25]))

def my_system(seed):
    "The matrix A in 1/s. Its eigenvalues are complex."
    g = np.random.default_rng(101_000 + seed)
    while True:
        A = g.integers(-6, 7, (2, 2)); s, d = np.trace(A), A[0, 0] * A[1, 1] - A[0, 1] * A[1, 0]; b2 = 4 * d - s**2
        if s and b2 > 0 and A[0, 0] != A[1, 1] and round(b2**0.5)**2 == b2 and 0.02 < np.exp(2 * np.pi * s / b2**0.5) < 50: return A

def my_record(seed):
    "Half a second of vibration of the unknown bearing, in V."
    k = int(np.random.default_rng(102_000 + seed).integers(0, 10241)); return data["unknown"][k:k + 10240] / 1000

x, dt = my_readings(SEED); print("readings:", x.tolist(), " every", dt, "s"); print("system: A =", my_system(SEED).tolist(), "1/s")
print("unknown bearing:", len(my_record(SEED)), "readings at", fs, "Hz")
''')
code(r"""
# Task 1
""")
code(r"""
# Task 2
""")
