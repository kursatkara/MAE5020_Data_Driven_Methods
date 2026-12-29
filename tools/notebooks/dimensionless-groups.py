md(r"""
# Units and dimensionless groups in Python

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/dimensionless-groups.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/match-the-model.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Units: a test that a program can do
2. Four spheres, one curve
3. Extension: groups from the null space
4. Extension: the same with the SVD
5. Model and flight
6. The groups of airfoil noise
7. Homework 1, part B
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. The data are the *Airfoil Self-Noise* set of T. F. Brooks, D. S. Pope and M. A. Marcolini ([UCI, doi 10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), CC BY 4.0), measured by NASA on NACA 0012 airfoils.
""")
code(r"""
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "sympy==@sympy@" "pandas==@pandas@" "matplotlib==@matplotlib@"
import os, urllib.request, urllib.error, zipfile
import numpy as np
import pandas as pd
import sympy as sp
import matplotlib.pyplot as plt
from scipy.linalg import null_space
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
## 1. Units: a test that a program can do

We describe a dimension by three exponents, of mass, length and time. Multiplying quantities adds the exponents.
""")
code(r"""
DIM = {"F": (1, 1, -2), "rho": (1, -3, 0), "U": (0, 1, -1), "D": (0, 1, 0), "mu": (1, -1, -1),   # M, L, T
       "nu": (0, 2, -1), "a": (0, 1, -1), "T": (1, 1, -2), "n": (0, 0, -1), "V": (0, 1, -1), "f": (0, 0, -1)}

def dimension(**powers):
    "Dimension of a product of powers, for example dimension(rho=1, U=2, D=2)."
    return tuple(sum(p * DIM[q][k] for q, p in powers.items()) for k in range(3))

print("rho U^2 D^2:", dimension(rho=1, U=2, D=2), "  force:", DIM["F"])
print("rho U D / mu:", dimension(rho=1, U=1, D=1, mu=-1), " no dimension")
assert dimension(rho=1, U=2, D=2) == DIM["F"]
""")
code(r"""
knot = 1852 / 3600                                    # m/s
for U in (120 * knot, 120):
    print(f"U = {U:6.1f} m/s   dynamic pressure {0.5 * 1.225 * U**2:6.0f} Pa")
""")
md(r"""
Both lines run without an error. Only the unit tells which one is right.

## 2. Four spheres, one curve

**Synthetic data.** The drag coefficient is the fit of Brown and Lawler (2003) to 480 measured values, for $\mathrm{Re}<2\times10^5$, and we add random errors of 3%:

$$C_D=\frac{24}{\mathrm{Re}}\left(1+0.150\,\mathrm{Re}^{0.681}\right)+\frac{0.407}{1+8710/\mathrm{Re}}$$
""")
code(r"""
def cd_sphere(Re):
    return 24 / Re * (1 + 0.150 * Re**0.681) + 0.407 / (1 + 8710 / Re)

rng = np.random.default_rng(0)
tests = []
for name, rho, mu, D, U0, U1 in [("air, 1 cm", 1.2, 1.8e-5, 0.01, 1, 20), ("air, 4 cm", 1.2, 1.8e-5, 0.04, 1, 30),
                                 ("air, 10 cm", 1.2, 1.8e-5, 0.10, 1, 25), ("water, 1 cm", 998, 1.0e-3, 0.01, 0.05, 2)]:
    U = np.geomspace(U0, U1, 10)
    F = cd_sphere(rho * U * D / mu) * 0.5 * rho * U**2 * np.pi * D**2 / 4 * np.exp(0.03 * rng.standard_normal(10))
    tests.append(pd.DataFrame({"name": name, "F": F, "rho": rho, "U": U, "D": D, "mu": mu}))
s = pd.concat(tests, ignore_index=True)
s["Re"] = s.rho * s.U * s.D / s.mu
s["CD"] = s.F / (0.5 * s.rho * s.U**2 * np.pi * s.D**2 / 4)

fig, (a1, a2) = plt.subplots(1, 2, figsize=(11, 4))
for (name, t), color in zip(s.groupby("name", sort=False), [BLUE, ORANGE, RED, "black"]):
    a1.loglog(t.U, t.F, "o-", color=color, label=name); a2.semilogx(t.Re, t.CD, "o", color=color)
Re = np.geomspace(400, 2e5, 200); a2.semilogx(Re, cd_sphere(Re), color=GRAY, zorder=0)
a1.set(xlabel="speed U (m/s)", ylabel="drag F (N)"); a2.set(xlabel="Reynolds number", ylabel="drag coefficient"); a1.legend(); plt.tight_layout(); plt.show()
""")
md(r"""
Can the data find the exponents without the units? We fit $\log(F/\rho)=b\log U+c\log D+p(\log\mathrm{Re})$ with a cubic polynomial $p$.
""")
code(r"""
x = np.log10(s.Re) - 3.9
A = np.column_stack([np.log(s.U), np.log(s.D), *(x**k for k in range(4))])
w, *_ = np.linalg.lstsq(A, np.log(s.F / s.rho), rcond=None)
print(f"b = {w[0]:.3f}, c = {w[1]:.3f}   (the units say 2 and 2)")
assert np.allclose(w[:2], 2, atol=0.1)
""")
md(r"""
The data find nearly 2 and 2. The units say exactly 2 and 2, and without any test.

## 3. Extension: groups from the null space

Parts 3 and 4 belong to the extension page of the notes. For the core, run the cells and read only the printed groups: they are the ones that you find by hand.

A product of powers $\prod_j q_j^{w_j}$ has no dimension exactly when $\mathbf A\boldsymbol w=\boldsymbol 0$. The number of groups is $k-r$, with $r=\operatorname{rank}\mathbf A$. SymPy calculates with fractions, so that the exponents can be read.
""")
code(r"""
def groups(*names):
    "Prints a basis of the dimensionless groups of the quantities."
    A = sp.Matrix([[DIM[q][k] for q in names] for k in range(3)])
    basis = A.nullspace()
    print(f"k = {len(names)} quantities, rank r = {A.rank()}, {len(basis)} groups")
    for w in basis:
        w = w * sp.ilcm(*[e.q for e in w])                    # whole numbers
        assert A * w == sp.zeros(3, 1)
        display(Math(r"\Pi=" + sp.latex(sp.Mul(*[sp.Symbol(q, positive=True)**e for q, e in zip(names, w)]))))
    return A

A = groups("rho", "U", "D", "F", "mu")
""")
code(r"""
_ = groups("rho", "n", "D", "T", "V")      # the thrust T of a propeller, n in 1/s
_ = groups("rho", "U", "D", "F", "mu", "a")   # the sphere at high speed: a is the speed of sound
""")
md(r"""
The order matters: the quantities at the front are used to remove the dimensions. Every basis is correct, but some are easier to interpret.

## 4. Extension: the same with the SVD

`null_space` of SciPy uses the SVD. It gives an orthonormal basis, which spans the same space but has no whole numbers. It is good for checks.
""")
code(r"""
An = np.array(A, dtype=float)
N = null_space(An)
print(N.round(3), "\nA N =", np.abs(An @ N).max().round(15))
w = np.array([1, 1, 1, 0, -1.])                                # the Reynolds number, in the order rho, U, D, F, mu
assert np.allclose(N @ (N.T @ w), w)                          # it lies in the null space
""")
md(r"""
**Free of units by construction.** Let us change the units of mass, length and time by any factors. All logarithms of the quantities move by $\mathbf A^{\mathsf T}\boldsymbol s$, but the groups do not.
""")
code(r"""
q = np.log(s[["rho", "U", "D", "F", "mu"]].to_numpy())
shift = np.random.default_rng(1).normal(size=3) @ An          # new units
assert np.allclose((q + shift) @ N, q @ N)
print("largest change of the quantities:", np.abs(shift).max().round(2), "  of the groups:", np.abs(shift @ N).max().round(12))
""")
md(r"""
## 5. Model and flight

An airliner at 11 km and Mach 0.8, chord 7 m, and a model of 3% of its size at the same Mach number. We use an ideal gas and Sutherland's law.
""")
code(r"""
R, gamma = 287.05, 1.4
mu = lambda T: 1.458e-6 * T**1.5 / (T + 110.4)

def flow(M, chord, p, T):
    "Reynolds number and dynamic pressure (Pa) for the static state p (Pa), T (K)."
    rho, U = p / (R * T), M * np.sqrt(gamma * R * T)
    return rho * U * chord / mu(T), 0.5 * rho * U**2

flight, _ = flow(0.8, 7, 22632, 216.65)
print(f"flight: Re = {flight / 1e6:.1f} million")
for p, T in [(1, 300), (5, 300), (1, 110), (3, 110)]:
    Re, qd = flow(0.8, 0.21, p * 1e5, T)
    print(f"model at {p} bar, {T} K: {100 * Re / flight:5.1f}% of the Reynolds number, dynamic pressure {qd / 1e3:4.0f} kPa")
""")
md(r"""
Pressure raises the Reynolds number and the load on the model. Cold gas raises the Reynolds number without more load.

## 6. The groups of airfoil noise

We take $\nu=1.5\times10^{-5}$ m²/s and $a=340$ m/s. The values of the thickness, which were calculated, fit best with $\nu=1.45\times10^{-5}$ m²/s.
""")
code(r"""
df = pd.read_csv(find("airfoil_self_noise.dat"), sep=r"\s+", header=None, names=["f_Hz", "alpha_deg", "chord_m", "speed_m_s", "delta_m", "level_dB"])
nu, sound = 1.5e-5, 340.0
df["St"], df["Re"], df["M"], df["dc"] = df.f_Hz * df.delta_m / df.speed_m_s, df.speed_m_s * df.chord_m / nu, df.speed_m_s / sound, df.delta_m / df.chord_m

peak = df[df.alpha_deg == 0].sort_values("level_dB").groupby(["speed_m_s", "chord_m"]).tail(1).sort_values("chord_m")
fig, axes = plt.subplots(1, 2, figsize=(11, 4))
for U, color in [(31.7, BLUE), (71.3, RED)]:
    t = peak[peak.speed_m_s == U]
    axes[0].loglog(100 * t.chord_m, t.f_Hz, "o-", color=color, label=f"{U} m/s"); axes[1].loglog(100 * t.chord_m, t.St, "o-", color=color)
    print(f"{U} m/s: peak frequencies a factor {t.f_Hz.max() / t.f_Hz.min():.2f} apart, Strouhal numbers {t.St.max() / t.St.min():.2f}")
axes[0].set(xlabel="chord (cm)", ylabel="peak frequency (Hz)"); axes[1].set(xlabel="chord (cm)", ylabel="peak Strouhal number", ylim=(0.01, 0.2)); axes[0].legend()
plt.tight_layout(); plt.show()
""")
md(r"""
At the low speed one group explains the peaks. At the high speed it does not.

**What groups cannot do.** The logarithms of $\mathrm{St},\mathrm{Re},M,\delta^*/c$ are sums of those of $f,c,U,\delta^*$. A least-squares fit with all quadratic terms has the same error in both forms. The fit uses the 64 training tests of the first notebook, since the sealed tests stay closed until week 9:
""")
code(r"""
test = df.groupby(["alpha_deg", "chord_m", "speed_m_s", "delta_m"]).ngroup()
part = pd.read_csv(find("airfoil_noise_split.csv"))["part"].to_numpy()[test]
known = df[part == "training"]

def fit_error(columns):
    Z = np.column_stack([np.log(known[c]) if c != "alpha_deg" else known[c] for c in columns])
    Z = (Z - Z.mean(axis=0)) / Z.std(axis=0)
    k = Z.shape[1]
    A = np.column_stack([np.ones(len(Z)), Z, *(Z[:, i] * Z[:, j] for i in range(k) for j in range(i, k))])
    r = known.level_dB - A @ np.linalg.lstsq(A, known.level_dB, rcond=None)[0]
    return np.sqrt(np.mean(r**2))

raw, grouped = fit_error(["f_Hz", "chord_m", "speed_m_s", "delta_m", "alpha_deg"]), fit_error(["St", "Re", "M", "dc", "alpha_deg"])
print(f"{len(known)} rows; error of the fit: {raw:.3f} dB with the quantities, {grouped:.3f} dB with the groups")
assert np.isclose(raw, grouped)
for left_out in ["Re", "M", "dc"]:
    print(f"without {left_out:2s}: {fit_error([c for c in ['St', 'Re', 'M', 'dc', 'alpha_deg'] if c != left_out]):.3f} dB")
""")
md(r"""
Only the last lines can teach us something: which group can be left out, and at what cost? These are errors on the data of the fit itself. The fair test, with whole tests held out, follows in week 3.

## 7. Homework 1, part B

**Core**

0. **In the playground.** Solve the challenge of [Match the Model](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/match-the-model.html#challenge). Write one sentence that says which change you made and what it costs.

1. **By hand, then by code.** The drag $F$ of a flat plate depends on its length $L$, width $W$, the density, the viscosity and the speed. Find the groups on paper. Then add `L` and `W` to `DIM` and check each group with `dimension`.
2. **A forgotten quantity.** Leave the viscosity out of the sphere problem. How many groups remain, and what does the result say about the drag coefficient? For which range of the plot in part 2 is this nearly true?

**Extension**

3. **Another basis.** Find the exponents that turn the two groups of the sphere into $F/(\mu UD)$. Plot this group against $\mathrm{Re}$ for the synthetic data.
4. **Your own problem.** List the quantities of a problem from your research with their dimensions, and find the groups. Which one could you leave out?
5. **Units against data.** Search for $b$ and $c$ in part 2 by least squares with errors of 30% instead of 3%, for 200 random starts of the generator. How much do they scatter? What do the units give you that the data cannot?

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it.
""")
