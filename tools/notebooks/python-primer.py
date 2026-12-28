md(r"""
# Python and NumPy in Colab

**MAE 5020** · [the module](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/start/python-primer.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Cells and variables
2. Lists and arrays
3. A table
4. Rows by a question
5. Functions and loops
6. A plot
7. Exercises with tests
""")
md(r"""
Choose **File, Save a copy in Drive** first. Run each cell with **Shift and Enter**, from top to bottom. Before each cell, guess what it prints.

## 1. Cells and variables
""")
code(r"""
speed = 31.7          # m/s
chord = 0.3048        # m
print(speed * chord)
print(f"in inches the chord is {chord / 0.0254:.1f}")
""")
md(r"""
Change `chord` to 0.1524 and run only the cell above. Then run it again after a restart of the session. A variable keeps its value until its cell runs again or the session ends.

## 2. Lists and arrays
""")
code(r"""
# !pip install -q "numpy==@numpy@" "matplotlib==@matplotlib@"
import os, urllib.request, urllib.error, zipfile
import numpy as np
import matplotlib.pyplot as plt

chords = [0.0254, 0.1524, 0.3048]     # a list
print(chords + chords)                # joins the lists
c = np.array(chords)                  # an array
print(c + c)                          # adds the numbers
print(c / 0.0254, "inches")
print("first", c[0], " last", c[-1], " first two", c[0:2], " shape", c.shape)
""")
code(r"""
v = c[0:2]            # a view: the same memory
v[0] = 99
print("after a change of the view:", c)
c = np.array(chords)
v = c[0:2].copy()     # a copy: its own memory
v[0] = 99
print("after a change of the copy:", c)
""")
md(r"""
## 3. A table

The data are the *Airfoil Self-Noise* set of T. F. Brooks, D. S. Pope and M. A. Marcolini ([UCI, doi 10.24432/C5VW2C](https://doi.org/10.24432/C5VW2C), CC BY 4.0), measured by NASA on NACA 0012 airfoils. The columns are frequency (Hz), angle of attack (degrees), chord (m), speed (m/s), displacement thickness (m) and scaled level (dB).
""")
code(r"""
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

D = np.loadtxt(find("airfoil_self_noise.dat"))
print(D.shape)                        # rows, columns
print(D[0])                           # the first row
print(D[0:3, 5])                      # the levels in the first three rows
print("means of the columns:", D.mean(axis=0).round(3))
""")
md(r"""
## 4. Rows by a question
""")
code(r"""
speed = D[:, 3]                       # the column of the speed, all rows
fast = speed > 50                     # True or False for each row
print(fast[:5], fast.sum(), "rows are fast")
print(f"mean level: {D[fast, 5].mean():.1f} dB above 50 m/s, {D[~fast, 5].mean():.1f} dB below")
one = (D[:, 1] == 0) & (D[:, 2] == 0.3048) & (D[:, 3] == 71.3)
print("rows of one test:", one.sum())
""")
md(r"""
Note the brackets around each comparison, and `&` in place of `and`.

## 5. Functions and loops
""")
code(r"""
def reynolds(speed, length, nu=1.5e-5):
    "Reynolds number. speed in m/s, length in m, nu in m^2/s."
    return speed * length / nu

print(f"{reynolds(31.7, 0.3048):.3g}")
Re = reynolds(D[:, 3], D[:, 2])       # one call for all rows
print(Re.shape, f"from {Re.min():.2g} to {Re.max():.2g}")

for chord in np.unique(D[:, 2]):      # one step for each chord
    rows = D[:, 2] == chord
    print(f"{chord:.4f} m: {rows.sum()} rows")
""")
md(r"""
## 6. A plot
""")
code(r"""
fig, ax = plt.subplots(figsize=(7.5, 4))
ax.semilogx(D[one, 0], D[one, 5], "o-", color="#1f5fae", label="chord 30.5 cm, 71.3 m/s, zero angle")
ax.set(xlabel="frequency (Hz)", ylabel="scaled level (dB)")
ax.grid(alpha=0.3); ax.legend()
plt.show()
""")
md(r"""
## 7. Exercises with tests

Replace each `...` by your code. Write the first version yourself, without an AI tool. Then run the cell below the exercises. It tells you which answers are right.
""")
code(r"""
# 1. The third column (chord) in centimeters, for all rows
chord_cm = ...

# 2. The number of rows with an angle of attack of exactly 0
zero_angle = ...

# 3. The largest level in the table, in dB
loudest = ...

# 4. The frequency of the row with the largest level (hint: np.argmax)
f_loudest = ...

# 5. A function: dynamic pressure in Pa, from the speed in knots and the density in kg/m^3 (1 knot = 1852 m per hour)
def dynamic_pressure(knots, rho=1.225):
    return ...
""")
code(r"""
def check(name, answer, test):
    "Says whether an exercise is open, right or not right yet."
    if answer is Ellipsis:
        print(f"{name}: open"); return
    try:
        print(f"{name}: {'right' if test(answer) else 'not right yet'}")
    except Exception as e:
        print(f"{name}: not right yet ({type(e).__name__}: {e})")

row = D[D[:, 5].argsort()[-1]]
check("1", chord_cm, lambda a: np.shape(a) == (1503,) and np.isclose(np.sum(a), 100 * D[:, 2].sum()))
check("2", zero_angle, lambda a: a == len(D) - np.count_nonzero(D[:, 1]))
check("3", loudest, lambda a: np.isclose(a, row[5]))
check("4", f_loudest, lambda a: np.isclose(a, row[0]))
check("5", dynamic_pressure(120), lambda a: abs(a - 2334) < 1)
""")
