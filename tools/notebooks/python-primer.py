md(r"""
# Python and NumPy in Colab

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [the module](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/start/python-primer.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Cells and variables
2. Lists and arrays
3. A table
4. Rows by a question
5. Functions and loops
6. A plot
7. The same table with names: pandas
8. Exercises with tests
9. If you know MATLAB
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
# !pip install -q "numpy==@numpy@" "pandas==@pandas@" "matplotlib==@matplotlib@"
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
## 7. The same table with names: pandas

The class notebooks read tables with **pandas**. A pandas table, a `DataFrame`, has names in place of column numbers.
""")
code(r"""
import pandas as pd

names = ["f_Hz", "alpha_deg", "chord_m", "speed_m_s", "delta_m", "level_dB"]
df = pd.DataFrame(D, columns=names)          # from the array; pd.read_csv reads a file directly
print(df.head(3))                            # the first three rows
print(df["speed_m_s"].max())                 # one column, by its name
print(len(df[df["speed_m_s"] > 50]))         # rows by a question, as before
print(df["level_dB"].to_numpy()[:3])         # back to an array
""")
md(r"""
`df[:, 3]` does not work here and gives an `InvalidIndexError`. Use the name, or go back to an array with `.to_numpy()`.

**One number for each group.** `groupby` makes one small table for each value of a column and does the same with all of them. It replaces the loop of part 5:
""")
code(r"""
print(df.groupby("chord_m").size())                          # number of rows for each chord
print(df.groupby("chord_m")["level_dB"].mean().round(1))     # mean level for each chord
""")
md(r"""
## 8. Exercises with tests

Replace each `...` by your code. Write the first version yourself, without an AI tool. Run the next cell once, and then each exercise. It tells you at once whether the answer is right.
""")
code(r"""
def check(answer, right, slips=()):
    "Compares an answer with the right one, and names some usual slips."
    if answer is Ellipsis:
        print("still open"); return
    try:
        same = lambda a, b: np.shape(a) == np.shape(b) and np.allclose(np.asarray(a, float), np.asarray(b, float), rtol=1e-3)
        if same(answer, right): print("right"); return
        for wrong, hint in slips:
            if same(answer, wrong): print("not yet:", hint); return
        print(f"not yet: the shape is {np.shape(answer)}, and it should be {np.shape(right)}" if np.shape(answer) != np.shape(right) else "not yet: the shape is right, the value is not")
    except Exception as e:
        print(f"not yet: {type(e).__name__}: {e}")
""")
code(r"""
# 1. The chord (third column) in centimeters, for all rows
chord_cm = ...
check(chord_cm, 100 * D[:, 2], [(100 * D[:, 3], "this is column 4. Python counts from 0"), (D[:, 2], "this is still in meters"), (100 * D[2], "this is a row. Write D[:, 2]")])
""")
code(r"""
# 2. The number of rows with an angle of attack of exactly 0
zero_angle = ...
check(zero_angle, np.count_nonzero(D[:, 1] == 0), [(D[:, 1] == 0, "this is True or False for each row. Add .sum()"), (np.count_nonzero(D[:, 1]), "these are the rows where the angle is not 0")])
""")
code(r"""
# 3. The largest level in the table, in dB
loudest = ...
check(loudest, D[:, 5].max(), [(D.max(), "this is the largest number of the whole table. Choose the column first"), (D.max(axis=0), "this is one number for each column. Choose the last one")])
""")
code(r"""
# 4. The frequency of the row with the largest level (hint: np.argmax)
f_loudest = ...
check(f_loudest, D[D[:, 5].argmax(), 0], [(D[:, 5].argmax(), "this is the number of the row. Use it to look up the frequency"), (D[:, 0].max(), "this is the largest frequency of the table, not that of the loudest row")])
""")
code(r"""
# 5. A function: dynamic pressure in Pa, from the speed in knots and the density in kg/m^3 (1 knot = 1852 m per hour)
def dynamic_pressure(knots, rho=1.225):
    return ...

try:
    check(dynamic_pressure(120), 2334.4, [(8820, "the speed is still in knots"), (4668.8, "a factor of 1/2 is missing")])
except Exception as e:
    print(f"not yet: {type(e).__name__}: {e}. A power is written ** in Python, not ^")
""")
code(r"""
# 6. With pandas: the mean level for each speed (four numbers)
level_by_speed = ...
check(level_by_speed, df.groupby("speed_m_s")["level_dB"].mean(), [(df.groupby("speed_m_s").size(), "these are the numbers of rows"), (df.groupby("chord_m")["level_dB"].mean(), "these are the means for each chord")])
""")
md(r"""
<details><summary><b>One possible solution</b>, after you have tried</summary>

```python
chord_cm = 100 * D[:, 2]
zero_angle = (D[:, 1] == 0).sum()
loudest = D[:, 5].max()
f_loudest = D[np.argmax(D[:, 5]), 0]
def dynamic_pressure(knots, rho=1.225):
    return 0.5 * rho * (knots * 1852 / 3600)**2
level_by_speed = df.groupby("speed_m_s")["level_dB"].mean()
```

</details>

## 9. If you know MATLAB

| MATLAB | Python |
|---|---|
| `A(1, 3)` | `A[0, 2]` |
| `A(:, end)` | `A[:, -1]` |
| `x(2:4)` | `x[1:4]` |
| `x.^2`, `x.*y` | `x**2`, `x * y` |
| `A*B` | `A @ B` |
| `mean(A, 1)` | `A.mean(axis=0)` |
| `size(A)` | `A.shape` |
| `% comment` | `# comment` |
| `end` closes a loop | the indentation ends |
""")
