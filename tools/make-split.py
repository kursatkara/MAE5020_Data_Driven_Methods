#!/usr/bin/env python3
"""Writes notebooks/data/airfoil_noise_split.csv: the part of each of the 106 tests of the airfoil noise. python3 tools/make-split.py

The notebook of week 1 makes the same division. Every later page, notebook and homework reads this file, so that the sealed tests stay sealed
until week 9. tools/check-split.js watches over it. Do not make the file again with other numbers during a term."""
import pathlib
import numpy as np

DATA = pathlib.Path(__file__).resolve().parent.parent / "notebooks" / "data"
table = np.loadtxt(DATA / "airfoil_self_noise.dat")
tests, test = np.unique(table[:, 1:5], axis=0, return_inverse=True)       # sorted by angle, chord, speed, thickness
order = np.random.default_rng(0).permutation(len(tests))
part = np.full(len(tests), "training", dtype=object)
part[order[:21]], part[order[21:42]] = "sealed", "tuning"
rows = np.bincount(test.ravel())
with open(DATA / "airfoil_noise_split.csv", "w", newline="\n") as f:
    f.write("test,alpha_deg,chord_m,speed_m_s,delta_m,rows,part\n")
    for i, t in enumerate(tests):
        f.write(f"{i},{t[0]:g},{t[1]:g},{t[2]:g},{t[3]:.9g},{rows[i]},{part[i]}\n")
print({k: (int(sum(part == k)), int(rows[part == k].sum())) for k in ("training", "tuning", "sealed")})
