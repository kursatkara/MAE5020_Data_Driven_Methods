#!/usr/bin/env python3
"""Writes src/shared/classics.js and notebooks/data/bearings.csv: the data behind the examples from other fields (section on the SVD).

    python3 -I tools/make-classics.py bearings.csv ovariancancer_obs.csv ovariancancer_grp.csv jupiter.jpg

The first file: https://raw.githubusercontent.com/jeffprosise/Machine-Learning/refs/heads/master/Data/bearings.csv
The other three: https://github.com/kursatkara/MAE_5020_S24/tree/master/Data
Of the patients only ten scores each are kept, of the photo only its singular values."""
import csv
import json
import pathlib
import sys
from datetime import datetime

import numpy as np
from PIL import Image

ROOT = pathlib.Path(__file__).resolve().parent.parent
bearings, obs, groups, photo = sys.argv[1:5]

rows = list(csv.reader(open(bearings)))[1:]
times = [datetime.fromisoformat(r[0]) for r in rows]
B = np.array([[float(q) for q in r[1:]] for r in rows])
days = np.array([(t - times[0]).total_seconds() / 86400 for t in times])
with open(ROOT / "notebooks/data/bearings.csv", "w") as f:
    f.write("time,bearing_1,bearing_2,bearing_3,bearing_4\n")
    for t, r in zip(times, B):
        f.write(f"{t.isoformat(sep=' ')}," + ",".join(f"{q:.5f}" for q in r) + "\n")

X = np.loadtxt(obs, delimiter=",")
sick = np.array([line.strip() == "Cancer" for line in open(groups)])
Z = X - X.mean(axis=0)
U, s, _ = np.linalg.svd(Z, full_matrices=False)
S = U[:, :10] * s[:10]
S *= np.sign(S[sick].mean(axis=0) - S[~sick].mean(axis=0))


def left_out(k):
    """Share of patients that a linear rule on k scores puts into the right group, each patient left out of the whole fit once."""
    right = 0
    for i in range(len(X)):
        m = np.arange(len(X)) != i
        mu = X[m].mean(axis=0)
        w, v = np.linalg.eigh((X[m] - mu) @ (X[m] - mu).T)
        D = (X[m] - mu).T @ (v[:, ::-1][:, :k] / np.sqrt(w[::-1][:k]))
        A = np.column_stack([np.ones(m.sum()), (X[m] - mu) @ D])
        c = np.linalg.lstsq(A, 2.0 * sick[m] - 1, rcond=None)[0]
        right += ((c[0] + (X[i] - mu) @ D @ c[1:]) > 0) == sick[i]
    return right


J = np.asarray(Image.open(photo), float).mean(axis=2)
sj = np.linalg.svd(J, compute_uv=False)
size = np.sqrt(np.sum(sj**2))


def sketch(r, q, seed, extra=10):
    """Error of the randomized SVD, relative to the size of the photo: r terms, q rounds of the power iteration."""
    Q = np.linalg.qr(J @ np.random.default_rng(seed).standard_normal((J.shape[1], r + extra)))[0]
    for _ in range(q):
        Q = np.linalg.qr(J @ np.linalg.qr(J.T @ Q)[0])[0]
    c = np.linalg.svd(Q.T @ J, compute_uv=False)[:r]
    return np.sqrt(size**2 - np.sum(c**2)) / size           # the r terms are a projection of the photo


ranks = [10, 20, 50, 100, 200]
errors = [[round(float(np.median([sketch(r, q, seed) for seed in range(9)])), 5) for r in ranks] for q in (0, 1, 2)]
js = lambda a: json.dumps(a, separators=(",", ":"))
right = {k: int(left_out(k)) for k in (1, 3, 10)}
(ROOT / "src/shared/classics.js").write_text(f"""/* Three classic data sets, written by tools/make-classics.py. Credits: THIRD-PARTY.md.
   bearings: mean size of the vibration of four bearings on one shaft, in units of 0.00001 as in the file, every ten minutes; days: time since the first reading.
   cancer: scores of {len(X)} patients on the first ten principal components of {X.shape[1]} intensities, in units of 0.001; sick: 1 for cancer; total: sum of all squares
   without the mean; right: patients put into the right group by a linear rule on k scores, each one left out of the fit once.
   jupiter: size of the gray photograph and its {len(sj)} singular values; errors: of the randomized SVD with the ranks and 0, 1, 2 power iterations, medians of 9. */
const CLASSIC = {{
  bearings: {js(np.rint(1e5 * B).astype(int).tolist())}.map(r => r.map(v => v / 1e5)),
  days: {js([round(float(d), 4) for d in days])},
  cancer: {{ values: {X.shape[1]}, total: {np.sum(Z**2):.4f}, sick: {js(sick.astype(int).tolist())}, right: {js(right)},
    scores: {js(np.rint(1e3 * S).astype(int).tolist())}.map(r => r.map(v => v / 1e3)) }},
  jupiter: {{ m: {J.shape[0]}, n: {J.shape[1]}, ranks: {js(ranks)}, errors: {js(errors)}, s: {js([float(f'{q:.6g}') for q in sj])} }}
}};
if (typeof module !== 'undefined') module.exports = CLASSIC;
""")
print(len(B), "readings,", len(X), "patients, right:", right, ", photo", J.shape, errors)
