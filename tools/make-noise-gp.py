#!/usr/bin/env python3
"""Writes src/shared/noise-gp.js: a Gaussian process with five inputs and unknown noise for the airfoil noise. python3 tools/make-noise-gp.py
It needs scikit-learn and some ten seconds. The 21 sealed tests are not used. tools/numbers/gaussian-processes.js calculates the errors and the
likelihood again in JavaScript, from the lengths alone."""
import hashlib
import json
import pathlib

import numpy as np
from sklearn.gaussian_process import GaussianProcessRegressor
from sklearn.gaussian_process.kernels import RBF, ConstantKernel, Matern, WhiteKernel

ROOT = pathlib.Path(__file__).resolve().parent.parent
D = np.loadtxt(ROOT / "notebooks/data/airfoil_self_noise.dat")
test = np.unique(D[:, 1:5], axis=0, return_inverse=True)[1].ravel()
part = np.loadtxt(ROOT / "notebooks/data/airfoil_noise_split.csv", str, delimiter=",", skiprows=1)[test, -1]
X = np.column_stack([np.log10(D[:, 0]), D[:, 1:4], np.log10(D[:, 4])]); y = D[:, 5]


def study(known, held, matern=False):
    m, s, m0, sy = X[known].mean(0), X[known].std(0), y[known].mean(), y[known].std()
    kernel = ConstantKernel(4, (0.1, 1e3)) * (Matern(np.ones(5), (0.05, 100), nu=1.5) if matern else RBF(np.ones(5), (0.05, 100))) + WhiteKernel(0.05, (1e-5, 2))
    gp = GaussianProcessRegressor(kernel, n_restarts_optimizer=2, random_state=0).fit((X[known] - m) / s, (y[known] - m0) / sy)
    k = gp.kernel_; p = [float(f"{v:.4g}") for v in (*k.k1.k2.length_scale, np.sqrt(k.k1.k1.constant_value) * sy, np.sqrt(k.k2.noise_level) * sy)]
    # the prediction with the rounded numbers, which are the ones on the page
    r2 = lambda A, B: (((A[:, None] - B[None]) / np.array(p[:5]))**2).sum(-1)
    cov = lambda A, B: p[5]**2 * ((1 + np.sqrt(3 * r2(A, B))) * np.exp(-np.sqrt(3 * r2(A, B))) if matern else np.exp(-0.5 * r2(A, B)))
    Z, T = (X[known] - m) / s, (X[held] - m) / s
    L = np.linalg.cholesky(cov(Z, Z) + p[6]**2 * np.eye(len(Z))); q = np.linalg.solve(L, cov(Z, T))
    mean, sd = m0 + q.T @ np.linalg.solve(L, y[known] - m0), np.sqrt(p[5]**2 - (q**2).sum(0) + p[6]**2)
    e = y[held] - mean
    out = {"l": p[:5], "s": p[5], "sigma": p[6], "scale": [float(f"{v:.4g}") for v in s], "known": int(known.sum()), "held": int(held.sum()),
           "lnp": round(float(-0.5 * np.sum(np.linalg.solve(L, y[known] - m0)**2) - np.log(np.diag(L)).sum() - len(Z) / 2 * np.log(2 * np.pi)), 2),
           "rmse": round(float(np.sqrt(np.mean(e**2))), 3), "base": round(float(np.sqrt(np.mean((y[held] - m0)**2))), 3),
           "inside": int((np.abs(e) < 2 * sd).sum()), "curve": int((np.abs(e) < 2 * np.sqrt(sd**2 - p[6]**2)).sum()), "wide": round(float(np.sqrt(np.mean((e / sd)**2))), 3)}
    return out, mean, sd


tests, mean, sd = study(part == "training", part == "tuning")
open_ = np.flatnonzero(part != "sealed"); fourth = np.zeros(len(y), bool); fourth[open_[3::4]] = True
matern = study(part == "training", part == "tuning", True)[0]
rows = study((part != "sealed") & ~fourth, fourth)[0]
shown, at = [], np.flatnonzero(part == "tuning")
for t in ((1.5, 0.3048, 71.3), (5.3, 0.2286, 39.6)):
    j = [i for i, r in enumerate(at) if tuple(D[r, 1:4]) == t]
    shown.append({"a": t[0], "c": t[1], "U": t[2], "pts": [[float(D[at[i], 0]), float(D[at[i], 5]), round(float(mean[i]), 2), round(float(sd[i]), 2)] for i in j]})
text = f"""/* A Gaussian process for the airfoil noise with five inputs, log f, angle, chord, speed and log thickness, each scaled with the known rows. Written by
   tools/make-noise-gp.py with scikit-learn. l = length of each input in scaled units, s = size and sigma = noise in dB, scale = standard deviation of each
   input. tests: known = the 64 training tests, held = the 21 tuning tests. matern: the same as tests with the Matérn covariance for nu = 3/2. lnp = logarithm of the likelihood. rows: every fourth row of these 85 tests is held out. inside = rows within two
   standard deviations of a new measurement, curve = the same without the noise, wide = root mean square of error / standard deviation.
   shown: two tuning tests, each point [f, measured level, estimate, standard deviation of a new measurement]. The sealed tests are not used. */
const NOISEGP = {json.dumps({"tests": tests, "rows": rows, "matern": matern, "shown": shown})};
if (typeof module !== 'undefined') module.exports = NOISEGP;
"""
(ROOT / "src/shared/noise-gp.js").write_text(text + "// sealed " + hashlib.sha256(text.encode()).hexdigest()[:16] + "\n", encoding="utf-8")
print(tests); print(matern); print(rows)
