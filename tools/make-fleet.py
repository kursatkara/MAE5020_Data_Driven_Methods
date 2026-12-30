"""Compares ways to predict the remaining life of a turbofan and writes src/shared/fleet.js and notebooks/data/turbofan-fd001.npz.

    python tools/make-fleet.py <folder with train_FD001.txt, test_FD001.txt, RUL_FD001.txt> <folder for results> <job> [<job> ...]

Jobs: simple:<seed>, net:<name>:<seed> (plain, rnn, gru, conv, transformer, shuffled = a transformer without positions; seeds 0 to 4), leak:<k> (0 to 3), event:<net>:<length>:<seed>
(rnn, gru, attention), write. A network takes up to a minute on one processor core. Tested with PyTorch 2.16.0 and scikit-learn 1.9.
Data: NASA, C-MAPSS turbofan engine degradation, set FD001, https://data.nasa.gov/dataset/cmapss-jet-engine-simulated-data. sha256 sums: train_FD001.txt 963b5e22825b34d8b21c69e1aeb4af3e647050eb672ee8834ba4b5d91d2de0f8,
test_FD001.txt 3cda7109ce17bafb5443f2ac926cfcf88154b941b8c4cf95eb55d1ddd6f52851, RUL_FD001.txt a19c8ec94931949d0485bdc35118206e9c81c4547b422efb9cf86f4ceddbceca.
In each seed 80 of the 100 training engines are for the fit and 20 to choose the epoch or the sharpness. The 100 test engines give the errors, at their last flight.
"""
import json, os, sys
import numpy as np, torch
import torch.nn as nn
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, KFold, cross_val_predict

torch.set_num_threads(1)
DATA, OUT, JOBS = sys.argv[1], sys.argv[2], sys.argv[3:]
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
NAMES = "T2 T24 T30 T50 P2 P15 P30 Nf Nc epr Ps30 phi NRf NRc BPR farB htBleed Nf_dmd PCNfR_dmd W31 W32".split()
L, CAP = 30, 125
train, test, left = (np.loadtxt(os.path.join(DATA, n + "_FD001.txt")) for n in ("train", "test", "RUL"))
USE = [k for k in range(21) if len(np.unique(train[:, 5 + k])) > 2]                       # 14 sensors that change
mean, std = train[:, 5:][:, USE].mean(0), train[:, 5:][:, USE].std(0)
split = lambda T: [(T[T[:, 0] == u][:, 5:][:, USE] - mean) / std for u in range(1, 101)]
fleet, new = split(train), split(test); truth = np.minimum(left, CAP)
rms = lambda a, b: float(np.sqrt(np.mean((np.asarray(a) - b) ** 2)))
slope = np.arange(L) - (L - 1) / 2
two = lambda w: np.r_[w.mean(0), slope @ w / (slope @ slope) * L]                        # mean and change over the window, for each sensor


def windows(ids, f=lambda w: w, cap=CAP):
    "f of every window of L flights, and how many flights were left after it"
    return np.array([f(fleet[i][t - L + 1:t + 1]) for i in ids for t in range(L - 1, len(fleet[i]))]), np.array([min(len(fleet[i]) - 1 - t, cap) for i in ids for t in range(L - 1, len(fleet[i]))], float)


def axis(E):
    "first principal component, more = more wear"
    c = np.linalg.svd(np.vstack(E) - np.vstack(E).mean(0), full_matrices=False)[2][0]; return c * np.sign(c[NAMES_USED.index("T50")])


NAMES_USED = [NAMES[k] for k in USE]
part = lambda seed: np.split(np.random.default_rng(seed).permutation(100), [80])


def attend(Q, K, v, sharp):
    d = ((Q**2).sum(1)[:, None] + (K**2).sum(1) - 2 * Q @ K.T) / K.shape[1]; a = np.exp(-sharp * (d - d.min(1, keepdims=True))); return a @ v / a.sum(1)


def simple(seed):
    A, V = part(seed); out = {}
    for name, f, m in (("last", lambda w: w[-1], Ridge(1)), ("linear", two, Ridge(1)), ("forest", two, RandomForestRegressor(200, min_samples_leaf=5, random_state=seed))):
        X, y = windows(A, f); m.fit(X, y); p = np.clip(m.predict(np.array([f(e[-L:]) for e in new])), 0, CAP); out[name] = {"test": rms(p, truth), "p": np.round(p, 1).tolist()}
    c = axis([fleet[i] for i in A]); K, v = windows(A, lambda w: w @ c); KV, yV = windows(V, lambda w: w @ c); j = np.random.default_rng(1).choice(len(KV), 800, replace=False)
    b = min((2, 5, 10, 20, 50, 100), key=lambda b: rms(attend(KV[j], K, v, b), yV[j])); p = attend(np.array([e[-L:] @ c for e in new]), K, v, b); out["fleet"] = {"test": rms(p, truth), "sharp": b}
    return out


class Recurrent(nn.Module):
    def __init__(s, kind, n=14, h=32): super().__init__(); s.net = getattr(nn, kind)(n, h, batch_first=True); s.out = nn.Linear(h, 1)
    def forward(s, x): return s.out(s.net(x)[0][:, -1])[:, 0]


class Transformer(nn.Module):
    def __init__(s, d=16, heads=2, places=True):
        super().__init__(); s.into = nn.Linear(14, d); s.place = nn.Parameter(torch.randn(L, d) * 0.02) if places else None
        s.block = nn.TransformerEncoder(nn.TransformerEncoderLayer(d, heads, 2 * d, 0.3, "gelu", batch_first=True, norm_first=True), 1, enable_nested_tensor=False); s.out = nn.Linear(d, 1)
    def forward(s, x): z = s.into(x); return s.out(s.block(z if s.place is None else z + s.place).mean(1))[:, 0]


class Conv(nn.Module):
    def __init__(s, c=32): super().__init__(); s.net = nn.Sequential(nn.Conv1d(14, c, 5, padding=2), nn.ReLU(), nn.Conv1d(c, c, 5, padding=2), nn.ReLU(), nn.Flatten(), nn.Linear(c * L, 1))
    def forward(s, x): return s.net(x.transpose(1, 2))[:, 0]


class Plain(nn.Module):
    def __init__(s, h=32): super().__init__(); s.net = nn.Sequential(nn.Flatten(), nn.Linear(14 * L, h), nn.ReLU(), nn.Linear(h, 1))
    def forward(s, x): return s.net(x)[:, 0]


NETS = {"plain": Plain, "rnn": lambda: Recurrent("RNN"), "gru": lambda: Recurrent("GRU"), "conv": Conv, "transformer": Transformer, "shuffled": lambda: Transformer(places=False)}


def net(name, seed):
    A, V = part(seed); torch.manual_seed(seed); ten = lambda a: torch.tensor(a, dtype=torch.float32); (X, y), (XV, yV) = windows(A), windows(V); X, y, XV = ten(X), ten(y) / CAP, ten(XV); Z = ten(np.array([e[-L:] for e in new]))
    n = NETS[name](); epochs, steps = 20 if name == "plain" else 10, len(X) // 64; opt = torch.optim.AdamW(n.parameters(), 1e-3, weight_decay=1e-3); plan = torch.optim.lr_scheduler.OneCycleLR(opt, 3e-3, total_steps=epochs * steps); best = (1e9, None)
    for _ in range(epochs):
        n.train(); q = torch.randperm(len(X))
        for i in range(steps): b = q[64 * i:64 * i + 64]; loss = ((n(X[b]) - y[b]) ** 2).mean(); opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(n.parameters(), 1); opt.step(); plan.step()
        n.eval()
        with torch.no_grad(): e = rms(n(XV).numpy() * CAP, yV); best = min(best, (e, np.clip(n(Z).numpy() * CAP, 0, CAP)), key=lambda t: t[0])
    return {"test": rms(best[1], truth), "val": best[0], "weights": sum(p.numel() for p in n.parameters()), "p": np.round(best[1].astype(float), 1).tolist()}


def leak(k):
    "windows held out at random, and whole engines held out: mean or mean and change, life up to 125 or up to the end"
    f = two if k % 2 else (lambda w: w.mean(0)); X, y = windows(range(100), f, CAP if k < 2 else 999); g = np.concatenate([[i] * (len(e) - L + 1) for i, e in enumerate(fleet)]); m = RandomForestRegressor(100, random_state=0)
    return {"random": rms(cross_val_predict(m, X, y, cv=KFold(5, shuffle=True, random_state=0)), y), "engines": rms(cross_val_predict(m, X, y, cv=GroupKFold(5), groups=g), y)}


class Ask(nn.Module):
    "One question to all times, without any order."
    def __init__(s, d=8, h=32): super().__init__(); s.key = nn.Linear(2, d); s.ask = nn.Parameter(torch.randn(d)); s.value = nn.Linear(2, h); s.out = nn.Linear(h, 1); s.d = d
    def forward(s, x): a = (s.key(x) @ s.ask / s.d**0.5).softmax(1); return s.out((a[..., None] * s.value(x)).sum(1))[:, 0]


def event(name, T, seed):
    "The reading at the moment of an event, somewhere in a record of T steps. Error of the answer in standard deviations of the readings."
    torch.manual_seed(seed); n = Ask() if name == "attention" else Recurrent(name.upper(), 2); opt = torch.optim.Adam(n.parameters(), 3e-3)
    def draw(m): x, k, i = torch.randn(m, T), torch.zeros(m, T), torch.randint(0, T, (m,)); k[torch.arange(m), i] = 1; return torch.stack([x, k], -1), x[torch.arange(m), i]
    for _ in range(3000): x, y = draw(64); loss = ((n(x) - y) ** 2).mean(); opt.zero_grad(); loss.backward(); nn.utils.clip_grad_norm_(n.parameters(), 1); opt.step()
    with torch.no_grad(): x, y = draw(2000); return {"error": float(((n(x) - y) ** 2).mean() ** 0.5), "weights": sum(p.numel() for p in n.parameters())}


def job(j):
    k, *a = j.split(":"); r = {"simple": lambda: simple(int(a[0])), "net": lambda: net(a[0], int(a[1])), "leak": lambda: leak(int(a[0])), "event": lambda: event(a[0], int(a[1]), int(a[2]))}[k]()
    json.dump(r, open(os.path.join(OUT, j.replace(":", "-") + ".json"), "w")); print(j, {q: v for q, v in r.items() if q != "p"} if k != "simple" else {q: round(v["test"], 2) for q, v in r.items()}, flush=True)


def write():
    get = lambda j: json.load(open(os.path.join(OUT, j + ".json"))); r = lambda l, d=2: [round(float(v), d) for v in l]; S = [get(f"simple-{s}") for s in range(5)]; N = {n: [get(f"net-{n}-{s}") for s in range(5)] for n in NETS}
    res = {k: r(s[k]["test"] for s in S) for k in ("last", "linear", "forest", "fleet")}; res.update({n: r(q["test"] for q in l) for n, l in N.items()})
    out = {"rms": res, "sharp": [s["fleet"]["sharp"] for s in S], "weights": {n: l[0]["weights"] for n, l in N.items()}, "leak": [r((q["random"], q["engines"])) for q in map(get, (f"leak-{k}" for k in range(4)))], "p": {"forest": r(S[0]["forest"]["p"], 0), "transformer": r(N["transformer"][0]["p"], 0)},
           "event": {"T": [10, 30, 100], **{n: [r((get(f"event-{n}-{T}-{s}")["error"] for s in range(3)), 3) for T in (10, 30, 100)] for n in ("rnn", "gru", "attention")}, "weights": {n: get(f"event-{n}-10-0")["weights"] for n in ("rnn", "gru", "attention")}}}
    P = {k: np.array([q["p"] for q in l]) for k, l in [("linear", [s["linear"] for s in S]), ("forest", [s["forest"] for s in S]), *N.items()]}; end = truth < 50; e2 = {k: (p - truth) ** 2 for k, p in P.items()}; out["near"] = {k: r((v[:, end].mean(1) ** 0.5), 1) for k, v in e2.items()}
    draw = np.random.default_rng(0).integers(0, 100, (4000, 100)); root = lambda k, m=None: np.sqrt((e2[k].mean(0)[draw] * (1 if m is None else m[draw])).sum(1) / (100 if m is None else m[draw].sum(1)))      # the same engines for both models
    out["gap"] = {k: [r(np.percentile(root(k, m) - root("forest", m), [2.5, 97.5]), 1) for m in (None, end)] for k in ("gru", "transformer", "plain")}
    c = axis(fleet); m = np.vstack(fleet).mean(0) @ c; ABC = "ABCDEFGHIJKLMNOPQRSTUVWXYZabcdefghijklmnopqrstuvwxyz0123456789+/"; pack = lambda e: "".join(ABC[q >> 6] + ABC[q & 63] for q in np.clip(np.round((e @ c - m) * 100 + 2048), 0, 4095).astype(int))
    head = """/* The wear of 100 turbofan engines until they failed, and of 100 others that stopped earlier. Used by the section on sequences and its playground. Needs nothing.
   Simulated by NASA with C-MAPSS, set FD001: A. Saxena and K. Goebel, https://data.nasa.gov/dataset/cmapss-jet-engine-simulated-data. Written by tools/make-fleet.py. Credits: THIRD-PARTY.md.
     FLEET.engines    one Float64Array for each engine: the wear after each flight = first principal component of 14 sensors, each divided by its standard deviation
     FLEET.test       the same for the test engines, FLEET.left = flights that these had left
     FLEET.axis       the weights of the 14 sensors, FLEET.sensors their names
     FLEET.results    errors in flights on the test engines (life counted up to 125): rms = five trainings each; p = predictions of the first one; leak = forests on the mean, or the mean and
                      the change of 30 flights, [windows held out at random, whole engines held out], first two up to 125, last two up to the end; event = finding a reading in a record;
                      near = like rms, only the 30 test engines with fewer than 50 flights left; gap = 95% range of the error minus that of the forest, from 4000 draws of test engines with
                      replacement, [all engines, those with fewer than 50 flights left] */
"""
    js = head + "const FLEET = (() => {\n  const ABC = '" + ABC + "', read = s => Float64Array.from({ length: s.length / 2 }, (_, i) => (ABC.indexOf(s[2 * i]) * 64 + ABC.indexOf(s[2 * i + 1]) - 2048) / 100);\n"
    js += "  const E = " + json.dumps([pack(e) for e in fleet], separators=(",", ":")) + ",\n    N = " + json.dumps([pack(e) for e in new], separators=(",", ":")) + ";\n"
    js += f"  return {{ engines: E.map(read), test: N.map(read), left: {json.dumps(left.astype(int).tolist())}, sensors: {json.dumps(NAMES_USED)}, axis: {json.dumps(r(c, 4))},\n    results: {json.dumps(out, separators=(',', ':'))} }};\n}})();\nif (typeof module !== 'undefined') module.exports = FLEET;\n"
    open(os.path.join(HERE, "src/shared/fleet.js"), "w").write(js)
    cols = [0, 1] + [5 + k for k in USE]; np.savez_compressed(os.path.join(HERE, "notebooks/data/turbofan-fd001.npz"), train=train[:, cols].astype(np.float32), test=test[:, cols].astype(np.float32), left=left.astype(np.int16), columns=np.array(["engine", "flight"] + NAMES_USED))
    print(json.dumps({k: v for k, v in out.items() if k != "p"}, indent=1), len(js))


for j in JOBS: write() if j == "write" else job(j)
