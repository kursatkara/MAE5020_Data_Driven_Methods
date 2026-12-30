md(r"""
# Sequences, attention and transformers in PyTorch

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/sequences-and-attention.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/how-many-flights-left.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. Attention by hand
2. A hundred engines, until they fail
3. Windows, and how a test can lie
4. What a sequence model must beat
5. A memory that fades
6. Attention over the fleet
7. A gated network and a transformer
8. Who wins?
9. Where does the transformer look?
10. The cost of a late forecast
11. Extension: a forecast, and a pretrained model
12. Exercises
13. **Homework 14**

Data: turbofan engines simulated by NASA with C-MAPSS, set FD001. A. Saxena, K. Goebel, D. Simon and N. Eklund, "Damage propagation modeling for aircraft engine run-to-failure simulation", PHM 2008, and the [page of the data](https://data.nasa.gov/dataset/cmapss-jet-engine-simulated-data). We keep the 14 sensors that change.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. On a processor the notebook runs in about five minutes. With a GPU (Runtime, Change runtime type, T4 GPU) the networks train faster.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "matplotlib==@matplotlib@" "scikit-learn==@scikit-learn@" "torch==@torch@"
import os, time, urllib.request
import numpy as np
import matplotlib.pyplot as plt
import torch
from torch import nn
from sklearn.ensemble import RandomForestRegressor
from sklearn.linear_model import Ridge
from sklearn.model_selection import GroupKFold, KFold, cross_val_predict

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GREEN, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#1d7a4f", "#7d8894"
device = "cuda" if torch.cuda.is_available() else "cpu"; print("running on", device)

def find(name, url="https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/"):
    "Path of a data file: beside the notebook, or downloaded once."
    for place in ("data/", "notebooks/data/", ""):
        if os.path.exists(place + name): return place + name
    return urllib.request.urlretrieve(url + name, name)[0]
''')
md(r"""
## 1. Attention by hand

One query $\boldsymbol q$, and a key $\boldsymbol k_j$ and a value $v_j$ for each of $n$ steps:

$$a_j=\frac{e^{\,\boldsymbol q\cdot\boldsymbol k_j/\sqrt d}}{\sum_m e^{\,\boldsymbol q\cdot\boldsymbol k_m/\sqrt d}},\qquad y=\sum_{j=1}^{n}a_j\,v_j$$
""")
code(r'''
def softmax(z): e = np.exp(z - z.max(-1, keepdims=True)); return e / e.sum(-1, keepdims=True)

def attention(Q, K, V):
    a = softmax(Q @ K.T / np.sqrt(K.shape[1])); return a @ V, a

q, K, v = np.array([[1, 2.]]), np.array([[1, 2], [2, 1], [0, 1.]]), np.array([[40], [20], [100.]])
y, a = attention(q, K, v); print("weights", a.round(2), " answer", y.round(1))

# the same with PyTorch
T = lambda x: torch.tensor(np.asarray(x), dtype=torch.float32)
print("PyTorch", nn.functional.scaled_dot_product_attention(T(q)[None], T(K)[None], T(v)[None]).numpy().round(1))

# self-attention: every step asks all steps. Shuffle the steps: what happens to the mean of the outputs?
rng = np.random.default_rng(0); X = rng.normal(size=(30, 8)); W = rng.normal(size=(3, 8, 8)); own = lambda X: attention(X @ W[0], X @ W[1], X @ W[2])[0]
print("mean of the outputs is the same after a shuffle:", np.allclose(own(X).mean(0), own(X[rng.permutation(30)]).mean(0)))
''')
md(r"""
## 2. A hundred engines, until they fail

`train` holds 100 engines from their first recorded flight to the failure. `test` holds 100 others that stop earlier, and `left` tells how many flights each of these had left. One row for each flight: engine, flight, 14 sensors.
""")
code(r'''
data = np.load(find("turbofan-fd001.npz")); train, test, left = data["train"], data["test"], data["left"].astype(float); names = data["columns"][2:].tolist()
print("train", train.shape, " test", test.shape, " sensors", names)
mean, std = train[:, 2:].mean(0), train[:, 2:].std(0)                       # from the training engines only
engines = lambda T: [((T[T[:, 0] == e, 2:] - mean) / std).astype(float) for e in np.unique(T[:, 0])]
fleet, new = engines(train), engines(test); life = np.array([len(e) for e in fleet]); print(f"lives from {life.min()} to {life.max()} flights, median {np.median(life):.0f}")

axis = np.linalg.svd(np.vstack(fleet) - np.vstack(fleet).mean(0), full_matrices=False)[2][0]; axis *= np.sign(axis[names.index("T50")])      # first principal component: more = more wear
fig, ax = plt.subplots(1, 2, figsize=(13, 4))
for e in fleet: ax[0].plot(np.arange(len(e)) - len(e), e @ axis, color=GRAY, lw=0.5, alpha=0.5)
ax[0].set_xlabel("flights before the failure"); ax[0].set_ylabel("wear"); ax[1].barh(names, axis, color=BLUE); ax[1].set_xlabel("weight of the sensor in the wear"); plt.show()
''')
md(r"""
## 3. Windows, and how a test can lie

Each window of 30 flights is one example. Its answer is the number of flights left after it, counted only up to 125, because a new engine shows no wear.

**Before you run the second cell, guess:** a forest on the mean of each sensor is tested once with windows held out at random, and once with whole engines held out. How far apart are the two errors?
""")
code(r'''
L, CAP = 30, 125
def windows(ids, cap=CAP):
    "All windows of the engines ids, the flights left after each, and the engine of each"
    X = [np.lib.stride_tricks.sliding_window_view(fleet[i], L, axis=0).transpose(0, 2, 1) for i in ids]
    return np.concatenate(X), np.concatenate([np.minimum(np.arange(len(x))[::-1], cap) for x in X]).astype(float), np.concatenate([np.full(len(x), i) for i, x in zip(ids, X)])

rms = lambda a, b: float(np.sqrt(np.mean((np.asarray(a) - b) ** 2)))
X, y, who = windows(range(100)); print(X.shape, "windows, flights, sensors;", f"{np.mean(y == CAP):.0%} of the answers are 125")
''')
code(r'''
f = RandomForestRegressor(40, n_jobs=-1, random_state=0); mean_only = X.mean(1)
for cap in (125, 999):
    z = windows(range(100), cap)[1]; a = rms(cross_val_predict(f, mean_only, z, cv=KFold(5, shuffle=True, random_state=0)), z); b = rms(cross_val_predict(f, mean_only, z, cv=GroupKFold(5), groups=who), z)
    print(f"life up to {cap}: windows at random {a:.1f} flights, whole engines {b:.1f} flights")
''')
md(r"""
Two neighboring windows share 29 of 30 flights. In the first test the forest recognizes the engine. From here on, whole engines are held out: 80 engines train, 20 choose the settings, and the 100 test engines are looked at in the end.

## 4. What a sequence model must beat

How worn is the engine, and how fast does it get worse? For each sensor the mean over the window and the slope of a straight line, $s=\sum\tau x_\tau/\sum\tau^2$, with $\tau$ counted from the middle.
""")
code(r'''
who_all = np.random.default_rng(0).permutation(100); A, V = who_all[:80], who_all[80:]
(XA, yA, _), (XV, yV, _) = windows(A), windows(V); XT, yT = np.array([e[-L:] for e in new]), np.minimum(left, CAP)          # one window for each test engine, its last one
tau = np.arange(L) - (L - 1) / 2; two = lambda X: np.hstack([X.mean(1), np.einsum("t,ntk->nk", tau, X) / (tau @ tau) * L])
print("example 1 by hand: slope", np.dot([-2, -1, 0, 1, 2], [2.0, 2.2, 2.1, 2.5, 2.7]) / 10)

table, forecast = {}, {}
def report(name, pv, pt, count=""):
    pv, pt = np.clip(pv, 0, CAP), np.clip(pt, 0, CAP); table[name], forecast[name] = (rms(pv, yV), rms(pt, yT), count), pt; print(f"{name:34} validation {table[name][0]:5.1f}   test {table[name][1]:5.1f} flights   {count}")

for name, g, m in (("linear, last flight", lambda X: X[:, -1], Ridge(1)), ("linear, mean and slope", two, Ridge(1)), ("forest, mean and slope", two, RandomForestRegressor(200, min_samples_leaf=5, n_jobs=-1, random_state=0))):
    m.fit(g(XA), yA); report(name, m.predict(g(XV)), m.predict(g(XT)))
''')
md(r"""
## 5. A memory that fades

The simplest recurrent network has one number as its state, $h_t=a\,h_{t-1}+(1-a)\,x_t$. A reading that is $n$ steps old has the weight $(1-a)\,a^n$, and its gradient has the same factor $a^n$. PyTorch confirms it.

Then a test for memory: a record holds random readings and one flag. What was the reading at the flag?
""")
code(r'''
x = torch.tensor([1., 1, 0, 0, 0] + [0.] * 16, requires_grad=True); h = torch.zeros(())
for r in x: h = 0.8 * h + 0.2 * r
h.backward(); print("weight of a reading that is 20 steps old:", round(float(x.grad[0]), 5), " by hand:", round(0.2 * 0.8**20, 5))

class Recurrent(nn.Module):
    def __init__(self, kind="GRU", n=14, h=32): super().__init__(); self.net = getattr(nn, kind)(n, h, batch_first=True); self.out = nn.Linear(h, 1)
    def forward(self, x): return self.out(self.net(x)[0][:, -1])[:, 0]

class Ask(nn.Module):
    "One learned question to all steps, without any order."
    def __init__(self, n=2, d=8, h=32): super().__init__(); self.key, self.value, self.ask, self.out, self.d = nn.Linear(n, d), nn.Linear(n, h), nn.Parameter(torch.randn(d)), nn.Linear(h, 1), d
    def forward(self, x): a = (self.key(x) @ self.ask / self.d**0.5).softmax(1); return self.out((a[..., None] * self.value(x)).sum(1))[:, 0]

def event(net, T=60, steps=1200):
    opt = torch.optim.Adam(net.parameters(), 3e-3)
    def draw(m): x, k, i = torch.randn(m, T), torch.zeros(m, T), torch.randint(0, T, (m,)); k[torch.arange(m), i] = 1; return torch.stack([x, k], -1), x[torch.arange(m), i]
    for _ in range(steps): xb, yb = draw(64); opt.zero_grad(); ((net(xb) - yb) ** 2).mean().backward(); nn.utils.clip_grad_norm_(net.parameters(), 1); opt.step()
    with torch.no_grad(): xb, yb = draw(2000); return float(((net(xb) - yb) ** 2).mean() ** 0.5)

weights = lambda net: sum(p.numel() for p in net.parameters())
for name, net in (("recurrent", Recurrent("RNN", 2)), ("gated (GRU)", Recurrent("GRU", 2)), ("attention", Ask())): torch.manual_seed(0); print(f"{name:12} error {event(net):.2f} (the answer 0 has 1.00), {weights(net)} weights")
''')
md(r"""
## 6. Attention over the fleet

No training: the query is the wear of an engine over its last 30 flights, the keys are all windows of the old engines, the values the flights that were left.

$$D_j=\frac1L\sum_i(q_i-k_{ji})^2,\qquad a_j\propto e^{-\beta D_j},\qquad\hat y=\sum_ja_j\,y_j$$

Only the sharpness $\beta$ is chosen, on the 20 validation engines.
""")
code(r'''
KA, KV, KT = XA @ axis, XV @ axis, XT @ axis; some = np.random.default_rng(1).choice(len(KV), 800, replace=False)
def look(Q, beta): D = ((Q**2).sum(1)[:, None] + (KA**2).sum(1) - 2 * Q @ KA.T) / L; a = softmax(-beta * D); return a @ yA, a

errors = {b: rms(look(KV[some], b)[0], yV[some]) for b in (0, 1, 2, 5, 10, 20, 50, 100, 500)}; best = min(errors, key=errors.get); print({b: round(e, 1) for b, e in errors.items()}, " best:", best)
report("attention over the fleet", look(KV, best)[0], look(KT, best)[0], "no training")

one = 23; p, a = look(KT[one:one + 1], best); order = np.argsort(yA); part = np.cumsum(a[0][order]); lo, hi = yA[order][np.searchsorted(part, [0.1, 0.9])]
plt.hist(yA, bins=np.arange(0, 131, 5), weights=a[0], color=BLUE); plt.axvline(p[0], color=ORANGE, lw=3, label=f"estimate {p[0]:.0f}"); plt.axvline(yT[one], color="k", ls="--", label=f"truth {yT[one]:.0f}")
plt.xlabel("flights left after the old window"); plt.ylabel("weight"); plt.title(f"test engine {one + 1}: 80% of the weight from {lo:.0f} to {hi:.0f}"); plt.legend(); plt.show()
''')
md(r"""
## 7. A gated network and a transformer

The transformer has one block with two heads. `place` is what tells it the order of the flights. The training loop is that of week 7, with the 20 validation engines to choose the epoch.
""")
code(r'''
class Transformer(nn.Module):
    def __init__(self, sensors=14, L=30, d=16, heads=2, order=True):
        super().__init__()
        self.into = nn.Linear(sensors, d)
        self.place = nn.Parameter(0.02 * torch.randn(L, d)) if order else 0.0
        self.block = nn.TransformerEncoderLayer(d, heads, 2 * d, dropout=0.3, activation="gelu", batch_first=True, norm_first=True)
        self.out = nn.Linear(d, 1)

    def forward(self, x):                                                   # (windows, flights, sensors)
        z = self.block(self.into(x) + self.place)
        return self.out(z.mean(1))[:, 0]                                    # mean over the flights

print("transformer:", weights(Transformer()), "weights;  by hand:", 15 * 16 + 30 * 16 + 4 * 17 * 16 + 17 * 32 + 33 * 16 + 2 * 2 * 16 + 17)
plain = lambda: nn.Sequential(nn.Flatten(), nn.Linear(30 * 14, 32), nn.ReLU(), nn.Dropout(0.2), nn.Linear(32, 1), nn.Flatten(0))

def fit(make, X, y, XV, yV, epochs=10, batch=64, rate=3e-3, seed=0, quiet=False):
    "Trains a network and returns the one of the best epoch."
    ten = lambda a: torch.tensor(a, dtype=torch.float32, device=device); torch.manual_seed(seed); net = make().to(device); X, y, XV = ten(X), ten(y) / CAP, ten(XV); steps = len(X) // batch; start = time.time()
    opt = torch.optim.AdamW(net.parameters(), 1e-3, weight_decay=1e-3); plan = torch.optim.lr_scheduler.OneCycleLR(opt, rate, total_steps=epochs * steps); best = (np.inf, None)
    for _ in range(epochs):
        net.train(); q = torch.randperm(len(X), device=device)
        for i in range(steps): b = q[batch * i:batch * i + batch]; opt.zero_grad(); ((net(X[b]) - y[b]) ** 2).mean().backward(); nn.utils.clip_grad_norm_(net.parameters(), 1); opt.step(); plan.step()
        e = rms(predict(net, XV), yV)
        if e < best[0]: best = (e, {k: v.clone() for k, v in net.state_dict().items()})
    net.load_state_dict(best[1])
    if not quiet: print(f"{time.time() - start:3.0f} s, ", end="")
    return net

def predict(net, X):
    net.eval(); X = X if torch.is_tensor(X) else torch.tensor(X, dtype=torch.float32, device=device)
    with torch.no_grad(): return np.clip(torch.cat([net(b) for b in X.split(2000)]).cpu().numpy() * CAP, 0, CAP)

nets = {}
for name, make in (("plain network", plain), ("GRU", Recurrent)): nets[name] = fit(make, XA, yA, XV, yV); report(name, predict(nets[name], XV), predict(nets[name], XT), f"{weights(nets[name])} weights")
''')
code(r'''
for name, make in (("transformer", Transformer), ("transformer without positions", lambda: Transformer(order=False))): nets[name] = fit(make, XA, yA, XV, yV); report(name, predict(nets[name], XV), predict(nets[name], XT), f"{weights(nets[name])} weights")
''')
md(r"""
## 8. Who wins?

One run is one sample: another seed moves the networks by about a flight. The page of the course shows five trainings of each.
""")
code(r'''
rank = sorted(table, key=lambda k: table[k][1]); fig, ax = plt.subplots(1, 3, figsize=(15, 4.2), gridspec_kw={"width_ratios": [1.5, 1, 1]})
ax[0].barh(rank[::-1], [table[k][1] for k in rank[::-1]], color=[ORANGE if "slope" in k or "last" in k else BLUE for k in rank[::-1]]); ax[0].set_xlabel("RMS error on the test engines, flights")
for a, k in zip(ax[1:], ("forest, mean and slope", "transformer")): a.plot([0, 125], [0, 125], color=GRAY); a.plot(yT, forecast[k], "o", ms=5, color=BLUE); a.set_title(k); a.set_xlabel("true flights left"); a.set_ylabel("predicted")
plt.tight_layout(); plt.show()
near, draw = yT < 50, np.random.default_rng(0).integers(0, 100, (4000, 100)); e2 = {k: (forecast[k] - yT) ** 2 for k in ("GRU", "forest, mean and slope")}
gap = np.sqrt(e2["GRU"][draw].mean(1)) - np.sqrt(e2["forest, mean and slope"][draw].mean(1)); print("error of the GRU minus error of the forest, 95% of 4000 draws of the test engines:", np.percentile(gap, [2.5, 97.5]).round(1))
print("only engines with fewer than 50 flights left:", {k: round(rms(forecast[k][near], yT[near]), 1) for k in rank[:5]})
''')
md(r"""
Over all engines a forest on two features that we understand is the one to beat. The records are few, the fault is always the same, and mean and slope hold most of what matters. For the engines near their end, where it counts, the GRU is often better by a flight. But these are only 30 engines, too few to be sure.

## 9. Where does the transformer look?

The weights of attention can be read. Row $i$ shows from which flights flight $i$ takes its information. Be careful with the story: large weights are not a proof that a flight **caused** the answer.
""")
code(r'''
net = nets["transformer"]; fig, ax = plt.subplots(1, 3, figsize=(14, 4))
with torch.no_grad(): z = net.block.norm1(net.into(torch.tensor(XT[one:one + 1], dtype=torch.float32, device=device)) + net.place); a = net.block.self_attn(z, z, z, average_attn_weights=False)[1][0].cpu().numpy()
for h in (0, 1): im = ax[h].imshow(a[h], cmap="Oranges", origin="lower"); ax[h].set_title(f"head {h + 1}"); ax[h].set_xlabel("looks at flight"); ax[h].set_ylabel("flight"); ax[h].grid(False); plt.colorbar(im, ax=ax[h], shrink=0.8)
ax[2].plot(a.mean(1).T); ax[2].set_xlabel("flight in the window"); ax[2].set_ylabel("weight, mean over the rows"); ax[2].legend(["head 1", "head 2"]); plt.tight_layout(); plt.show(); print("each row adds up to", a.sum(-1).round(3).min(), "to", a.sum(-1).round(3).max())
''')
md(r"""
## 10. The cost of a late forecast

A forecast that is too late can cost an engine. The prediction challenge of 2008 used, with $e=\hat y-y$,

$$c(e)=\begin{cases}e^{-e/13}-1,&e<0\\e^{\,e/10}-1,&e\ge0\end{cases}$$

The cheapest answer to an unequal cost is not a better model, but a **margin** subtracted from each forecast. It is chosen on the validation engines.
""")
code(r'''
cost = lambda p, y: float(np.mean(np.where(p < y, np.exp(-(p - y) / 13), np.exp((p - y) / 10)) - 1)); print("example 5:", round(cost(np.array([30.]), np.array([20.])), 2), round(cost(np.array([10.]), np.array([20.])), 2))
pv, pt = predict(net, XV), forecast["transformer"]; m = np.arange(0, 21); cv = [cost(pv - k, yV) for k in m]; best_m = m[np.argmin(cv)]
print(f"margin chosen on the validation engines: {best_m} flights;  cost on the test engines {cost(pt, yT):.1f} without, {cost(pt - best_m, yT):.1f} with;  RMS error {rms(pt, yT):.1f} and {rms(pt - best_m, yT):.1f}")
''')
md(r"""
## 11. Extension: a forecast, and a pretrained model

Another use of a sequence model: continue the record itself. The first two rivals cost nothing: “the same as now”, and a linear model on the last 30 readings. Here we forecast the wear 10 flights ahead.
""")
code(r'''
ahead = 10; pair = lambda ids: tuple(np.concatenate(p) for p in zip(*[(np.lib.stride_tricks.sliding_window_view(w, L)[:-ahead], np.convolve(w, np.ones(5) / 5, "valid")[L + ahead - 5:]) for w in (fleet[i] @ axis for i in ids)]))
(Xa, ya), (Xv, yv) = pair(A), pair(V); lin = Ridge(1).fit(Xa, ya); print("the same as now", round(rms(Xv[:, -1], yv), 2), "  mean of the last 5", round(rms(Xv[:, -5:].mean(1), yv), 2), "  linear on 30 flights", round(rms(lin.predict(Xv), yv), 2))
''')
md(r"""
A model that was trained on many other records needs no training here. Chronos-2 has 120 million weights and an open license, and it runs on a GPU of Colab. Remove the comment signs if you want to try it, and compare it with the line above. Look up the current form of the call on [its page](https://huggingface.co/amazon/chronos-2) first, because such packages change often.
""")
code(r'''
# !pip install -q chronos-forecasting
# from chronos import Chronos2Pipeline
# model = Chronos2Pipeline.from_pretrained("amazon/chronos-2", device_map=device)
# take = np.random.default_rng(0).choice(len(Xv), 200, replace=False)
# quantiles, means = model.predict_quantiles([torch.tensor(w, dtype=torch.float32) for w in Xv[take]], prediction_length=ahead, quantile_levels=[0.1, 0.5, 0.9])
# print("Chronos-2", rms([m.reshape(-1)[-1].item() for m in means], yv[take]), "  linear", rms(lin.predict(Xv[take]), yv[take]))
''')
md(r"""
## 12. Exercises

1. In part 1, multiply the query by 10 and by 0. What happens to the weights? Which of the two could an optimizer still improve?
2. In part 3, hold out every fifth flight number in place of every fifth window. Is this test honest?
3. In part 4, use windows of 10 flights in place of 30. Which model loses most?
4. In part 5, let the record have 200 steps. Which networks still find the event? What does the attention lose if the question is “the reading **two steps before** the flag”?
5. In part 6, take all 14 sensors in place of the wear for the distance. Why does it not get better?
6. In part 7, reverse the order of the flights in the test windows. Which models notice, and what do they say?
7. *Extension.* Give the transformer a mask, so that each flight sees only earlier ones (`src_mask=nn.Transformer.generate_square_subsequent_mask(30)`), and use the last output in place of the mean. Does the error change?
""")
md(r"""
## 13. Homework 14: a sequence model against a simple one

**Due Friday, April 23, 5:00 PM.** About 100 minutes.

Your airline has only 60 old engines, and only 8 of the 14 sensors were recorded. Both depend on your number. You have to say how many flights each of the 100 engines in service has left, and whether a sequence model is worth it.

`mine()` gives you the records of your 60 engines, each until its failure (a list of arrays, flights × 8 sensors), the last known 30 flights of the 100 engines in service, and the names of your sensors. `answer(p)` compares your 100 forecasts with the truth. **Use it only for the final table.**

**Core tasks**

1. *(15 min)* Plot two of your sensors over the flights before the failure, for five engines. Then cut windows of 30 flights with the life counted up to 125, and hold out 15 whole engines for validation. Scale with the training engines only. Check with one line of code that no engine is on both sides.
2. *(20 min)* A linear model or a forest on features that you choose yourself. Say in one sentence each why you chose them. Which error does it have on your 15 engines?
3. *(25 min)* Train `starter`, a small GRU, on the same windows. Count its weights **by hand** and compare. Then change **one** thing (the network, the length of the window, the rate, the dropout) and keep the change only if the validation says so. You may use the transformer of part 7 in its place.
4. *(15 min)* Shuffle the 30 flights inside each validation window, in the same way for all windows. Do not train again. How do the errors of both models change? What does this say about what each of them uses?
5. *(25 min)* Fill the final table with `answer`: RMS error, cost of part 10, and both again for engines with fewer than 50 flights left. Look at the three largest errors: too late or too early, and could a person have seen it in the record? Then write at most six sentences to the head of maintenance: which model, with which margin, and for which engines would you not trust it?

**Extensions (choose one)**

- **A.** Physics against data. Train the physics-informed network of Wednesday's notebook, and solve the same problem with finite differences to the same error. Compare the **total** cost: your time, training, one solution, and a hundred solutions with other parameters. When would you use which?
- **B.** Build attention over your 60 engines (part 6). Choose $\beta$ on the validation engines. How often is the truth inside the range of 80% of the weight?
- **C.** Train with 15, 30 and 45 engines, three seeds each. Plot the errors of both models over the number of engines. From how many engines on could the sequence model win?
- **D.** Which record in your own project is a sequence? Say what a window, its answer and a held-out group would be, and give the error of “the same as now”.

**Checks before you submit:** no engine is in training and validation; mean and standard deviation come from the training engines; `answer` was used only for the final table; the number of weights is the same by hand and by program; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number

def mine():
    g = np.random.default_rng(140_000 + SEED); ids, use = np.sort(g.permutation(100)[:60]), np.sort(g.permutation(14)[:8]); cut = lambda T, e: T[T[:, 0] == e][:, 2 + use]
    return [cut(train, i + 1) for i in ids], np.array([cut(test, e)[-30:] for e in range(1, 101)]), [names[j] for j in use]

def answer(p, y=np.minimum(left, 125)):
    "RMS error and mean cost, for all engines and for those with fewer than 50 flights left"
    p = np.clip(np.asarray(p, float), 0, 125); assert p.shape == (100,), "one forecast for each of the 100 engines"; s = y < 50; return {"rms": round(rms(p, y), 1), "cost": round(cost(p, y), 1), "rms below 50": round(rms(p[s], y[s]), 1), "cost below 50": round(cost(p[s], y[s]), 1)}

starter = lambda: Recurrent("GRU", n=8, h=16)

old, service, sensors = mine(); print(len(old), "old engines with", min(map(len, old)), "to", max(map(len, old)), "flights;  in service", service.shape, ";  sensors", sensors)
# examples of calls: net = fit(starter, X, y, X_val, y_val); p = predict(net, service_scaled); answer(p)
''')
code(r"""
# Task 1
""")
