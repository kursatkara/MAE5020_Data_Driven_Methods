"""Trains the networks of the section on convolutional networks and writes src/shared/pictures.js.

    python tools/make-digits.py <folder with the four MNIST files> <folder for results> <job> [<job> ...]
    python tools/make-digits.py <folder with the four MNIST files> <folder for results> write

Jobs: main:<net>:<seed> (net = plain, conv, top; seeds 0 to 4), aug:<net>:<seed> (plain, conv; 0 to 2: trained with images that are moved by up to 6 pixels),
few:<net>:<seed>:<images> (plain, conv; 0 to 2; 100, 300, 1000, 3000, 10000), pass:<seed>:<images per digit> (0 to 2; 5, 10, 20, 50, 200: the filters of the
digits 0 to 4 used for 5 to 9). One takes up to two minutes on one processor core, all of them about half an hour on four. Tested with PyTorch 2.16.0.
MNIST: https://ossci-datasets.s3.amazonaws.com/mnist/<file>.gz, the source that torchvision uses. Images 1 to 55 000 of the training set are for training, the other 5000 were
for choosing the networks, and the 10 000 of the test set give the errors.
"""
import base64, gzip, json, os, sys
import numpy as np, torch
import torch.nn as nn
from PIL import Image

torch.set_num_threads(1)
DATA, OUT, JOBS = sys.argv[1], sys.argv[2], sys.argv[3:]
HERE = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))


def read(name, offset, shape):
    return np.frombuffer(gzip.open(os.path.join(DATA, name + ".gz")).read(), np.uint8, offset=offset).reshape(shape).copy()


raw = read("t10k-images-idx3-ubyte", 16, (-1, 1, 28, 28))
X, Y = torch.tensor(read("train-images-idx3-ubyte", 16, (-1, 1, 28, 28))).float() / 255, torch.tensor(read("train-labels-idx1-ubyte", 8, (-1,))).long()
Xt, Yt = torch.tensor(raw).float() / 255, torch.tensor(read("t10k-labels-idx1-ubyte", 8, (-1,))).long()
Xv, Yv, X, Y = X[55000:], Y[55000:], X[:55000], Y[:55000]


class Top(nn.Module):
    "The largest value of each map."
    def forward(self, x): return x.amax((2, 3))


def plain(): return nn.Sequential(nn.Flatten(), nn.Linear(784, 32), nn.ReLU(), nn.Linear(32, 10))
def first(): return [nn.Conv2d(1, 8, 5, padding=2), nn.ReLU(), nn.MaxPool2d(2), nn.Conv2d(8, 16, 5, padding=2), nn.ReLU(), nn.MaxPool2d(2)]
def conv(out=10): return nn.Sequential(*first(), nn.Flatten(), nn.Linear(784, out))
def top(): return nn.Sequential(*first(), nn.Conv2d(16, 32, 3, padding=1), nn.ReLU(), Top(), nn.Linear(32, 10))


NETS = {"plain": plain, "conv": conv, "top": top}


def shift(x, dx, dy):
    o = torch.zeros_like(x); h, w = x.shape[-2:]
    o[..., max(dy, 0):h + min(dy, 0), max(dx, 0):w + min(dx, 0)] = x[..., max(-dy, 0):h + min(-dy, 0), max(-dx, 0):w + min(-dx, 0)]
    return o


def error(net, x, y):
    net.eval()
    with torch.no_grad(): return float((torch.cat([net(b) for b in x.split(2000)]).argmax(1) != y).float().mean())


def fit(make, seed, x=X, y=Y, n=55000, steps=None, aug=0, bs=64, lr=1e-3):
    "Adam with a rate that falls to zero; without `steps` eight times through the data."
    torch.manual_seed(seed); net = make(); g = torch.Generator().manual_seed(100 + seed); pick = torch.randperm(len(x), generator=g)[:n]; x, y = x[pick], y[pick]
    steps = steps or max(1500, 8 * (n // bs)); opt = torch.optim.Adam(net.parameters(), lr=lr); rate = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps); k = 0; order = torch.randperm(n, generator=g)
    net.train()
    for _ in range(steps):
        if k + bs > n: order = torch.randperm(n, generator=g); k = 0
        j = order[k:k + bs]; k += bs; b = x[j]
        if aug: b = shift(b, *torch.randint(-aug, aug + 1, (2,), generator=g).tolist())
        opt.zero_grad(); nn.functional.cross_entropy(net(b), y[j]).backward(); opt.step(); rate.step()
    return net


def moved(net): return {"test": error(net, Xt, Yt), "dx": [error(net, shift(Xt, d, 0), Yt) for d in range(9)], "dy": [error(net, shift(Xt, 0, d), Yt) for d in range(9)]}


def job(name):
    file = os.path.join(OUT, name.replace(":", "-")); kind, *a = name.split(":")
    if os.path.exists(file + ".json"): return
    if kind in ("main", "aug"):
        net = fit(NETS[a[0]], int(a[1]), aug=6 if kind == "aug" else 0); torch.save(net.state_dict(), file + ".pt"); out = {"val": error(net, Xv, Yv), **moved(net)}
    elif kind == "few":
        n = int(a[2]); out = {"test": error(fit(NETS[a[0]], int(a[1]), n=n, steps=2000 if n < 10000 else None), Xt, Yt)}
    else:
        s, c = int(a[0]), int(a[1]); five = lambda: conv(5); low, high, t = Y < 5, Y >= 5, Yt >= 5; g = os.path.join(OUT, f"low-{s}.pt")
        if not os.path.exists(g): torch.save(fit(five, s, X[low], Y[low], int(low.sum()), 3000).state_dict(), g)
        xb, yb = X[high], Y[high] - 5; r = torch.Generator().manual_seed(7 + s); i = torch.cat([(yb == k).nonzero()[:, 0][torch.randperm(int((yb == k).sum()), generator=r)[:c]] for k in range(5)])

        def old(frozen=False):
            net = five(); d = torch.load(g); d.pop("7.weight"); d.pop("7.bias"); net.load_state_dict(d, strict=False)
            for p in net[:7].parameters(): p.requires_grad_(not frozen)
            return net
        more = dict(x=xb[i], y=yb[i], n=len(i), steps=800, bs=min(64, len(i))); test = lambda net: error(net, Xt[t], Yt[t] - 5)
        out = {"new": test(fit(five, s, **more)), "frozen": test(fit(lambda: old(True), s, **more)), "tuned": test(fit(old, s, lr=3e-4, **more))}
    json.dump(out, open(file + ".json", "w"))


def small(state):
    "The weights as whole numbers from -127 to 127 times a scale, and the network that they make."
    out, keys = {}, sorted({k.rsplit(".", 1)[0] for k in state}, key=int)
    for k in keys:
        w, b = state[k + ".weight"], state[k + ".bias"]; s = float(f"{float(w.abs().max()) / 127:.6g}"); q = torch.round(w / s).clamp(-127, 127).to(torch.int8)
        b = torch.tensor([float(f"{float(v):.4g}") for v in b]); out[k] = (w, q, s, b); state[k + ".weight"], state[k + ".bias"] = q.float() * s, b
    return out, state


def write():
    b64 = lambda a: base64.b64encode(a.tobytes()).decode(); get = lambda n: json.load(open(os.path.join(OUT, n.replace(":", "-") + ".json"))); r4 = lambda l: [round(float(v), 5) for v in l]
    nets, res = {}, {"main": {}, "aug": {}, "few": {"n": [100, 300, 1000, 3000, 10000, 55000]}, "pass": {"n": [5, 10, 20, 50, 200]}, "saved": {}}
    for n in NETS:
        l = [get(f"main:{n}:{s}") for s in range(5)]; res["main"][n] = {"test": r4(q["test"] for q in l), "dx": r4(np.mean([q["dx"] for q in l], 0)), "dy": r4(np.mean([q["dy"] for q in l], 0))}
        layers, state = small(torch.load(os.path.join(OUT, f"main-{n}-0.pt"))); net = NETS[n](); net.load_state_dict(state); res["saved"][n] = round(error(net, Xt, Yt), 5); keys = list(layers); nets[n] = []
        for i, k in enumerate(keys):
            w, q, s, b = layers[k]; e = {"out": w.shape[0], "scale": s, "b": [float(f"{float(v):.4g}") for v in b], "w": b64(q.numpy())}
            if w.dim() == 4: e = {"k": w.shape[2], **({"pool": 1} if i < 2 else {"top": 1}), **e}
            nets[n].append(e)
    for n in ("plain", "conv"):
        l = [get(f"aug:{n}:{s}") for s in range(3)]; res["aug"][n] = {"test": r4(q["test"] for q in l), "dx": r4(np.mean([q["dx"] for q in l], 0)), "dy": r4(np.mean([q["dy"] for q in l], 0))}
        res["few"][n] = r4([np.mean([get(f"few:{n}:{s}:{c}")["test"] for s in range(3)]) for c in res["few"]["n"][:-1]] + [np.mean(res["main"][n]["test"])])
    for k in ("new", "frozen", "tuned"): res["pass"][k] = r4(np.mean([get(f"pass:{s}:{c}")[k] for s in range(3)]) for c in res["pass"]["n"])
    # the first two images of each digit in the test set
    digits = [{"d": d, "i": int(i), "x": b64(raw[i, 0])} for d in range(10) for i in (Yt == d).nonzero()[:2, 0]]
    im = Image.open(os.path.join(HERE, "notebooks/data/t38-shocks.png")).convert("L").resize((100, 80), Image.LANCZOS)
    head = """/* Pictures and trained networks for the section on convolutional networks, written by tools/make-digits.py. Credits: THIRD-PARTY.md.
   digits: the first two images of each digit in the test set of MNIST, 28 x 28 bytes, i = the number of the image. shock: the photograph of two T-38 airplanes, 100 x 80 bytes.
   nets: the first of five trainings of each network, weights = whole numbers from -127 to 127 times scale; k = size of the filters, pool = then the largest of each 2 x 2,
   top = then the largest value of each map. results: shares of wrong answers on the 10 000 test images: main = five trainings, with dx and dy = moved by 0 to 8 pixels, mean of five;
   aug = trained with moved images; few = with n training images, mean of three; pass = the digits 5 to 9 with n images each, new = from random weights, frozen = with
   the filters of the digits 0 to 4, tuned = trained on from them; saved = the networks as they are stored here. */
"""
    open(os.path.join(HERE, "src/shared/pictures.js"), "w").write(head + "const PICS = " + json.dumps({"digits": digits, "shock": {"w": 100, "h": 80, "x": b64(np.asarray(im))}, "nets": nets, "results": res}, separators=(",", ":")) + ";\nif (typeof module !== 'undefined') module.exports = PICS;\n")
    print(json.dumps(res, indent=1))


for j in JOBS: write() if j == "write" else job(j)
