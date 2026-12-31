md(r"""
# Convolutional networks in PyTorch

**MAE 5020 Data-Driven Methods in Aerospace Engineering** · [notes and slides](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/learn/convolutional-networks.html) · [playground](https://kursatkara.github.io/MAE5020_Data_Driven_Methods/playgrounds/read-my-handwriting.html)

Kursat Kara, Oklahoma State University. Text and figures: CC BY 4.0. Code: MIT.

1. A filter by hand
2. Shock waves in a photograph
3. A filter from data
4. Weights, sizes, and how far a network sees
5. Handwritten digits
6. Three networks
7. The mistakes
8. Move the digits
9. The networks of the class of 2025
10. Pictures that are no digits
11. Extension: use filters again
12. Exercises
13. **Homework 13**

Data: MNIST, Y. LeCun and C. Cortes, [CC BY-SA 3.0](https://creativecommons.org/licenses/by-sa/3.0/), downloaded from the server that `torchvision` uses. Photograph of the T-38 airplanes: NASA, J. T. Heineck and N. Smith. Cylinder wake: our own computation at $Re=100$.
""")
md(r"""
## 0. Setup

Colab already has these packages. The commented line installs the versions this notebook was tested with. On a processor the notebook runs in about five minutes. With a GPU (Runtime, Change runtime type, T4 GPU) it is much faster.
""")
code(r'''
# !pip install -q "numpy==@numpy@" "scipy==@scipy@" "matplotlib==@matplotlib@" "torch==@torch@"
import gzip, os, time, urllib.request
import numpy as np
import matplotlib.pyplot as plt
import torch
from torch import nn

plt.rcParams.update({"figure.figsize": (7.5, 4), "axes.grid": True, "grid.alpha": 0.3, "font.size": 12,
                     "axes.spines.top": False, "axes.spines.right": False})
ORANGE, BLUE, RED, GREEN, GRAY = "#c9450c", "#1f5fae", "#c0262d", "#1d7a4f", "#7d8894"
device = "cuda" if torch.cuda.is_available() else "cpu"; print("running on", device)

def find(name, url="https://raw.githubusercontent.com/kursatkara/MAE5020_Data_Driven_Methods/main/notebooks/data/"):
    "Path of a data file: beside the notebook, or downloaded once."
    for place in ("data/", "notebooks/data/", ""):
        if os.path.exists(place + name): return place + name
    return urllib.request.urlretrieve(url + name, name)[0]

def picture(ax, X, title="", **more):
    ax.imshow(X, **{"cmap": "gray_r", **more}); ax.set_title(title, fontsize=11); ax.axis("off")
''')
md(r"""
## 1. A filter by hand

Lay the filter $\mathbf K$ on a patch of the image, multiply place by place, add, and move on:

$$Z_{ij}=b+\sum_{p=0}^{k-1}\sum_{q=0}^{k-1}K_{pq}\,X_{i+p,\,j+q}$$

A pressure field jumps from 1 to 3 along an oblique line. The filter takes the right column minus the left one.
""")
code(r'''
def slide(X, K, b=0.0):
    "One filter, every place, without padding."
    k = len(K); return np.array([[b + np.sum(K * X[i:i + k, j:j + k]) for j in range(X.shape[1] - k + 1)] for i in range(X.shape[0] - k + 1)])

X = np.array([[1, 1, 1, 3, 3], [1, 1, 1, 3, 3], [1, 1, 3, 3, 3], [1, 1, 3, 3, 3], [1, 3, 3, 3, 3]], float)
K = np.array([[-1, 0, 1]] * 3, float); Z = slide(X, K); print(Z)

# the same with PyTorch: (images, channels, rows, columns)
Zt = nn.functional.conv2d(torch.tensor(X)[None, None], torch.tensor(K)[None, None]); assert np.allclose(Zt[0, 0], Z)

# scipy.signal.convolve2d turns the filter around, correlate2d does not
from scipy.signal import convolve2d, correlate2d
print("correlate2d is the same:", np.allclose(correlate2d(X, K, "valid"), Z), "  convolve2d is the same:", np.allclose(convolve2d(X, K, "valid"), Z))
''')
md(r"""
## 2. Shock waves in a photograph

Nine weights find every dark line that lies nearly flat, wherever it is. Turn the filter by 90° and it finds the airplanes instead.
""")
code(r'''
from matplotlib.image import imread
photo = imread(find("t38-shocks.png")); photo = photo if photo.ndim == 2 else photo[..., :3].mean(2)
flat = np.array([[-1, -1, -1], [0, 0, 0], [1, 1, 1]], float)
fig, ax = plt.subplots(1, 3, figsize=(13, 3.8)); picture(ax[0], photo, "photograph", cmap="gray")
for a, F, t in ((ax[1], flat, "row below minus row above"), (ax[2], flat.T, "right column minus left column")): picture(a, correlate2d(photo, F, "valid"), t, cmap="RdBu_r", vmin=-1.2, vmax=1.2)
plt.show()
''')
md(r"""
## 3. A filter from data

The vorticity by central differences is a filter with two channels, $u$ and $v$:

$$\omega\approx\frac{v_{j,i+1}-v_{j,i-1}}{2h}-\frac{u_{j+1,i}-u_{j-1,i}}{2h}$$

We forget the formula, give least squares the velocities and the vorticity, and let it find the weights. The left half of the wake is for training, the right half for the test, at other times.
""")
code(r'''
wake = np.load(find("cylinder-wake.npz")); x, y, St = wake["x"], wake["y"], float(wake["St"]); h = x[1] - x[0]; T = 1 / St

def flow(t):
    "u and v at the time t, shape (2, rows, columns), rows from y = -2 up"
    p = 2 * np.pi * St * t * np.arange(1, 7); w = np.stack([np.cos(p), np.sin(p)], 1).ravel()
    return np.moveaxis(wake["mean"] + np.tensordot(w, wake["harmonics"], 1), -1, 0).astype(float)

def curl(q): w = np.full(q.shape[1:], np.nan); w[1:-1, 1:-1] = (q[1, 1:-1, 2:] - q[1, 1:-1, :-2] - q[0, 2:, 1:-1] + q[0, :-2, 1:-1]) / (2 * h); return w

def patches(q, k):
    "All patches of k x k points with both channels, one in each row, with their centers from row 3 and column 3 on"
    r = k // 2; w = np.lib.stride_tricks.sliding_window_view(q, (k, k), axis=(1, 2)); w = w[:, 3 - r:w.shape[1] - 3 + r, 3 - r:w.shape[2] - 3 + r]; return np.moveaxis(w, 0, 2).reshape(w.shape[1], w.shape[2], -1)

inner = lambda w: w[3:-3, 3:-3]; xi = x[3:-3]; left, right = (xi >= 1) & (xi < 5), xi >= 5
def learn(k, noise, seed=0):
    rng = np.random.default_rng(seed); dirty = lambda q: q + noise * rng.normal(size=q.shape)
    A = [patches(dirty(flow(t)), k)[:, left].reshape(-1, 2 * k * k) for t in np.arange(8) * T / 8]; b = [inner(curl(flow(t)))[:, left].ravel() for t in np.arange(8) * T / 8]
    w = np.linalg.lstsq(np.vstack(A), np.concatenate(b), rcond=None)[0]; e, c, s = [], [], []
    for t in (np.arange(4) + 0.5) * T / 4 + 0.3:
        q = dirty(flow(t)); true = inner(curl(flow(t)))[:, right]; e.append(patches(q, k)[:, right] @ w - true); c.append(inner(curl(q))[:, right] - true); s.append(true)
    rms = lambda l: np.sqrt(np.mean(np.square(l))); return w.reshape(2, k, k), rms(e) / rms(s), rms(c) / rms(s)

np.set_printoptions(precision=2, suppress=True)
for noise in (0, 0.05):
    w, e, c = learn(3, noise); print(f"noise {noise:.0%}: error {e:.1%}, central difference {c:.1%}\nweights of u times 2h, upper row first\n{w[0, ::-1] * 2 * h}\nweights of v times 2h\n{w[1, ::-1] * 2 * h}\n")
print("size of the filter:  ", *(f"{k} x {k}: {learn(k, 0.05)[1]:.1%}" for k in (3, 5, 7)))
print(f"noise after the filter, by hand: central {0.05 / h:.2f}, mean of three {0.05 / h / 3**0.5:.2f} U/D")
''')
md(r"""
Without noise the data give back the central difference. With noise a mean of three differences is better, and least squares finds it.

One layer `nn.Conv2d(2, 1, 3)` is the same model. It gets there by training, and one more layer with a ReLU could learn what no single filter can.

## 4. Weights, sizes, and how far a network sees

$$\text{weights}=(k^2\,C_\text{in}+1)\,C_\text{out},\qquad o=\Big\lfloor\frac{n+2p-k}{s}\Big\rfloor+1,\qquad r=1+\sum_\ell(k_\ell-1)\prod_{m<\ell}s_m$$

`describe` follows these formulas. The last line asks PyTorch which input pixels have a gradient, so it measures the receptive field.
""")
code(r'''
class Largest(nn.Module):
    "The largest value of each map. It forgets the place."
    def forward(self, x): return x.amax((2, 3))

filters = lambda: [nn.Conv2d(1, 8, 5, padding=2), nn.ReLU(), nn.MaxPool2d(2), nn.Conv2d(8, 16, 5, padding=2), nn.ReLU(), nn.MaxPool2d(2)]
plain = lambda: nn.Sequential(nn.Flatten(), nn.Linear(784, 32), nn.ReLU(), nn.Linear(32, 10))
conv = lambda: nn.Sequential(*filters(), nn.Flatten(), nn.Linear(16 * 7 * 7, 10))
largest = lambda: nn.Sequential(*filters(), nn.Conv2d(16, 32, 3, padding=1), nn.ReLU(), Largest(), nn.Linear(32, 10))
weights = lambda net: sum(p.numel() for p in net.parameters())

def describe(net, n=28, c=1):
    r, step = 1, 1
    for m in net:
        if isinstance(m, (nn.Conv2d, nn.MaxPool2d)):
            one = lambda v: v[0] if isinstance(v, tuple) else v; k, s, p = one(m.kernel_size), one(m.stride), one(m.padding)
            count = 0
            if isinstance(m, nn.Conv2d): count = (k * k * c + 1) * m.out_channels; c = m.out_channels; assert count == weights(m)
            n = (n + 2 * p - k) // s + 1; r += (k - 1) * step; step *= s; print(f"{type(m).__name__:10} {c:3} maps of {n} x {n}, {count:6} weights, sees {r} pixels")
        elif isinstance(m, nn.Linear): print(f"{'Linear':10} {m.in_features} to {m.out_features}, {weights(m)} weights")
    print("together", weights(net), "weights")

for make in (conv, largest): describe(make()); print()

seen = nn.Sequential(*[nn.Conv2d(1, 1, 5, padding=2), nn.AvgPool2d(2), nn.Conv2d(1, 1, 5, padding=2), nn.AvgPool2d(2)])      # means, so that every pixel leaves a trace
for p in seen.parameters(): nn.init.ones_(p)
z = torch.zeros(1, 1, 64, 64, requires_grad=True); seen(z)[0, 0, 8, 8].backward(); print("measured with the gradient:", int((z.grad[0, 0] != 0).any(0).sum()), "pixels")
''')
md(r"""
## 5. Handwritten digits

MNIST has 60 000 training images and 10 000 test images of 28 × 28 pixels. We keep the last 5000 training images to choose between networks, and look at the test images only at the end.

With `torchvision` this is `datasets.MNIST(root, train=True, download=True)`. Here we read the four files ourselves, to see that there is nothing behind it but numbers.
""")
code(r'''
def mnist(name, offset, shape): return torch.tensor(np.frombuffer(gzip.open(find(name + ".gz", "https://ossci-datasets.s3.amazonaws.com/mnist/")).read(), np.uint8, offset=offset).reshape(shape).copy())
X, Y = mnist("train-images-idx3-ubyte", 16, (-1, 1, 28, 28)).float().to(device) / 255, mnist("train-labels-idx1-ubyte", 8, (-1,)).long().to(device)
Xt, Yt = mnist("t10k-images-idx3-ubyte", 16, (-1, 1, 28, 28)).float().to(device) / 255, mnist("t10k-labels-idx1-ubyte", 8, (-1,)).long().to(device)
Xv, Yv, X, Y = X[55000:], Y[55000:], X[:55000], Y[:55000]; print("training", tuple(X.shape), " validation", tuple(Xv.shape), " test", tuple(Xt.shape))
print("images of each digit:", torch.bincount(Y).tolist())
fig, ax = plt.subplots(2, 10, figsize=(13, 2.9))
for i, a in enumerate(ax.flat): picture(a, X[i, 0].cpu(), int(Y[i]))
plt.show()
''')
md(r"""
## 6. Three networks

The training loop is that of week 7: batches, cross-entropy, Adam, and a learning rate that falls to zero. `move` is for section 8.

**Before you run it, guess:** the plain network has more than twice as many weights as the others. Which one makes the fewest mistakes?
""")
code(r'''
def shift(x, right, down):
    "Move all images by whole pixels and fill up with zeros."
    o = torch.zeros_like(x); n, m = x.shape[-2:]; o[..., max(down, 0):n + min(down, 0), max(right, 0):m + min(right, 0)] = x[..., max(-down, 0):n + min(-down, 0), max(-right, 0):m + min(-right, 0)]; return o

def wrong(net, x, y):
    net.eval()
    with torch.no_grad(): return float((torch.cat([net(b) for b in x.split(2000)]).argmax(1) != y).float().mean())

def train(make, x, y, epochs=4, batch=64, rate=2e-3, seed=0, move=0, quiet=False):
    torch.manual_seed(seed); np.random.seed(seed); net = make().to(device); steps = epochs * (len(x) // batch); start = time.time()
    opt = torch.optim.Adam([p for p in net.parameters() if p.requires_grad], lr=rate); plan = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps); net.train()
    for _ in range(epochs):
        for i in torch.randperm(len(x), device=x.device).split(batch):
            if len(i) < batch and len(x) >= batch: continue
            b = x[i]
            if move: b = shift(b, *np.random.randint(-move, move + 1, 2).tolist())
            opt.zero_grad(); nn.functional.cross_entropy(net(b), y[i]).backward(); opt.step(); plan.step()
    if not quiet: print(f"{weights(net):8} weights, {time.time() - start:4.0f} s", end=";  ")
    return net

nets = {}
for name, make in (("plain", plain), ("filters, dense end", conv), ("filters, largest value", largest)):
    nets[name] = train(make, X, Y); print(f"wrong: validation {wrong(nets[name], Xv, Yv):.2%}, test {wrong(nets[name], Xt, Yt):.2%}   {name}")
''')
md(r"""
One run is one sample. Another `seed` changes the errors by some tenths of a percent. The page of the course shows means of five trainings with twice as many steps.

## 7. The mistakes

Always look at them. The first row shows the test images with the largest loss, the second the eight filters of the first layer, the third what they find in the first test image.
""")
code(r'''
net = nets["filters, dense end"]
with torch.no_grad(): z = net(Xt); loss = nn.functional.cross_entropy(z, Yt, reduction="none"); worst = loss.argsort(descending=True)[:8]; maps = net[:2](Xt[:1])[0].cpu()
F = net[0].weight.detach().cpu()[:, 0]; fig, ax = plt.subplots(3, 8, figsize=(13, 5.2))
for i in range(8):
    k = int(worst[i]); picture(ax[0, i], Xt[k, 0].cpu(), f"is {int(Yt[k])}, read {int(z[k].argmax())}"); picture(ax[1, i], F[i], f"filter {i + 1}", cmap="RdBu_r", vmin=-F.abs().max(), vmax=F.abs().max()); picture(ax[2, i], maps[i], "")
plt.show()
table = torch.zeros(10, 10, dtype=int)
for a, b in zip(Yt.tolist(), z.argmax(1).tolist()): table[a, b] += 1
table.fill_diagonal_(0); a, b = divmod(int(table.argmax()), 10); print(f"most common mistake: {a} is read as {b}, {int(table[a, b])} times")
''')
md(r"""
## 8. Move the digits

A filter works the same at each place, $\mathbf K\star(\mathcal T\mathbf X)=\mathcal T(\mathbf K\star\mathbf X)$. Does the whole network?
""")
code(r'''
d = range(9); moved = lambda net: [wrong(net, shift(Xt, k, 0), Yt) for k in d]
a, b = net[:2](Xt[:1]), net[:2](shift(Xt[:1], 4, 0)); print("the maps move with the digit:", torch.allclose(shift(a, 4, 0)[..., 6:-2], b[..., 6:-2], atol=1e-5))
nets["filters, dense end, trained with moves"] = train(conv, X, Y, move=6); print()
for (name, n), c, l in zip(nets.items(), (BLUE, RED, ORANGE, GREEN), ("-", "--", "-", "-")): plt.plot(d, [100 * e for e in moved(n)], "o" + l, color=c, label=name)
plt.xlabel("moved to the right by, pixels"); plt.ylabel("wrong answers, %"); plt.legend(fontsize=10, loc="center left", bbox_to_anchor=(1.01, 0.5)); plt.show()
''')
md(r"""
The maps move, but the dense layer behind them has a separate weight for each place. Two remedies: forget the place (largest value), or show the network digits at other places.

## 9. The networks of the class of 2025

The same task with much larger networks: 512 and 128 units, or 32 and 64 filters with a dense layer of 128 units. In 2025 they made 208 and 99 mistakes. On a processor one of them takes several minutes, so this cell only counts the weights unless there is a GPU.
""")
code(r'''
class FeedForwardNet(nn.Sequential):
    def __init__(self): super().__init__(nn.Flatten(), nn.Linear(784, 512), nn.ReLU(), nn.Dropout(0.2), nn.Linear(512, 128), nn.ReLU(), nn.Dropout(0.2), nn.Linear(128, 10))

class Net(nn.Sequential):
    def __init__(self): super().__init__(nn.Conv2d(1, 32, 3), nn.ReLU(), nn.Conv2d(32, 64, 3), nn.ReLU(), nn.MaxPool2d(2), nn.Dropout2d(0.25), nn.Flatten(), nn.Linear(9216, 128), nn.ReLU(), nn.Dropout(0.5), nn.Linear(128, 10))

for make in (FeedForwardNet, Net):
    if device == "cuda": n = train(make, X, Y, epochs=5, rate=1e-3); print(f"test: {round(1e4 * wrong(n, Xt, Yt))} mistakes")
    else: print(make.__name__, weights(make()), "weights")
print(f"in the dense layer behind the filters: {weights(Net()[7]) / weights(Net()):.0%}")
''')
md(r"""
## 10. Pictures that are no digits

Softmax gives ten probabilities that add up to one. There is no eleventh answer. So what does the network say to a photograph, a flow, or noise?
""")
code(r'''
def small(a, n=28): i = np.linspace(0, a.shape[0], n + 1).astype(int); j = np.linspace(0, a.shape[1], n + 1).astype(int); return np.array([[a[i[p]:i[p + 1], j[q]:j[q + 1]].mean() for q in range(n)] for p in range(n)])
rng = np.random.default_rng(0); vort = np.nan_to_num(np.abs(curl(flow(2.4)))[::-1, 14:47]); plane = np.zeros((28, 28)); plane[13:15, 3:25] = 1; plane[3:25, 11:14] = 1; plane[9:19, 21:23] = 1
strange = {"T-38": np.clip(1.25 - 2 * small(photo[:, 40:360]), 0, 1), "wake": np.clip(small(vort) / 1.6, 0, 1), "noise": (rng.random((28, 28)) < 0.15) * 1.0, "airplane": plane, "nothing": np.zeros((28, 28))}
fig, ax = plt.subplots(1, 5, figsize=(13, 3))
for a, (t, P) in zip(ax, strange.items()):
    p = net(torch.tensor(P, dtype=torch.float32, device=device)[None, None]).detach().softmax(1)[0]; picture(a, P, f"{t}\nread as {int(p.argmax())}, {float(p.max()):.0%}", vmin=0, vmax=1)
plt.show()
''')
md(r"""
## 11. Extension: use filters again

Filters that were learned on the digits 0 to 4 are used for 5 to 9, with few images of each. Three ways: a new network, the old filters with a new last layer, and all weights trained further with a small rate.
""")
code(r'''
low, high, th = Y < 5, Y >= 5, Yt >= 5; five = lambda: nn.Sequential(*filters(), nn.Flatten(), nn.Linear(784, 5)); old = train(five, X[low], Y[low], epochs=2); print("filters of 0 to 4 are ready")

def again(freeze):
    n = five(); n[:7].load_state_dict(old[:7].state_dict())
    for p in n[:7].parameters(): p.requires_grad_(not freeze)
    return n

for count in (5, 20, 200):
    pick = torch.cat([torch.nonzero((Y == k))[:count, 0] for k in range(5, 10)]); x, y5 = X[pick], Y[pick] - 5; ep = max(1, 600 * 32 // len(x)); more = dict(epochs=ep, batch=min(32, len(x)), quiet=True)
    e = [wrong(n, Xt[th], Yt[th] - 5) for n in (train(five, x, y5, **more), train(lambda: again(True), x, y5, **more), train(lambda: again(False), x, y5, **{**more, "rate": 3e-4}))]
    print(f"{count:4} images of each: new {e[0]:6.1%}   old filters, new last layer {e[1]:6.1%}   all trained further {e[2]:6.1%}")
''')
md(r"""
## 12. Exercises

1. In part 3, use the filter that was learned at the spacing $h$ on every second point of the wake, spacing $2h$. By which factor is the vorticity wrong? How can you repair it without a new training?
2. In part 3, train `nn.Conv2d(2, 1, 3, bias=False)` with Adam on the same patches. Does it reach the weights of least squares? How many steps does it need?
3. In part 6, shuffle the 784 pixels of all images in the same way. Which network gets worse, and which does not? Why?
4. In part 6, train with 300 images only. How large is the distance between the networks now?
5. In part 8, turn the test images by 5° to 45° (`scipy.ndimage.rotate`, `reshape=False`). Which network holds longest? Which digits must never be turned by 180° in training?
6. *Extension.* Give the network an eleventh class, “no digit”, and train it with random pixels. Does it now recognize the T-38? What does this say about unknown inputs?
""")
md(r"""
## 13. Homework 13: is there a vortex? (short)

**Due Friday, April 16, 5:00 PM.** About 75 minutes. Progress report 2 is due on Wednesday, so start with the report.

A camera measures the velocity in a square of 32 × 32 points. Somewhere in it there may be a vortex. It turns to the left, or to the right, or there is none: three classes. In all training fields the vortex is in the **left half** of the picture. In use it can be anywhere.

`fields(n, side, part)` gives you `n` fields with your own core radius and noise: an array of the shape (fields, 2, 32, 32) with $u$ and $v$, and the classes 0 (none), 1 (left, counterclockwise), 2 (right, clockwise).

**Core tasks**

1. *(10 min)* Show one field of each class with `quiver`. Then a baseline without a network: take the vorticity with a filter of your choice, find its largest and its smallest value in each field, and choose a threshold on the training fields. What share of wrong answers does it have for test vortices on the left, and on the right?
2. *(10 min)* For the network `starter`: count the weights of each layer and its receptive field **by hand**, and compare with `describe(starter(), 32, 2)`. Is your vortex, about four core radii wide, smaller than what one value of the last maps sees?
3. *(20 min)* Train `flat` and `starter` on the same fields. Give a table: weights, and wrong answers in training, for the test on the left, and for the test on the right. Which of the two fails on the right, and why?
4. *(20 min)* Change **one** thing, in the network or in the training, so that it also works on the right. You must not use fields with a vortex on the right that the function made for you. If you move pictures, plot five of them first: is the vortex still in each picture, and is its label still true? Show the new row of the table, and say which property you used.
5. *(5 min)* Your network now goes to a colleague whose camera has points twice as close together. In two sentences: what goes wrong, and what would you tell them?
6. *(10 min)* **One code, by hand.** `my_code(SEED)` gives you three snapshots of two sensors and the unit vector $\boldsymbol w$ of a linear autoencoder: the code is $z=\boldsymbol w^{\mathsf T}\boldsymbol x$, the rebuilt snapshot $z\,\boldsymbol w$. Find the three codes and the sum of all squared errors. The best linear autoencoder with one code leaves the smaller eigenvalue of $\mathbf X\mathbf X^{\mathsf T}$: how much is it here? A curved decoder with one code can hit all three points. Why is this no proof that it is better?

**Extensions (choose one)**

- **A.** Train with five seeds and give the spread of task 3 and 4. Is your improvement larger than the spread?
- **B.** Raise the noise until your network fails in 20% of the cases. Does the baseline fail earlier?
- **C.** From the last maps of a network that keeps the largest value: read off **where** the vortex is. How far is it from the true place, on average?
- **D.** Bring one field or picture of your project into the shape (images, channels, rows, columns). What is the same everywhere in it? What must a network not forget?

**Checks before you submit:** the classes are about equally frequent; test fields come from another `part` than training fields; the number of weights is the same by hand and by program; the photo of task 6 is readable; the notebook runs from top to bottom.

**How I used AI:** the tool, what you asked, what you kept or changed, how you checked it. “Not used” is a valid answer.
""")
code(r'''
SEED = 1                                                # your number

def fields(n, side="left", part="training"):
    "n velocity fields with a vortex in the left or the right half, or none. part: training or test."
    me = np.random.default_rng(130_000 + SEED); core, noise = me.uniform(2.2, 3.2), me.uniform(0.75, 0.9)
    g = np.random.default_rng([130_000 + SEED, {"training": 0, "test": 1}[part], {"left": 0, "right": 1}[side]]); j, i = np.mgrid[0:32, 0:32].astype(float); X, y = np.zeros((n, 2, 32, 32), np.float32), g.integers(0, 3, n)
    for k in range(n):
        x0, y0, a, b, c = g.uniform(4, 13) + (15 if side == "right" else 0), g.uniform(6, 25), g.uniform(-1, 1), g.uniform(-0.3, 0.3), g.uniform(-0.02, 0.02)
        dx, dy = i - x0, j - y0; r2 = dx**2 + dy**2 + 1e-9; turn = {0: 0, 1: 1, 2: -1}[int(y[k])] * g.uniform(0.7, 1.3) * 1.57 * core * (1 - np.exp(-r2 / core**2)) / r2
        X[k, 0], X[k, 1] = a + c * (j - 16) - turn * dy, b + turn * dx
    return torch.tensor(X + noise * g.normal(size=X.shape).astype(np.float32), device=device), torch.tensor(y, device=device), core

def my_code(seed):
    "Three snapshots of two sensors, one in each column, and the unit vector w."
    g = np.random.default_rng(131_000 + seed); w = np.array([[0.6, 0.8], [0.8, 0.6], [0.6, -0.8], [0.8, -0.6]][g.integers(4)])
    while True:
        S = np.rint(5 * np.outer(w, g.choice([-1, -0.6, 0.4, 0.8, 1], 3, replace=False)) + g.integers(-1, 2, (2, 3))).astype(int)
        if len({*map(tuple, S.T)}) == 3 and np.linalg.eigvalsh(S @ S.T)[0] > 0.1 and abs(S).max() < 7 and np.linalg.norm(S - np.outer(w, w @ S)) > 0.8: return S, w

flat = lambda: nn.Sequential(nn.Flatten(), nn.Linear(2 * 32 * 32, 32), nn.ReLU(), nn.Linear(32, 3))
starter = lambda: nn.Sequential(nn.Conv2d(2, 8, 3, padding=1), nn.ReLU(), nn.MaxPool2d(2), nn.Conv2d(8, 16, 3, padding=1), nn.ReLU(), nn.MaxPool2d(2), nn.Flatten(), nn.Linear(16 * 8 * 8, 3))

XL, YL, core = fields(1500); print(tuple(XL.shape), "classes", torch.bincount(YL).tolist(), f" core radius {core:.1f} points")
S, w = my_code(SEED); print("snapshots in the columns:", S.tolist(), "  w =", w.tolist())
# example of a call: net = train(starter, XL, YL, epochs=20); print(wrong(net, XL, YL))
''')
code(r"""
# Task 1
""")
