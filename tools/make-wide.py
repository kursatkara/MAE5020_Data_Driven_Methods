#!/usr/bin/env python3
"""A wide plain network as a fair rival on MNIST, for the table of the section on convolutional networks. python3 tools/make-wide.py <folder with the four .gz files of MNIST> <seed>
One hidden layer with 256 units and the training of tools/make-digits.py: Adam, a rate that falls to zero, batches of 64, eight times through the data or at least 1500 steps.
About a minute for each seed on one core. The results for the seeds 0, 1 and 2 are typed in src/sections/convolutional-networks/numbers.js."""
import gzip
import sys

import numpy as np
import torch
from torch import nn

torch.set_num_threads(1); folder, seed = sys.argv[1] + "/", int(sys.argv[2])
read = lambda name, offset, shape: torch.tensor(np.frombuffer(gzip.open(folder + name + ".gz").read(), np.uint8, offset=offset).reshape(shape).copy())
X, Y = read("train-images-idx3-ubyte", 16, (-1, 784)) / 255.0, read("train-labels-idx1-ubyte", 8, -1).long()
Xt, Yt = read("t10k-images-idx3-ubyte", 16, (-1, 784)) / 255.0, read("t10k-labels-idx1-ubyte", 8, -1).long()
for n in (1000, 3000, 10000, 55000):
    torch.manual_seed(seed); g = torch.Generator().manual_seed(seed); net = nn.Sequential(nn.Linear(784, 256), nn.ReLU(), nn.Linear(256, 10))
    steps = max(1500, 8 * (n // 64)); opt = torch.optim.Adam(net.parameters(), lr=1e-3); rate = torch.optim.lr_scheduler.CosineAnnealingLR(opt, steps); k = 0; order = torch.randperm(n, generator=g)
    for _ in range(steps):
        if k + 64 > n: order = torch.randperm(n, generator=g); k = 0
        j = order[k:k + 64]; k += 64; opt.zero_grad(); nn.functional.cross_entropy(net(X[j]), Y[j]).backward(); opt.step(); rate.step()
    with torch.no_grad(): print(f"seed {seed}, {n} images: {int((net(Xt).argmax(1) != Yt).sum())} wrong of 10 000", flush=True)
