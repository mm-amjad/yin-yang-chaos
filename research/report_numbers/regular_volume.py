"""Regular share of the energy surface, regular_volume.py E seed."""

import sys
import fast

E = float(sys.argv[1])
fast.E0 = E
import numpy as np, numba
from lyapunov_on_section import ftle

numba.set_num_threads(2)
rng = np.random.default_rng(int(sys.argv[2]))
n = 0
Y = []
A, B, G = 4 / 3, 1 / 3, 9.81
while len(Y) < 3000:
    a = rng.uniform(-np.pi / 2 - 0.1, np.pi / 2 + 0.1)
    b = rng.uniform(-np.pi, np.pi)
    K = E + G * (1.5 * np.cos(a) + 0.5 * np.cos(b))
    if K <= 0:
        continue
    C = 0.5 * np.cos(a - b)
    d = A * B - C * C
    if rng.uniform() > np.sqrt(d / (A * B)):
        continue
    L = np.linalg.cholesky([[A, C], [C, B]])
    f = rng.uniform(0, 2 * np.pi)
    p = L @ [np.cos(f), np.sin(f)] * np.sqrt(2 * K)
    Y.append((a, b, *p))
Y = np.array(Y)
r = ftle(Y, 400.0, 0.004)
l = r[:, 1]
print(
    "E",
    E,
    "n",
    len(l),
    "volume frac FTLE<.2:",
    (l < 0.2).mean(),
    "+-",
    np.sqrt((l < 0.2).mean() / len(l)),
    " <.45:",
    (l < 0.45).mean(),
    "hist",
    np.histogram(l, bins=np.arange(0, 1.5, 0.1))[0],
    "chaotic mean",
    l[l > 0.45].mean(),
    "sd",
    l[l > 0.45].std(),
)
