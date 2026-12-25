"""Statistics of stable orbits."""

import pickle, numpy as np
from collections import defaultdict

O = pickle.load(open("O.pkl", "rb")) if __import__("os").path.exists("O.pkl") else None
g = defaultdict(list)
for o in O:
    g[o[:3]].append(o)
rep = 0
K = []
for k, L in g.items():
    L.sort(key=lambda o: o[6])
    prim = []
    for o in L:
        # odd or even repeat of a shorter orbit from the same start
        if any(
            abs(o[6] / q[6] - round(o[6] / q[6])) < 2e-4
            and round(o[6] / q[6]) > 1
            and o[4][0] == q[4][0]
            and abs(o[5] - q[5]) < 1e-6
            for q in prim
        ):
            rep += 1
            continue
        prim.append(o)
    K += prim
print(len(K), "primitive,", rep, "repeats removed")
rng = np.random.default_rng(1)
al, be = rng.uniform(0, np.pi, (2, 100000))
sg = np.exp(np.linspace(0, 14, 300))
P = []
for s in sg:
    b = s * np.cos(al) * np.sin(be) - np.sin(al) * np.cos(be) / s
    c = s * np.sin(al) * np.cos(be) - np.cos(al) * np.sin(be) / s
    R = -b * c
    P.append(np.mean((R > 0) & (R < 1)))
N = np.array([o[8:12] for o in K]).reshape(-1, 2, 2)
S = np.linalg.svd(N, compute_uv=False)[:, 0]
R = np.array([o[7] for o in K])
T = np.array([o[6] for o in K])
isr = np.array([o[12].strip() in ("1", "2") for o in K]) & (T < 1.3)
s = np.array([float(o[2]) for o in K])
eq = np.array([o[0] == "1" and o[1] == "1" for o in K])
grid = (
    eq & (s >= 0.2) & (s <= 0.4) & (abs((s - 0.2) / 0.00125 - np.round((s - 0.2) / 0.00125)) < 1e-6)
)
px = np.interp(S, sg, P)
st = (R > 0) & (R < 1)
for nm, m0 in (("grid equal rods", grid & ~isr), ("random cases", ~grid & ~isr)):
    print(nm)
    for a, b in (
        (1, 1.5),
        (1.5, 2),
        (2, 3),
        (3, 5),
        (5, 8),
        (8, 12),
        (12, 20),
        (20, 40),
        (40, 80),
        (80, 200),
        (200, 1e3),
        (1e3, 1e9),
    ):
        m = m0 & (S >= a) & (S < b)
        print("  %g-%g n=%d stable %d expected %.1f" % (a, b, m.sum(), st[m].sum(), px[m].sum()))
    print("  total", m0.sum(), st[m0].sum(), px[m0].sum())
pickle.dump((K, S, st), open("K.pkl", "wb"))
m = ~isr & st
import collections

print(collections.Counter((o[4], o[12].strip()) for o, x in zip(K, m) if x).most_common(25))
