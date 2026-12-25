"""Volume reached, and repeated transits (needs W.npy)."""

from fast import *
import numba

numba.set_num_threads(2)
W = np.load("W.npy")


@njit(parallel=True)
def run(Y, K):
    n = len(Y)
    D = np.zeros((n, K), np.int64)
    C = np.zeros((n, K), np.int64)
    t = np.zeros((n, K))
    er = np.zeros(n)
    for i in prange(n):
        y = (Y[i, 0], Y[i, 1], Y[i, 2], Y[i, 3])
        for k in range(K):
            y, tt, d, c = nextsec(y, 0.0025, 80.0)
            D[i, k] = d
            C[i, k] = c
            t[i, k] = tt
            if d == 0:
                break
            y = (y[0], y[1] - 2 * np.pi * c, y[2], y[3])
        er[i] = energy(y) - E0
    return D, C, t, er


rng = np.random.default_rng(3)
xs = np.linspace(xe, a0, 4001)
pv = np.array([pmax(x) for x in xs])
n = 30000
x = rng.uniform(xe, a0, n)
p = rng.uniform(-pv.max(), pv.max(), n)
k = abs(p) < np.interp(x, xs, pv) * 0.9999999
x, p = x[k], p[k]
Y = np.array([lift(a, b, 1.0) for a, b in zip(x, p)])
D, C, t, er = run(Y, 12)
S = 2 * np.trapezoid(pv, xs)
print("n", len(Y), "drift", abs(er).max(), "lost", (D == 0).any(1).sum())
print(
    "map check first step (dir,copy):",
    {(a, b): int(((D[:, 0] == a) & (C[:, 0] == b)).sum()) for a in (-1, 0, 1) for b in (-1, 0, 1)},
)
from matplotlib.path import Path

q = np.c_[x, p]
red = Path(W[:, :2]).contains_points(q)
blue = Path(W[:, :2] * [-1, 1]).contains_points(q)
tr = (D[:, 0] == 1) & (C[:, 0] == 1)
print("transit iff in SE+: mismatches", (tr != blue).sum())
print(
    "volume via 2*int tau dA", 2 * S * t[:, 0].mean(), "+-", 2 * S * t[:, 0].std() / len(Y) ** 0.5
)
G = 9.81
th = np.linspace(-np.pi / 2, np.pi / 2, 4001)
a, b = np.meshgrid(th, np.linspace(-np.pi, np.pi, 4001)[:-1])
V = -G * (1.5 * np.cos(a) + 0.5 * np.cos(b))
f = np.where(V < E0, 2 * np.pi * np.sqrt(A * B - 0.25 * np.cos(a - b) ** 2), 0)
print("volume direct", f.mean() * np.pi * 2 * np.pi)
# entries from h0 (in SD-): number of e-section crossings before crossing next neck
idx = np.where(red)[0]
cnt = []
out = []
for i in idx:
    c = 1
    s = 1
    for k in range(12):
        if D[i, k] == 0:
            break
        if C[i, k] != 0:
            cnt.append(c)
            out.append(C[i, k])
            break
        c += 1
cnt = np.array(cnt)
out = np.array(out)
print(
    "entered from h0:",
    len(idx),
    "exit via h1",
    (out == 1).sum(),
    "via h0",
    (out == -1).sum(),
    "not yet",
    len(idx) - len(out),
)
for s in (1, -1):
    print("exit", s, "crossing-count histogram", np.bincount(cnt[out == s]))
for k in range(1, 8):
    print(
        "area frac with",
        k,
        "successive +1 transits",
        ((D[:, :k] == 1) & (C[:, :k] == 1)).all(1).mean(),
        end="; ",
    )
print()
print("fraction of S never crossing a neck in 12 returns", (C == 0).all(1).mean())
