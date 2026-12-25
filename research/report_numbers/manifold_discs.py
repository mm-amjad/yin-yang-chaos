"""Areas of the manifold discs and where their edges cross (writes W.npy)."""

from fast import *
import time

W, act, T, R = footprint(3000)
print("nan", np.isnan(W).sum(), "action of h", act, "area SD-", abs(curve_area(W[:, :2])))
xs = np.linspace(xe, a0, 200001)
pm = np.array([pmax(x) for x in xs])
Stot = 2 * np.trapezoid(pm, xs)
q = ye
d = np.array([dp.f_(*q[:, i], Gv)[:2] for i in range(q.shape[1])]).T
print(
    "area S",
    Stot,
    "action e",
    2 * np.trapezoid(q[2] * d[0] + q[3] * d[1], tt),
    "frac SD",
    abs(curve_area(W[:, :2])) / Stot,
)
# extension of section outside hill?
for x in (a0 + 0.02, a0 + 0.08, 1.57):
    f, _ = fs(x)
    print("ext V-E", x, -Gv * (1.5 * np.cos(x) + 0.5 * np.cos(f)) - E0)


# intersections with mirror image, canonical coordinates and (th1,p1)
def inter(P, Q):
    out = []
    P2 = np.roll(P, -1, 0)
    Q2 = np.roll(Q, -1, 0)
    for i in range(len(P)):
        r = P2[i] - P[i]
        s = Q2 - Q
        den = r[0] * s[:, 1] - r[1] * s[:, 0]
        w = Q - P[i]
        with np.errstate(all="ignore"):
            t = (w[:, 0] * s[:, 1] - w[:, 1] * s[:, 0]) / den
            u = (w[:, 0] * r[1] - w[:, 1] * r[0]) / den
        for j in np.where((t >= 0) & (t < 1) & (u >= 0) & (u < 1))[0]:
            a = np.degrees(np.arccos(abs(r @ s[j]) / np.linalg.norm(r) / np.linalg.norm(s[j])))
            out.append((*np.round(P[i] + t[j] * r, 4), round(a, 1)))
    return out


for nm, c in (("canonical", 1), ("p1", 2)):
    P = W[:, [0, c]]
    Q = P * [-1, 1]
    print(nm, "intersections (x,p,angle deg)", inter(P, Q))
from matplotlib.path import Path

rng = np.random.default_rng(1)
n = 400000
X = np.column_stack([rng.uniform(xe, a0, n), rng.uniform(-pm.max(), pm.max(), n)])
X = X[abs(X[:, 1]) < np.interp(X[:, 0], xs, pm)]
a = Path(W[:, :2]).contains_points(X)
b = Path(W[:, :2] * [-1, 1]).contains_points(X)
print(
    "fractions of S: SD",
    a.mean(),
    "SE",
    b.mean(),
    "overlap",
    (a & b).mean(),
    "overlap/SD",
    (a & b).sum() / a.sum(),
    "outside both",
    (~a & ~b).mean(),
)
# thdot2 sign on S
Y = np.array([lift(x, p, 1.0) for x, p in X[:60000]])
C = 0.5 * np.cos(Y[:, 0] - Y[:, 1])
dt2 = A * Y[:, 3] - C * Y[:, 2]
print(
    "E err",
    np.nanmax(abs(np.array([energy(y) for y in Y[:2000]]) - E0)),
    "fraction of true S with thdot2<=0",
    np.mean(dt2 <= 0),
    "in SD|SE",
    np.mean((dt2 <= 0)[(a | b)[:60000]]),
)
np.save("W.npy", W)
print(
    "max drift footprint check pcurve ok; polygon star-shaped convex? turning signs",
)
