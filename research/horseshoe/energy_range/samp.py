# independent non-rigorous test: random points (e,r,s) of each box, integrated with scipy, against the ranges printed by horseshoe_range
import numpy as np, subprocess, re, sys
from scipy.integrate import solve_ivp

g = 9.81
A = 4 / 3
B = 1 / 3
K = 0.5
G1 = 1.5 * g
G2 = 0.5 * g


def f(t, y):
    a, b, p, q = y
    s = K * np.sin(a - b)
    c = K * np.cos(a - b)
    D = A * B - c * c
    u = (B * p - c * q) / D
    v = (A * q - c * p) / D
    return [u, v, -s * u * v - G1 * np.sin(a), s * u * v - G2 * np.sin(b)]


def Q(x, y, E):
    c = K * np.cos(x)
    D = A * B - c * c
    p = (c * y + np.sqrt((c * y) ** 2 - B * (A * y * y - 2 * D * (E + G1 + G2 * np.cos(x))))) / B
    ev = lambda t, z: z[0]
    ev.direction = -1
    ev.terminal = True
    s = solve_ivp(f, [0, 30], [1e-300, x, p, y], events=ev, method="DOP853", rtol=1e-12, atol=1e-13)
    return -s.y[1, -1], -s.y[3, -1]


L = open(sys.argv[1]).read().split("\n")
n = int(L[0])
k1, k2, q, E0 = map(float, L[1].split())
H = [np.array(list(map(float, l.split()))) for l in L[2 : 2 + n]]
R = re.findall(
    r"N(\d+) => N(\d+)  stable \[([^,]+), ([^\]]+)\]  edges \[([^,]+), ([^\]]+)\] \[([^,]+), ([^\]]+)\]",
    subprocess.run(
        ["./horseshoe_range", sys.argv[1], "1", "1", "1", "1", "1", "v"],
        capture_output=True,
        text=True,
    ).stdout,
)
rng = np.random.default_rng(1)
bad = 0
for m in R:
    i, j = int(m[0]), int(m[1])
    lo, hi, l1, l2, r1, r2 = map(float, m[2:])
    h = H[i]
    t = H[j]
    W = []
    ed = {-1: [], 1: []}
    for k in range(24):
        e = rng.choice([k1, k2, rng.uniform(k1, k2)]) / q - E0
        r = rng.choice([-1, 1, rng.uniform(-1, 1)])
        s = rng.choice([-1, 1, rng.uniform(-1, 1)])
        x, y = Q(
            h[0] + e * (h[1] + e * h[2]) + r * h[10] * h[6] + s * h[11] * h[8],
            h[3] + e * (h[4] + e * h[5]) + r * h[10] * h[7] + s * h[11] * h[9],
            E0 + e,
        )
        dx = x - t[0] - e * (t[1] + e * t[2])
        dy = y - t[3] - e * (t[4] + e * t[5])
        d = t[6] * t[9] - t[8] * t[7]
        U = (t[9] * dx - t[8] * dy) / d / t[10]
        w = (t[6] * dy - t[7] * dx) / d / t[11]
        W.append(w)
        if abs(r) == 1:
            ed[int(r)].append(U)
    tol = 1e-3
    ok = (
        lo - tol <= min(W)
        and max(W) <= hi + tol
        and all(l1 - tol <= u <= l2 + tol for u in ed[-1])
        and all(r1 - tol <= u <= r2 + tol for u in ed[1])
    )
    bad += not ok
    print(
        i,
        j,
        "bound [%.3f,%.3f] sampled [%.3f,%.3f]" % (lo, hi, min(W), max(W)),
        "edge [%.2f,%.2f] sampled [%.2f,%.2f]" % (l1, l2, min(ed[-1]), max(ed[-1])),
        "inside" if ok else "OUTSIDE",
    )
print("violations", bad)
