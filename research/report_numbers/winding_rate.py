"""Winding of the transit image (needs W.npy)."""

from fast import *

W = np.load("W.npy")
H1 = 0.0025
from matplotlib.path import Path

red = Path(W[:, :2])
blu = Path(W[:, :2] * [-1, 1])


def up(x):  # p1=0 state on S
    lo, hi = -pmax(x), pmax(x)
    # p1 as function of ptilde monotone on thdot2>0 region: scan
    ps = np.linspace(lo, hi, 4001)
    v = np.array([lift(x, p, 1.0)[2] for p in ps])
    return ps, v


from scipy.optimize import brentq


def seed(x):
    G = 9.81
    f, _ = fs(x)
    C = 0.5 * np.cos(x - f)
    D = A * B - C * C
    K = E0 + G * (1.5 * np.cos(x) + 0.5 * np.cos(f))
    p = np.sqrt(2 * K * D / A)
    return (x, f, 0.0, p)


def first(x):
    return nextsec(seed(x), H1, 60.0)


z = [first(x) for x in np.linspace(-1.2, 1.2, 25)]
print([(round(x, 1), q[2], q[3]) for x, q in zip(np.linspace(-1.2, 1.2, 25), z)])
# left boundary of SE+ on p1=0
tr = lambda x: (lambda q: q[2] == 1 and q[3] == 1)(first(x))
lo, hi = -0.2, 0.0
assert tr(hi) and not tr(lo)
while hi - lo > 2e-16 * 10 and (hi + lo) / 2 not in (lo, hi):
    m = (lo + hi) / 2
    if tr(m):
        hi = m
    else:
        lo = m
xl = hi
print("SE left boundary on p1=0:", xl)
lo2, hi2 = 0.0, 1.0
while hi2 - lo2 > 1e-13:
    m = (lo2 + hi2) / 2
    if tr(m):
        lo2 = m
    else:
        hi2 = m
print(
    "SE right boundary",
    lo2,
    "; purple = [%.4f,%.4f], grid spacing %.2e" % (xl, -xl, (a0 - xe) / 4999),
)
ds = np.logspace(np.log10(0.0725), -12, 900)
P = [first(xl + d) for d in ds]
I = np.array([(q[0][0], pt(q[0]), q[0][2], q[1]) for q in P])
T = 1.7092159
sc = np.array([1, 0.1])


def near(pt_, curve):
    d = np.hypot(curve[:, 0] - pt_[0], (curve[:, 2] - pt_[2]) * 0.25)
    i = d.argmin()
    return d[i], i / len(curve)


R = W[:, [0, 1, 2]]
Bc = R * [-1, 1, 1]
r = np.array([near(i, R) for i in I])
b = np.array([near(i, Bc) for i in I])
ph = np.unwrap(r[:, 1] * 2 * np.pi)
for d in (0.07, 0.02, 1e-2, 1e-3, 3e-4, 1e-4, 1e-6, 1e-8, 1e-10, 1e-12):
    i = abs(np.log(ds / d)).argmin()
    print(
        "d=%.0e transit t=%.3f phase=%.3f rad  dist to dSD-=%.1e  dist to dSE+=%.2e"
        % (ds[i], I[i, 3], ph[i], r[i, 0], b[i, 0])
    )
m = ds < 1e-3
print(
    "slope phase vs ln(1/d)",
    np.polyfit(np.log(1 / ds[m]), ph[m], 1)[0],
    "time slope*lambda",
    np.polyfit(np.log(1 / ds[m]), I[m, 3], 1)[0] * 5.26193,
)
g = (a0 - xe) / 4999
i0 = 0
i = abs(np.log(ds / (g / 2))).argmin()
print(
    "turns visible with 5000 seeds, purple up to d=%.1e:" % ds[i],
    abs(ph[i] - ph[0]) / 2 / np.pi,
    "geometric",
)
