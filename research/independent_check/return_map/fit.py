"""fit.py E file fits their curves and writes the file the programs read."""

import subprocess, numpy as np, sys

# fit.py E out : curves h, e as odd polynomials (least squares on dense Taylor output)
from scipy.interpolate import CubicSpline


def table(E):
    ws = [
        np.array(l.split(), float)
        for l in subprocess.run(
            ["./orb", repr(E), "0"], capture_output=True, text=True
        ).stdout.splitlines()
    ]
    w = [w for w in ws if w[2] > 0][0]
    s = w[6:].reshape(-1, 2)[::-1]
    x = np.r_[0, s[:, 0]]
    y = np.r_[0, s[:, 1]]
    k = np.r_[True, np.diff(x) > 1e-7]
    x = x[k]
    y = y[k]
    C = CubicSpline(x, y)
    C2 = CubicSpline(x[::2], y[::2])
    print(
        "e table",
        len(x),
        "T",
        w[4],
        "R",
        w[5],
        "halving err %.1e" % abs(C(x) - C2(x)).max(),
        file=sys.stderr,
    )
    return w[1], np.c_[x, y, C(x, 1)]


def curve(E, bs, pick):
    best = None
    for l in subprocess.run(
        ["./orb", repr(E), str(bs)], capture_output=True, text=True
    ).stdout.splitlines():
        w = np.array(l.split(), float)
        if pick(w):
            best = w
    assert best is not None and best[3] == 1
    s = best[6:].reshape(-1, 2)
    am = best[1]
    x = np.r_[s[:, 0], am]
    y = np.r_[s[:, 1], s[0, 1]]
    r = None
    for deg in (12, 16, 20, 24):
        X = np.array([(x / am) ** (2 * k + 1) for k in range(deg)]).T
        c = np.linalg.lstsq(X, y, rcond=1e-15)[0]
        e = abs(X @ c - y).max()
        if r is None or e < r[0] * 0.5:
            r = (e, deg, c / am ** (2 * np.arange(deg) + 1.0))
    print(
        "curve",
        bs,
        "am",
        am,
        "T",
        best[4],
        "R",
        best[5],
        "deg",
        r[1],
        "err %.1e" % r[0],
        file=sys.stderr,
    )
    return am, r[2]


E = float(sys.argv[1])
h = curve(E, 1, lambda w: w[5] < -100)
am, t = table(E)
f = open(sys.argv[2], "w")
print(repr(E), file=f)
print(repr(float(h[0])), len(h[1]), *["%.17g" % v for v in h[1]], file=f)
print(repr(float(am)), len(t), *["%.17g" % v for v in t.ravel()], file=f)
