# h file at any s, from a spline through the computed ones
import numpy as np, glob, os, subprocess
from scipy.interpolate import CubicSpline

F = {}
for f in glob.glob("h_0.*.txt"):
    v = np.loadtxt(f).ravel()
    if len(v) == 17:
        F[float(f[2:-4])] = v
S = sorted(F)
X = np.array([F[s] for s in S])
dg = np.array(X)
sp = CubicSpline(S, X)


def h(s, fn):
    v = sp(s)
    v[0] = -9.81 * (1 - 2 * s)
    v[5] = 11
    open(fn, "w").write(
        " ".join(["%.17g" % t for t in v[:5]] + ["11"] + ["%.17g" % t for t in v[6:]]) + "\n"
    )


def po(s, k, x, P, tag=""):
    fn = "tmph%s.txt" % tag
    h(s, fn)
    o = subprocess.run(
        ["./po", fn, str(k), repr(float(x)), repr(float(P))], capture_output=True, text=True
    ).stdout.split()
    return (
        None
        if len(o) < 14 or float(o[7]) > 1e-7
        else (float(o[3]), float(o[5]), float(o[11]), float(o[13]), float(o[1]))
    )


def follow(s, k, x, P, ds, s1, tag=""):
    a = po(s, k, x, P, tag)
    out = [(s, *a)]
    st = ds
    while (s1 - s) * ds > 0 and abs(st) > 1e-6:
        g = (
            a[:2]
            if len(out) < 2
            else [a[i] + (a[i] - out[-2][1 + i]) * st / (out[-1][0] - out[-2][0]) for i in (0, 1)]
        )
        b = po(s + st, k, *g, tag)
        if (
            b
            and abs(b[3] - a[3]) < 0.02
            and abs(b[2] - a[2]) < 0.12
            and abs(b[0] - a[0]) + abs(b[1] - a[1]) < 0.03
        ):
            s += st
            a = b
            out.append((s, *a))
            st = np.sign(ds) * min(abs(st) * 1.5, abs(ds))
        else:
            st /= 2
    return out
