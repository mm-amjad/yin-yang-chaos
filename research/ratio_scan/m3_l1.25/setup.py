# writes neck curve and invariants for energy E: xmax, S, V, coeffs
import sys, numpy as np
from core import *


def setup(E, deg=11):
    b, T, R, S = orbit(E, np.pi, 3.15, 4.5, 60)[0]
    a = zvc(b, E)
    s = solve_ivp(
        f,
        [0, T / 4],
        [a, b, 0, 0],
        rtol=1e-13,
        atol=1e-13,
        method="DOP853",
        t_eval=T / 4 * (1 - np.cos(np.linspace(0, np.pi, 200))) / 2,
    )
    x = s.y[0]
    y = s.y[1] - np.pi
    m = x > 1e-3 * a
    X = np.array([(x[m] / a) ** (2 * k) for k in range(deg)]).T
    c = np.linalg.lstsq(X, y[m] / (x[m] / a), rcond=None)[0]
    res = np.abs(X @ c * (x[m] / a) - y[m]).max()
    c = c / a ** (2 * np.arange(deg) + 1)
    n = 2000
    tb = (np.arange(n) + 0.5) * 2 * np.pi / n
    xa, w = np.polynomial.legendre.leggauss(200)
    V = 0
    for t in tb:
        z = (-E / g - 1.875 * np.cos(t)) / 3.5
        if z >= 1:
            continue
        am = np.arccos(max(z, -1))
        al = am * xa
        V += am * np.sum(w * np.sqrt(A * B - (K * np.cos(al - t)) ** 2)) * 2 * np.pi / n
    return dict(E=E, b=b, T=T, R=R, S=S, xmax=a, V=2 * np.pi * V, res=res, c=c)


if __name__ == "__main__":
    for E in map(float, sys.argv[1:]):
        d = setup(E)
        open("n_%g.txt" % E, "w").write(
            " ".join(
                "%.17g" % v for v in [E, d["xmax"], d["S"], d["V"], d["T"], len(d["c"]), *d["c"]]
            )
        )
        print(E, "fit res %.1e" % d["res"], "S", d["S"], "V", d["V"], flush=True)
