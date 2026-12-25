# numerical test of the claim: points on tori round the first 1 5 orbit (-4.6 J) and round r (-2.7 J) keep one periodic code
import sys

sys.path.insert(0, "../orbit_figures")
import numpy as np, hill_orbits as H
from hill_trips import geo
from find import refine, start

pi = np.pi


def codes(E, y, T):
    h, e, fh, fe = geo(E)
    s = H.solve_ivp(H.f, (0, T), y, method="DOP853", rtol=1e-11, atol=1e-11, max_step=0.02)
    a, b = s.y[0], s.y[1]
    g = lambda f: np.floor((b - f(a)) / (2 * pi))
    ne = np.abs(np.diff(g(fe)))
    nh = np.abs(np.diff(g(fh)))
    out = []
    c = 0
    for i in range(len(ne)):
        if nh[i]:
            out.append(c)
            c = 0  # steps are short; h and e are never both crossed in one
        elif ne[i]:
            c += 1
    return out[1:], s.y


def onE(y, E):
    y = y.copy()
    d = np.sqrt((E - H.V(y[0], y[1])) / H.T(y))
    y[2:] *= d
    return y


if __name__ == "__main__":
    H.E = -4.6
    q, _ = refine(-4.6, 2.257443, 2.24063)
    y = start(np.array(q[0]), -4.6)
    for d in (1e-3, 3e-3, 1e-2):
        c, _ = codes(-4.6, onE(y + [d, 0, 0, 0], -4.6), 200)
        print(
            "1 5 orbit, offset",
            d,
            len(c),
            "returns, first",
            c[:8],
            "keeps 1 5:",
            all(sorted(c[i : i + 2]) == [1, 5] for i in range(len(c) - 1)),
        )
    H.E = -2.7
    k, p, y, _ = [o for o in H.rot() if (o[3][3] > 0).all()][0]
    for d in (1e-2, 5e-2):
        c, _ = codes(-2.7, onE(y + [d, 0, 0, 0], -2.7), 200)
        print("r at -2.7, offset", d, len(c), "returns, codes", set(c))
