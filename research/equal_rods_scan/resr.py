# residue of r against energy, equal rods
import sys

sys.path.insert(0, "../orbit_figures")
import numpy as np, hill_orbits as H
from scipy.optimize import brentq
from multiprocessing import Pool

pi = np.pi


def one(E):
    H.E = E
    y0 = lambda k: np.array(
        [0, 0, *(np.array([k, 1.0]) * np.sqrt((E - H.V(0, 0)) / H.T(np.array([0, 0, k, 1.0]))))]
    )
    miss = lambda k: (lambda s: s.y_events[0][0][0] if len(s.y_events[0]) else np.nan)(
        H.run(y0(k), 20, H.stop(lambda y: y[1] - pi, 1))
    )
    x = np.linspace(-0.75, -0.05, 36)
    m = [miss(q) for q in x]
    o = []
    for i in range(35):
        if m[i] * m[i + 1] < 0 and abs(m[i] - m[i + 1]) < 0.5:
            try:
                k = brentq(miss, x[i], x[i + 1], xtol=1e-12)
            except ValueError:
                continue  # theta2 = pi not reached in between
            s = H.run(y0(k), 20, H.stop(lambda y: y[1] - pi, 1))
            P = 2 * s.t[-1]
            y = y0(k)
            F = lambda y: H.run(y, P).y[:, -1]
            M = np.array([(F(y + 1e-5 * d) - F(y - 1e-5 * d)) / 2e-5 for d in np.eye(4)]).T
            o.append((P, (4 - np.trace(M)) / 4))
    return E, min(o) if o else None


if __name__ == "__main__":
    Es = sorted(
        set(np.r_[np.round(np.arange(-9.4, 9.5, 0.4), 2), -3.19, -3.18, -3.17, -3.1, -3, -4.9])
    )
    with Pool(4) as p:
        R = [r for r in p.map(one, Es, chunksize=1)]
    for E, r in R:
        print(E, *(r if r else ("none",)))
