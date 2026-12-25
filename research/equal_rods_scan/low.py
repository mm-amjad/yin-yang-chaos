"""The same near the lower saddle."""

import sys

sys.path.insert(0, "../orbit_figures")
import numpy as np, resr, hill_orbits as H
from scipy.optimize import brentq
from multiprocessing import Pool

pi = np.pi


def f(E):
    H.E = E
    y0 = lambda k: np.array(
        [
            0,
            0,
            *(
                np.array([np.cos(k), np.sin(k)])
                * np.sqrt((E - H.V(0, 0)) / H.T(np.array([0, 0, np.cos(k), np.sin(k)])))
            ),
        ]
    )
    miss = lambda k: (lambda s: s.y_events[0][0][0] if len(s.y_events[0]) else np.nan)(
        H.run(y0(k), 6, H.stop(lambda y: y[1] - pi, 1))
    )
    x = np.linspace(1.6, 2.6, 160)
    m = [miss(q) for q in x]
    o = []
    for i in range(159):
        if m[i] * m[i + 1] < 0 and abs(m[i] - m[i + 1]) < 0.4:
            try:
                k = brentq(miss, x[i], x[i + 1], xtol=1e-12)
            except ValueError:
                continue
            s = H.run(y0(k), 6, H.stop(lambda y: y[1] - pi, 1), dense_output=True)
            P = 2 * s.t[-1]
            y = y0(k)
            F = lambda y: H.run(y, P).y[:, -1]
            mono = (s.sol(np.linspace(0, s.t[-1], 300))[3] > 0).all()
            M = np.array([(F(y + 1e-5 * d) - F(y - 1e-5 * d)) / 2e-5 for d in np.eye(4)]).T
            o.append((round(P, 4), round((4 - np.trace(M)) / 4, 4), bool(mono)))
    return E, o


if __name__ == "__main__":
    with Pool(2) as p:
        for r in p.imap(f, [-9.7, -9.5, -9.3, -9.2, -9.1, -9, -8.9, -8.8, -8.7, -8.6, -8.55, -8.5]):
            print(*r, flush=True)
