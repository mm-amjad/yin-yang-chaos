"""Finds those orbits."""

import sys

sys.path.insert(0, "../orbit_figures")
import numpy as np, hill_orbits as H
from scipy.interpolate import CubicSpline

pi = np.pi


def batch(y, E, T, dt=1e-3):
    # vectorised RK4, returns history (every step) of th1,th2
    f = lambda y: np.array(H.f(0, y))
    out = [y[:2].copy()]
    for i in range(int(T / dt)):
        a = f(y)
        b = f(y + dt / 2 * a)
        c = f(y + dt / 2 * b)
        d = f(y + dt * c)
        y = y + dt / 6 * (a + 2 * b + 2 * c + d)
        out.append(y[:2].copy())
    return np.array(out)


def start(ph, E):
    u, v = np.cos(ph), np.sin(ph)
    d = np.array([0 * ph, 0 * ph, u, v])
    s = np.sqrt((E - H.V(0, 0)) / H.T(d))
    return np.array([0 * ph, 0 * ph, u * s, v * s])


def orbits15(E, n=6000, T=2.6):
    ph = np.linspace(0, pi, n)
    z = batch(start(ph, E), E, T, 2e-3)
    a, b = z[:, 0], z[:, 1]
    res = []
    X = np.full((n, 6), np.nan)
    tt = np.full((n, 6), np.nan)
    s = b - 2 * pi
    c = s[:-1] * s[1:] < 0
    for i in range(n):
        k = np.nonzero(c[:, i])[0][:6]
        w = s[k, i] / (s[k, i] - s[k + 1, i])
        X[i, : len(k)] = a[k, i] + w * (a[k + 1, i] - a[k, i])
        tt[i, : len(k)] = (k + w) * 2e-3
    for j in range(6):
        for i in np.nonzero((X[:-1, j] * X[1:, j] < 0) & (abs(X[1:, j] - X[:-1, j]) < 0.4))[0]:
            res.append(
                (ph[i] - X[i, j] * (ph[i + 1] - ph[i]) / (X[i + 1, j] - X[i, j]), j, tt[i, j])
            )
    return res


def refine(E, p0, t0):
    y = lambda p: start(np.array(p), E)
    from scipy.optimize import fsolve

    def g(q):
        s = H.run(y(q[0]), q[1])
        return [s.y[0, -1], s.y[1, -1] - 2 * pi]

    q, _, ok, _ = fsolve(g, [p0, t0], full_output=True, xtol=1e-13)
    return (q, ok == 1)


def resid(E, q):
    y = start(np.array(q[0]), E)
    P = 2 * q[1]
    F = lambda y: H.run(y, P).y[:, -1]
    M = np.array([(F(y + 1e-5 * d) - F(y - 1e-5 * d)) / 2e-5 for d in np.eye(4)]).T
    return (4 - np.trace(M)) / 4, np.abs(F(y) - y - [0, 4 * pi, 0, 0]).max()


if __name__ == "__main__":
    for E in (-4.6, -3.5, -3.78):
        H.E = E
        seen = []
        for p, j, t in orbits15(E):
            q, ok = refine(E, p, t)
            if ok and not any(abs(q[0] - z) < 1e-6 for z in seen):
                seen.append(q[0])
                R, cl = resid(E, q)
                if -0.5 < R < 1.6:
                    print(E, "phi %.6f half period %.5f j %d R %.4f closes %.0e" % (*q, j, R, cl))
