# WARNING: does not check that e closes up; use mapc.cpp for residues of e
# e (in-phase brake orbit through (0,0)) and rotating orbit residues for general uniform rods m2=m, l2=l
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq


class P:
    def __init__(s, m, l):
        g = 9.81
        s.A = 1 / 3 + m
        s.B = m * l * l / 3
        s.K = m * l / 2
        s.g1 = (0.5 + m) * g
        s.g2 = m * l / 2 * g

    def E(s, x):
        return -(s.g1 - s.g2) * (1 - 2 * x)

    def f(s, t, y):
        a, b, p, q = y[:4]
        S = np.sin(a - b)
        c = s.K * np.cos(a - b)
        D = s.A * s.B - c * c
        u = (s.B * p - c * q) / D
        v = (s.A * q - c * p) / D
        return [u, v, -s.K * S * u * v - s.g1 * np.sin(a), s.K * S * u * v - s.g2 * np.sin(b)]

    def mono(s, y0, T):
        def F(t, z):
            h = 1e-6
            y = z[:4]
            J = np.array(
                [
                    (np.array(s.f(0, y + h * e)) - np.array(s.f(0, y - h * e))) / (2 * h)
                    for e in np.eye(4)
                ]
            ).T
            return np.r_[s.f(0, y), (J @ z[4:].reshape(4, 4)).ravel()]

        M = (
            solve_ivp(
                F, [0, T], np.r_[y0, np.eye(4).ravel()], rtol=1e-9, atol=1e-9, method="DOP853"
            )
            .y[4:, -1]
            .reshape(4, 4)
        )
        return (4 - np.trace(M)) / 4

    def z(s, b, E):
        x = (-E - s.g2 * np.cos(b)) / s.g1
        return np.arccos(x) if abs(x) < 1 else None

    def ebr(s, E):
        def sh(b):
            ev = lambda t, y: y[0]
            ev.terminal = True
            r = solve_ivp(
                s.f,
                [0, 20],
                [s.z(b, E), b, 0, 0],
                events=ev,
                rtol=1e-10,
                atol=1e-10,
                method="DOP853",
            )
            return r.y[1, -1], r.t[-1]

        bs = [b for b in np.linspace(0.02, 3, 60) if s.z(b, E)]
        v = [sh(b)[0] for b in bs]
        o = []
        for i in range(len(bs) - 1):
            if v[i] * v[i + 1] < 0 and abs(v[i] - v[i + 1]) < 1.5:
                b = brentq(lambda x: sh(x)[0], bs[i], bs[i + 1], xtol=1e-11)
                T = 4 * sh(b)[1]
                o.append(
                    (round(b, 3), round(T, 3), round(s.mono(np.array([s.z(b, E), b, 0, 0]), T), 3))
                )
        return o

    def rot(s, E):
        k = np.sqrt(2 * (E + s.g1 + s.g2))
        D = np.sqrt(s.A * s.B - s.K**2)
        q = np.sqrt(s.A)
        st = lambda w: np.array(
            [0, 0, q * k * np.cos(w), s.K / q * k * np.cos(w) + D / q * k * np.sin(w)]
        )

        def h(w):
            e1 = lambda t, y: y[1] - np.pi
            e1.terminal = True
            e2 = lambda t, y: y[1] + np.pi
            e2.terminal = True
            r = solve_ivp(
                s.f, [0, 3], st(w), events=[e1, e2], rtol=1e-9, atol=1e-9, method="DOP853"
            )
            return (r.y[0, -1], r.t[-1]) if len(r.t_events[0]) else (np.nan, 0)

        W = np.linspace(1.4, 2.2, 41)
        v = [h(w)[0] for w in W]
        o = []
        for i in range(40):
            if v[i] * v[i + 1] < 0 and abs(v[i] - v[i + 1]) < 0.8:
                try:
                    w = brentq(lambda x: h(x)[0], W[i], W[i + 1], xtol=1e-10)
                except ValueError:
                    continue
                T = 2 * h(w)[1]
                o.append((round(w, 3), round(T, 3), round(s.mono(st(w), T), 3)))
        return o


if __name__ == "__main__":
    m, l, x = map(float, sys.argv[1:4])
    p = P(m, l)
    E = p.E(x)
    print(m, l, x, "E %.3f" % E, "e:", p.ebr(E), "rot:", p.rot(E))
