# independent implementation (Lagrangian angular velocities), uniform rods m=l=1
import numpy as np, sys
from scipy.integrate import solve_ivp, quad, dblquad
from scipy.optimize import brentq

g = 9.81
import os

m_ = float(os.environ["MR"])
l_ = float(os.environ["LR"])
A = 1 / 3 + m_
B = m_ * l_ * l_ / 3
K = m_ * l_ / 2
GA = 0.5 + m_
GB = m_ * l_ / 2


def f(t, y):
    a, b, p, q = y[:4]
    s = np.sin(a - b)
    c = K * np.cos(a - b)
    D = A * B - c * c
    u = (B * p - c * q) / D
    v = (A * q - c * p) / D
    return [u, v, -K * s * u * v - GA * g * np.sin(a), K * s * u * v - GB * g * np.sin(b)]


def V(a, b):
    return -g * (GA * np.cos(a) + GB * np.cos(b))


def H(y):
    a, b, p, q = y
    c = K * np.cos(a - b)
    D = A * B - c * c
    return (B * p * p - 2 * c * p * q + A * q * q) / (2 * D) + V(a, b)


def vel(y):
    a, b, p, q = y
    c = K * np.cos(a - b)
    D = A * B - c * c
    return (B * p - c * q) / D, (A * q - c * p) / D


def zvc(b, E):
    x = (-E / g - GB * np.cos(b)) / GA
    return np.arccos(x) if abs(x) < 1 else None


def J(y, h=1e-6):
    return np.array(
        [(np.array(f(0, y + h * e)) - np.array(f(0, y - h * e))) / (2 * h) for e in np.eye(4)]
    ).T


def fv(t, z):
    return np.concatenate([f(t, z[:4]), (J(z[:4]) @ z[4:].reshape(4, 4)).ravel()])


# symmetric brake orbits: released from ZVC, pass through symmetric point (0,c) at quarter period
def shot(b, E, c):
    a = zvc(b, E)
    ev = lambda t, y: y[0]
    ev.terminal = True
    s = solve_ivp(f, [0, 20], [a, b, 0, 0], events=ev, rtol=1e-12, atol=1e-12, method="DOP853")
    return s.y[1, -1] - c, s.t[-1]


def orbit(E, c, lo, hi, n=60):
    bs = [b for b in np.linspace(lo, hi, n) if zvc(b, E) is not None]
    r = [shot(b, E, c)[0] for b in bs]
    out = []
    for i in range(len(bs) - 1):
        if r[i] * r[i + 1] < 0 and abs(r[i] - r[i + 1]) < 2:
            b = brentq(lambda x: shot(x, E, c)[0], bs[i], bs[i + 1], xtol=1e-13)
            T = 4 * shot(b, E, c)[1]
            y0 = np.array([zvc(b, E), b, 0, 0])
            M = (
                solve_ivp(
                    fv,
                    [0, T],
                    np.r_[y0, np.eye(4).ravel()],
                    rtol=1e-11,
                    atol=1e-11,
                    method="DOP853",
                )
                .y[4:, -1]
                .reshape(4, 4)
            )
            act = solve_ivp(
                lambda t, z: f(t, z[:4]) + [np.dot(z[2:4], vel(z[:4]))],
                [0, T],
                np.r_[y0, 0],
                rtol=1e-11,
                atol=1e-11,
            ).y[4, -1]
            out.append((b, T, (4 - np.trace(M)) / 4, act))
    return out


if __name__ == "__main__":
    for E in [-9.7, -9, -8, -7, -6, -5.5, -4.905, -4.9, -4.5, -4, -3, -2, 0, 2, 4, 6, 8, 9]:
        h = orbit(E, np.pi, 2.0, 4.5)
        e = orbit(E, 0, -3, 3)
        fm = lambda L: " | ".join("b=%.5f T=%.4f R=%.4f S=%.4f" % o for o in L)
        print("E", E, "\n  h:", fm(h), "\n  e:", fm(e), flush=True)
