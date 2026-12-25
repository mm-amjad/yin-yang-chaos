# r as a 2pi-periodic orbit in the relative angle x; orbit by Picard iteration (quadratures), stability by Hill's equation
import numpy as np, sys
from av import par
from scipy.optimize import brentq

n = 512
x = 2 * np.pi * np.arange(n) / n
k = np.fft.fftfreq(n, 1 / n)
kk = np.where(k == 0, 1, k)


def integ(f):
    F = np.fft.fft(f) / (1j * kk)
    F[0] = 0
    F[n // 2] = 0
    return np.fft.ifft(F).real


def dif(f):
    F = np.fft.fft(f) * 1j * k
    F[n // 2] = 0
    return np.fft.ifft(F).real


def parts(th, P, p):
    A, B, K, G1, G2, E = p
    c = K * np.cos(x)
    D = A * B - c * c
    a = A + B + 2 * c
    W = E + G1 * np.cos(th) + G2 * np.cos(th + x)
    Wt = -G1 * np.sin(th) - G2 * np.sin(th + x)
    Wtt = -G1 * np.cos(th) - G2 * np.cos(th + x)
    q = D * (2 * W * a - P * P)
    if q.min() <= 0:
        raise ValueError
    S = np.sqrt(q)
    St = D * a * Wt / S
    return (
        (B + c - D * P / S) / a,
        St / a,
        (-D / S - D * D * P * P / S**3) / a,
        (D * a * Wtt / S - St**2 / S) / a,
        (D * P * St / S**2) / a,
    )  # p2_P p2_t p2_PP p2_tt p2_tP


def orbit(m, l, s, it=60, mix=1.0):
    A, B, K, G1, G2 = par(m, l)
    E = -(G1 - G2) * (1 - 2 * s)
    p = (A, B, K, G1, G2, E)
    th = np.zeros(n)
    dP = np.zeros(n)
    c = K * np.cos(x)
    a = A + B + 2 * c
    err = 1
    for j in range(it):
        W = E + G1 * np.cos(th) + G2 * np.cos(th + x)
        lim = (np.sqrt(2 * W * a) - dP).min() * (1 - 1e-9)
        f = lambda P0: parts(th, P0 + dP, p)[0].mean()
        if f(lim) > 0:
            raise ValueError
        P0 = brentq(f, (-np.sqrt(2 * W * a) - dP).max() * (1 - 1e-9), lim)
        u = parts(th, P0 + dP, p)
        t2 = -integ(u[0])
        t2 -= 0 * t2.mean()
        d2 = integ(u[1])
        d2 -= d2.mean()
        err = abs(t2 - th).max() + abs(d2 - dP).max()
        th = th + mix * (t2 - th)
        dP = dP + mix * (d2 - dP)
        if err < 1e-11:
            break
    return p, th, P0 + dP, err, j + 1


def hill(p, th, P):
    u = parts(th, P, p)
    a, c, b = -u[2], -u[3], -u[4]
    T = a.mean() * 2 * np.pi
    r = b / a
    Q = c / a - r * r - dif(r) / a
    tau = 2 * np.pi * (x + integ(a) / a.mean())
    tau = (tau - tau[0]) / (2 * np.pi)
    w = a / a.mean()
    q = [(Q * np.exp(-1j * j * tau) * w).mean() for j in range(4)]
    Z = T / (2 * np.pi)
    return [v * Z * Z for v in q], (a, b, c)


def Rhill(q):
    # Hill's equation y''+(q0+2 Re sum qk e^{ikt})y=0 on [0,2pi]: discriminant to second order in q1..
    q0 = q[0].real
    nu = np.sqrt(q0 + 0j)
    D = 2 * np.cos(2 * np.pi * nu)
    for j in (1, 2, 3):
        D += (
            2
            * np.pi
            * np.sin(2 * np.pi * nu)
            / (nu)
            * abs(q[j]) ** 2
            * 2
            / (j * j - 4 * nu * nu)
            * (-1)
        )
    return ((2 - D) / 4).real


def Rnum(abc, N=n // 2):
    a, b, c = abc
    M = np.eye(2)
    h = 2 * 2 * np.pi / n
    f = lambda i: np.array([[b[i % n], a[i % n]], [-c[i % n], -b[i % n]]])
    for i in range(0, n, 2):
        A0, A1, A2 = f(i), f(i + 1), f(i + 2)
        k1 = A0 @ M
        k2 = A1 @ (M + h / 2 * k1)
        k3 = A1 @ (M + h / 2 * k2)
        k4 = A2 @ (M + h * k3)
        M = M + h / 6 * (k1 + 2 * k2 + 2 * k3 + k4)
    return (2 - np.trace(M)) / 4


if __name__ == "__main__":
    for l in sorted(
        open("../crossing_test/r_res.txt"), key=lambda l: [float(v) for v in l.split()[:3]]
    ):
        t = [float(v) for v in l.split()]
        o = "%4g %4g %4g R %9.3f |" % (*t[:3], t[3])
        for it in (1, 2, 60):
            try:
                p, th, P, e, j = orbit(*t[:3], it=it)
                q, abc = hill(p, th, P)
                o += " [%d] nu0 %.3f |q1| %.3f R %.3f num %.3f" % (
                    j,
                    np.sqrt(max(q[0].real, 0)),
                    abs(q[1]),
                    Rhill(q),
                    Rnum(abc),
                )
            except ValueError:
                o += " fail"
        print(o, "err %.0e" % e)
