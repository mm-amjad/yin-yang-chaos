# first-order averaging in coordinates that are exact without gravity: theta1, P=p1+p2, relative angle psi. nu^2 = J_tt J_PP at the fixed point J_P=0
import numpy as np
from av import par, nu1
from scipy.optimize import brentq


def nu2(m, l, s, n=4096, full=False):
    A, B, K, G1, G2 = par(m, l)
    E = -(G1 - G2) * (1 - 2 * s)
    x = 2 * np.pi * (np.arange(n) + 0.5) / n
    c = K * np.cos(x)
    D = A * B - c * c
    a = A + B + 2 * c
    W = lambda t: E + G1 * np.cos(t) + G2 * np.cos(t + x)
    W0 = W(0)
    JP = lambda P: (((B + c) - P * np.sqrt(D / (2 * W0 * a - P * P))) / a).mean()
    Pm = np.sqrt((2 * W0 * a).min()) * (1 - 1e-9)
    if JP(Pm) > 0:
        return np.nan
    P = brentq(JP, 0, Pm)
    q = 2 * W0 * a - P * P
    Jpp = -(np.sqrt(D / q) * (1 + P * P / q) / a).mean()
    # d2/dt2 of sqrt(D(2Wa-P^2))/a at t=0
    W1 = -G2 * np.sin(x)
    W2 = -G1 - G2 * np.cos(x)
    Jtt = (np.sqrt(D) * (W2 / np.sqrt(q) - a * W1**2 / q**1.5)).mean()
    return Jtt * Jpp


if __name__ == "__main__":
    ok1 = ok2 = N = 0
    e = []
    for l in open("../crossing_test/r_res.txt"):
        t = [float(x) for x in l.split()]
        v = nu1(*t[:3])
        w = nu2(*t[:3])
        R = t[3]
        nt = np.arcsin(np.sqrt(R)) / np.pi if 0 < R < 1 else np.nan
        print(
            "%4g %4g %4g R %9.3f nu_true %.3f  first %.3f  improved %.3f"
            % (*t[:3], R, nt, np.sqrt(v), np.sqrt(w))
        )
        if R == R:
            N += 1
            st = 0 < R < 1
            ok1 += st == (v < 0.25)
            ok2 += st == (w < 0.25)
    print(N, ok1, ok2)
