"""Averaging at leading order."""

import numpy as np

g = 9.81


def par(m, l):
    return 1 / 3 + m, m * l * l / 3, m * l / 2, (0.5 + m) * g, m * l / 2 * g


def nu1(m, l, s, n=4096):
    A, B, K, G1, G2 = par(m, l)
    E = -(G1 - G2) * (1 - 2 * s)
    f = 2 * np.pi * (np.arange(n) + 0.5) / n

    def J(t):
        return (
            np.sqrt(
                (A * B - (K * np.cos(t - f)) ** 2) * 2 * A * (E + G1 * np.cos(t) + G2 * np.cos(f))
            ).mean()
            / A
        )

    # exact second derivative by complex/high-order differences
    h = min(0.02, 0.3 * np.sqrt(2 * 2 * s * (G1 - G2) / G1))
    Jt = (-J(2 * h) + 16 * J(h) - 30 * J(0) + 16 * J(-h) - J(-2 * h)) / (12 * h * h)
    Jp = -np.sqrt((A * B - (K * np.cos(f)) ** 2) / (2 * A * (E + G1 + G2 * np.cos(f)))).mean() / A
    return Jt * Jp


if __name__ == "__main__":
    for l in open("../crossing_test/r_res.txt"):
        t = [float(x) for x in l.split()]
        v = nu1(*t[:3])
        R = np.sin(np.pi * np.sqrt(v)) ** 2 if 0 < v < 0.25 else (1 if v >= 0.25 else -1)
        print(
            "%4g %4g %4g  R true %9.3f  nu^2 %.3f  R avg %.3f   true nu %s"
            % (
                *t[:3],
                t[3],
                v,
                R,
                "%.3f" % (np.arcsin(np.sqrt(t[3])) / np.pi) if 0 < t[3] < 1 else "-",
            )
        )
