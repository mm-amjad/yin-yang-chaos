"""Tests whether it covers the section evenly."""

import numpy as np, sys

sys.path.insert(0, ".")
v = [float(x) for x in open("n_0.txt").read().split()]
E, xm, S, V = v[:4]
c = v[6:]
g = 9.81


def G(x):
    return sum(c[k] * x ** (2 * k + 1) for k in range(len(c)))


def dG(x):
    return sum((2 * k + 1) * c[k] * x ** (2 * k) for k in range(len(c)))


def inside(x, P):  # disc = where quadratic in p2 has real roots
    gp = dG(x)
    b = np.pi + G(x)
    C = 1.875 * np.cos(x - b)
    D = 10 / 3 * 1.5625 - C * C
    KK = E + g * (3.5 * np.cos(x) + 1.875 * np.cos(b))
    a2 = gp * gp * 1.5625 + 2 * C * gp + 10 / 3
    a1 = -2 * (gp * 1.5625 + C) * P
    a0 = P * P * 1.5625 - 2 * D * KK
    return (KK > 0) & (a1 * a1 - 4 * a2 * a0 > 0)


D = [np.loadtxt("out/e%d.txt" % i) for i in (1, 2, 3)]
Pm = max(np.abs(d[:, 1]).max() for d in D) * 1.001
nb = 24
m = nb * 40
X = (np.arange(m) + 0.5) / m * 2 * xm - xm
Y = (np.arange(m) + 0.5) / m * 2 * Pm - Pm
I = inside(X[:, None], Y[None]).reshape(nb, 40, nb, 40).sum((1, 3)) / 1600.0
cell = 4 * xm * Pm / nb**2
print("area/S", I.sum() * cell / S)
for d in D:
    h = np.histogram2d(d[:, 0], d[:, 1], bins=nb, range=[[-xm, xm], [-Pm, Pm]])[0]
    ex = len(d) * I * cell / S
    k = I > 0.2
    z = (h - ex)[k] / np.sqrt(ex[k])
    print("cells", k.sum(), "chi2/dof %.3f" % (z**2).mean(), "max|z| %.2f" % abs(z).max())
    # deviation at finer grid
    print("  outside pts", (I[k == 0].sum()))
