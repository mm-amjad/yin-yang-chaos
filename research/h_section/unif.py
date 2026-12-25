# uniform density: equal-area cells on the disc, counts of a long orbit against exact cell area, for independent blocks
import numpy as np, sys

for n in ("eq35",):
    d = np.loadtxt("d/orb_" + n, usecols=(0, 1))
    q = np.loadtxt("d/rand_" + n, usecols=(0, 1), max_rows=2900000) if n != "x" else 0
    x0 = np.abs(d[:, 0]).max()
    p0 = np.abs(d[:, 1]).max()
    k = 40
    e = [np.linspace(-x0, x0, k + 1), np.linspace(-p0, p0, k + 1)]
    c = np.histogram2d(d[:, 0], d[:, 1], e)[0]
    a = np.histogram2d(q[:, 0], q[:, 1], e)[0]
    N, M = len(d), a.sum()
    w = a > M / k / k * 0.3
    f = a / M
    z = (c / N - f) / np.sqrt(f / N + f / M + 1e-30)
    print(
        n,
        "N",
        N,
        "cells",
        w.sum(),
        "chi2/cell %.3f" % (z[w] ** 2).mean(),
        "max|z| %.2f" % np.abs(z[w]).max(),
        "rel rms dev %.4f" % np.std((c / N / f)[w]),
        "expected %.4f" % np.sqrt((1 / (N * f) + 1 / (M * f))[w].mean()),
        "min,max ratio",
        (c / N / f)[w].min(),
        (c / N / f)[w].max(),
        flush=True,
    )
