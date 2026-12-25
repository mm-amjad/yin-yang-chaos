"""Summarises the output of chaos by energy."""

import numpy as np, glob, re, sys

F = {}
for f in glob.glob("out/c_*.txt"):
    m = re.match(r"out/c_(.*)_s\d+.txt", f)
    F.setdefault(float(m[1]), []).append(np.loadtxt(f, ndmin=2))
for E in sorted(F):
    d = np.vstack(F[E])
    L = d[:, 4]
    m = np.median(L)
    n = len(L)
    reg = L < 0.1 * m
    mid = (L >= 0.1 * m) & (L < 0.5 * m)
    tr = d[:, 6] == 0
    rot = (d[:, 7] == d[:, 6]) | (d[:, 7] == 0)
    print(
        "E %6.2f n %d med %.3f regular %.4f +- %.4f [never flip %.4f, always same way %.4f, other %.4f] intermediate %.4f dE %.0e"
        % (
            E,
            n,
            m,
            reg.mean(),
            np.sqrt(max(reg.sum(), 1)) / n,
            (reg & tr).mean(),
            (reg & ~tr & rot).mean(),
            (reg & ~tr & ~rot).mean(),
            mid.mean(),
            d[:, 8].max(),
        )
    )
