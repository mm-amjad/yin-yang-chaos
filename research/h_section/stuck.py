"""Follows starts with low exponents."""

import numpy as np, subprocess
from concurrent.futures import ThreadPoolExecutor

J = []
for n in ("eq49", "eq35"):
    f = np.loadtxt("d/f_" + n)
    md = np.median(f[:, 2])
    J += [(n, *r[:5]) for r in f[f[:, 3] < 0.1 * md]]


def g(j):
    d = np.array(
        subprocess.run(
            ["./dp2", j[0] + ".tab", "growth", str(j[1]), str(j[2]), "6000", "500"],
            capture_output=True,
            text=True,
        ).stdout.split(),
        float,
    ).reshape(-1, 2)
    return j, np.diff(d[:, 1]) / np.diff(d[:, 0])


with ThreadPoolExecutor(3) as ex:
    for j, r in ex.map(g, J):
        print(j[0], [round(float(v), 3) for v in j[1:]], np.round(r, 2))
