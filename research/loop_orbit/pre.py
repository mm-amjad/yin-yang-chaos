"""Draws random rods and energies and sorts them by which of the orbits e, r and c are stable."""

import numpy as np, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

rg = np.random.default_rng(20261225)
sd = open("../ratio_scan/seed").read().split()[:2]


def cls(p):
    m, l, s = p
    try:
        k = subprocess.run(
            ["../ratio_scan/mapc", *sd, f"{l:.5f}", "0", "0", f"{m:.5f}", f"{s:.5f}"],
            capture_output=True,
            text=True,
            timeout=20,
        ).stdout.split()
        c = subprocess.run(
            ["./cpt", f"{m:.5f}", f"{l:.5f}", f"{s:.5f}"],
            capture_output=True,
            text=True,
            timeout=20,
        ).stdout.split()
        return m, l, s, float(k[6]), float(k[4]), float(c[0]), float(k[8])
    except Exception as e:
        return m, l, s, np.nan, np.nan, np.nan, np.nan


P = [(10 ** rg.uniform(-1, 1), rg.uniform(0.8, 1.6), rg.uniform(0.03, 0.97)) for _ in range(500)]
P = [p for p in P if p[0] * p[1] / 2 < 0.5 + p[0]]
with ThreadPoolExecutor(4) as ex:
    A = np.array(list(ex.map(cls, P)))
np.savetxt("out/pre_all.txt", A, fmt="%.6g")
ok = np.isfinite(A[:, 3:6]).all(1) & (A[:, 6] < 1e-6)
el = lambda R: (R > 0) & (R < 1)
e, r, c = el(A[:, 3]), el(A[:, 4]), el(A[:, 5])
print(len(A), "ok", ok.sum())
for n, q in (
    ("none", ~e & ~r & ~c),
    ("c only", ~e & ~r & c),
    ("e only", e & ~r & ~c),
    ("r only", ~e & r & ~c),
):
    print(n, (q & ok).sum())
u = A[ok & ~e & ~r & ~c][:48]
v = A[ok & ~e & ~r & c][:20]
np.savetxt("out/pre_u.txt", u, fmt="%.5f")
np.savetxt("out/pre_c.txt", v, fmt="%.5f")
