"""Residue of e over a range of energies."""

from dp import *

a, b, _ = newton(0.9906881, 2.5432, -4.9, 9.81)
for lo, hi in ((-4.9, -7.7), (-4.9, -2.5)):
    x, y = a, b
    m = []
    for E in np.linspace(lo, hi, 29):
        x, y, _ = newton(x, y, E, 9.81)
        m.append((E, 1 - residue(x, y, E, 9.81)[0]))
    print(min(m, key=lambda t: t[1]), all(t[1] > 0 for t in m))
