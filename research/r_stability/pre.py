"""Picks new cases on either side of the stability boundary."""

import numpy as np
from bnd0 import R

f = open("newcases", "w")
for m in (0.5, 2, 5, 20):
    lo, hi = 0.6, 2.6
    for _ in range(18):
        l = (lo + hi) / 2
        if R(m, l, 0.9, 80) < 1:
            lo = l
        else:
            hi = l
    for d in (-0.12, 0.12):
        f.write("%g %.3f 0.9 %.3f\n" % (m, lo + d, R(m, round(lo + d, 3), 0.9, 80)))
