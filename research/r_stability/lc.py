"""Length ratio below which r is stable at the upper saddle."""

import numpy as np
from hill import *
from bnd0 import R

for m in (0.1, 0.3, 1, 3, 10, 100):
    o = []
    for it in (80, 1):
        lo, hi = 0.6, 2.6
        for _ in range(16):
            l = (lo + hi) / 2
            r = R(m, l, 0.999, it)
            if r < 1:
                lo = l
            else:
                hi = l
        o.append("%.3f" % lo)
    lead = (
        lambda l: (l * l * m / 3 / (1 / 3 + m)) * (0.5 + m) / (2 * (2 * (0.5 + m) - m * l / 2))
        - 0.25
    )
    a, b = 0.3, 3.0
    for _ in range(50):
        c = (a + b) / 2
        if lead(c) < 0:
            a = c
        else:
            b = c
    print(m, *o, "leading %.3f" % a, flush=True)
