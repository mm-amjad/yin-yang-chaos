"""Ends of the energy ranges where an orbit is stable."""

import sys
from hs import *
from scipy.optimize import brentq

s, x, P, lo, hi, t = (
    float(sys.argv[1]),
    float(sys.argv[2]),
    float(sys.argv[3]),
    float(sys.argv[4]),
    float(sys.argv[5]),
    sys.argv[6],
)
R = np.array(follow(s, 2, x, P, -0.002, lo, t)[::-1][:-1] + follow(s, 2, x, P, 0.002, hi, t))
for i in range(len(R) - 1):
    for v in (0, 0.75, 1):
        if (R[i, 3] - v) * (R[i + 1, 3] - v) < 0:
            w = (v - R[i, 3]) / (R[i + 1, 3] - R[i, 3])
            print(
                t,
                "R =",
                v,
                "at E = %.4f J" % (R[i, 5] + w * (R[i + 1, 5] - R[i, 5])),
                "rising" if R[i + 1, 3] > R[i, 3] else "falling",
            )
j = np.argmax(R[:, 3])
print(
    t,
    "max R %.3f at E %.3f" % (R[j, 3], R[j, 5]),
    "lowest E followed %.4f, R there %.4f" % (R[0, 5], R[0, 3]),
)
np.savetxt("br_%s.txt" % t, R, header="s x P residue T E")
