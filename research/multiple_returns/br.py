"""Prints one branch of periodic orbits."""

import sys
from hs import *

s, k, x, P = float(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3]), float(sys.argv[4])
lo, hi = map(float, sys.argv[5:7])
t = sys.argv[7]
R = follow(s, k, x, P, -0.004, lo, t)[::-1][:-1] + follow(s, k, x, P, 0.004, hi, t)
for r in R[:: max(1, len(R) // 30)] + [R[-1]]:
    print("s %.6f x %.6f P %.6f R %.4f T %.5f E %.4f" % r)
