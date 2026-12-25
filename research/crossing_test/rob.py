"""Draws 12 cases to repeat with other settings."""

import random

L = [l.split() for l in open("cases") if l.strip()]
random.seed(20261225)
S = sorted(random.sample(L, 12), key=lambda t: [float(v) for v in t[:3]])
with open("jobsr", "w") as f:
    for t in S:
        for T, tol in ((500, "1e-10"), (1000, "1e-8"), (4000, "1e-10")):
            print(*t[:3], T, tol, file=f)
print(S)
