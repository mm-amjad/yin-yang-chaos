"""Share of D where the cone condition fails."""

import numpy as np, sys

A = np.array(
    [
        l.split()
        for l in sum([open(f).read().split("\n") for f in sys.argv[1:]], [])
        if l and l != "fail"
    ],
    float,
)
s0, s1, s2, t1, t2, de = A[:, 2:8].T
n = len(A)
print("n", n, "max rel det err", de.max(), np.median(de))
print(
    "sigma quantiles 0,.1,1,10,50,90%",
    np.quantile(s1, [0, 0.001, 0.01, 0.1, 0.5, 0.9]).round(2),
    "mean log",
    np.log(s1).mean(),
    "mean log sin",
    np.log(np.sin(t1)).mean(),
)
h2 = s1**2 * np.tan(t1 / 2) * np.tan(t2 / 2) < 1
h1 = s1 * np.sin(t1 / 2) <= 1
print("fail cone", h2.mean(), "fail expand", h1.mean(), "B", (h1 | h2).mean())
print("P(theta<t)/t", [(t, round((t1 < t).mean() / t, 2)) for t in (0.3, 0.1, 0.03, 0.01, 0.003)])
