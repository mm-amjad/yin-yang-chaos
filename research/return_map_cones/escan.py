"""Escape rate and exponent from that."""

import numpy as np, sys

for f, k in ((x, int(x[-1])) for x in sys.argv[1:]):
    A = np.loadtxt(f)
    q = A[:, 0]
    n = len(A)
    S = [(q >= j).mean() for j in range(2, int(q.max()) + 1)]
    # fit survival between 90% and 10%
    j = np.arange(2, 2 + len(S))
    S = np.array(S)
    w = (S < 0.93) & (S > 0.05)
    g = -np.polyfit(j[w], np.log(S[w]), 1)[0]
    L = A[q >= q.max(), 2] if (q >= q.max()).sum() > 30 else A[q > 8, 2]
    l = L.mean()
    print(
        f,
        "escape rate per block %.4f" % g,
        "exponent per block %.3f" % l,
        "dim ~ %.4f" % (2 * (1 - g / l)),
        "survivors",
        (q >= q.max()).sum(),
        S[:4].round(3),
    )
