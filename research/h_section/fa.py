"""Counts regular starts."""

import numpy as np

for n in ("eq49", "eq35", "hv", "eq1", "m0.03", "m0.1", "m0.3"):
    f = np.loadtxt("d/f_" + n)
    L = f[:, 2]
    L2 = f[:, 3]
    md = np.median(L)
    lam = 0
    print(
        n,
        len(f),
        "median %.3f 1-99%% %.3f %.3f min %.4f" % (md, *np.percentile(L, [1, 99]), L.min()),
        "<.1med",
        (L2 < 0.1 * md).sum(),
        "<.5med",
        (L2 < 0.5 * md).sum(),
        "abs<.03",
        (L2 < 0.03).sum(),
        "crossings med",
        np.median(f[:, 4]),
        "dE max",
        f[:, 6].max(),
    )
