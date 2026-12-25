"""Quick summary of the first runs."""

import glob, os, numpy as np

print(
    "  m    l    s     N  cross% | reg&cross chaotic&non-cross reg&non | logv/lnT regular max, chaotic min | Eerr"
)
F = [0, 0]
for f in sorted(
    glob.glob("run/*"), key=lambda f: tuple(map(float, os.path.basename(f).split("_")))
):
    A = np.loadtxt(f)
    L = A[:, 1] / np.log(1000)
    r = L < 3
    c = A[:, 2] > 0
    print(
        "%4s %5s %5s" % tuple(os.path.basename(f).split("_")),
        len(A),
        "%5.1f" % (100 * c.mean()),
        "|",
        (r & c).sum(),
        (~r & ~c).sum(),
        (r & ~c).sum(),
        "| near threshold",
        ((L > 2) & (L < 5)).sum(),
        "%.0e" % np.abs(A[:, 5]).max(),
    )
