"""Compares the two."""

import numpy as np, sys

for f in sys.argv[1:]:
    A = np.loadtxt("t" + f)
    B = np.loadtxt("c" + f)
    C = np.loadtxt("d" + f)
    T = C[:, 1]
    print(
        f,
        len(A),
        "failed or outside: first code",
        (A[:, 0] < 0).sum(),
        "this code",
        (B[:, 0] < 0).sum(),
    )
    for nm, X, Y in (
        ("first code against this code", A, C),
        ("this code against a tighter tolerance", B, C),
    ):
        bad = X[:, 0] != Y[:, 0]
        dz = np.hypot(X[:, 2] - Y[:, 2], X[:, 3] - Y[:, 3])
        print(nm, "code differs", bad.sum())
        for lo, hi in ((0, 5), (5, 10), (10, 15), (15, 20), (20, 30), (30, 1e9)):
            m = (T >= lo) & (T < hi)
            print(
                "  T %g-%g N %d code %d endpoint>1e-6 %d >1e-2 %d"
                % (lo, hi, m.sum(), (bad & m).sum(), (dz[m] > 1e-6).sum(), (dz[m] > 1e-2).sum())
            )
    i = np.where((A[:, 0] != C[:, 0]) & (T < 15))[0]
    print(i[:8], A[i][:8], C[i][:8])
    for k in (1, 5, 4, 6, 8):
        print(
            k,
            "share first code %.4f this code %.4f" % ((A[:, 0] == k).mean(), (C[:, 0] == k).mean()),
            end="; ",
        )
    print()
