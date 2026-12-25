"""Summary of fac."""

import numpy as np, sys

for f in sys.argv[1:]:
    A = np.loadtxt(f)
    n = A[:, 0].astype(int)
    B = A[:, 11] > 0
    print(
        f,
        len(A),
        "time mismatch",
        np.abs(A[:, 1] - A[:, 12]).max(),
        "B %.4f" % B.mean(),
        "log growth in/laps/out",
        A[:, 4:7].mean(0).round(3),
        "times in/out/total",
        A[:, 2].mean().round(3),
        A[:, 3].mean().round(3),
        A[:, 1].mean().round(3),
        "mean n %.2f" % n.mean(),
    )
    print(" n  share  B|n  meanT  g_in g_laps g_out  median sigma  P(theta1<.1)")
    for k in range(0, 16):
        q = n == k
        if q.sum() > 15:
            print(
                "%2d %.4f %.3f %.2f  %.2f %.2f %.2f  %.1f  %.3f  share of B %.3f"
                % (
                    k,
                    q.mean(),
                    B[q].mean(),
                    A[q, 1].mean(),
                    *A[q, 4:7].mean(0),
                    np.median(A[q, 8]),
                    (np.minimum(A[q, 9], A[q, 10]) < 0.1).mean(),
                    (B & q).sum() / B.sum(),
                )
            )
