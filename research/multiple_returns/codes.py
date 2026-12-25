# codes.py file.. : codes (n1..nk, signs dropped) by share of D, number seen, and entropy of the split
import numpy as np, sys

for f in sys.argv[1:]:
    A = np.loadtxt(f, dtype=int)[:, 2:]
    S = np.abs(A)
    print(f, len(A), "parity changes seen", sorted(set(np.sign(A[:, 0]))))
    for k in range(1, A.shape[1] + 1):
        c, n = np.unique(S[:, :k], axis=0, return_counts=True)
        o = np.argsort(-n)
        p = n / len(A)
        print(
            k,
            len(c),
            "H/k %.3f" % (-(p * np.log(p)).sum() / k),
            "; ".join("%s %.4f" % (" ".join(map(str, c[i])), p[i]) for i in o[:9]),
        )
