"""Largest connected pieces with the same crossing numbers."""

import numpy as np, sys
from scipy.ndimage import label

for f in sys.argv[1:]:
    A = np.loadtxt(f, dtype=int)
    N = A[:, :2].max() + 1
    ids = np.zeros(len(A), int)
    tot = len(A)
    res = []
    for k in range(A.shape[1] - 2):
        _, ids = np.unique(np.c_[ids, A[:, 2 + k]], axis=0, return_inverse=True)
        ids = ids.ravel()
        img = -np.ones((N, N), int)
        img[A[:, 0], A[:, 1]] = ids
        # connected components of equal symbol
        best = []
        cnt = np.bincount(ids)
        for q in np.argsort(-cnt)[:400]:
            if best and cnt[q] < best[min(9, len(best) - 1)][0]:
                break
            l, n = label(img == q)
            c = np.bincount(l.ravel())[1:]
            j = c.argmax()
            best.append((c[j], q))
            best.sort(reverse=True)
        b = best[0]
        row = A[np.where(ids == b[1])[0][0], 2 : 3 + k]
        res.append("%d: %.4f (%s)" % (k + 1, b[0] / tot, " ".join(map(str, row))))
    print(f, tot, "largest component after k returns:\n  " + "\n  ".join(res))
