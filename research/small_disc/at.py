"""Summary of the hypt runs."""

import numpy as np, glob, collections

d = collections.defaultdict(list)
for f in glob.glob("t_*.txt"):
    L = [l.split() for l in open(f).read().split("\n")[:-1]]
    d[f.rsplit("_", 1)[0]] += [list(map(float, x)) for x in L if len(x) == 8]
for k in sorted(d):
    A = np.array(d[k])
    T, s1, t1, t2 = A[:, 1], A[:, 3], A[:, 5], A[:, 6]
    with np.errstate(over="ignore"):
        h = (s1 * np.sin(t1 / 2) <= 1) | (s1**2 * np.tan(t1 / 2) * np.tan(t2 / 2) < 1)
    n = len(A)
    p = h.mean()
    q = np.quantile(T, [0, 0.25, 0.5, 0.75, 0.9])
    print(
        k,
        n,
        "B %.4f+-%.4f" % (p, (p * (1 - p) / n) ** 0.5),
        "meanT %.1f" % T.mean(),
        "failing T quant",
        np.quantile(T[h], [0.1, 0.5, 0.9]).round(1),
        "B by T bin",
        [
            (int(a), int(((T >= a) & (T < b)).sum()), round(h[(T >= a) & (T < b)].mean(), 3))
            for a, b in ((0, 5), (5, 10), (10, 20), (20, 40), (40, 80), (80, 1e9))
            if ((T >= a) & (T < b)).sum() > 0
        ],
    )
