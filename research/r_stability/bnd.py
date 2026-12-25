"""Compares it with the integrated residues in ../crossing_test/r_res.txt."""

import sys, numpy as np
from hill import *


def R(m, l, s, it):
    try:
        p, th, P, e, j = orbit(m, l, s, it=it)
    except ValueError:
        return np.nan
    if it > 5 and e > 1e-7:
        return np.nan
    try:
        q, abc = hill(p, th, P)
    except ValueError:
        return np.nan
    return Rhill(q) if it == 1 else Rnum(abc)


# classification of the cases
c = {1: [0, 0, []], 80: [0, 0, []]}
er = []
for l in open("../crossing_test/r_res.txt"):
    t = [float(v) for v in l.split()]
    if t[3] != t[3]:
        continue
    for it in c:
        r = R(*t[:3], it)
        ok = r == r
        if it == 1 and ok and t[2] > 0.1 and 0.02 < t[3] < 1.2:
            er.append((r - t[3]) / t[3])
        if not ok:
            c[it][2].append((*t[:4], "no value"))
            continue
        c[it][1] += 1
        a = (0 < r < 1) == (0 < t[3] < 1)
        c[it][0] += a
        if not a:
            c[it][2].append((*t[:4], round(r, 3)))
for it in c:
    print(it, c[it][0], "of", c[it][1], c[it][2])
print(
    "one-step relative error, s>=.25, R<1.2: median %.3f max %.3f"
    % (np.median(np.abs(er)), np.abs(er).max())
)
# highest energy where R=1, as fraction s; '-' none in (0.1,1)
print("s* : converged, one step")
for m in (0.1, 0.3, 1, 3, 10):
    for l in (0.6, 1, 1.25, 1.6):
        o = []
        for it in (80, 1):
            S = np.linspace(1, 0.03, 60)
            r = np.array([R(m, l, s, it) for s in S])
            v = None
            if r[0] > 1:
                o.append("unstable at top")
                continue
            for i in range(1, 60):
                if not (r[i] < 1):
                    if r[i] != r[i]:
                        o.append("lost %.2f" % S[i])
                    else:
                        o.append(
                            "%.3f"
                            % (S[i - 1] + (1 - r[i - 1]) / (r[i] - r[i - 1]) * (S[i] - S[i - 1]))
                        )
                    break
            else:
                o.append("stable to .03")
        print(m, l, *o, flush=True)
