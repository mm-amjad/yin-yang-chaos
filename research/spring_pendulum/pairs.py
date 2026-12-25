"""Pairs neighbouring energies where an orbit becomes stable."""

import numpy as np, glob

out = []
for f in glob.glob("out/r_*.txt"):
    d = np.array([list(map(float, l.split())) for l in open(f) if len(l.split()) == 6])
    Es = np.unique(d[:, 0])
    for a, b in zip(Es[:-1], Es[1:]):
        A = d[d[:, 0] == a]
        B = d[d[:, 0] == b]
        for r in A:
            m = B[(B[:, 2] == r[2]) & (abs(B[:, 3] - r[3]) < 0.08) & (abs(B[:, 5] - r[5]) < 0.05)]
            if len(m) == 0:
                continue
            q = m[np.argmin(abs(m[:, 1] - r[1]))]
            if (r[4] - 0.4) * (q[4] - 0.4) < 0:
                out.append((r[3], a, r[1], b, q[1], int(r[2])))
out.sort(reverse=True)
print(len(out), "long T:", [round(o[0], 2) for o in out[:10]])
rng = np.random.default_rng(0)
sel = (
    out[:160] + [out[i] for i in rng.permutation(np.arange(160, len(out)))[:120]]
    if len(out) > 160
    else out
)
for k in range(4):
    open("out/p%d" % k, "w").writelines("%.8f %.12f %.8f %.12f %d\n" % o[1:] for o in sel[k::4])
