"""Island sizes against return time."""

import numpy as np

lam = {".95": 1.189, "1.0": 1.2133, "1.1": 1.2663, "1.3": 1.3942}
for k, l in lam.items():
    d = np.loadtxt("out/s_%s.txt.c" % k)
    d = d[(d[:, 5] < 0.35) & (d[:, 6] < 0.03) & (d[:, 1] > 1e-9)]
    print(
        k,
        "closed curves",
        len(d),
        "flip frac>0:",
        (d[:, 4] > 0).sum(),
        "periods",
        np.unique(d[:, 0], return_counts=True)[0][:15],
    )
    T = d[:, 2]
    e = np.arange(2, 14, 1.0)
    print(
        "   Tmax bin: n, max area, area*exp(lam*T)max:",
        [
            (
                int(a),
                int(m.sum()),
                float("%.2g" % d[m, 1].max()),
                float("%.2g" % (d[m, 1] * np.exp(l * T[m])).max()),
            )
            for a in e
            if (m := (T >= a) & (T < a + 1)).any()
        ],
    )
