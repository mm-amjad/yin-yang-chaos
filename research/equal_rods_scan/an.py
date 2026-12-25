"""Summary of the first runs."""

import numpy as np, os

for E in [l.strip() for l in open("es")]:
    if not os.path.exists("run/" + E):
        continue
    A = np.loadtxt("run/" + E)
    r = A[:, 1] < 3 * np.log(1000)
    c = A[:, 2] > 0
    print(
        "%6s N %d crossed %4d | regular crossing %3d | chaotic not crossing %3d | regular not crossing %3d"
        % (E, len(A), c.sum(), (r & c).sum(), (~r & ~c).sum(), (r & ~c).sum())
    )
