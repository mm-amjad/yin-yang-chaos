"""The same for the symmetric orbits."""

import numpy as np, glob
from scipy.integrate import solve_ivp


def lam(E, k=4):
    a = np.sqrt(2 * (E - 1 + 1 / (2 * k)) / k)
    T = 2 * np.pi / np.sqrt(k)
    r = lambda t: 1 - 1 / k + a * np.cos(np.sqrt(k) * t)
    M = solve_ivp(
        lambda t, z: [z[1] / r(t) ** 2, r(t) * z[0], z[3] / r(t) ** 2, r(t) * z[2]],
        [0, T],
        [1, 0, 0, 1],
        rtol=1e-9,
        atol=1e-9,
    ).y[:, -1]
    tr = M[0] + M[3]
    return np.log((tr + np.sqrt(tr * tr - 4)) / 2) / T


d = np.vstack([np.loadtxt(f, ndmin=2, usecols=range(9)) for f in glob.glob("out/y_*.txt")])
d = d[(d[:, 6] > 0)]
L = np.array([lam(e) for e in d[:, 0]])
Tm = np.maximum(d[:, 3], d[:, 4])
z = L * Tm
np.save("out/sy.npy", np.c_[d, L, z])
print("lambda range", L.min(), L.max(), "n", len(d))
for a in np.arange(5, 18, 1):
    m = (z >= a) & (z < a + 1)
    if m.any():
        print(
            a,
            m.sum(),
            "max area %.2e" % d[m, 6].max(),
            "max area*e^z %.3g" % (d[m, 6] * np.exp(z[m])).max(),
            "max area*e^2z %.3g" % (d[m, 6] * np.exp(2 * z[m])).max(),
        )
