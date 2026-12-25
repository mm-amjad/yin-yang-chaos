"""Table of h and e, and how they change with energy."""

from dp import *

for G in (9.81, 9.8):
    for n, a, b in (("h", -2.4320286, 1.7092), ("e", 0.9906881, 2.5432)):
        th, T, r = newton(a, b, -4.9, G)
        R, M = residue(th, T, -4.9, G)
        mu = 1 - 2 * R + 2 * np.sqrt(complex(R * (R - 1)))
        lam = np.log(max(abs(mu), 1 / abs(mu))) / T
        print(
            G,
            n,
            zvc(th, -4.9, G),
            th,
            T,
            r,
            "R",
            R,
            "mu",
            mu,
            "lam",
            lam,
            "w/l",
            2 * np.pi / T / lam if lam > 1e-9 else "",
            "detM",
            np.linalg.det(M),
            "eig",
            np.linalg.eigvals(M),
        )
G = 9.8
print("theta from t.. V(pi/2,0) at 9.81", -4.905)
# continuation of e in E
th, T, _ = newton(0.9906881, 2.5432, -4.9, 9.81)
for sgn in (1, -1):
    a, b = th, T
    for k in range(0, 41):
        E = -4.9 + sgn * k * 0.1
        try:
            a, b, r = newton(a, b, E, 9.81)
            R, _ = residue(a, b, E, 9.81)
        except Exception as ex:
            print(E, ex)
            break
        if k % 2 == 0 or k < 4:
            print("e E=%.2f th2=%.5f T=%.4f R=%.4f" % (E, a, b, R))
        if not np.isfinite(R) or r > 1e-8:
            break
# continuation of h downward to saddle
a, b, _ = newton(-2.4320286, 1.7092, -4.9, 9.81)
for E in np.linspace(-4.9, -9.80, 26):
    a, b, r = newton(a, b, E, 9.81)
    R, _ = residue(a, b, E, 9.81)
    print("h E=%.3f th2=%.5f T=%.5f R=%.2f %.1e" % (E, a, b, R, r))
