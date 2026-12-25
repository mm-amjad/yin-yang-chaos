"""Orbit e at E=-4.9 J: tabulate theta2=f(theta1) and f' (exact slope thetadot2/thetadot1); write e_section.txt."""

import sys

sys.path.insert(0, "../chaos_measure")
from core import *
from scipy.interpolate import CubicHermiteSpline

E = -4.9
b, T, R, S = min(orbit(E, 0, 0.5, 1.5, 40), key=lambda o: abs(o[0] - 0.99))
a = zvc(b, E)
s = solve_ivp(
    f, [0, T / 4], [a, b, 0, 0], rtol=1e-13, atol=1e-13, method="DOP853", dense_output=True
)
y = s.sol(T / 4 * np.linspace(0, 1, 20001)[1:])
u, v = vel(y)
o = np.argsort(y[0])
g_ = CubicHermiteSpline(y[0][o], y[1][o], (v / u)[o])
n = 4000
xx = np.linspace(0, a, n + 1)
sl = g_(xx, 1)
sl[-1] = (v / u)[0]
val = g_(xx)
val[0] = 0
val[-1] = b
print(
    "e: th1,th2",
    a,
    b,
    "T",
    T,
    "residue",
    R,
    "area",
    S,
    "slope at 0",
    sl[0],
    "min slope",
    sl.min(),
    "monotone theta1",
    np.all(np.diff(y[0]) < 0),
)
open("e_section.txt", "w").write(
    "%.17g %.17g %d\n" % (E, a, n) + "\n".join("%.17g %.17g" % p for p in zip(val, sl))
)
