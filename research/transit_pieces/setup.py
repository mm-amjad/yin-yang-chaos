"""setup.py s file: curve of h."""

import sys, os, numpy as np
from core import *

s_ = float(sys.argv[1])
fn = sys.argv[2]
E = -(GA - GB) * g * (1 - 2 * s_)
o = orbit(E, np.pi, 3.1420, 5.5, 90)
if not o:
    print("noh")
    sys.exit(1)
b, T, R, S = o[0]
deg = 11
a = zvc(b, E)
s = solve_ivp(
    f,
    [0, T / 4],
    [a, b, 0, 0],
    rtol=1e-13,
    atol=1e-13,
    method="DOP853",
    t_eval=T / 4 * (1 - np.cos(np.linspace(0, np.pi, 200))) / 2,
)
x = s.y[0]
y = s.y[1] - np.pi
m = x > 1e-3 * a
X = np.array([(x[m] / a) ** (2 * k) for k in range(deg)]).T
c = np.linalg.lstsq(X, y[m] / (x[m] / a), rcond=None)[0]
res = np.abs(X @ c * (x[m] / a) - y[m]).max()
c = c / a ** (2 * np.arange(deg) + 1)
open(fn, "w").write(" ".join("%.17g" % v for v in [E, a, S, 0, T, deg, *c]))
print("nh%d res%.0e R%.3g" % (len(o), res, R))
