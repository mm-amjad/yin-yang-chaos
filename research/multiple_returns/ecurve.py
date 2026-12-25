# ecurve.py s out : table x f f' of the in-phase brake orbit e as a graph theta2=f(theta1), theta1>=0
import sys
from core import *

s_ = float(sys.argv[1])
E = -(GA - GB) * g * (1 - 2 * s_)
for o in orbit(E, 0, 0.05, 3.1, 80):
    b, T, R, S = o
    a = zvc(b, E)
    s = solve_ivp(
        f,
        [0, T / 4],
        [a, b, 0, 0],
        rtol=1e-13,
        atol=1e-13,
        method="DOP853",
        t_eval=T / 4 * (1 - np.cos(np.linspace(0, np.pi, 1500))) / 2,
    )
    x, y = s.y[0][::-1], s.y[1][::-1]
    mono = np.all(np.diff(x) > -1e-12)
    print("e: b %.4f a %.4f T %.4f R %.4f S %.4f graph %s" % (b, a, T, R, S, mono))
    if mono:
        x[0] = y[0] = 0
        np.savetxt(sys.argv[2], np.c_[x, y], header=str(len(x)), comments="")
        break
