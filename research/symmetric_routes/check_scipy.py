# separate check: angular velocities, second-order equations, scipy DOP853; the C++ code uses momenta
import numpy as np, sys
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

m = l = 1.0
g = 9.81
A = 1 / 3 + m
B = m * l * l / 3
K = m * l / 2
G1 = (0.5 + m) * g
G2 = K * g


def f(t, y):
    a, b, u, v = y
    c = K * np.cos(a - b)
    s = K * np.sin(a - b)
    D = A * B - c * c
    r1 = -s * v * v - G1 * np.sin(a)
    r2 = s * u * u - G2 * np.sin(b)
    return [u, v, (B * r1 - c * r2) / D, (A * r2 - c * r1) / D]


E = -9.81 * (1 - 2 * 0.247)


def run(d, T):
    b = 2 * np.pi * (-0.0081929797) + d
    a = np.arccos((-E - G2 * np.cos(b)) / G1)
    return solve_ivp(
        f, (0, T), [a, b, 0, 0], method="DOP853", rtol=1e-12, atol=1e-12, dense_output=True
    )


P = 2 * 4.77612
for d in (0, 1e-5, 1e-4, 1e-3):
    s = run(d, 400)
    n = np.arange(1, int(400 / P))
    y = s.sol(n * P)
    k = np.round((y[1] - s.y[1][0]) / (2 * np.pi))
    dev = np.hypot(
        np.angle(np.exp(1j * (y[1] - s.y[1][0]))), np.angle(np.exp(1j * (y[0] - s.y[0][0])))
    )
    b = s.sol(np.linspace(0, 400, 120001))[1]
    cr = np.sum(np.diff(np.floor((b - np.pi) / (2 * np.pi))) != 0)
    print(
        "offset",
        d,
        "max deviation at multiples of period: first 30 %.2g, all %.2g"
        % (dev[:30].max(), dev.max()),
        "crossings of theta2=pi",
        cr,
        flush=True,
    )
