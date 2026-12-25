# independent implementation: analytic Jacobian from sympy, numba DOP-like RK8? use fixed-step Gauss/RK via scipy DOP853
import numpy as np, sympy as sp
from scipy.integrate import solve_ivp
from scipy.optimize import brentq

t1, t2, p1, p2, g = sp.symbols("t1 t2 p1 p2 g", real=True)
A = sp.Rational(1, 4) + 1 + sp.Rational(1, 12)
B = sp.Rational(1, 4) + sp.Rational(1, 12)
C = sp.cos(t1 - t2) / 2
D = A * B - C**2
H = (B * p1**2 - 2 * C * p1 * p2 + A * p2**2) / (2 * D) - g * (
    sp.Rational(3, 2) * sp.cos(t1) + sp.cos(t2) / 2
)
z = [t1, t2, p1, p2]
F = [sp.diff(H, p1), sp.diff(H, p2), -sp.diff(H, t1), -sp.diff(H, t2)]
J = [[sp.diff(f, v) for v in z] for f in F]
f_ = sp.lambdify(z + [g], F, "math", cse=True)
J_ = sp.lambdify(z + [g], J, "math", cse=True)
H_ = sp.lambdify(z + [g], H, "numpy")
Fnp = sp.lambdify(z + [g], F, "numpy", cse=True)
Jnp = sp.lambdify(z + [g], J, "numpy", cse=True)
KW = dict(method="DOP853", rtol=1e-13, atol=1e-13)


def flow(y, T, G, **k):
    return solve_ivp(lambda t, y: f_(*y, G), [0, T], y, **{**KW, **k})


def var(t, Y, G):
    y = Y[:4]
    return np.concatenate([f_(*y, G), (np.array(J_(*y, G)) @ Y[4:].reshape(4, 4)).ravel()])


def mono(y, T, G, **k):
    s = solve_ivp(var, [0, T], np.r_[y, np.eye(4).ravel()], args=(G,), **{**KW, **k})
    return s


def zvc(th2, E, G):
    c = (-E / G - np.cos(th2) / 2) / 1.5
    return np.arccos(c) if abs(c) <= 1 else np.nan


def shoot(th2, T, E, G):
    s = flow([zvc(th2, E, G), th2, 0, 0], T / 2, G)
    return s.y[:, -1]


def newton(th2, T, E, G):
    # solve p(T/2)=0 in (th2,T)
    x = np.array([th2, T], float)
    for _ in range(30):
        F0 = shoot(*x, E, G)[2:]
        h = 1e-6
        Jm = np.column_stack(
            [
                (shoot(x[0] + h, x[1], E, G)[2:] - shoot(x[0] - h, x[1], E, G)[2:]) / (2 * h),
                (shoot(x[0], x[1] + h, E, G)[2:] - shoot(x[0], x[1] - h, E, G)[2:]) / (2 * h),
            ]
        )
        d = np.linalg.solve(Jm, -F0)
        x += d
        if abs(d).max() < 1e-11:
            break
    return x[0], x[1], abs(F0).max()


def residue(th2, T, E, G):
    M = mono([zvc(th2, E, G), th2, 0, 0], T, G).y[4:, -1].reshape(4, 4)
    return (4 - np.trace(M)) / 4, M
