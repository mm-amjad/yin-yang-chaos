# From-scratch check: physical double pendulum from the Lagrangian (sympy), full 4D orbit closure + monodromy.
import sympy as sp, numpy as np, subprocess, os, sys
from scipy.integrate import solve_ivp

a, b, u, v, p, q = sp.symbols("a b u v p q")
g = sp.Rational(981, 100)
# uniform rods m=l=1: centres at (sin a/2,-cos a/2) and (sin a+sin b/2, -cos a-cos b/2), I=1/12
xs = [
    (sp.sin(a) / 2, -sp.cos(a) / 2, u),
    (sp.sin(a) + sp.sin(b) / 2, -sp.cos(a) - sp.cos(b) / 2, v),
]
T = 0
V = 0
for X, Y, w in xs:
    dX = sp.diff(X, a) * u + sp.diff(X, b) * v
    dY = sp.diff(Y, a) * u + sp.diff(Y, b) * v
    T += (dX**2 + dY**2) / 2 + w**2 / 24
    V += g * Y
T = sp.simplify(T)
M = sp.Matrix([[sp.diff(T, i, j) for j in (u, v)] for i in (u, v)])
P = sp.Matrix([p, q])
H = (P.T * M.inv() * P)[0] / 2 + V
z = [a, b, p, q]
f = sp.Matrix([sp.diff(H, p), sp.diff(H, q), -sp.diff(H, a), -sp.diff(H, b)])
J = f.jacobian(z)
F = sp.lambdify(z, list(f), "numpy", cse=True)
JF = sp.lambdify(z, J, "numpy", cse=True)
HF = sp.lambdify(z, H, "numpy")


def rhs(t, y):
    d = np.array(F(*y[:4]), float)
    return (
        d if len(y) == 4 else np.r_[d, (np.array(JF(*y[:4]), float) @ y[4:].reshape(4, 4)).ravel()]
    )


def flow(y, T, m=False, tol=1e-12):
    y0 = np.r_[y, np.eye(4).ravel()] if m else y
    s = solve_ivp(rhs, [0, T], y0, method="DOP853", rtol=tol, atol=tol).y[:, -1]
    return (s[:4], s[4:].reshape(4, 4)) if m else s


import json

R = np.loadtxt(sys.argv[1])
out = []
for Et in map(float, sys.argv[2:]):
    r = R[np.argmin(abs(R[:, 5] - Et))]
    s, x, Pt, res, Tp, E = r
    subprocess.run(
        ["python3", "../multiple_returns/setup.py", str(float(s)), "h.txt"],
        env={**os.environ, "MR": "1", "LR": "1"},
        capture_output=True,
    )
    c = np.array(open("h.txt").read().split(), float)[6:]
    k = np.arange(len(c))
    G = (c * x ** (2 * k + 1)).sum()
    dG = ((2 * k + 1) * c * x ** (2 * k)).sum()
    best = None
    for qq in np.linspace(-6, 6, 4001):
        y = np.array([x, np.pi + G, Pt - dG * qq, qq])
        h = HF(*y) - E
        if best is not None and best[1] * h < 0:
            lo, hi = best[0], qq
            for _ in range(80):
                mid = (lo + hi) / 2
                hm = HF(x, np.pi + G, Pt - dG * mid, mid) - E
                hl = HF(x, np.pi + G, Pt - dG * lo, lo) - E
                if hl * hm <= 0:
                    hi = mid
                else:
                    lo = mid
            y = np.array([x, np.pi + G, Pt - dG * lo, lo])
            d = F(*y)
            if d[1] - dG * d[0] > 0:
                # full closure, possibly modulo reflection theta->-theta and 2pi shifts
                for sg in (1, -1):
                    e = flow(y, Tp)
                    w = sg * e
                    n = round((w[1] - y[1]) / (2 * np.pi))
                    err = np.linalg.norm(w - y - [0, 2 * np.pi * n, 0, 0])
                    if err < 1e-2:
                        yy, TT = y.copy(), Tp
                        for it in range(6):  # Newton on (y,T), energy fixed, phase fixed
                            e, Mo = flow(yy, TT, True)
                            rr = sg * e - yy - np.array([0, 2 * np.pi * n, 0, 0])
                            A = np.zeros((6, 5))
                            A[:4, :4] = sg * Mo - np.eye(4)
                            A[:4, 4] = sg * rhs(0, e)
                            A[4, :4] = [-t for t in rhs(0, yy)[2:]] + list(rhs(0, yy)[:2])
                            A[5, :4] = rhs(0, yy)
                            dl = np.linalg.lstsq(A, -np.r_[rr, HF(*yy) - E, 0], rcond=None)[0]
                            yy += dl[:4]
                            TT += dl[4]
                        e, Mo = flow(yy, TT, True)
                        rr = np.linalg.norm(sg * e - yy - np.array([0, 2 * np.pi * n, 0, 0]))
                        tr = np.trace(sg * Mo)
                        print(
                            f"E {E:.4f} first code T {Tp:.5f} R {res:.4f} | this code T {TT:.5f} R {(4-tr)/4:.4f} closure {rr:.1e} H-E {HF(*yy)-E:.1e} mirror {sg} n {n} det {np.linalg.det(Mo):.6f}"
                        )
        best = (qq, h)
