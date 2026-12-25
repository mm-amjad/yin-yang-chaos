"""Compiled version, with the section spanned by e and the manifold footprint."""

import numpy as np, sympy as sp
from numba import njit, prange
from scipy.interpolate import CubicSpline
import dp
from dp import t1, t2, p1, p2, F, J

Gv = 9.81
E0 = -4.9
sub = {dp.g: sp.Float(Gv)}


def gen(name, exprs, args):
    rep, red = sp.cse(exprs)
    s = "def %s(%s):\n" % (name, args)
    for a, b in rep:
        s += "    %s=%s\n" % (a, sp.pycode(b).replace("math.", ""))
    return s + "    return (" + ",".join(sp.pycode(r).replace("math.", "") for r in red) + ")\n"


v = sp.symbols("v1:5")
FF = [f.subs(sub) for f in F]
Jv = [sum(J[i][j].subs(sub) * v[j] for j in range(4)) for i in range(4)]
ns = {"sin": np.sin, "cos": np.cos}
exec(gen("fr", FF, "t1,t2,p1,p2"), ns)
exec(gen("fv", FF + Jv, "t1,t2,p1,p2,v1,v2,v3,v4"), ns)
fr = njit(inline="always", fastmath=True)(ns["fr"])
fv = njit(fastmath=True)(ns["fv"])


@njit
def rk(y, h):
    a, b, c, d = y
    k = fr(a, b, c, d)
    g = h / 2
    l = fr(a + g * k[0], b + g * k[1], c + g * k[2], d + g * k[3])
    m = fr(a + g * l[0], b + g * l[1], c + g * l[2], d + g * l[3])
    n = fr(a + h * m[0], b + h * m[1], c + h * m[2], d + h * m[3])
    s = h / 6
    return (
        a + s * (k[0] + 2 * l[0] + 2 * m[0] + n[0]),
        b + s * (k[1] + 2 * l[1] + 2 * m[1] + n[1]),
        c + s * (k[2] + 2 * l[2] + 2 * m[2] + n[2]),
        d + s * (k[3] + 2 * l[3] + 2 * m[3] + n[3]),
    )


# section curve
thE, TE, _ = dp.newton(0.9906881, 2.5432, E0, Gv)
a0 = dp.zvc(thE, E0, Gv)
sE = dp.flow([a0, thE, 0, 0], TE / 2, Gv, dense_output=True)
tt = np.linspace(0, TE / 2, 4001)
ye = sE.sol(tt)
o = np.argsort(ye[0])
cs = CubicSpline(ye[0][o], ye[1][o])
assert (np.diff(ye[0]) < 0).all()
xe = ye[0].min()
NX = 20001
gx = np.linspace(xe, a0, NX)
gf = cs(gx)
gd = cs(gx, 1)
dx = gx[1] - gx[0]


@njit
def fs(x):
    if x <= gx[0]:
        return gf[0] + gd[0] * (x - gx[0]), gd[0]
    if x >= gx[-1]:
        return gf[-1] + gd[-1] * (x - gx[-1]), gd[-1]
    i = min(int((x - gx[0]) / dx), NX - 2)
    s = (x - gx[i]) / dx
    v = (
        (1 + 2 * s) * (1 - s) ** 2 * gf[i]
        + s * (1 - s) ** 2 * dx * gd[i]
        + s * s * (3 - 2 * s) * gf[i + 1]
        + s * s * (s - 1) * dx * gd[i + 1]
    )
    return v, (1 - s) * gd[i] + s * gd[i + 1]


A = 4 / 3
B = 1 / 3


@njit
def energy(y):
    C = 0.5 * np.cos(y[0] - y[1])
    D = A * B - C * C
    return (B * y[2] ** 2 - 2 * C * y[2] * y[3] + A * y[3] ** 2) / (2 * D) - Gv * (
        1.5 * np.cos(y[0]) + 0.5 * np.cos(y[1])
    )


@njit
def lift(x, P, sg):
    # (theta1, ptilde1) on section -> state, sg=+1: S (gdot>0)
    f, d = fs(x)
    C = 0.5 * np.cos(x - f)
    K = E0 + Gv * (1.5 * np.cos(x) + 0.5 * np.cos(f))
    m1 = A + C * d
    m2 = C + B * d
    tMt = m1 + d * m2
    u = P / tMt
    n1, n2 = -m2, m1
    nMn = A * n1 * n1 + 2 * C * n1 * n2 + B * n2 * n2
    r = 2 * K - u * u * tMt
    if r < 0:
        return (np.nan, np.nan, np.nan, np.nan)
    w = np.sqrt(r / nMn) * sg
    if n2 - d * n1 < 0:
        w = -w
    q1 = u + w * n1
    q2 = u * d + w * n2
    return (x, f, A * q1 + C * q2, C * q1 + B * q2)


@njit
def pt(y):
    return y[2] + fs(y[0])[1] * y[3]


@njit
def nextsec(y, h, tmax):
    """integrate to next crossing of section (any 2pi copy). returns state,time,dir(+1 up in physical time),copy index"""
    tp = 2 * np.pi
    g0 = (y[1] - fs(y[0])[0]) / tp
    t = 0.0
    # nudge off section
    y = rk(y, h)
    t += h
    g = (y[1] - fs(y[0])[0]) / tp
    while abs(t) < tmax:
        z = rk(y, h)
        g1 = (z[1] - fs(z[0])[0]) / tp
        if np.floor(g) != np.floor(g1):
            k = np.floor(max(g, g1))
            lo, hi = 0.0, h
            # secant/bisection
            for _ in range(45):
                m = (lo + hi) / 2
                w = rk(y, m)
                gm = (w[1] - fs(w[0])[0]) / tp - k
                if (gm >= 0) == (g >= k):
                    lo = m
                else:
                    hi = m
            w = rk(y, (lo + hi) / 2)
            up = (1 if g1 > g else -1) * (1 if h > 0 else -1)
            return w, t + lo, up, int(k)
        y = z
        g = g1
        t += h
    return y, t, 0, 0


def curve_area(P):
    x, y = P[:, 0], P[:, 1]
    return 0.5 * np.sum(x * np.roll(y, -1) - np.roll(x, -1) * y)


KEmax = lambda x: None


@njit
def pmax(x):
    f, d = fs(x)
    C = 0.5 * np.cos(x - f)
    K = E0 + Gv * (1.5 * np.cos(x) + 0.5 * np.cos(f))
    return np.sqrt(max(0, 2 * K * (A + 2 * C * d + B * d * d)))


def footprint(N=2000, eps=1e-6):
    th, T, _ = dp.newton(-2.4320286, 1.7092, E0, Gv)
    y0 = [dp.zvc(th, E0, Gv), th, 0, 0]
    R, M = dp.residue(th, T, E0, Gv)
    w, V = np.linalg.eig(M)
    vu = np.real(V[:, np.argmax(abs(w))])
    s = dp.solve_ivp(
        dp.var, [0, T], np.r_[y0, np.eye(4).ravel()], args=(Gv,), dense_output=True, **dp.KW
    )
    res = []
    for t in np.arange(N) * T / N:
        Y = s.sol(t)
        v = Y[4:].reshape(4, 4) @ vu
        v /= np.linalg.norm(v)
        got = None
        for sg in (1, -1):
            z = nextsec(tuple(Y[:4] + sg * eps * v), 0.0025, 8.0)
            if z[2] == 1 and z[3] == 0:
                got = z
        res.append((got[0][0], pt(got[0]), got[0][2], got[0][3], got[1]) if got else (np.nan,) * 5)
    # orbit action
    q = s.sol(np.linspace(0, T, 4001))
    d = np.array([dp.f_(*q[:4, i], Gv)[:2] for i in range(4001)]).T
    act = np.trapezoid(q[2] * d[0] + q[3] * d[1], dx=T / 4000)
    return np.array(res), act, T, R
