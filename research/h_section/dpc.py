# general double pendulum of uniform rods, m1=l1=1, m2=m, l2=l; symmetric brake orbits h (through theta=(0,pi)) and e (through (0,0))
import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
from scipy.interpolate import CubicHermiteSpline

g = 9.81


class P:
    def __init__(s, m, l):
        s.m, s.l = m, l
        s.A = 1 / 3 + m
        s.B = m * l * l / 3
        s.K = m * l / 2
        s.g1 = (0.5 + m) * g
        s.g2 = m * l / 2 * g

    def f(s, t, y):
        a, b, p, q = y[:4]
        S = s.K * np.sin(a - b)
        c = s.K * np.cos(a - b)
        D = s.A * s.B - c * c
        u = (s.B * p - c * q) / D
        v = (s.A * q - c * p) / D
        return [u, v, -S * u * v - s.g1 * np.sin(a), S * u * v - s.g2 * np.sin(b)]

    def V(s, a, b):
        return -s.g1 * np.cos(a) - s.g2 * np.cos(b)

    def vel(s, y):
        a, b, p, q = y
        c = s.K * np.cos(a - b)
        D = s.A * s.B - c * c
        return (s.B * p - c * q) / D, (s.A * q - c * p) / D

    def H(s, y):
        u, v = s.vel(y)
        return 0.5 * (u * y[2] + v * y[3]) + s.V(y[0], y[1])

    def zvc(s, b, E):
        x = (-E - s.g2 * np.cos(b)) / s.g1
        return np.arccos(x) if abs(x) < 1 else None

    def J(s, y, h=1e-6):
        return np.array(
            [
                (np.array(s.f(0, y + h * e)) - np.array(s.f(0, y - h * e))) / (2 * h)
                for e in np.eye(4)
            ]
        ).T

    def shot(s, b, E, c):
        a = s.zvc(b, E)
        ev = lambda t, y: y[0]
        ev.terminal = True
        r = solve_ivp(
            s.f, [0, 30], [a, b, 0, 0], events=ev, rtol=1e-12, atol=1e-12, method="DOP853"
        )
        return r.y[1, -1] - c, r.t[-1]

    def orbit(s, E, c, lo, hi, n=60):
        bs = [b for b in np.linspace(lo, hi, n) if s.zvc(b, E) is not None]
        r = [s.shot(b, E, c)[0] for b in bs]
        out = []
        fv = lambda t, z: np.concatenate(
            [s.f(t, z[:4]), (s.J(z[:4]) @ z[4:].reshape(4, 4)).ravel()]
        )
        for i in range(len(bs) - 1):
            if r[i] * r[i + 1] < 0 and abs(r[i] - r[i + 1]) < 2:
                b = brentq(lambda x: s.shot(x, E, c)[0], bs[i], bs[i + 1], xtol=1e-13)
                T = 4 * s.shot(b, E, c)[1]
                y0 = np.array([s.zvc(b, E), b, 0, 0])
                z = solve_ivp(
                    fv,
                    [0, T],
                    np.r_[y0, np.eye(4).ravel()],
                    rtol=1e-11,
                    atol=1e-11,
                    method="DOP853",
                ).y[:, -1]
                tr = np.trace(z[4:].reshape(4, 4)) - 2
                close = np.abs(z[:4] - y0).max()
                w = solve_ivp(
                    lambda t, z: s.f(t, z[:4]) + [np.dot(z[2:4], s.vel(z[:4]))],
                    [0, T],
                    np.r_[y0, 0],
                    rtol=1e-11,
                    atol=1e-11,
                ).y[4, -1]
                lam = np.log(abs(tr / 2) + np.sqrt(tr * tr / 4 - 1)) / T if abs(tr) > 2 else 0.0
                out.append(dict(b=b, T=T, R=(2 - tr) / 4, S=w, lam=lam, close=close, a=y0[0]))
        return out

    def table(s, o, E, c, n=4000, kap=0.0):
        r = solve_ivp(
            s.f,
            [0, o["T"] / 4],
            [o["a"], o["b"], 0, 0],
            rtol=1e-13,
            atol=1e-13,
            method="DOP853",
            dense_output=True,
        )
        y = r.sol(o["T"] / 4 * np.linspace(0, 1, 20001)[1:])
        u, v = s.vel(y)
        y[0] += kap * y[1]
        u = u + kap * v
        mono = bool(np.all(np.diff(y[0]) < 0))
        k = np.argsort(y[0])
        sp = CubicHermiteSpline(y[0][k], y[1][k] - c, (v / u)[k])
        xx = np.linspace(0, o["a"] + kap * o["b"], n + 1)
        sl = sp(xx, 1)
        val = sp(xx)
        sl[-1] = (v / u)[0]
        val[0] = 0
        val[-1] = o["b"] - c
        return mono, val, sl

    def vol(s, E, n=2000):
        tb = (np.arange(n) + 0.5) * 2 * np.pi / n
        xa, w = np.polynomial.legendre.leggauss(200)
        V = 0
        for t in tb:
            z = (-E - s.g2 * np.cos(t)) / s.g1
            if z >= 1:
                continue
            am = np.arccos(max(z, -1))
            al = am * xa
            V += am * np.sum(w * np.sqrt(s.A * s.B - (s.K * np.cos(al - t)) ** 2)) * 2 * np.pi / n
        return 2 * np.pi * V


def ebrake(b, t, m, l, E):
    """refine brake orbit through (0,0) by Newton (quarter period t); closure-checked monodromy"""
    from scipy.optimize import fsolve

    p = P(m, l)
    F = lambda z: solve_ivp(
        p.f, [0, z[1]], [p.zvc(z[0], E), z[0], 0, 0], rtol=1e-12, atol=1e-12, method="DOP853"
    ).y[:2, -1]
    (b, t), _, ok, _ = fsolve(F, [b, t], full_output=True, xtol=1e-13)
    T = 4 * t
    y0 = np.array([p.zvc(b, E), b, 0, 0])
    fv = lambda t, z: np.concatenate([p.f(t, z[:4]), (p.J(z[:4]) @ z[4:].reshape(4, 4)).ravel()])
    z = solve_ivp(
        fv, [0, T], np.r_[y0, np.eye(4).ravel()], rtol=1e-12, atol=1e-12, method="DOP853"
    ).y[:, -1]
    tr = np.trace(z[4:].reshape(4, 4)) - 2
    w = solve_ivp(
        lambda t, z: p.f(t, z[:4]) + [np.dot(z[2:4], p.vel(z[:4]))],
        [0, T],
        np.r_[y0, 0],
        rtol=1e-11,
        atol=1e-11,
    ).y[4, -1]
    return dict(
        b=b,
        T=T,
        R=(2 - tr) / 4,
        S=w,
        lam=np.log(abs(tr / 2) + np.sqrt(tr * tr / 4 - 1)) / T if abs(tr) > 2 else 0.0,
        close=np.abs(z[:4] - y0).max(),
        a=y0[0],
    )


def setup(m, l, E, name, b=None, t=None, kap=0.0):
    p = P(m, l)
    h = p.orbit(E, np.pi, 3.15, 4.6, 60)[0]
    V = p.vol(E)
    mh, hv, hd = p.table(h, E, np.pi)
    if b is None:
        e = dict(a=1.0, b=0.0, S=0.0, T=0, R=0, lam=0)
        me, ev, ed = True, 0 * hv, 0 * hv
    else:
        e = ebrake(b, t, m, l, E)
        me, ev, ed = p.table(e, E, 0, kap=kap)
    print(name, "m", m, "l", l, "E", E, "V", V)
    print("  h", h)
    print("  e", e)
    print("  mono", mh, me, flush=True)
    with open(name + ".tab", "w") as f:
        f.write(
            "%.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %.17g %d\n"
            % (m, l, E, h["a"], h["S"], V, e["a"] + kap * e["b"], kap, h["T"], len(hv) - 1)
        )
        for r in zip(hv, hd, ev, ed):
            f.write("%.17g %.17g %.17g %.17g\n" % r)
    return h, e, V


if __name__ == "__main__":
    setup(1, 1, -4.9, "eq49", 0.990688, 2.54319 / 4)
    setup(1, 1, -3.5, "eq35", 1.012788, 2.573988 / 4)
    setup(3, 1.25, 6.38, "hv", 1.0931233, 3.051587 / 4, 0.3)
    setup(1, 1, 1.0, "eq1", 1.1033, 2.706755 / 4)
    for m in (0.03, 0.1, 0.3):
        q = P(m, 1)
        setup(m, 1, (-q.g1 + q.g2) * 0.4, "m%g" % m)
