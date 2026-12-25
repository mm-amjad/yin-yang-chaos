"""h, e and r at E = -4.9 J, equal uniform rods, on the Hill region V <= E. Writes hill_orbits.png."""

import numpy as np
from scipy.integrate import solve_ivp
from scipy.optimize import brentq
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

E, g = -4.9, 9.81
A, B, K = 4 / 3, 1 / 3, 0.5
G1, G2 = 1.5 * g, 0.5 * g
pi = np.pi
V = lambda a, b: -G1 * np.cos(a) - G2 * np.cos(b)


def f(t, y):
    a, b, u, v = y
    c = K * np.cos(a - b)
    s = K * np.sin(a - b)
    q = -s * v * v - G1 * np.sin(a)
    w = s * u * u - G2 * np.sin(b)
    D = A * B - c * c  # A a''+c b''=q, c a''+B b''=w
    return [u, v, (B * q - c * w) / D, (A * w - c * q) / D]


def T(y):
    a, b, u, v = y
    return 0.5 * (A * u * u + 2 * K * np.cos(a - b) * u * v + B * v * v)


def run(y, t, ev=None, **k):
    return solve_ivp(f, (0, t), y, method="DOP853", rtol=1e-12, atol=1e-12, events=ev, **k)


def level(b):
    return np.arccos(np.clip(-(E + G2 * np.cos(b)) / G1, -1, 1))  # zero velocity curve, theta1 >= 0


def stop(fun, d=0):
    e = lambda t, y: fun(y)
    e.terminal = True
    e.direction = d
    return e


def brake(c, lo, hi):
    # brake orbit through (0,c): start at rest on the zero velocity curve and hit theta1 = 0 at theta2 = c
    def miss(b):
        s = run([level(b), b, 0, 0], 20, stop(lambda y: y[0], -1))
        return s.y_events[0][0][1] - c

    x = np.linspace(lo, hi, 81)
    m = [miss(q) for q in x]
    out = []
    for i in range(80):
        if m[i] * m[i + 1] < 0 and abs(m[i] - m[i + 1]) < 1:
            b = brentq(miss, x[i], x[i + 1], xtol=1e-13)
            s = run([level(b), b, 0, 0], 20, stop(lambda y: y[0], -1), dense_output=True)
            q = s.sol(np.linspace(0, s.t[-1], 400))
            out.append((b, 4 * s.t[-1], np.hstack([q[:2], 2 * np.array([[0], [c]]) - q[:2, ::-1]])))
    return out


def rot():
    # rotating orbit: from (0,0) with the velocity direction chosen so that theta1 = 0 again at theta2 = pi
    def y0(k):
        d = np.array([0, 0, k, 1.0])
        return np.array([0, 0, *(d[2:] * np.sqrt((E - V(0, 0)) / T(d)))])

    def miss(k):
        s = run(y0(k), 20, stop(lambda y: y[1] - pi, 1))
        return s.y_events[0][0][0] if len(s.y_events[0]) else np.nan

    x = np.linspace(-1.5, 1, 126)
    m = [miss(q) for q in x]
    out = []
    for i in range(125):
        if m[i] * m[i + 1] < 0 and abs(m[i] - m[i + 1]) < 0.5:
            k = brentq(miss, x[i], x[i + 1], xtol=1e-13)
            s = run(y0(k), 20, stop(lambda y: y[1] - pi, 1), dense_output=True)
            tt = s.t[-1]
            q = s.sol(np.linspace(0, tt, 600))
            out.append((k, 2 * tt, y0(k), q))
    return out


def figure(H, Eo, R):
    fig, a = plt.subplots(figsize=(4.6, 5.6))
    y = np.linspace(-1.5 * pi, 1.5 * pi, 900)
    L = level(y)
    a.set_facecolor("#e3e3e3")
    a.fill_betweenx(y, -L, L, color="white")
    a.plot(L, y, "k--", lw=1.1)
    a.plot(-L, y, "k--", lw=1.1)
    r = np.hstack([-R[:2, ::-1], R[:2]])  # half a turn computed, the other half by symmetry
    r = np.hstack([r - [[0], [2 * pi]], r, r + [[0], [2 * pi]]])
    k = abs(r[1]) < 1.5 * pi
    a.plot(*(H - [[0], [2 * pi]]), color="#8b0000", lw=2.4)
    a.plot(*H, color="#00008b", lw=2.4)
    a.plot(*Eo, color="k", lw=2.4)
    a.plot(*r[:, k], color="#d95f02", lw=2.4)
    for x in (1.05, -1.9, 4.0):  # direction of motion
        j = np.argmin(abs(r[1] - x))
        a.annotate(
            "",
            r[:, j + 6],
            r[:, j - 6],
            arrowprops=dict(arrowstyle="-|>", color="#d95f02", lw=2, mutation_scale=16),
        )
    for t, x, z, c in (
        (r"$h_0$", 0.6, -3.25, "#8b0000"),
        (r"$h_1$", 0.68, 4.1, "#00008b"),
        (r"$e$", 1.12, 1.5, "k"),
        (r"$r$", -0.62, 1.3, "#d95f02"),
    ):
        a.text(x, z, t, color=c, fontsize=15, ha="center", va="center")
    a.set_xlim(-2.2, 2.2)
    a.set_ylim(-1.5 * pi, 1.5 * pi)
    a.set_xticks([-pi / 2, 0, pi / 2], [r"$-\pi/2$", "0", r"$\pi/2$"])
    a.set_yticks([-pi, 0, pi], [r"$-\pi$", "0", r"$\pi$"])
    a.set_xlabel(r"$\theta_1$", fontsize=13)
    a.set_ylabel(r"$\theta_2$", fontsize=13)
    fig.tight_layout()
    fig.savefig("hill_orbits.png", dpi=220)


if __name__ == "__main__":
    H = brake(pi, pi - 1.2, pi + 1.2)[0]
    Eo = [o for o in brake(0, -3, 3) if o[0] > 0][0]
    R = [o for o in rot() if (o[3][3] > 0).all()][0]
    print(
        "periods h %.5f e %.5f r %.5f s; largest theta1 on r %.3f"
        % (H[1], Eo[1], R[1], abs(R[3][0]).max())
    )
    figure(H[2], Eo[2], R[3])
