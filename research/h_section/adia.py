# adiabatic invariant: action of the fast second rod at frozen (theta1,p1), along a trajectory of a light-second-rod pendulum
import numpy as np
from scipy.integrate import solve_ivp
from dpc import P


def action(p, E, a, p1, n=256):
    b = (np.arange(n) + 0.5) * 2 * np.pi / n
    c = p.K * np.cos(a - b)
    D = p.A * p.B - c * c
    # (B p1^2-2c p1 q+A q^2)=2D(E-V)
    d = (c * p1) ** 2 - p.A * (p.B * p1 * p1 - 2 * D * (E - p.V(a, b)))
    if d.min() <= 0:
        return np.nan  # second rod not whirling at frozen first rod
    return ((c * p1 + np.sqrt(d)) / p.A).mean(), ((c * p1 - np.sqrt(d)) / p.A).mean()


def run(m, l, E, a0, b0, s, T, nt):
    p = P(m, l)  # start theta1=a0, p1=0, theta2=b0, second rod whirling with sign s
    c = p.K * np.cos(a0 - b0)
    D = p.A * p.B - c * c
    q = s * np.sqrt(2 * D * (E - p.V(a0, b0)) / p.A)
    t = np.linspace(0, T, nt)
    y = solve_ivp(p.f, [0, T], [a0, b0, 0, q], rtol=1e-11, atol=1e-12, method="DOP853", t_eval=t).y
    I = np.full(nt, np.nan)
    for i in range(nt):
        r = action(p, E, y[0, i], y[2, i])
        if r is not np.nan:
            I[i] = r[0] if y[3, i] > 0 else r[1]
    return p, t, y, I


if __name__ == "__main__":
    for m in (0.03,):
        q = P(m, 1)
        E = (-q.g1 + q.g2) * 0.4
        for a0 in (0.3, 0.5, 0.7, 0.8, 0.9, 1.0, 1.1):
            p, t, y, I = run(m, 1, E, a0, 0, 1, 60, 3000)
            th = np.abs(y[1] / 2 / np.pi).max()
            print(
                m,
                a0,
                "nan",
                np.isnan(I).mean(),
                "I %.4f sd/mean %.4f" % (np.nanmean(I), np.nanstd(I) / abs(np.nanmean(I))),
                "turns",
                th,
                "E drift",
                np.ptp(p.H(y)),
            )
