# symmetric rotating periodic orbits: (0,0) -> (0,pi)
from core import *


def st(w, E):
    k = np.sqrt(2 * (E + 2 * g))
    D = np.sqrt(A * B - K * K)
    return np.array(
        [
            0,
            0,
            np.sqrt(A) * k * np.cos(w),
            K / np.sqrt(A) * k * np.cos(w) + D / np.sqrt(A) * k * np.sin(w),
        ]
    )


def half(w, E):
    ev = lambda t, y: y[1] - np.pi
    ev.terminal = True
    ev2 = lambda t, y: y[1] + np.pi
    ev2.terminal = True
    s = solve_ivp(f, [0, 6], st(w, E), events=[ev, ev2], rtol=1e-10, atol=1e-10, method="DOP853")
    return (s.y[0, -1], s.t[-1]) if len(s.t_events[0]) else (np.nan, np.nan)


import sys

for E in map(float, sys.argv[1:]):
    W = np.linspace(0, np.pi, 241)
    r = np.array([half(w, E) for w in W])
    out = []
    for i in range(240):
        if r[i, 0] * r[i + 1, 0] < 0 and abs(r[i, 0] - r[i + 1, 0]) < 1.2:
            try:
                w = brentq(lambda x: half(x, E)[0], W[i], W[i + 1], xtol=1e-11)
                T = 2 * half(w, E)[1]
            except ValueError:
                continue
            if abs(half(w, E)[0]) > 1e-6:
                continue
            M = (
                solve_ivp(
                    fv,
                    [0, T],
                    np.r_[st(w, E), np.eye(4).ravel()],
                    rtol=1e-10,
                    atol=1e-10,
                    method="DOP853",
                )
                .y[4:, -1]
                .reshape(4, 4)
            )
            out.append("w=%.4f T=%.3f R=%.4g" % (w, T, (4 - np.trace(M)) / 4))
    print(E, out, flush=True)
