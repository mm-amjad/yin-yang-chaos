"""Hill region plots, equal uniform rods. trips.png: single trips at -4.9 J with n = 1, 2, 3, 5 crossings of e. stable15.png: the three stable orbits with code 1 5."""

import sys

sys.path.insert(0, "../orbit_figures")
import numpy as np, hill_orbits as H
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from find import refine, resid, start, batch

pi = np.pi
OR = "#d95f02"


def geo(E):
    H.E = E
    h = H.brake(pi, pi - 1.2, pi + 1.2)[0][2]
    e = [o for o in H.brake(0, -3, 3) if o[0] > 0][0][2]
    j = np.argsort(h[0])
    fh = lambda a: np.interp(a, h[0][j], h[1][j])  # h_1; h_0 is 2 pi lower
    i = np.argsort(e[0])
    fe = lambda a: np.interp(a, e[0][i], e[1][i])
    return h, e, fh, fe


def base(a, h, e, lo, hi, labels=False):
    y = np.linspace(lo, hi, 900)
    L = H.level(y)
    a.set_facecolor("#e3e3e3")
    a.fill_betweenx(y, -L, L, color="white")
    a.plot(L, y, "k--", lw=0.8)
    a.plot(-L, y, "k--", lw=0.8)
    for k in range(-2, 3):
        a.plot(h[0], h[1] + 2 * pi * k, color="#8b0000" if k == -1 else "#00008b", lw=1.8)
        a.plot(e[0], e[1] + 2 * pi * k, "k", lw=1.8)
    a.set_xlim(-1.75, 1.75)
    a.set_ylim(lo, hi)
    a.set_xticks([-pi / 2, 0, pi / 2], [r"$-\pi/2$", "0", r"$\pi/2$"])
    a.set_xlabel(r"$\theta_1$", fontsize=12)


def arrows(a, q, at):
    n = q.shape[1]
    s = np.r_[0, np.cumsum(np.hypot(*np.diff(q)))]
    for x in at:
        i = np.searchsorted(s, x * s[-1])
        j = min(i + max(2, n // 150), n - 1)
        a.annotate(
            "",
            q[:, j],
            q[:, i],
            arrowprops=dict(arrowstyle="-|>", color=OR, lw=1.6, mutation_scale=13),
        )


def trip(y0, fh, fe, T=12):
    s = H.run(y0, T, dense_output=True)
    t = np.arange(0, T, 0.002)
    q = s.sol(t)[:2]
    lo = q[1] - (fh(q[0]) - 2 * pi)
    hi = q[1] - fh(q[0])
    out = np.nonzero((lo[5:] < 0) | (hi[5:] > 0))[0]
    if not len(out):
        return None
    k = out[0] + 5
    w = (q[1] - fe(q[0]))[:k]
    return (w[:-1] * w[1:] < 0).sum(), t[k], q[:, : k + 1], hi[k] > 0


def trips():
    h, e, fh, fe = geo(-4.9)
    rng = np.random.default_rng(5)
    C = {1: [], 2: [], 3: [], 5: []}
    a = rng.uniform(-0.9, 0.9, 3000)
    b = fh(a) - 2 * pi
    ph = rng.uniform(0, 2 * pi, 3000)
    d = np.array([0 * a, 0 * a, np.cos(ph), np.sin(ph)])
    K = H.E - H.V(a, b)
    ok = K > 0
    a, b, d, K = a[ok], b[ok], d[:, ok], K[ok]
    y = np.array([a, b, 0 * a, 0 * a]) + d * np.sqrt(K / H.T(np.array([a, b, d[2], d[3]])))
    ok = y[3] - (fh(a + 1e-4) - fh(a - 1e-4)) / 2e-4 * y[2] > 0.3
    y = y[:, ok]  # entering the well
    z = batch(
        y, H.E, 6, 2e-3
    )  # quick pass to sort the starts, chosen ones are integrated again accurately
    for i in range(y.shape[1]):
        q = z[:, :, i].T
        k = np.nonzero((q[1] < fh(q[0]) - 2 * pi)[5:] | (q[1] > fh(q[0]))[5:])[0]
        if len(k):
            k = k[0] + 5
            w = (q[1] - fe(q[0]))[:k]
            n = (w[:-1] * w[1:] < 0).sum()
            if n in C:
                C[n].append((n, k * 2e-3, y[:, i]))
    print("starts", y.shape[1], {n: len(v) for n, v in C.items()})
    fig, ax = plt.subplots(1, 4, figsize=(11, 4.6), sharey=True)
    for i, (n, a) in enumerate(zip((1, 2, 3, 5), ax)):
        c = sorted(C[n], key=lambda r: r[1])
        r = trip(c[len(c) // 3][2], fh, fe, 7)
        assert r[0] == n
        base(a, h, e, -1.42 * pi, 1.42 * pi)
        a.plot(*r[2], color=OR, lw=1.7)
        arrows(a, r[2], (0.12, 0.45, 0.93))
        assert (
            abs(r[2][1, 0] - fh(r[2][0, 0]) + 2 * pi) < 1e-9
            and abs(r[2][1, -1] - fh(r[2][0, -1]) + (0 if r[3] else 2 * pi)) < 0.03
        )
        a.plot(*r[2][:, 0], "o", color=OR, ms=5)
        print("n", n, "time %.2f s" % r[1], "out over", "h1" if r[3] else "h0")
        a.set_title("$n=%d$, %.1f s" % (n, r[1]), fontsize=12)
        assert r[3] == (n % 2 == 1)
    ax[0].set_yticks([-pi, 0, pi], [r"$-\pi$", "0", r"$\pi$"])
    ax[0].set_ylabel(r"$\theta_2$", fontsize=12)
    ax[0].text(0.62, -3.25, "$h_0$", color="#8b0000", fontsize=13, ha="center")
    ax[0].text(-0.62, 3.15, "$h_1$", color="#00008b", fontsize=13)
    ax[0].text(0.85, 1.55, "$e$", fontsize=13)
    fig.tight_layout()
    fig.savefig("hill_trips.png", dpi=190)


def stable15():
    fig, ax = plt.subplots(1, 3, figsize=(8.6, 6.2), sharey=True)
    for a, E, p, t, nm in (
        (ax[0], -4.6, 2.257443, 2.24063, "first"),
        (ax[1], -3.5, 2.210254, 2.28565, "second"),
        (ax[2], -3.78, 2.728509, 2.09128, "third"),
    ):
        h, e, fh, fe = geo(E)
        q, ok = refine(E, p, t)
        assert ok
        R, cl = resid(E, q)
        s = H.run(start(np.array(q[0]), E), 2 * q[1], dense_output=True)
        z = s.sol(np.linspace(0, 2 * q[1], 6000))[:2]
        # crossings of e between successive crossings of h
        ev = []
        for k in range(-2, 4):
            for nme, f in (
                ("e", lambda x: fe(x) + 2 * pi * k),
                ("h", lambda x: fh(x) + 2 * pi * k),
            ):
                w = z[1] - f(z[0])
                ev += [(i, nme) for i in np.nonzero(w[:-1] * w[1:] < 0)[0]]
        print(
            nm,
            E,
            "R %.4f" % R,
            "closes %.0e" % cl,
            "period %.3f" % (2 * q[1]),
            "".join(x[1] for x in sorted(ev)),
            "start on e counts once",
        )
        ks = "".join(x[1] for x in sorted(ev))
        base(a, h, e, -1.42 * pi, 3.42 * pi)
        b = z.copy()
        a.plot(*b, color=OR, lw=1.6)
        for sh in (-4 * pi,):
            a.plot(b[0], b[1] + sh, color=OR, lw=1.6)
        arrows(a, b, (0.07, 0.5, 0.93))
        a.set_title("%s, $%.2f$ J" % (nm, E), fontsize=12)
    ax[0].set_yticks([-pi, 0, pi, 2 * pi, 3 * pi], [r"$-\pi$", "0", r"$\pi$", r"$2\pi$", r"$3\pi$"])
    ax[0].set_ylabel(r"$\theta_2$", fontsize=12)
    fig.tight_layout()
    fig.savefig("hill_stable15.png", dpi=190)


if __name__ == "__main__":
    trips()
    stable15()
