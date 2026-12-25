"""Figure 4."""

from sty import *
from dpc import *
import subprocess


def sec(E, p, ics, n):
    out = []
    for a0, p10 in ics:
        d = np.array(
            subprocess.run(
                ["timeout", "5", "./dp2", "g%d.tab" % E, "orb", str(a0), str(p10), str(n)],
                capture_output=True,
                text=True,
            ).stdout.split(),
            float,
        ).reshape(-1, 5)
        if len(d):
            out.append(np.c_[np.mod(d[:, 0] + np.pi, 2 * np.pi) - np.pi, d[:, 1]])
    return out


p = P(1, 1)
fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.4), sharey=False)
for a, E, n, t in (
    (ax[0], None, 0, "(a) no gravity: level sets of L"),
    (ax[1], 400, 600, "(b) with gravity, E = 400 J"),
    (ax[2], 40, 1500, "(c) E = 40 J"),
):
    e = E or 400
    sc = np.sqrt(e)
    g0 = 0 if E is None else 1
    x = np.linspace(-np.pi, np.pi, 400)[None, :]
    P1 = np.linspace(-2.2, 2.2, 500)[:, None] * sc * (1.0)
    c = p.K * np.cos(x - np.pi)
    D = p.A * p.B - c * c
    d = (c * P1) ** 2 - p.A * (p.B * P1**2 - 2 * D * (e - g0 * p.V(x, np.pi)))
    q = np.where(d > 0, (c * P1 + np.sqrt(np.maximum(d, 0))) / p.A, np.nan)
    L = (P1 + q) / sc
    if E is None:
        a.contour(x[0], P1[:, 0] / sc, L, 14, colors=[B], linewidths=1.2, linestyles="solid")
    else:
        ics = [(0.0, k * sc) for k in np.linspace(-1.3, 1.5, 15)] + [
            (np.pi * 0.98, k * sc) for k in np.linspace(-1.0, 1.6, 7)
        ]
        for r in sec(E, p, ics, n):
            a.plot(r[:, 0], r[:, 1] / sc, ".", ms=1.4, color=B, mew=0)
    a.contour(x[0], P1[:, 0] / sc, np.where(d > 0, 1.0, 0.0), [0.5], colors=[ink], linewidths=1)
    a.set_title(t)
    a.set_xlabel(r"$\theta_1$")
    a.set_ylabel(r"$p_1/\sqrt{E}$")
    a.set_xticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
clean(*ax)
plt.tight_layout()
plt.savefig("fig4_integrable_limit.png", dpi=170)
