"""Figure 5."""

from sty import *
from dpc import *

fig, ax = plt.subplots(1, 2, figsize=(11, 5.6))
for a, n, t in (
    (ax[0], "eq49", "equal rods, −4.9 J"),
    (ax[1], "hv", "heavier, longer second rod, 6.38 J"),
):
    h = np.array(open(n + ".tab").readline().split(), float)
    m, l, E = h[:3]
    p = P(m, l)
    T = np.loadtxt(n + ".tab", skiprows=1)
    kap = h[7]
    x, y = np.meshgrid(np.linspace(-2.6, 2.6, 400), np.linspace(-4.6, 4.6, 700))
    a.contourf(y, x, p.V(x, y), [-999, E], colors=["#efeee9"])
    a.contour(y, x, p.V(x, y), [E], colors=[mut], linewidths=1.2, linestyles="solid")
    b = np.loadtxt("d/bd_" + n)[::100]
    G = lambda q: np.sign(q) * np.interp(abs(q), np.linspace(0, h[3], len(T)), T[:, 0])
    dG = lambda q: np.interp(abs(q), np.linspace(0, h[3], len(T)), T[:, 1])
    for r in b:
        X, PP = r[4], r[5]
        g_ = dG(X)
        bb = np.pi + G(X)
        c = p.K * np.cos(X - bb)
        D = p.A * p.B - c * c
        K = E - p.V(X, bb)
        a2 = p.B * g_ * g_ + 2 * c * g_ + p.A
        a1 = -2 * (p.B * g_ + c) * PP
        a0 = p.B * PP * PP - 2 * D * K
        d = max(a1 * a1 - 4 * a2 * a0, 0)
        q = (-a1 + np.sqrt(d)) / (2 * a2)
        s = solve_ivp(
            p.f,
            [0, r[3] + 1],
            [X, bb - 2 * np.pi, PP - g_ * q, q],
            rtol=1e-12,
            atol=1e-13,
            method="DOP853",
            max_step=0.02,
        ).y
        U = s[0] + kap * s[1]
        F = np.sign(U) * np.interp(abs(U), np.linspace(0, h[6], len(T)), T[:, 2])
        k = np.argmax(s[1] > F)
        if k == 0:
            continue
        s = s[:, : k + 1]
        a.plot(s[1], s[0], color=B, lw=0.45, alpha=0.8)
    u = np.linspace(-h[3], h[3], 400)
    for k in (-1, 1):
        a.plot(k * np.pi + np.array([G(q) for q in u]), u, color=O, lw=2.6)
    U = np.linspace(0, h[6], len(T))
    f = T[:, 2]
    a.plot(np.r_[-f[::-1], f], np.r_[-(U - kap * f)[::-1], U - kap * f], color=Gn, lw=2.6)
    a.text(-3.35, -h[3] - 0.32, "h", fontsize=13, ha="center")
    a.text(3.1, -h[3] - 0.32, "h", fontsize=13, ha="center")
    a.text(f[-1] + 0.12, U[-1] - kap * f[-1] + 0.12, "e", fontsize=13)
    a.set_title(t)
    a.set_xlabel(r"$\theta_2$")
    a.set_ylabel(r"$\theta_1$")
    a.set_xticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
    a.set_ylim(-2.5, 2.5)
clean(*ax)
plt.tight_layout()
plt.savefig("fig5_manifold.png", dpi=170)
