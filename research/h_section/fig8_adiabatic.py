"""Figure 8."""

from sty import *
from adia import *
import subprocess

fig, ax = plt.subplots(1, 3, figsize=(13, 4.4))
q = P(0.03, 1)
E = (-q.g1 + q.g2) * 0.4
p, t, y, I = run(0.03, 1, E, 0.5, 0, 1, 6, 6000)
jx, jy = np.sin(y[0]), -np.cos(y[0])
ax[0].plot(jx + np.sin(y[1]), jy - np.cos(y[1]), color=B, lw=0.8)
ax[0].plot(jx, jy, color=O, lw=3)
ax[0].plot(0, 0, "o", color=ink, ms=5)
ax[0].set_aspect("equal")
ax[0].set_title("(a) path of the tip (blue) and\nof the joint (orange), 6 s")
ax[0].set_xlabel("x (m)")
ax[0].set_ylabel("y (m)")
# predicted closed curves: level sets of the action on the section theta2=pi+G
T_ = np.loadtxt("m0.03.tab", skiprows=1)
h = np.array(open("m0.03.tab").readline().split(), float)
a = ax[1]
for x in (0.28, 0.55, 0.76, 0.84):
    d = np.array(
        subprocess.run(
            ["./dp2", "m0.03.tab", "orb", str(x), "0", "1500"], capture_output=True, text=True
        ).stdout.split(),
        float,
    ).reshape(-1, 5)
    a.plot(d[:, 0], d[:, 1], ".", ms=1.6, color=B, mew=0)
xs = np.linspace(-1.1, 1.1, 90)
ps = np.linspace(-1.4, 1.4, 90)
Z = np.full((90, 90), np.nan)
for i, X in enumerate(xs):
    g_ = np.interp(abs(X), np.linspace(0, h[3], len(T_)), T_[:, 1])
    bb = np.pi + np.sign(X) * np.interp(abs(X), np.linspace(0, h[3], len(T_)), T_[:, 0])
    c = p.K * np.cos(X - bb)
    D = p.A * p.B - c * c
    K = E - p.V(X, bb)
    for j, PP in enumerate(ps):
        a2 = p.B * g_ * g_ + 2 * c * g_ + p.A
        a1 = -2 * (p.B * g_ + c) * PP
        a0 = p.B * PP * PP - 2 * D * K
        d = a1 * a1 - 4 * a2 * a0
        if d > 0:
            r = action(p, E, X, PP - g_ * (-a1 + np.sqrt(d)) / (2 * a2))
            Z[j, i] = np.nan if isinstance(r, float) else r[0]
lv = sorted(np.interp(x, xs, Z[np.argmin(abs(ps))]) for x in (0.28, 0.55, 0.76))
a.contour(xs, ps, Z, lv, colors=[O], linewidths=1.1, linestyles="solid")
a.plot(*edge("m0.03"), color=ink, lw=1)
a.set_title("(b) section: computed orbits (blue),\nconstant action (orange)")
a.set_xlabel(r"$\theta_1$")
a.set_ylabel(r"$p_1+G'(\theta_1)\,p_2$")
a = ax[2]
for a0, c in ((0.5, B), (1.1, O)):
    p, t, y, I = run(0.03, 1, E, a0, 0, 1, 60, 6000)
    a.plot(t, I, ".", ms=1.8, color=c, mew=0)
    print(a0, np.nanmin(I), np.nanmax(I), np.isnan(I).mean())
a.text(60, 0.27, "starts at 0.5 rad", ha="right")
a.text(60, 0.135, "starts at 1.1 rad", ha="right")
a.set_ylim(-0.24, 0.32)
a.set_title("(c) action of the second rod\nwhile it whirls")
a.set_xlabel("time (s)")
a.set_ylabel(r"$I=\oint p_2\,d\theta_2/2\pi$ (J s)", labelpad=8)
clean(*ax)
plt.tight_layout()
plt.savefig("fig8_adiabatic.png", dpi=170)
