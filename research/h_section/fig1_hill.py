"""Figure 1."""

from sty import *
from dpc import *

fig = plt.figure(figsize=(12, 4.9))
a = fig.add_axes([0.055, 0.12, 0.3, 0.78])
r = np.linspace(0, 1, 200)
d = np.abs(1 - 2 * r)
a.fill_between(r, -1.45, -1, color="#e9e8e2")
a.fill_between(r, -1, -d, color="#cfe0f6")
a.fill_between(r, -d, d, color="#86b6ef")
a.fill_between(r, d, 1, color="#cfe0f6")
a.fill_between(r, 1, 1.45, color="#fcfcfb")
for y in (-1 + 0 * r, 1 + 0 * r, 1 - 2 * r, 2 * r - 1):
    a.plot(r, y, color=mut, lw=1.4)
for t, x, y in (
    ("empty", 0.42, -1.25),
    ("disc: 1", 0.42, -0.68),
    ("band: 2", 0.03, -0.05),
    ("band the\nother way", 0.8, -0.1),
    ("all but a disc: 3", 0.33, 0.62),
    ("whole torus: 4", 0.33, 1.2),
):
    a.text(x, y, t, fontsize=9.5)
for rr, E, n in (
    (0.25, -14.7 / 19.62, 1),
    (0.25, -4.9 / 19.62, 2),
    (1.875 / 5.375, 6.38 / (5.375 * g), 2),
):
    a.plot(rr, E, "o", color=O, ms=6)
a.annotate(
    "equal rods\n−4.9 J",
    (0.25, -0.25),
    (0.015, -0.45),
    fontsize=8.5,
    arrowprops=dict(arrowstyle="-", color=mut, lw=0.7),
)
a.annotate(
    "heavier, longer\nsecond rod, 6.38 J",
    (0.349, 0.121),
    (0.02, 0.3),
    fontsize=8.5,
    arrowprops=dict(arrowstyle="-", color=mut, lw=0.7),
)
a.text(0.02, -0.99, "both down", fontsize=8, color=mut, va="bottom")
a.text(0.02, 1.02, "both up", fontsize=8, color=mut, va="bottom")
a.text(0.80, 0.50, "second up", fontsize=8, color=mut, rotation=40, ha="right")
a.text(0.66, -0.50, "first up", fontsize=8, color=mut, rotation=-40, ha="left")
a.set_xlim(0, 1)
a.set_ylim(-1.45, 1.45)
a.set_xlabel(r"share of $\theta_2$ in the potential, $V_2/(V_1+V_2)$")
a.set_ylabel(r"energy, $E/(V_1+V_2)$")
a.set_title("Energies of the equilibria split the plane")
p = P(1, 1)
t1, t2 = np.meshgrid(
    np.linspace(-np.pi, np.pi, 400), np.linspace(-np.pi, 2 * np.pi * 1.5 - np.pi * 0 - 0, 700)
)
t2 = np.linspace(-np.pi, 3 * np.pi, 700)[:, None] + 0 * t1[:1]
t1 = np.linspace(-np.pi, np.pi, 400)[None, :] + 0 * t2
for i, (E, t, y0) in enumerate(
    (
        (-14.7, "1  E = −14.7 J", (0.3, 0.6)),
        (-4.9, "2  E = −4.9 J", (0.9, 0.3)),
        (13, "3  E = 13 J", (1.0, 2.0)),
        (60, "4  E = 60 J", (1.0, 2.0)),
    )
):
    b = fig.add_axes([0.415 + 0.148 * i, 0.12, 0.125, 0.78])
    b.contourf(t1, t2, p.V(t1, t2), [-99, E], colors=["#e6e5df"])
    if E < 19:
        b.contour(t1, t2, p.V(t1, t2), [E], colors=[Rd], linewidths=1.3, linestyles="solid")
    K = E - p.V(*y0)
    q = np.sqrt(2 * K * p.B) * 0.98
    c = p.K * np.cos(y0[0] - y0[1])
    D = p.A * p.B - c * c
    p2 = np.sqrt(2 * K * D / p.A)
    s = solve_ivp(
        p.f,
        [0, {0: 25, 1: 14, 2: 5, 3: 3}[i]],
        [*y0, 0, p2],
        rtol=1e-10,
        atol=1e-10,
        max_step=0.02,
        method="DOP853",
    ).y
    x, y = np.mod(s[0] + np.pi, 2 * np.pi) - np.pi, np.mod(s[1] + np.pi, 4 * np.pi) - np.pi
    j = np.where((np.abs(np.diff(x)) > 3) | (np.abs(np.diff(y)) > 3))[0] + 1
    b.plot(np.insert(x, j, np.nan), np.insert(y, j, np.nan), color=B, lw=0.7)
    b.set_xlim(-np.pi, np.pi)
    b.set_ylim(-np.pi, 3 * np.pi)
    b.set_title(t, fontsize=10)
    b.set_xticks([-np.pi, 0, np.pi], ["−π", "0", "π"])
    b.set_yticks(
        [-np.pi, 0, np.pi, 2 * np.pi, 3 * np.pi],
        ["−π", "0", "π", "2π", "3π"] if i == 0 else [""] * 5,
    )
    b.set_xlabel(r"$\theta_1$")
    if i == 0:
        b.set_ylabel(r"$\theta_2$")
clean(a)
plt.savefig("fig1_hill.png", dpi=170)
