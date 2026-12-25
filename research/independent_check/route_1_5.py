"""Plots one orbit with sequence 1 5."""

import sys

sys.path.insert(0, "../multiple_returns")
import numpy as np, os

os.environ["MR"] = "1"
os.environ["LR"] = "1"
from core import *
from scipy.integrate import solve_ivp
from scipy.interpolate import interp1d
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

R = np.loadtxt("../multiple_returns/br_a.txt")
s, x, P, res, T, E = R[np.argmin(abs(R[:, 5] + 3.73))]


def brake(E, c, lo, hi, n=80):
    b, Tb, Rb, S = orbit(E, c, lo, hi, n)[0]
    a = zvc(b, E)
    q = solve_ivp(
        f,
        [0, Tb / 2],
        [a, b, 0, 0],
        rtol=1e-12,
        atol=1e-12,
        method="DOP853",
        t_eval=np.linspace(0, Tb / 2, 1500),
    ).y
    return q[0], q[1]


hx, hy = brake(E, np.pi, 3.142, 5.5)
ex, ey = brake(E, 0, 0.05, 3.1)
o = np.argsort(hx)
G = interp1d(hx[o], hy[o], fill_value="extrapolate")
o = np.argsort(ex)
Fe = interp1d(ex[o], ey[o], bounds_error=False, fill_value=(ey[o][0], ey[o][-1]))
b0 = float(G(x))
d = 1e-5
gp = float((G(x + d) - G(x - d)) / (2 * d))
qs = np.linspace(-6, 6, 20001)
ini = None
hv = np.array([H([x, b0, P - gp * q, q]) - E for q in qs])
for i in np.where(hv[:-1] * hv[1:] < 0)[0]:
    q = qs[i] - hv[i] * (qs[i + 1] - qs[i]) / (hv[i + 1] - hv[i])
    y = [x, b0, P - gp * q, q]
    u, v = vel(y)
    if v - gp * u > 0:
        ini = y


def run(y, T, n=12001):
    return solve_ivp(
        f, [0, T], y, rtol=1e-12, atol=1e-12, method="DOP853", t_eval=np.linspace(0, T, n)
    )


# polish closure (graph interpolation gives a slightly off start)
from scipy.optimize import least_squares


def clo(z):
    y = z[:4]
    w = run(y, z[4], 3).y[:, -1]
    return np.r_[w - y - np.array([0, 4 * np.pi, 0, 0]), H(y) - E, y[1] - float(G(y[0]))]


z = least_squares(clo, np.r_[ini, T], xtol=1e-15, ftol=1e-15, gtol=1e-15, x_scale=1).x
print("closure", np.abs(clo(z)).max(), "T", z[4], T, "E", E, "res", res)
w = run(z[:4], z[4])
t = w.t
a, b = w.y[0], w.y[1]
hs = b - np.pi - (G(a) - np.pi)
k = np.floor(hs / (2 * np.pi) + 1e-9)
i1 = np.where(np.diff(k) != 0)[0]
i1 = [i for i in i1 if 50 < i < len(t) - 50]
print("saddle crossings at", t[i1])
ph = (b - Fe(a) + np.pi) % (2 * np.pi) - np.pi
c = [i for i in range(len(t) - 1) if ph[i] * ph[i + 1] < 0 and abs(ph[i] - ph[i + 1]) < 1]
ts = t[i1[0]]
n1 = [i for i in c if i < i1[0]]
n2 = [i for i in c if i > i1[0]]
print("e crossings per trip", len(n1), len(n2))
C1, C2 = ("#2a78d6", "#d9531e") if len(n1) == 1 else ("#d9531e", "#2a78d6")
ink, mut = "#1a1a19", "#6b6a66"
plt.rcParams.update(
    {"font.size": 11, "font.family": "DejaVu Sans", "axes.edgecolor": "#8a8a85", "text.color": ink}
)
fig = plt.figure(figsize=(13.5, 8.6))
gs = fig.add_gridspec(2, 2, width_ratios=[1, 1.45], wspace=0.2, hspace=0.28)
ax = fig.add_subplot(gs[:, 0])
lo, hi = b.min() - 1.0, b.max() + 1.0
X, Y = np.meshgrid(np.linspace(-2.4, 2.4, 700), np.linspace(lo, hi, 1100))
Z = V(X, Y)
ax.contourf(X, Y, Z, levels=[-1e3, E, 1e3], colors=["#ffffff", "#dcdbd6"])
ax.contour(X, Y, Z, levels=[E], colors="#8a8a85", linewidths=1.2)
for m in range(-1, 5):
    ax.plot(
        ex,
        ey + 2 * np.pi * m,
        color=ink,
        lw=1.6,
        ls=(0, (5, 2)),
        label="orbit e" if m == 0 else None,
    )
    ax.plot(
        hx,
        hy + 2 * np.pi * (m),
        color="#1baf7a",
        lw=2.4,
        label="orbit h (on the saddle)" if m == 0 else None,
    )
j = i1[0]
ax.plot(a[: j + 2], b[: j + 2], color=C1, lw=2)
ax.plot(a[j + 1 :], b[j + 1 :], color=C2, lw=2)
one, five = (n1, n2) if len(n1) == 1 else (n2, n1)


def dots(A, fx, fy, cc):
    for q, i in enumerate(cc):
        col = C1 if i < j else C2
        A.plot(fx[i], fy[i], "o", ms=8, color=col, mec="white", mew=1.4, zorder=6)


dots(ax, a, b, c)
for L in (one, five):
    for q, i in enumerate(L):
        ax.annotate(
            str(q + 1),
            (a[i], b[i]),
            xytext=(9 if a[i] >= 0 else -9, -11 if q % 2 else 7),
            textcoords="offset points",
            ha="center",
            fontsize=11,
            fontweight="bold",
            zorder=7,
            bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.8),
        )
for i in (j // 2, j + 500):
    pass
ax.set_xlim(-2.4, 2.4)
ax.set_ylim(lo, hi)
ax.set_xlabel("θ₁ (rad)")
ax.set_ylabel("θ₂ (rad), unwrapped")
ax.set_title(("On the Hill region, E = %.2f J" % E).replace("-", "−"), loc="left", fontsize=12)
yt = np.arange(np.ceil(lo / np.pi), np.floor(hi / np.pi) + 1)
ax.set_yticks(yt * np.pi)
ax.set_yticklabels(["%dπ" % v if v not in (0, 1) else ("0" if v == 0 else "π") for v in yt])
from matplotlib.patches import Patch
from matplotlib.lines import Line2D

ax.legend(
    handles=[
        Line2D([], [], color="#2a78d6", lw=2, label="direct trip: crosses e once"),
        Line2D([], [], color="#d9531e", lw=2, label="long trip: crosses e five times"),
        Line2D([], [], color=ink, ls=(0, (5, 2)), lw=1.6, label="orbit e"),
        Line2D([], [], color="#1baf7a", lw=2.4, label="orbit h, over the saddle"),
        Patch(fc="#dcdbd6", ec="#8a8a85", label="forbidden (V > E)"),
    ],
    loc="upper center",
    bbox_to_anchor=(0.5, -0.08),
    ncol=2,
    frameon=False,
    fontsize=10,
)
TT = z[4]
for r, (q, name) in enumerate(((a, "θ₁ (rad)"), (b, "θ₂ (rad), unwrapped"))):
    A = fig.add_subplot(gs[r, 1])
    for m in (0, 1):
        off = 4 * np.pi * m if r else 0
        A.plot(t[: j + 2] + m * TT, q[: j + 2] + off, color=C1, lw=2)
        A.plot(t[j + 1 :] + m * TT, q[j + 1 :] + off, color=C2, lw=2)
        dots(A, t + m * TT, q + off, c)
        for L in (one, five):
            for g, i in enumerate(L):
                if m == 0:
                    A.annotate(
                        str(g + 1),
                        (t[i], q[i] + off),
                        xytext=(6, -17) if r else (10, 4),
                        textcoords="offset points",
                        fontsize=10,
                        fontweight="bold",
                    )
        for tt in (m * TT, ts + m * TT):
            A.axvline(tt, color="#1baf7a", lw=1.6, zorder=0)
    A.axvline(2 * TT, color="#1baf7a", lw=1.6, zorder=0)
    A.set_xlim(0, 2 * TT)
    A.set_xlabel("t (s)")
    A.set_ylabel(name)
    if r:
        yy = np.arange(np.ceil(b.min() / np.pi), np.floor((b.max() + 4 * np.pi) / np.pi) + 1, 2)
        A.set_yticks(yy * np.pi)
        A.set_yticklabels(["%dπ" % v if v != 1 else "π" for v in yy])
    A.set_title(
        ("First rod" if r == 0 else "Second rod")
        + (
            " (two full repeats; green lines are saddle crossings)"
            if r == 0
            else " (rises by 2π on every trip)"
        ),
        loc="left",
        fontsize=12,
    )
    for sd in ("top", "right"):
        A.spines[sd].set_visible(False)
fig.savefig("route_1_5.png", dpi=130, bbox_inches="tight", facecolor="white")
