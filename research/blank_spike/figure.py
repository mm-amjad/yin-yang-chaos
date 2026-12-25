"""The lower spike of the long-run section, with crossings selected both ways. Writes bottom_spike.png."""

import os

os.chdir(os.path.dirname(os.path.abspath(__file__)))
from section import *
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

x, P, v, s = np.loadtxt("long_orbit_100000s.txt.gz").T
d = np.loadtxt("launches_blank_500s.txt")
r = np.loadtxt("launches_regular_recheck_4000s.txt")
reg = r[r[:, 5] < np.pi]
key = {(p[0], p[1]) for p in reg}
R = np.array([(p[0], p[1]) in key for p in d])  # still regular after 4000 s
X = np.linspace(-a, a, 4001)[1:-1]
Pm = geom(X)[4]
lo = np.full(X.size, np.nan)  # edge of the empty region: dtheta2/dt=0 on the + sheet
for i, xx in enumerate(X):
    q = np.linspace(-1, 0, 4001) * Pm[i]
    w = dth2(np.full(q.size, xx), q, 1)
    k = np.nonzero(w <= 0)[0]
    if k.size and abs(xx) < 0.62:
        lo[i] = q[k[-1]]
B, O = "#2a78d6", "#eb6834"
ink, mut = "#0b0b0b", "#52514e"
plt.rcParams.update(
    {
        "font.size": 11,
        "text.color": ink,
        "axes.labelcolor": mut,
        "xtick.color": mut,
        "ytick.color": mut,
        "axes.edgecolor": "#c3c2b7",
    }
)
fig, ax = plt.subplots(1, 3, figsize=(15, 5.6), facecolor="#fcfcfb")
inb = (s > 0) & (v < 0)
ax[0].scatter(x[v > 0], P[v > 0], s=0.5, c=B, lw=0, label="orbit started next to h")
ax[1].scatter(x[(s > 0) & ~inb], P[(s > 0) & ~inb], s=0.5, c=B, lw=0, label="kept by the old rule")
ax[1].scatter(x[inb], P[inb], s=1.6, c=O, lw=0, label="dropped by the old rule")
ax[2].scatter(d[~R, 0], d[~R, 1], s=5, c=O, lw=0, label=f"chaotic ({(~R).sum()})")
ax[2].scatter(d[R, 0], d[R, 1], s=9, c=ink, lw=0, label=f"regular for 4000 s ({R.sum()})")
for i, (k, t) in enumerate(
    zip(
        ax,
        (
            r"Old rule: $\dot\theta_2>0$",
            r"Same orbit, true section: $\frac{d}{dt}(\theta_2-f(\theta_1))>0$",
            "2,000 trajectories started in the blank region",
        ),
    )
):
    k.plot(X, Pm, color=mut, lw=0.8)
    k.plot(X, -Pm, color=mut, lw=0.8, label="orbit e (edge of section)")
    if i != 1:
        k.plot(X, lo, color=ink, lw=1.2, ls=(0, (4, 2)), label=r"predicted edge of the gap")
    k.set_title(t, loc="left", fontsize=12)
    k.set_xlabel(r"$\theta_1$ (rad)")
    k.set_facecolor("#fcfcfb")
    [k.spines[q].set_visible(False) for q in ("top", "right")]
    k.legend(
        frameon=False,
        loc="upper right" if i < 2 else "lower right",
        fontsize=9,
        markerscale=6 if i < 2 else 2,
        handletextpad=0.4,
    )
ax[0].set_ylabel(r"$\tilde p_1=p_1+f'(\theta_1)\,p_2$")
for k in ax[:2]:
    k.set_ylim(-46, 46)
    k.set_xlim(-1.5, 1.5)
ax[2].set_xlim(-0.3, 0.3)
ax[2].set_ylim(-45, -5)
plt.tight_layout()
plt.savefig("bottom_spike.png", dpi=170)
print(
    "dropped",
    inb.sum(),
    "of",
    (s > 0).sum(),
    "lowest old",
    P[v > 0].min(),
    "lowest true",
    P[s > 0].min(),
    "edge at 0",
    np.nanmin(lo),
    "regular",
    R.sum(),
)
