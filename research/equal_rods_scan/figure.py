"""Equal rods: residue of r, and share of regular orbits which cross the saddle, against energy. Writes equal_rods_scan.png."""

import numpy as np, os, sys
import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import beta

R = [tuple(map(float, l.split())) for l in open(sys.argv[1]) if "none" not in l]
R = np.array([r for r in R if r[0] > -8.55])
L = np.array(
    [
        (-8.97, 0.2014),
        (-8.96, 0.2911),
        (-8.95, 0.3556),
        (-8.93, 0.4519),
        (-8.91, 0.525),
        (-8.9, 0.5562),
        (-8.8, 0.7683),
        (-8.7, 0.8939),
        (-8.6, 0.9796),
        (-8.55, 1.0131),
        (-8.5, 1.0419),
    ]
)
T = []
for E in [l.strip() for l in open("es")]:
    a = np.loadtxt("run/" + E)
    k = 0
    n = len(a)
    if os.path.getsize("conf/" + E):
        b = np.atleast_2d(np.loadtxt("conf/" + E))
        k = ((b[:, 1] < 3 * np.log(10000)) & (b[:, 2] > 0)).sum()
    if E in ("-3.1", "-3"):
        k += {"-3.1": 2, "-3": 3}[E]
        n += 4000
    T.append((float(E), k, n))
T = np.array(T)
k, n = T[:, 1], T[:, 2]
lo = np.where(k > 0, beta.ppf(0.025, np.maximum(k, 0.5), n - k + 1), 0)
hi = np.where(k > 0, beta.ppf(0.975, k + 1, n - k), 1 - 0.05 ** (1 / n))
p = k / n
B = "#2a78d6"
plt.rcParams.update({"font.size": 11, "axes.edgecolor": "#8a8a85"})
fig, ax = plt.subplots(2, 1, figsize=(8.6, 5.6), sharex=True)
for a in ax:
    for q in (-8.97, -8.57), (-3.18, 9.81):
        a.axvspan(*q, color="#e9eef6", lw=0)
    a.axvline(-4.9, color="#8a8a85", lw=1, ls=":")
    for q in ("top", "right"):
        a.spines[q].set_visible(False)
x = np.r_[L[:, 0], R[:, 0]]
y = np.r_[L[:, 1], R[:, 2]]
i = np.argsort(x)
ax[0].plot(x[i], y[i], color=B, lw=2)
ax[0].axhline(1, color="#1a1a19", lw=0.9, ls="--")
ax[0].set_ylim(0, 1.35)
ax[0].set_ylabel("residue of $r$")
ax[0].text(3.3, 1.1, "$r$ stable (shaded)", ha="center")
ax[0].text(-5.9, 0.75, "$r$ unstable", ha="center")
ax[0].text(-4.8, 0.08, "$-4.9$ J", color="#52514e", fontsize=10)
f = k > 0
ax[1].errorbar(
    T[f, 0],
    100 * p[f],
    yerr=100 * np.array([p - lo, hi - p])[:, f],
    fmt="o",
    color="#1a1a19",
    ms=6,
    lw=1.2,
    label="regular crossing orbits found",
)
ax[1].plot(
    T[~f, 0],
    0 * T[~f, 0],
    "o",
    mfc="white",
    mec="#1a1a19",
    ms=6,
    label="none found",
    clip_on=False,
    zorder=5,
)
ax[1].set_ylabel("% of energy surface")
ax[1].set_xlabel("energy (J)")
ax[1].set_xlim(-9.81, 9.81)
ax[1].set_ylim(0, 4.3)
ax[1].legend(frameon=False, loc="upper left", bbox_to_anchor=(0.35, 1))
fig.tight_layout()
fig.savefig("equal_rods_scan.png", dpi=190)
for t, h in zip(T, hi):
    print(*t, "%.2f" % (100 * h))
