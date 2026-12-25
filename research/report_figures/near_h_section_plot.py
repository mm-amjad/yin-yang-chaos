"""Long-run section. Run blank_spike first."""

import sys

sys.path.insert(0, "../blank_spike")
from section import *
import gzip, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

x, P, v, s = np.loadtxt("../blank_spike/long_orbit_100000s.txt.gz").T
k = s > 0
x, P = x[k], P[k]
X = np.linspace(-a, a, 8001)[1:-1]
Pm = geom(X)[4]
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11})
fig, ax = plt.subplots(figsize=(6, 4.3))
ax.scatter(x, P, s=0.55, c="#2a5fa5", lw=0, rasterized=True)
Xa = np.r_[-a, X, a]
Pa = np.r_[0, Pm, 0]
ax.plot(Xa, Pa, "k", lw=0.9)
ax.plot(Xa, -Pa, "k", lw=0.9)
ax.set_xlabel(r"$\theta_1$")
ax.set_ylabel(r"$\tilde p_1 = p_1 + f'(\theta_1)\,p_2$")
ax.set_xlim(-1.55, 1.55)
ax.set_ylim(-46, 46)
ax.annotate(
    r"$e$",
    (0.12, geom(np.array([0.12]))[4][0]),
    (0.33, 24),
    fontsize=14,
    arrowprops=dict(arrowstyle="-", lw=0.6),
)
in_ = ax.inset_axes([0.70, 0.05, 0.29, 0.30])
in_.scatter(x, P, s=1.2, c="#2a5fa5", lw=0, rasterized=True)
in_.set_xlim(0.35, 0.65)
in_.set_ylim(-4.2, -0.8)
in_.set_xticks([])
in_.set_yticks([])
ax.indicate_inset_zoom(in_, edgecolor="k", alpha=0.8, lw=0.6)
plt.tight_layout()
plt.savefig("Near_h_Section.pdf", dpi=450)
