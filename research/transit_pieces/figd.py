"""Plots the direct returns."""

import numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm

plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": "#8a8a85"})
C = ["#ececea", "#cfe1f7", "#a5c8ef", "#76aae4", "#4688d3", "#2566b0", "#0d3f7a"]
fig, ax = plt.subplots(
    1, 4, figsize=(16, 4), gridspec_kw={"width_ratios": [1, 1, 1, 1.15], "wspace": 0.28}
)
for a, (s, t) in zip(ax, [("0.25025484", "−4.9 J"), ("0.3216106", "−3.5 J"), ("0.55", "0.98 J")]):
    A = np.loadtxt("p_%s.txt" % s, dtype=int)
    N = 360
    im = np.full((N, N), np.nan)
    d = np.abs(A[:, 2:]) == 1
    k = np.cumprod(d, 1).sum(1)
    im[A[:, 1], A[:, 0]] = k
    h = np.loadtxt("h_%s.txt" % s)
    xm = h[1]
    m = a.imshow(
        im,
        origin="lower",
        extent=[-xm, xm, -1, 1],
        aspect="auto",
        cmap=ListedColormap(C),
        norm=BoundaryNorm(np.arange(-0.5, 7), 7),
        interpolation="nearest",
    )
    a.set_title("E = " + t, loc="left", fontsize=11)
    a.set_xlabel("θ₁ (rad)")
    a.set_yticks([-1, 0, 1])
    for q in ("top", "right"):
        a.spines[q].set_visible(False)
ax[0].set_ylabel("p̃₁ / maximum")
cb = fig.colorbar(m, ax=ax[:3], orientation="horizontal", fraction=0.05, pad=0.2, ticks=range(7))
cb.ax.set_xticklabels(["0", "1", "2", "3", "4", "5", "6+"])
cb.set_label("direct passes in a row from this starting point")
cb.outline.set_visible(False)
D = {
    "−4.9 J": (0.5118, 0.2359, 0.0620, 0.0053, 0, 0, 0),
    "−3.5 J": (0.5261, 0.2384, 0.0784, 0.0155, 0.0013, 0.0001, 0),
    "−2.7 J": (0.5308, 0.2417, 0.0927, 0.0308, 0.0114, 0.0089, 0.0088),
    "0.98 J": (0.5392, 0.2671, 0.1771, 0.1333, 0.1099, 0.0954, 0.0864),
}
x = [1, 2, 4, 8, 16, 32, 64]
b = ax[3]
for (n, v), c, st in zip(
    D.items(), ["#2a78d6", "#1baf7a", "#eda100", "#e34948"], ["o", "s", "^", "D"]
):
    v = np.array(v) * 100
    q = v > 0
    b.plot(np.array(x)[q], v[q], color=c, lw=2, marker=st, ms=6, label=n)
b.set_xscale("log", base=2)
b.set_yscale("log")
b.set_xticks(x)
b.set_xticklabels(x)
b.set_ylim(0.005, 100)
b.set_yticks([0.01, 0.1, 1, 10, 100])
b.set_yticklabels(["0.01", "0.1", "1", "10", "100"])
b.grid(axis="y", color="#e6e6e2")
b.set_axisbelow(True)
b.set_xlabel("direct passes in a row")
b.set_ylabel("% of the disc")
b.legend(frameon=False, title="energy", loc="lower left")
b.set_title("Share left after repeated direct passes", loc="left", fontsize=11)
for q in ("top", "right"):
    b.spines[q].set_visible(False)
fig.savefig("direct_passes.png", dpi=130, bbox_inches="tight", facecolor="white")
