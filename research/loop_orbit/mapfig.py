"""Plots the stability map."""

import numpy as np, glob, re, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap
from matplotlib.patches import Patch

plt.rcParams.update(
    {
        "font.size": 9,
        "axes.spines.top": False,
        "axes.spines.right": False,
        "text.color": "#191919",
        "axes.labelcolor": "#444",
        "xtick.color": "#555",
        "ytick.color": "#555",
        "axes.edgecolor": "#aaa",
    }
)
B, O, G = "#2a78d6", "#eb6834", "#dddddd"
fig = plt.figure(figsize=(10.5, 5.6))
gs = fig.add_gridspec(
    2,
    4,
    height_ratios=[2.5, 1],
    hspace=0.62,
    wspace=0.12,
    left=0.12,
    right=0.985,
    top=0.87,
    bottom=0.1,
)
allm = [10 ** (-1 + 2 * (i + 0.5) / 28) for i in range(28)]
el = lambda R: 0 < R < 1
for a, l in enumerate([".8", "1", "1.25", "1.6"]):
    K = {(round(x[0], 3), round(x[2], 3)): x for x in np.loadtxt(f"out/k_{l}.txt")}
    D = {(round(x[0], 3), round(x[2], 3)): x for x in np.loadtxt(f"out/c_l{l}.txt")}
    Z = np.full((30, 28), np.nan)
    for i, m in enumerate(allm):
        for j in range(30):
            k = K.get((round(m, 3), round((j + 0.5) / 30, 3)))
            c = D.get((round(m, 3), round((j + 0.5) / 30, 3)))
            if k is None or not np.isfinite(k[6] * k[4]):
                if k is not None and (el(k[6]) or el(k[4])):
                    Z[j, i] = 0
                continue
            if el(k[6]) or el(k[4]):
                Z[j, i] = 0
            elif c is not None:
                Z[j, i] = 1 if el(c[4]) else 2
    ax = fig.add_subplot(gs[0, a])
    ax.pcolormesh(
        np.logspace(-1, 1, 29),
        np.linspace(0, 1, 31),
        np.ma.masked_invalid(Z),
        cmap=ListedColormap([G, O, B]),
        vmin=0,
        vmax=2,
        rasterized=True,
    )
    ax.set_xscale("log")
    ax.set_title(f"length ratio $l_2/l_1={float(l):g}$", fontsize=9.5, loc="left")
    ax.set_xlabel("mass ratio $m_2/m_1$")
    ax.set_xticks([0.1, 1, 10], ["0.1", "1", "10"])
    if a == 0:
        ax.set_ylabel("energy, 0 = lower saddle, 1 = upper")
    else:
        ax.set_yticklabels([])
    print(l, [(Z == q).sum() for q in range(3)], np.isnan(Z).sum())
    if l == "1.25":
        ax.plot([3, 3], [0.55, 0.9], color="white", lw=2.2, solid_capstyle="butt")
        ax.text(3.4, 0.72, "0 of\n1.1 million\nregular", color="white", fontsize=7.6, va="center")
fig.legend(
    handles=[
        Patch(color=G, label="e or r stable"),
        Patch(color=O, label="only the loop orbit c stable"),
        Patch(color=B, label="e, r and c all unstable"),
        Patch(fc="white", ec="#aaa", label="not computed"),
    ],
    loc="upper left",
    bbox_to_anchor=(0.11, 0.985),
    ncol=4,
    frameon=False,
)
ax = fig.add_subplot(gs[1, :])
rg = np.random.default_rng(1)
for y, (k, col) in enumerate([("c", O), ("u", B)]):
    v = []
    for f in glob.glob(f"out/f_{k}_*"):
        t = open(f).readline()
        v.append((int(re.search(r"well (\d+)", t)[1]) + int(re.search(r"rot (\d+)", t)[1])) / 10)
    v = np.array(v)
    print(k, len(v), v.mean(), v.min(), v.max(), (v == 0).sum())
    p = np.where(v == 0, 0.035 * np.exp(rg.uniform(-0.2, 0.2, len(v))), v)
    ax.scatter(
        p, y + rg.uniform(-0.24, 0.24, len(p)), s=26, color=col, ec="white", lw=0.7, zorder=3
    )
ax.set_xscale("log")
ax.set_xlim(0.027, 20)
ax.set_xticks([0.035, 0.1, 0.3, 1, 3, 10], ["0", "0.1", "0.3", "1", "3", "10"])
ax.minorticks_off()
ax.axvline(0.075, color="#bbb", lw=0.7, ls=":")
ax.set_yticks([0, 1], ["only c stable\n(20 cases)", "all three unstable\n(48 cases)"])
ax.set_ylim(-0.5, 1.5)
ax.text(0.047, 1, "42 cases", fontsize=8, color="#555", va="center")
ax.grid(axis="x", color="#eee")
ax.set_axisbelow(True)
ax.set_xlabel(
    "regular orbits, % of 1,000 random starts, at random parameters not used to form the prediction"
)
fig.savefig("stability_map.png", dpi=170, facecolor="white")
