"""Figure 7."""

from sty import *
import fig6_return_time
from matplotlib.colors import ListedColormap, BoundaryNorm

plt.close("all")
fig, ax = plt.subplots(2, 2, figsize=(11.5, 10.4))
for r, (n, t) in enumerate(
    (("eq49", "equal rods, −4.9 J"), ("hv", "heavier, longer second rod, 6.38 J"))
):
    a = ax[r, 0]
    b = np.loadtxt("d/bd_" + n)
    i = np.loadtxt("d/in_" + n)
    i = i[np.abs(i[:, 2]) == 2]
    k1 = i[i[:, 1] == 1]
    a.plot(k1[:, 3], k1[:, 4], ".", ms=1.6, color=Gn, mew=0, label="f(IN): next crossing")
    a.plot(b[:, 1], b[:, 2], color=B, lw=1.8, label="IN: first crossing after the neck")
    a.plot(-b[:, 1], b[:, 2], color=O, lw=1.8, label="OUT: last crossing before the neck")
    a.plot(*edge(n, False), color=ink, lw=1)
    a.set_title(t + ": section spanning e")
    a.set_xlabel(r"$\theta_1$" if n == "eq49" else r"$u=\theta_1+0.3\,\theta_2$")
    a.set_ylabel("conjugate momentum on the section")
    lg = a.legend(
        loc="lower center",
        bbox_to_anchor=(0.5, 1.05),
        ncol=3,
        fontsize=8.5,
        handlelength=1.2,
        columnspacing=1,
        markerscale=5,
    )
    # numbers: overlap IN & OUT by area
    k0 = i[i[:, 1] == 0]
    from matplotlib.path import Path

    q = Path(np.c_[-b[:, 1], b[:, 2]]).contains_points(k0[:, 3:5]).mean()
    print(n, "share of IN that goes straight out", q)
    a = ax[r, 1]
    x, y, Z = f6.img(n, 4)
    Z = np.minimum(Z, 6)
    print(
        n, "passes 1..6+", [round(float(np.nanmean(Z[~np.isnan(Z)] == k)), 4) for k in range(1, 7)]
    )
    cm = ListedColormap(["#e4eefb", "#b5d2f6", "#7fb0ee", "#257de0", "#155296", "#04162e"])
    m = a.pcolormesh(x, y, Z, cmap=cm, norm=BoundaryNorm(np.arange(0.5, 7), 6), rasterized=True)
    a.plot(*edge(n), color=ink, lw=1)
    c = plt.colorbar(m, ax=a, ticks=range(1, 7))
    c.ax.set_yticklabels(["1", "2", "3", "4", "5", "6+"])
    c.set_label("passes through the e section before the next neck")
    a.set_title("the same pendulum: section spanning h")
    a.set_xlabel(r"$\theta_1$")
    a.set_ylabel(r"$p_1+G'(\theta_1)\,p_2$")
[(q.set_xlim(q.get_xlim()[0] * 1.04, q.get_xlim()[1] * 1.04)) for q in ax[:, 1]]
clean(*ax.flat)
plt.tight_layout()
plt.savefig("fig7_transit.png", dpi=170)
