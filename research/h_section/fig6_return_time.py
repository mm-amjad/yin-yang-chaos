"""Figure 6."""

from sty import *
from matplotlib.colors import LogNorm, LinearSegmentedColormap, BoundaryNorm

cm = LinearSegmentedColormap.from_list("b", ["#e4eefb", "#86b6ef", "#257de0", "#0d3d78", "#04162e"])
fig, ax = plt.subplots(1, 2, figsize=(12, 5.4))


def img(n, col):
    d = np.loadtxt("d/grid_" + n, usecols=(0, 1, col))
    x = np.unique(d[:, 0])
    y = np.unique(d[:, 1])
    Z = np.full((len(y), len(x)), np.nan)
    Z[np.searchsorted(y, d[:, 1]), np.searchsorted(x, d[:, 0])] = d[:, 2]
    return x, y, Z


if __name__ == "__main__":
    for a, n, t in (
        (ax[0], "eq49", "equal rods, −4.9 J"),
        (ax[1], "hv", "heavier, longer second rod, 6.38 J"),
    ):
        x, y, Z = img(n, 2)
        print(n, np.nanpercentile(Z, [0, 50, 95, 100]))
        m = a.pcolormesh(x, y, Z, cmap=cm, norm=LogNorm(0.5, 20), rasterized=True)
        a.plot(*edge(n), color=ink, lw=1)
        a.set_title(t)
        a.set_xlabel(r"$\theta_1$")
        a.set_ylabel(r"$p_1+G'(\theta_1)\,p_2$")
        c = plt.colorbar(m, ax=a, extend="max", ticks=[0.5, 1, 2, 5, 10, 20])
        c.ax.set_yticklabels(["0.5", "1", "2", "5", "10", "20"])
        c.set_label("time to the next crossing (s)")
    [(q.set_xlim(q.get_xlim()[0] * 1.04, q.get_xlim()[1] * 1.04)) for q in ax]
    clean(*ax)
    plt.tight_layout()
    plt.savefig("fig6_return_time.png", dpi=190)
