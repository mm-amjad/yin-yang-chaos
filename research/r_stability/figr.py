"""Plots the boundary (needs ../crossing_test/table.csv)."""

import csv, numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from multiprocessing import Pool
from bnd0 import R


def curve(a):
    m, it = a
    X = []
    Y = []
    for l in np.linspace(0.6, 1.65, 43):
        S = np.linspace(0.999, 0.03, 49)
        r = [R(m, l, s, it) for s in S[:1]]
        if r[0] > 1 or r[0] != r[0]:
            break
        for i in range(1, 49):
            r.append(R(m, l, S[i], it))
            if not r[i] < 1:
                if r[i] == r[i]:
                    X.append(l)
                    Y.append(S[i - 1] + (1 - r[i - 1]) / (r[i] - r[i - 1]) * (S[i] - S[i - 1]))
                break
    return X, Y


if __name__ == "__main__":
    ms = [0.1, 0.3, 1, 3, 10]
    with Pool(4) as p:
        C = p.map(curve, [(m, it) for m in ms for it in (80, 1)], chunksize=1)
    T = list(csv.DictReader(open("../crossing_test/table.csv")))
    plt.rcParams.update(
        {"font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": "#8a8a85"}
    )
    fig, ax = plt.subplots(1, 5, figsize=(15, 3.9), sharey=True)
    for i, (m, a) in enumerate(zip(ms, ax)):
        a.plot(*C[2 * i], color="#2a78d6", lw=2, label="r loses stability")
        a.plot(
            *C[2 * i + 1], color="#2a78d6", lw=1.3, ls=(0, (4, 3)), label="same, one-step estimate"
        )
        for y, f, n in (
            (1, "#1a1a19", "regular crossing orbits found"),
            (0, "white", "none in 1,000 starts"),
        ):
            q = [
                (float(t["length_ratio"]), float(t["s"]))
                for t in T
                if float(t["mass_ratio"]) == m and (int(t["A_confirmed"]) > 0) == y
            ]
            q = q or [(np.nan, np.nan)]
            a.plot(
                [v[0] for v in q],
                [v[1] for v in q],
                "o",
                ms=8,
                mfc=f,
                mec="#1a1a19",
                mew=1.3,
                label=n,
                clip_on=False,
                zorder=3,
            )
        a.set_title("mass ratio %g" % m, loc="left", fontsize=11)
        a.set_xlabel("length ratio")
        a.set_xlim(0.52, 1.7)
        a.set_ylim(0, 1)
        a.set_xticks([0.6, 1, 1.25, 1.6])
        for q in ("top", "right"):
            a.spines[q].set_visible(False)
    ax[0].set_ylabel("energy, as fraction of the way\nbetween the saddles")
    h, l = ax[0].get_legend_handles_labels()
    fig.legend(h, l, ncol=4, frameon=False, loc="lower center", bbox_to_anchor=(0.5, -0.1))
    fig.savefig("r_boundary.png", dpi=130, bbox_inches="tight", facecolor="white")
