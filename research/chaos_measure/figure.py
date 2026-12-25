"""Plots the regular share against energy."""

import numpy as np, glob, re, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

F = {}
for f in glob.glob("out/c_*.txt"):
    m = re.match(r"out/c_(.*)_s\d+.txt", f)
    F.setdefault(float(m[1]), []).append(np.loadtxt(f, ndmin=2))
Es = sorted(F)
rows = []
for E in Es:
    d = np.vstack(F[E])
    L = d[:, 4]
    n = len(L)
    reg = L < 0.1 * np.median(L)
    t = d[:, 6] == 0
    a, b = (reg & t).sum(), (reg & ~t).sum()
    inter = ((L >= 0.1 * np.median(L)) & (L < 0.5 * np.median(L))).sum()
    rows.append((E, n, a / n, b / n, (a + b) / n, np.sqrt(max(a + b, 1)) / n, inter / n))
R = np.array(rows)
np.savetxt(
    "regular_volume.csv",
    R,
    delimiter=",",
    header="E_J,n,never_flip,flips_regular,regular_total,one_sigma,intermediate",
    comments="",
    fmt="%.6g",
)
ink = "#0b0b0b"
mut = "#52514e"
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
fig, ax = plt.subplots(1, 2, figsize=(12, 4.6), width_ratios=[1.35, 1], facecolor="#fcfcfb")
a = ax[0]
k = R[:, 0] >= -9
for c, col, lab in (
    (2, "#2a78d6", "second arm never flips"),
    (3, "#eb6834", "second arm flips regularly"),
):
    p = R[k, c]
    e = np.sqrt(np.maximum(p * R[k, 1], 1)) / R[k, 1]
    a.errorbar(
        R[k, 0], 100 * p, 100 * e, color=col, lw=2, marker="o", ms=5, elinewidth=1, label=lab
    )
a.set_ylim(0, 8.5)
a.set_xlabel("energy E (J)")
a.set_ylabel("regular orbits, % of energy surface")
a.grid(axis="y", color="#e6e5df", lw=0.7)
a.set_axisbelow(True)
a.axvline(-3.184, color="#898781", lw=1, ls=(0, (4, 3)))
a.text(-3.0, 6.9, "rotating orbit\nbecomes stable\n(−3.184 J)", color=mut, fontsize=9.5)
a.legend(frameon=False, loc="upper right")
a.set_title("Regular motion is rarest near −3.5 J and 2.25 J", loc="left", fontsize=12)
b = ax[1]
d = np.loadtxt("out/e2.txt")
b.plot(d[:60000, 0], d[:60000, 1], ",", color="#2a78d6", alpha=0.55)
b.set_xlabel(r"$\theta_1$ (rad)")
b.set_ylabel(r"$p_1+G'(\theta_1)\,p_2$")
b.set_title("One orbit, 60,000 passes over the saddle (E = −3.5 J)", loc="left", fontsize=12)
for x in ax:
    x.set_facecolor("#fcfcfb")
    [x.spines[s].set_visible(False) for s in ("top", "right")]
plt.tight_layout()
plt.savefig("chaos_vs_energy.png", dpi=170)
print(open("regular_volume.csv").read())
