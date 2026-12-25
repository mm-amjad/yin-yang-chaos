# figure: 1st, 2nd, 3rd return to D at -4.9 J with the bad sets, how fast lap codes die out, and where the repeated codes give stable orbits
import numpy as np, glob, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap

plt.rcParams.update({"font.size": 10, "font.family": "DejaVu Sans", "axes.edgecolor": "#8a8a85"})
fig = plt.figure(figsize=(15, 9.2))
gs = fig.add_gridspec(2, 6, hspace=0.36, wspace=0.75)
A = np.vstack([np.loadtxt(f, dtype=int) for f in glob.glob("g_0.25025484_*.txt")])
N = 700
xm = np.loadtxt("h_0.25025484.txt")[1]
Pm = max(np.abs(np.loadtxt("b_0.25025484_1.txt", usecols=1)))
sg = np.cumprod(np.sign(A[:, 2:]), 1)
for k in range(3):
    a = fig.add_subplot(gs[0, 2 * k : 2 * k + 2])
    im = np.full((N, N), np.nan)
    im[A[:, 1], A[:, 0]] = sg[:, k] > 0
    a.imshow(
        im,
        origin="lower",
        extent=[-xm, xm, -1, 1],
        aspect="auto",
        cmap=ListedColormap(["#f3d3bd", "#cfe1f7"]),
        interpolation="nearest",
    )
    L = [l.split() for l in open("b_0.25025484_%d.txt" % (k + 1)) if len(l.split()) == 4]
    B = np.array(L, float)
    b = B[B[:, 3] == 1][:4000]
    a.plot(b[:, 0], b[:, 1] / Pm, ".", ms=[1.4, 2, 2.6][k], color="#1a1a19", mew=0)
    a.set_title(
        ["1st", "2nd", "3rd"][k]
        + " return, bad set B%s = %.1f%%"
        % ("₁₂₃"[k], 100 * (B[:, 3] == 1).sum() / (B[:, 3] >= 0).sum()),
        loc="left",
        fontsize=11,
    )
    a.set_xlabel("θ₁ (rad)")
    a.set_yticks([-1, 0, 1])
    a.set_xlim(-1.03 * xm, 1.03 * xm)
    a.set_ylim(-1.03, 1.03)
    if k == 0:
        a.set_ylabel("p̃₁ / maximum")
    for q in ("top", "right"):
        a.spines[q].set_visible(False)
a = fig.add_subplot(gs[1, :3])
D = {}
import json

D = json.load(open("decay.json"))
for (n, v), c, m in zip(D.items(), ["#2a78d6", "#1baf7a", "#eda100"], ["o", "s", "^"]):
    v = np.array(v)
    a.plot(v[:, 0], 100 * v[:, 1], color=c, lw=2, marker=m, ms=5, label=n)
a.set_yscale("log")
a.set_yticks([0.01, 0.1, 1, 10])
a.set_yticklabels(["0.01", "0.1", "1", "10"])
a.set_xlabel("returns over the saddle")
a.set_ylabel("% of the disc still following it")
a.legend(frameon=False)
a.grid(axis="y", color="#e6e6e2")
a.set_axisbelow(True)
a.set_title("How fast the routes die out, E = −4.9 J", loc="left", fontsize=11)
a2 = fig.add_subplot(gs[1, 3:])
a2.axhspan(0, 1, color="#ececea", lw=0)
for t, n, c in (
    ("r", "direct every time (orbit r)", "#2a78d6"),
    ("b", "1 lap, 5 laps: first orbit", "#1baf7a"),
    ("a", "1 lap, 5 laps: second orbit", "#eda100"),
    ("t", "1 lap, 5 laps: third orbit", "#e34948"),
):
    R = np.loadtxt("br_%s.txt" % t)
    a2.plot(R[:, 5], R[:, 3], color=c, lw=2, label=n)
a2.axvline(-4.9, color="#52514e", lw=1, ls=(0, (4, 3)))
a2.text(-4.93, -0.42, "report's energy", ha="right", color="#52514e", fontsize=9)
a2.text(-1.55, 0.06, "stable", color="#52514e", fontsize=9)
a2.set_xlim(-6, -1.2)
a2.set_ylim(-0.5, 2.4)
a2.set_xlabel("energy (J)")
a2.set_ylabel("residue")
a2.legend(frameon=False, loc="upper right")
a2.set_title("Where a repeated route has a stable orbit", loc="left", fontsize=11)
for x in (a, a2):
    for q in ("top", "right"):
        x.spines[q].set_visible(False)
fig.savefig("returns.png", dpi=120, bbox_inches="tight", facecolor="white")
