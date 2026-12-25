"""Figure Extent.pdf: chaos on the section spanned by e, and the section spanned by h, at E=-4.9 J.
Run in the folder holding eq49.tab, sty.py and d/ (the h_section folder); argument = output file."""

import sys, numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path[:0] = ["."]
from sty import edge

plt.rcParams.update(plt.rcParamsDefault)
plt.rcParams.update({"font.family": "serif", "mathtext.fontset": "cm", "font.size": 11})
fig, ax = plt.subplots(1, 2, figsize=(8.6, 3.9), width_ratios=[1.35, 1])
f = np.loadtxt("d/mf_eq49")
k = f[:, 4] == 0
a = ax[0]
a.scatter(f[~k, 0], f[~k, 1], s=1.6, c="#2a5fa5", lw=0, rasterized=True)
a.scatter(f[k, 0], f[k, 1], s=9, c="#cc2424", lw=0)
a.plot(*edge("eq49", False), color="k", lw=0.9)
a.set_xlim(-1.55, 1.55)
a.set_ylim(-46, 46)
a.set_xlabel(r"$\theta_1$")
a.set_ylabel(r"$\tilde p_1 = p_1 + f'(\theta_1)\,p_2$")
a.annotate(r"$e$", (0.12, 14.4), (0.4, 24), fontsize=14, arrowprops=dict(arrowstyle="-", lw=0.6))
d = np.loadtxt("d/orb_eq49", usecols=(0, 1), max_rows=60000)
a = ax[1]
a.scatter(d[:, 0], d[:, 1], s=0.5, c="#2a5fa5", lw=0, rasterized=True)
a.plot(*edge("eq49"), color="k", lw=0.9)
a.set_xlim(-1.02, 1.02)
a.set_ylim(-2.95, 2.95)
a.set_xlabel(r"$\theta_1$")
a.set_ylabel(r"$\hat p_1 = p_1 + f_h'(\theta_1)\,p_2$")
a.annotate(r"$h$", (0.68, 1.87), (0.86, 2.45), fontsize=14, arrowprops=dict(arrowstyle="-", lw=0.6))
plt.tight_layout()
plt.savefig(sys.argv[1], dpi=400)
