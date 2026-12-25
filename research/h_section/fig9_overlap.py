"""Figure 9."""

from sty import *
import subprocess

fig, ax = plt.subplots(1, 3, figsize=(12.5, 4.3))
for a, f, t in zip(
    ax,
    ("0.005", "0.03", "0.25"),
    ("(a) −9.71 J: apart", "(b) −9.22 J: just overlapping", "(c) −4.905 J"),
):
    n = "ov_1_" + f
    b = np.array(
        subprocess.run(
            ["./dp2", n + ".tab", "bd", "3000", "1e-8"], capture_output=True, text=True
        ).stdout.split(),
        float,
    ).reshape(-1, 6)
    a.fill(b[:, 1], b[:, 2], color=B, alpha=0.25, lw=0)
    a.fill(-b[:, 1], b[:, 2], color=O, alpha=0.25, lw=0)
    a.plot(b[:, 1], b[:, 2], color=B, lw=1.5)
    a.plot(-b[:, 1], b[:, 2], color=O, lw=1.5)
    a.plot(*edge(n, False), color=ink, lw=1)
    a.set_title(t)
    a.set_xlabel(r"$\theta_1$")
    j = np.argmin(b[:, 1])
ax[0].set_ylabel(r"$p_1+f'(\theta_1)\,p_2$")
ax[0].text(-0.35, -12, "IN", ha="center")
ax[0].text(0.35, -12, "OUT", ha="center")
clean(*ax)
plt.tight_layout()
plt.savefig("fig9_overlap.png", dpi=170)
