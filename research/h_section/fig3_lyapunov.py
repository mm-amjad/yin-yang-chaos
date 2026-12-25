"""Figure 3."""

from sty import *

fig, ax = plt.subplots(1, 2, figsize=(11, 4.3))
for a, n, t in (
    (ax[0], "eq49", "equal rods, −4.9 J"),
    (ax[1], "hv", "heavier, longer second rod, 6.38 J"),
):
    d = np.loadtxt("d/gr_" + n)
    h = dict(eq49=5.2619, hv=4.7955)[n]
    s = np.polyfit(d[:, 0], d[:, 1], 1)[0]
    q = [np.polyfit(*d[i * 300 : (i + 1) * 300].T, 1)[0] for i in range(10)]
    print(n, "slope", s, "block sd", np.std(q), "ratio to h", s / h, "end/T", d[-1, 1] / d[-1, 0])
    a.plot(d[:, 0], d[:, 1], color=B, lw=2)
    a.plot([0, d[-1, 1] / h], [0, d[-1, 1]], color=O, lw=2)
    a.set_xlabel("time (s)")
    a.set_ylabel("log growth of a small displacement S(t)")
    a.set_title(t)
    a.text(1500, d[1500, 1] * 0.86, "one orbit:\n%.2f per second" % s, va="top")
    a.text(
        d[-1, 1] / h * 0.8 + 60,
        d[-1, 1] * 0.8,
        "the bounding orbit h:\n%.2f per second" % h,
        va="center",
    )
    a.set_xlim(0, 3000)
    a.set_ylim(0)
clean(*ax)
plt.tight_layout()
plt.savefig("fig3_lyapunov.png", dpi=170)
