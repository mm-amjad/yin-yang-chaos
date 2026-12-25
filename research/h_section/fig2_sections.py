"""Figure 2."""

from sty import *
import subprocess


def orb(n, x, P, M):
    return np.array(
        subprocess.run(
            ["./dp2", n + ".tab", "orb", str(x), str(P), str(M)], capture_output=True, text=True
        ).stdout.split(),
        float,
    ).reshape(-1, 5)


fig, ax = plt.subplots(2, 3, figsize=(12.5, 8))


def base(a, n, t):
    a.plot(*edge(n), color=ink, lw=1.1)
    a.set_title(t)
    a.set_xlabel(r"$\theta_1$")
    a.set_ylabel(r"$p_1+G'(\theta_1)\,p_2$")


a = ax[0, 0]
for i, x in enumerate((0.12, 0.28, 0.42, 0.55, 0.67, 0.76, 0.84, 0.9)):
    d = orb("m0.03", x, 0, 2500)
    a.plot(d[:, 0], d[:, 1], ".", ms=1.1, color=B if i < 7 else O, mew=0)
base(a, "m0.03", "(a) second rod 0.03 of the mass:\nnear-integrable, 8 orbits")
a = ax[0, 1]
d = orb("eq1", 0.9, 0, 40000)
a.plot(d[:, 0], d[:, 1], ".", ms=1, color=O, mew=0)
for x, p in ((0.1, 0.2), (0.1, 1.0), (0.02, 1.5), (0.05, 1.3)):
    d = orb("eq1", x, p, 1500)
    a.plot(d[:, 0], d[:, 1], ".", ms=1.3, color=B, mew=0)
f = np.loadtxt("d/isl_eq1") if False else None
base(a, "eq1", "(b) equal rods, 1 J: mixed,\n5 orbits")
for j, (n, t) in enumerate(
    (("eq49", "equal rods, −4.9 J"), ("hv", "heavier, longer second rod, 6.38 J"))
):
    d = np.loadtxt("d/orb_" + n, usecols=(0, 1), max_rows=60000)
    a = [ax[0, 2], ax[1, 0]][j]
    a.plot(d[:, 0], d[:, 1], ".", ms=0.9, color=B, mew=0)
    base(a, n, "(%s) %s:\none orbit, 60,000 points" % ("cd"[j], t))
    a = ax[1, 1 + j]
    a.plot(d[:, 0], d[:, 1], ".", ms=2.2, color=B, alpha=0.1, mew=0)
    base(a, n, "(%s) the orbit of (%s) at opacity 0.1" % ("ef"[j], "cd"[j]))
clean(*ax.flat)
plt.tight_layout()
plt.savefig("fig2_sections.png", dpi=170)
