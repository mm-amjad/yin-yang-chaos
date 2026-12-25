"""Figure."""

import pickle, numpy as np, matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt

K, S, st = pickle.load(open("K.pkl", "rb"))
rows = sorted(
    [
        o
        for o in K
        if o[0] == "1"
        and o[1] == "1"
        and o[4] == "OO"
        and o[12].strip() == "1 2 2 2"
        and 0.2 <= o[2] <= 0.4
    ],
    key=lambda o: o[2],
)
fam = []
for o in rows:
    b = None
    for F in fam:
        q = F[-1]
        if 0 < o[2] - q[2] < 0.0045 and abs(o[6] - q[6]) < 0.02 and abs(o[5] - q[5]) < 0.004:
            e = abs(o[5] - q[5]) + abs(o[6] - q[6])
            if b is None or e < b[0]:
                b = (e, F)
    if b:
        b[1].append(o)
    else:
        fam.append([o])
at = lambda E, T: min(
    (F for F in fam if len(F) > 50), key=lambda F: min(abs(o[3] - E) * 5 + abs(o[6] - T) for o in F)
)
F1, F2, F3 = at(-4.586, 4.4826), at(-3.483, 4.5732), at(-3.728, 4.18037)


def zeros(F):
    out = []
    for k, n in enumerate("abcd"):
        v = np.array([o[8 + k] for o in F])
        E = np.array([o[3] for o in F])
        for i in np.nonzero(v[:-1] * v[1:] < 0)[0]:
            out.append((round(E[i] - v[i] * (E[i + 1] - E[i]) / (v[i + 1] - v[i]), 3), n))
    return sorted(out)


for F in (F1, F2, F3):
    print(F[0][3], F[-1][3], zeros(F))
plt.rcParams.update(
    {"font.size": 9, "axes.spines.top": False, "axes.spines.right": False, "mathtext.fontset": "cm"}
)
fig, ax = plt.subplots(
    1, 2, figsize=(9.2, 3.5), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.25)
)
a = ax[0]
a.axhspan(0, 1, color="#ecebe8", lw=0)
C = ["#1baf7a", "#eda100", "#e34948"]
nm = ["first", "second", "third"]
birth = [-5.669, -3.944, None]
for F, c, n, b in zip((F1, F2, F3), C, nm, birth):
    E = [o[3] for o in F]
    R = [o[7] for o in F]
    if b:
        E = [b] + E
        R = [0] + R
    a.plot(E, R, color=c, lw=2, label=n + " orbit")
    z = zeros(F)
    if b:
        z = [(b, "c")] + z
    for e, k in z:
        y = 0 if k in "bc" else 1
        if e > -2.0:
            continue
        a.plot(e, y, "o", ms=6, mfc=c, mec="white", mew=1.2, zorder=5)
        dx, dy = (-6, -13) if y == 0 else (0, 7)
        if (n, k) == ("third", "a"):
            dx = -15
            dy = 5
        if (n, k) == ("first", "d"):
            dx = 16
            dy = 5
        if k == "b" and n != "third":
            dx = -16
            dy = -12
        if (n, k) == ("second", "c"):
            dx = -10
            dy = -13
        if (n, k) == ("third", "b"):
            dx = 17
            dy = 5
        if (n, k) == ("first", "a"):
            dx = 17
            dy = -10
        a.annotate(
            "$%s=0$" % k,
            (e, y),
            xytext=(dx, dy),
            textcoords="offset points",
            ha="center",
            fontsize=8.5,
            color="#33322f",
        )
a.set_ylim(-0.5, 2.45)
a.set_xlim(-5.9, -1.95)
a.set_xlabel("energy (J)")
a.set_ylabel("residue $R$")
a.legend(frameon=False, loc="upper right", fontsize=8.5)
a.text(-3.0, 0.42, "stable", color="#6b6a66", va="center", fontsize=8.5)
a.set_title("Each stable range ends where an entry of $N$ is zero", loc="left", fontsize=9.5)
# observed against expected
rng = np.random.default_rng(1)
al, be = rng.uniform(0, np.pi, (2, 200000))
sg = np.exp(np.linspace(0, 8, 160))
P = []
for s in sg:
    b = s * np.cos(al) * np.sin(be) - np.sin(al) * np.cos(be) / s
    c = s * np.sin(al) * np.cos(be) - np.cos(al) * np.sin(be) / s
    P.append(np.mean((-b * c > 0) & (-b * c < 1)))
P = np.array(P)
for s in (5, 10, 20, 50):
    print(
        s, "numeric", np.interp(s, sg, P), "formula", 8 / (np.pi**2 * s * s) * (np.log(s * s) + 1)
    )
T = np.array([o[6] for o in K])
s = np.array([o[2] for o in K])
eq = np.array([o[0] == "1" and o[1] == "1" for o in K])
isr = np.array([o[12].strip() in ("1", "2") for o in K]) & (T < 1.3)
grid = (
    eq & (s >= 0.2) & (s <= 0.4) & (abs((s - 0.2) / 0.00125 - np.round((s - 0.2) / 0.00125)) < 1e-6)
)
m0 = ~grid & ~isr
a = ax[1]
sm = np.linspace(np.log(1), np.log(400), 100)
a.plot(
    np.exp(sm),
    100 * np.interp(np.exp(sm), sg, P),
    color="#2a78d6",
    lw=2,
    label="directions spread evenly",
)
ed = [1, 2, 3, 5, 8, 12, 20, 40, 80, 200]
X = []
Y = []
lo = []
hi = []
for u, v in zip(ed, ed[1:]):
    m = m0 & (S >= u) & (S < v)
    n = m.sum()
    k = st[m].sum()
    X.append(np.exp(np.log(S[m]).mean()))
    Y.append(100 * k / n)
    lo.append(100 * (np.sqrt(k)) / n if k > 1 else 99 * k / n)
    hi.append(100 * (np.sqrt(k + 1)) / n)
a.errorbar(X, Y, yerr=[lo, hi], fmt="o", color="#1a1a19", ms=5, lw=1.2, label="computed orbits")
a.set_xscale("log")
a.set_yscale("log")
a.set_ylim(0.02, 130)
a.set_xticks([1, 3, 10, 30, 100, 300])
a.set_xticklabels(["1", "3", "10", "30", "100", "300"])
a.set_yticks([0.1, 1, 10, 100])
a.set_yticklabels(["0.1", "1", "10", "100"])
a.set_xlabel(r"stretch over half the route, $\sigma$")
a.set_ylabel("orbits that are stable (%)")
a.legend(frameon=False, fontsize=8.5)
a.set_title("Stable share, 160 rod and energy choices", loc="left", fontsize=9.5)
print(
    m0.sum(),
    st[m0].sum(),
    np.interp(S[m0], sg, P).sum(),
    len({(o[0], o[1], o[2]) for o, x in zip(K, m0) if x}),
)
fig.savefig("route15.png", dpi=200, bbox_inches="tight")
