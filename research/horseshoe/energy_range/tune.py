# tune.py E(micro-J) : box sizes and slice width that verify near E. Appends to tune.txt: E r0 w a[..] b[..]
import numpy as np, sys, subprocess, re
from scipy.interpolate import CubicSpline

A = np.vstack([np.loadtxt("dn.txt", ndmin=2)[::-1], np.loadtxt("up.txt", ndmin=2)[1:]])
cs = CubicSpline(A[:, 0], A[:, 1:])


def write(fn, sl, r0, a, b, q=1000000):
    f = open(fn, "w")
    NB = range(r0, 23 - r0)
    print(1 + len(NB), file=f)
    for k, kk in sl:
        E = (k + kk) / 2 / q
        v = [cs(E, d) for d in range(3)]
        print(k, kk, q, repr(float(E)), file=f)
        al = v[0][2:4]
        rows = [(0, 0, 0, v[0][0], v[1][0], v[2][0] / 2, al[0], al[1], -al[0], al[1])]
        for i in NB:
            o = 5 + 7 * i
            rows.append(
                (
                    v[0][o],
                    v[1][o],
                    v[2][o] / 2,
                    v[0][o + 1],
                    v[1][o + 1],
                    v[2][o + 1] / 2,
                    *v[0][o + 2 : o + 6],
                )
            )
        for r, x, y in zip(rows, a, b):
            print(*["%.17g" % t for t in (*r, x, y)], file=f)
    f.close()


def off(E, r0):
    v = cs(E / 1e6)
    o = 5 + 7 * r0
    return abs(v[o] / v[2])


def run(E, w, r0, a, b, tag):
    fn = "tu%s.txt" % tag
    write(fn, [(E - w // 2, E - w // 2 + w)], r0, a, b)
    out = subprocess.run(
        ["./horseshoe_range", fn, "1", "1", "1", "1", "1", "v"], capture_output=True, text=True
    ).stdout
    R = re.findall(
        r"N(\d+) => N(\d+)  stable \[([^,]+), ([^\]]+)\]  edges \[([^,]+), ([^\]]+)\] \[([^,]+), ([^\]]+)\]",
        out,
    )
    return "VERIFIED" in out.split("\n")[-2], R, out


if __name__ == "__main__":
    E = int(sys.argv[1])
    best = None
    lim = 5.1e-4 if E < -4400000 else 2.5e-4 if E < -2700000 else 2.4e-4
    r0 = max(r for r in range(1, 8) if off(E, r) < lim)
    o = off(E, r0)
    n = 24 - 2 * r0
    for S in (2e-4, 1.5e-4, 1e-4, 2.7e-4):
        a = np.full(n, S)
        a[0] = 0.5 * o
        a[1] = 0.18 * o
        for i in range(2, n):
            a[i] = min(S, a[i]) if i > 2 else min(S, 0.4 * o)
        a[11 - r0] = 0.12 * S
        a[12 - r0] = 0.3 * S
        b = np.full(n, S)
        b[0] = 0.45 * o
        b[1] = 0.15 * o
        w = 600
        for it in range(14):
            ok, R, out = run(E, w, r0, a, b, sys.argv[1])
            if len(R) < n + 1:
                w = max(w // 3, 20)
                a = a * 0.8
                b = np.minimum(b, S) * 0.8
                b[0] = 0.45 * o
                a[0] = 0.5 * o
                continue
            s = [max(-float(x[2]), float(x[3])) for x in R]
            if ok and (best is None or w > best[0]):
                best = (w, r0, a.copy(), b.copy())
            # new stable sizes from the ranges reached
            nb = b.copy()
            for x, t in zip(R[1:], s[1:]):
                j = int(x[1])
                if j:
                    nb[j] = max(b[j] * t * 1.35, 0.1 * S if j > 1 else 0.05 * o)
                    nb[j] = min(nb[j], 4 * S)
            nb[1] = min(nb[1], 0.2 * o)
            nb[0] = min(max(b[0] * max(s[0], s[-1]) * 1.15, 0.2 * o), 0.6 * o)
            b = nb
            if ok:
                w = int(w * 1.6)
            elif it > 3:
                w = int(w * 0.75)
    if best:
        open("tune.txt", "a").write(
            " ".join(map(str, [E, best[1], best[0], *best[2], *best[3]])) + "\n"
        )
        print(E, "r0", best[1], "off %.2g" % off(E, best[1]), "w", best[0], flush=True)
    else:
        print(E, "none", r0, o, out[-300:], flush=True)
