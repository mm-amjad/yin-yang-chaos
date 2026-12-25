"""Energies with a stable crossing orbit."""

import glob, os, collections


def rd(f, lines):
    out = []
    for l in open(f):
        t = l.split()
        if len(t) < 18 or t[6] not in lines or not l.endswith("\n"):
            continue
        out.append(
            (t[6], t[8], float(t[10]), float(t[12]), float(t[14]), l.split("swings ")[1].strip())
        )
    return out


rows = []
for f in sorted(glob.glob("r_1_1_*")):
    s = f.split("_")[-1]
    sf = float(s)
    E = -9.81 * (1 - 2 * sf)
    if not (-9.3 < E < -3.2):
        continue
    # O,S from the sweep (their residues are right); Z from the corrected rerun
    L = [(a, b, w, T, R, c) for a, b, w, T, R, c in rd(f, "OS")] + (
        rd("z/" + s, "Z") if os.path.exists("z/" + s) else []
    )
    done = os.path.exists("z/" + s)
    pr = {}
    for o in sorted(L, key=lambda o: o[3]):
        if any(abs(o[2] - q[2]) < 1e-6 and o[0] == q[0] and o[3] > 1.2 * q[3] for q in pr.values()):
            continue
        pr.setdefault(round(o[3], 2), o)
    rows.append((E, done, list(pr.values())))
print(
    len(rows),
    "energies; Z done",
    sum(r[1] for r in rows),
    "with stable crossing orbit",
    sum(bool(r[2]) for r in rows),
    "mean",
    sum(len(r[2]) for r in rows) / len(rows),
)
print("none at", [round(r[0], 2) for r in rows if not r[2]])
for E, d, P in rows:
    if -5.65 < E < -4.45:
        print("%.3f" % E, [(o[0] + o[1], o[3], round(o[4], 2), o[5]) for o in P])
c = collections.Counter((o[0] + o[1], o[5]) for r in rows for o in r[2])
print(c.most_common(12))
