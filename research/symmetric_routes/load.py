"""Reads the output of ent from e/."""

import glob, numpy as np
from collections import defaultdict

O = []
for f in glob.glob("e/*"):
    seen = set()
    for l in open(f):
        t = l.split()
        if "N" not in t:
            continue
        i = t.index("N")
        N = list(map(float, t[i + 1 : i + 5]))
        T = float(t[12])
        R = float(t[14])
        k = (round(T, 3), round(R, 2) if abs(R) < 50 else round(R / abs(R) * np.log(abs(R)), 1))
        if k in seen:
            continue
        seen.add(k)
        O.append(
            (
                t[0],
                t[1],
                float(t[2]),
                float(t[4]),
                t[6] + t[8],
                float(t[10]),
                T,
                R,
                *N,
                l.split(" swings ")[1].split(" N ")[0],
            )
        )
print(len(O), "orbits")
rng = np.random.default_rng(1)
al, be = rng.uniform(0, np.pi, (2, 2000000))
# lines starting at rest: residue is 2 - raw value (see README)
O = [o[:7] + (2 - o[7],) + o[8:] if o[4][0] == "Z" else o for o in O]
import pickle

pickle.dump(O, open("O.pkl", "wb"))
