"""The orbits with sequence 1 5."""

import pickle, numpy as np

K, S, st = pickle.load(open("K.pkl", "rb"))
print("40-80 stable:")
for o, s, x in zip(K, S, st):
    if x and 40 <= s < 80:
        print(o[:4], o[4], o[12].strip(), "T", o[6], "R", round(o[7], 3), "N", np.round(o[8:12], 4))
rows = [
    (o, s)
    for o, s in zip(K, S)
    if o[0] == "1"
    and o[1] == "1"
    and o[4] == "OO"
    and o[12].strip() == "1 2 2 2"
    and 0.2 <= o[2] <= 0.4
]
rows.sort(key=lambda z: (z[0][2]))
fam = []
for o, s in rows:
    b = None
    for F in fam:
        q = F[-1][0]
        if 0 < o[2] - q[2] < 0.0045 and abs(o[6] - q[6]) < 0.02 and abs(o[5] - q[5]) < 0.004:
            e = abs(o[5] - q[5]) + abs(o[6] - q[6])
            if b is None or e < b[0]:
                b = (e, F)
    if b:
        b[1].append((o, s))
    else:
        fam.append([(o, s)])
for F in fam:
    if len(F) < 6:
        continue
    print("--", len(F))
    for o, s in F[:: 3 if len(F) > 40 else 1]:
        a, b, c, d = o[8:12]
        U, Q, V = np.linalg.svd(np.array([[a, b], [c, d]]))
        al = np.degrees(np.arctan(U[1, 0] / U[0, 0]))
        be = np.degrees(np.arctan(V[0, 1] / V[0, 0]))
        print(
            "%.3f w %.4f T %.4f R %8.3f | a %7.2f b %7.2f c %7.2f d %7.2f | sig %.2f al %.1f be %.1f"
            % (o[3], o[5], o[6], o[7], a, b, c, d, s, al, be)
        )
