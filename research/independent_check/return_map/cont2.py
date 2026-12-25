"""Follows an orbit in energy."""

import subprocess, sys

E, a, P, st0, E1, tag = (
    float(sys.argv[1]),
    float(sys.argv[2]),
    float(sys.argv[3]),
    float(sys.argv[4]),
    float(sys.argv[5]),
    sys.argv[6],
)


def go(E, a, P):
    subprocess.run(["python3", "fit.py", repr(round(E, 6)), "sc_" + tag], stderr=subprocess.DEVNULL)
    l = subprocess.run(
        ["./nt", "sc_" + tag, repr(a), repr(P), "2"], capture_output=True, text=True
    ).stdout.split()
    return None if not l or l[0] == "none" else [float(x) for x in l[1:5]] + [" ".join(l[5:])]


r = go(E, a, P)
pr = None
print(E, r)
st = st0
n = 0
while (E1 - E) * st0 > 0 and abs(st) > 1e-4 and n < 130:
    n += 1
    g = r[:2] if not pr else [r[i] + (r[i] - pr[1][i]) * st / (E - pr[0]) for i in (0, 1)]
    q = go(E + st, *g)
    if q and abs(q[2] - r[2]) < 0.05 and abs(q[3] - r[3]) < 0.4:
        pr = (E, r)
        E += st
        r = q
        print("%.5f" % E, *["%.6f" % x for x in q[:4]], q[4], flush=True)
        st = st0
    else:
        print("  try %.5f" % (E + st), q)
        st /= 2
