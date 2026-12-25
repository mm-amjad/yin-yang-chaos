# check_cover.py [certdir] : if <name>.check files (outputs of horseshoe_range) are there, tests that every slice was VERIFIED. Then: the slices in the certificate files, in order, leave no gap. Prints each unbroken range (micro-J, integers) and the entropy bound.
import glob, sys
from math import log

S = []
for f in glob.glob((sys.argv[1] if len(sys.argv) > 1 else "cert") + "/*.txt"):
    L = open(f).read().split("\n")
    i = 0
    while i < len(L):
        t = L[i].split()
        if len(t) == 1:
            n = int(t[0])
            h = L[i + 1].split()
            if len(h) < 4 or i + 2 + n > len(L) or len(L[i + 1 + n].split()) != 12:
                break  # unfinished last slice
            assert h[2] == "1000000"
            S.append((int(h[0]), int(h[1]), n))
            i += 2 + n
        else:
            i += 1
S.sort()
a, b = S[0][:2]
R = []
for k, kk, n in S[1:]:
    if k > b:
        R.append((a, b))
        a, b = k, kk
    else:
        b = max(b, kk)
R.append((a, b))
nm = max(s[2] for s in S)
lo, hi = 1, 2
for _ in range(80):
    x = (lo + hi) / 2
    if x**nm - x ** (nm - 1) - 1 > 0:
        hi = x
    else:
        lo = x
print(
    len(S),
    "slices; longest loop",
    nm,
    "boxes; entropy >= %.4f per half return, %.4f per return" % (log(lo), 2 * log(lo)),
)
for r in sorted(R, key=lambda r: r[0] - r[1])[:8]:
    print("unbroken %.6f to %.6f J" % (r[0] / 1e6, r[1] / 1e6))
V = set()
F = 0
for f in glob.glob((sys.argv[1] if len(sys.argv) > 1 else "cert") + "/*.check"):
    for l in open(f):
        t = l.split()
        if t and t[0] == "VERIFIED":
            V.add((int(t[1]), int(t[2])))
        elif t and t[0] == "FAILED":
            F += 1
m = [s for s in S if s[:2] not in V]
print(
    "no .check files: this run tested the gaps only"
    if not V and not F
    else "%d slices VERIFIED in the .check files, %d FAILED, %d without a result"
    % (len(S) - len(m), F, len(m))
)
