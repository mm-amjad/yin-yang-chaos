# cover.py : unbroken energy ranges formed by the slices the verifier printed as VERIFIED (integers, micro-J)
import glob, sys

S = []
bad = 0
for f in glob.glob(sys.argv[1] + "/*.txt"):
    for l in open(f):
        w = l.split()
        if w[0] == "VERIFIED":
            assert w[4] == "1000000"
            S.append((int(w[1]), int(w[2]), float(w[7]), float(w[10])))
        else:
            bad += 1
S.sort()
R = [list(S[0][:2])]
for a, b, *_ in S[1:]:
    if a > R[-1][1]:
        R.append([a, b])
    else:
        R[-1][1] = max(R[-1][1], b)
print(
    len(S),
    "verified",
    bad,
    "not; least stretch",
    min(s[2] for s in S),
    "largest stable",
    max(s[3] for s in S),
)
for a, b in R:
    print("%.6f to %.6f J" % (a / 1e6, b / 1e6))
