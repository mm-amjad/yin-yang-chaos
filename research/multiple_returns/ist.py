# ist.py branch s : island of the orbit at s (interpolated along the branch), share of D of one copy
import sys, subprocess
from hs import *

t, s = sys.argv[1], float(sys.argv[2])
R = np.loadtxt("br_%s.txt" % t)
g = [np.interp(s, R[:, 0], R[:, i]) for i in (1, 2)]
tag = "%s%s" % (t, s)
a = po(s, 2, *g, tag)
e = "e_i%s.txt" % s
subprocess.run(["python3", "ecurve.py", str(s), e], stdout=subprocess.DEVNULL)
H = 0.06
for it in range(5):
    best = None
    for code in (["5", "1"], ["1", "5"]):
        o = subprocess.run(
            ["./isl", "tmph%s.txt" % tag, e, repr(a[0]), repr(a[1]), str(H), "24", "150", *code],
            capture_output=True,
            text=True,
        ).stdout.split()
        if len(o) < 13:
            continue
        n = int(o[3])
        if best is None or n > best[0]:
            best = (n, float(o[10].strip(",")), int(o[12]), code)
    if best is None:
        break
    if best[2] > 0 and H < 0.2:
        H *= 1.8
    elif best[0] < 40 and H > 5e-4:
        H /= 2.5
    else:
        break
print(t, "s %.4f E %.4f R %.4f half %.4f" % (s, a[4], a[2], H), best, flush=True)
