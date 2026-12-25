# an2.py : all 100 cases after the 10,000 s reruns -> table.csv, and the comparison with the residue of the rotating orbit r
import os, numpy as np

T = 3 * np.log(1e3)
T2 = 3 * np.log(1e4)
res = {}
for l in open("r_res.txt"):
    t = l.split()
    res[tuple(map(float, t[:3]))] = float(t[3])
rows = []
out = open("table.csv", "w")
out.write(
    "mass_ratio,length_ratio,s,crossing,A_seen,A_rerun,A_confirmed,B_seen,B_rerun,B_confirmed,B_slow,residue_r\n"
)
for l in open("cases"):
    k = "_".join(l.split()[:3])
    if not os.path.exists("run/" + k):
        continue
    A = np.loadtxt("run/" + k)
    r = A[:, 1] < T
    c = A[:, 2] > 0
    v = []
    for q in "AB":
        f = "conf/%s.%s" % (k, q)
        C = np.loadtxt(f, ndmin=2) if os.path.exists(f) and os.path.getsize(f) else np.zeros((0, 6))
        rr = C[:, 1] < T2 if len(C) else np.zeros(0, bool)
        cc = C[:, 2] > 0 if len(C) else rr
        v.append(
            (
                len(C),
                int((rr & cc).sum()) if q == "A" else int((~rr & ~cc).sum()),
                int((~rr & cc).sum()),
            )
        )
    R = res.get(tuple(map(float, k.split("_"))), np.nan)
    rows.append((k, c.sum(), (r & c).sum(), *v[0][:2], (~r & ~c).sum(), *v[1], R))
    out.write(",".join(map(str, k.split("_") + list(rows[-1][1:]))) + "\n")
A = [(x[4] > 0, 0 < x[9] < 1, x) for x in rows if x[9] == x[9]]
print(
    len(rows),
    "cases; A fails (confirmed)",
    sum(x[4] > 0 for x in rows),
    "; B fails",
    sum(x[7] > 0 for x in rows),
    "; both hold",
    sum(x[4] == 0 and x[7] == 0 for x in rows),
)
for a in (1, 0):
    for e in (1, 0):
        print(
            "A fails" if a else "A holds",
            "| r stable" if e else "| r unstable",
            sum(1 for p, q, _ in A if p == a and q == e),
        )
print("A fails, r unstable:", [(x[0], x[2], x[4], round(x[9], 3)) for p, q, x in A if p and not q])
print("A holds, r stable:", [(x[0], x[2], round(x[9], 3)) for p, q, x in A if q and not p])
print("no residue:", [(x[0], x[2], x[4]) for x in rows if x[9] != x[9]])
print("A seen but not confirmed:", [x[:5] for x in rows if x[2] and x[4] < x[3]])
print("B fails:", [(x[0], x[5], x[6], x[7]) for x in rows if x[7]])
print(
    "B seen",
    sum(x[5] for x in rows),
    "rerun",
    sum(x[6] for x in rows),
    "confirmed",
    sum(x[7] for x in rows),
    "crossed later and chaotic",
    sum(x[8] for x in rows),
)
