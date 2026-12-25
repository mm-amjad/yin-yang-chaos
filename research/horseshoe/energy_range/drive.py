# drive.py k0 k1 block : verify every energy in [k0,k1] micro-J, 4 processes; certificate slices go to cert/<block start>.txt
import numpy as np, sys, os, subprocess
from multiprocessing import Pool
from tune import write, off, cs

T = [list(map(float, l.split())) for l in open("tune.txt")]
T = [t for t in T if t[2] >= 600]


def verify(k, kk, t, tag):
    r0 = int(t[1])
    n = (len(t) - 3) // 2
    a = np.array(t[3 : 3 + n])
    b = np.array(t[3 + n :])
    c = off((k + kk) / 2, r0) / off(t[0], r0)
    a[:2] *= c
    b[:2] *= c
    fn = "tmp_%s.txt" % tag
    write(fn, [(k, kk)], r0, a, b)
    return (
        subprocess.run(
            ["./horseshoe_range", fn, "1", "1", "1", "1", "1"], capture_output=True, text=True
        ).stdout.startswith("VERIFIED"),
        fn,
    )


def block(B):
    k0, k1 = B
    out = open("cert/%d.txt" % k0, "w")
    log = open("cert/%d.log" % k0, "w")
    k = k0
    f = 0.95
    miss = 0
    while k < k1:
        done = False
        for t in sorted(T, key=lambda t: abs(t[0] - k))[:3]:
            w = max(int(t[2] * f), 40)
            for _ in range(4):
                kk = min(k + w, k1)
                ok, fn = verify(k, kk, t, k0)
                if ok:
                    break
                w = int(w * 0.65)
                f = max(f * 0.85, 0.2)
            if ok:
                done = True
                break
        if done:
            L = open(fn).read().split("\n", 1)
            out.write("%s\n" % L[0] + L[1])
            out.flush()
            log.write("ok %d %d\n" % (k, kk))
            k = kk
            f = min(f * 1.06, 1.3)
        else:
            log.write("MISS %d %d\n" % (k, k + 40))
            k += 40
            miss += 1
        log.flush()
        if miss > 20:
            log.write("GIVEUP %d %d\n" % (k, k1))
            break
    log.write("end\n")
    log.close()
    return B


if __name__ == "__main__":
    os.makedirs("cert", exist_ok=True)
    k0, k1, s = map(int, sys.argv[1:4])
    B = [(k, min(k + s, k1)) for k in range(k0, k1, s)]
    B = [
        x
        for x in B
        if not (os.path.exists("cert/%d.log" % x[0]) and "end" in open("cert/%d.log" % x[0]).read())
    ]
    B.sort(key=lambda x: abs(x[0] + 4900000))
    with Pool(4) as p:
        for x in p.imap_unordered(block, B):
            print(x, flush=True)
