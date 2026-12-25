# where do the entry disc IN and its mirror image OUT first overlap on the section spanning e? (IN reaches u=0)
import subprocess, sys, numpy as np
from dpc import *


def go(m, l, kap, f0, b, t, fs):
    p = P(m, l)
    lo = -p.g1 + p.g2
    w = -2 * lo
    f = f0
    for ft in fs:
        k = max(2, int(abs(ft - f) / 0.02) + 1)
        for ff in np.linspace(f, ft, k)[1:]:
            o = ebrake(b, t, m, l, lo + ff * w)
            b, t = o["b"], o["T"] / 4
        f = ft
        n = "ov_%g_%g" % (m, ft)
        import io, contextlib

        with contextlib.redirect_stdout(io.StringIO()):
            h, e, V = setup(m, l, lo + ft * w, n, b, t, kap)
        d = np.array(
            subprocess.run(
                ["./dp2", n + ".tab", "bd", "1500", "1e-7"], capture_output=True, text=True
            ).stdout.split(),
            float,
        ).reshape(-1, 6)
        x, y = d[:, 1], d[:, 2]
        A = abs(np.sum(x * np.roll(y, -1) - y * np.roll(x, -1))) / 2
        print(
            m,
            l,
            "frac %.4f E %.4f e: R %.3f close %.0e | IN u range %.4f %.4f  area/Sh %.4f npts %d  Sh/Se %.4f"
            % (
                ft,
                lo + ft * w,
                e["R"],
                e["close"],
                x.min(),
                x.max(),
                A / h["S"],
                len(x),
                h["S"] / e["S"],
            ),
            flush=True,
        )


if sys.argv[1] == "1":
    go(
        1,
        1,
        0.0,
        0.25,
        0.990688,
        2.54319 / 4,
        [0.25, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0.005],
    )
else:
    go(
        3,
        1.25,
        0.3,
        0.7,
        1.0931233,
        3.051587 / 4,
        [0.7, 0.5, 0.35, 0.25, 0.2, 0.15, 0.1, 0.07, 0.05, 0.03, 0.02, 0.01, 0.005],
    )
