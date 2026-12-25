"""Volume reached from the section."""

import numpy as np, os

for n in ("eq49", "eq35", "hv", "eq1"):
    h = open(n + ".tab").readline().split()
    S, V = float(h[4]), float(h[5])
    fn = "d/rand_" + n
    if os.path.exists(fn) and os.path.getsize(fn) > 1e6:
        import subprocess

        r = np.array(
            subprocess.run(
                "awk '{print $3,$4}' " + fn, shell=True, capture_output=True, text=True
            ).stdout.split()[:-10],
            float,
        )
        r = r[: len(r) // 2 * 2].reshape(-1, 2)
        print(
            n,
            len(r),
            "Tmean",
            r[:, 0].mean(),
            "max",
            r[:, 0].max(),
            "timeouts",
            (r[:, 1] == 0).sum(),
            "Vacc/V %.5f +- %.5f"
            % (2 * S / V * r[:, 0].mean(), 2 * S / V * r[:, 0].std() / len(r) ** 0.5),
            "T>20 %.5f" % (r[:, 0] > 20).mean(),
        )
