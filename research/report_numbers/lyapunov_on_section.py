"""Lyapunov exponents on the section."""

from fast import *
import sys, numba

numba.set_num_threads(3)


@njit(parallel=True)
def ftle(Y, T, h):
    n = len(Y)
    out = np.zeros((n, 3))
    for i in prange(n):
        y = (Y[i, 0], Y[i, 1], Y[i, 2], Y[i, 3])
        v = (0.5, 0.5, 0.5, 0.5)
        s = 0.0
        N = int(T / h)
        for k in range(N):
            a = fv(*y, *v)
            g = h / 2
            b = fv(
                y[0] + g * a[0],
                y[1] + g * a[1],
                y[2] + g * a[2],
                y[3] + g * a[3],
                v[0] + g * a[4],
                v[1] + g * a[5],
                v[2] + g * a[6],
                v[3] + g * a[7],
            )
            c = fv(
                y[0] + g * b[0],
                y[1] + g * b[1],
                y[2] + g * b[2],
                y[3] + g * b[3],
                v[0] + g * b[4],
                v[1] + g * b[5],
                v[2] + g * b[6],
                v[3] + g * b[7],
            )
            d = fv(
                y[0] + h * c[0],
                y[1] + h * c[1],
                y[2] + h * c[2],
                y[3] + h * c[3],
                v[0] + h * c[4],
                v[1] + h * c[5],
                v[2] + h * c[6],
                v[3] + h * c[7],
            )
            q = h / 6
            y = (
                y[0] + q * (a[0] + 2 * b[0] + 2 * c[0] + d[0]),
                y[1] + q * (a[1] + 2 * b[1] + 2 * c[1] + d[1]),
                y[2] + q * (a[2] + 2 * b[2] + 2 * c[2] + d[2]),
                y[3] + q * (a[3] + 2 * b[3] + 2 * c[3] + d[3]),
            )
            v = (
                v[0] + q * (a[4] + 2 * b[4] + 2 * c[4] + d[4]),
                v[1] + q * (a[5] + 2 * b[5] + 2 * c[5] + d[5]),
                v[2] + q * (a[6] + 2 * b[6] + 2 * c[6] + d[6]),
                v[3] + q * (a[7] + 2 * b[7] + 2 * c[7] + d[7]),
            )
            if k % 20 == 19 or k == N - 1:
                r = np.sqrt(v[0] ** 2 + v[1] ** 2 + v[2] ** 2 + v[3] ** 2)
                s += np.log(r)
                v = (v[0] / r, v[1] / r, v[2] / r, v[3] / r)
            if k == N // 2 - 1:
                out[i, 0] = s / (T / 2)  # approx (last renorm)
        out[i, 1] = s / T
        out[i, 2] = energy(y) - E0
    return out


if __name__ == "__main__":
    import time

    rng = np.random.default_rng(7)
    xs = np.linspace(xe, a0, 4001)
    P = max(pmax(x) for x in xs)
    pts = []
    while len(pts) < 1500:
        x, p = rng.uniform(xe, a0), rng.uniform(-P, P)
        if abs(p) < pmax(x):
            pts.append((x, p))
    Y = np.array([lift(x, p, 1.0) for x, p in pts])
    ftle(Y[:2], 1.0, 0.01)
    t = time.time()
    r = ftle(Y, 400.0, 0.004)
    print(
        "sec", time.time() - t, "max drift", abs(r[:, 2]).max(), "median", np.median(abs(r[:, 2]))
    )
    print("FTLE hist T=200 ", np.histogram(r[:, 0], bins=np.arange(0, 3.01, 0.1))[0])
    print("FTLE hist T=400", np.histogram(r[:, 1], bins=np.arange(0, 3.01, 0.1))[0])
    np.save("ft.npy", np.c_[np.array(pts), r])
    lo = r[:, 1] < 0.45
    print(
        "regular-ish frac (<.45):",
        lo.mean(),
        "(<.2):",
        (r[:, 1] < 0.2).mean(),
        "chaotic FTLE mean/sd",
        r[~lo, 1].mean(),
        r[~lo, 1].std(),
    )
    print("regular seeds x, ptilde/pmax, p1, thdot2sign, ftle:")
    for i in np.where(lo)[0][:70]:
        print(
            np.round([pts[i][0], pts[i][1] / pmax(pts[i][0]), Y[i, 2], r[i, 1]], 3).tolist(),
            end=" ",
        )
