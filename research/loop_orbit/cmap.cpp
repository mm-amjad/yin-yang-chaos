// cmap l nm ns m0 s0 x p : starts from the orbit through (x,p) at m0, s0
#include "sec.h"
#include <queue>

// cmap l nm ns m0 s0 x p : flood-fill continuation of a period-1 (section) orbit over the (m,s) grid
bool solve(double m, double l, double s, P2 &x, double &T, double &R) {
    setp(m, l);
    E = -(g1 - g2) * (1 - 2 * s);
    double cl;
    return newton(x, 1, T, R, cl);
}

int main(int c, char **a) {
    double l = atof(a[1]);
    int nm = atoi(a[2]), ns = atoi(a[3]);
    double m0 = atof(a[4]), s0 = atof(a[5]);
    P2 x = {atof(a[6]), atof(a[7])};
    double T, R;
    auto M = [&](double i) { return pow(10, -1 + 2. * (i + .5) / nm); };
    auto S = [&](double j) { return (j + .5) / ns; };
    double fi = (log10(m0) + 1) * nm / 2 - .5, fj = s0 * ns - .5;
    int i0 = lround(fi), j0 = lround(fj);
    auto walk = [&](double i, double j, double i2, double j2, P2 &x, double &T, double &R) {
        double t = 0, h = .25, lt = 0;
        P2 q = x, ql = x;
        double T0 = T;
        while (t < 1) {
            double n = fmin(1, t + h);
            P2 y = q;
            if (t > lt)
                for (int k = 0; k < 2; k++)
                    y[k] += (q[k] - ql[k]) * (n - t) / (t - lt);
            P2 g = y;
            double tt, rr;
            if (solve(M(i + (i2 - i) * n), l, S(j + (j2 - j) * n), y, tt, rr) && fabs(y[0] - g[0]) < .04 &&
                fabs(y[1] - g[1]) < .04 * (1 + fabs(g[1])) && fabs(tt - T0) < .06 * T0 &&
                hypot(y[0] - q[0], (y[1] - q[1]) / (1 + fabs(q[1]))) < .25) {
                ql = q;
                q = y;
                lt = t;
                t = n;
                T0 = tt;
                R = rr;
                h *= 2;
            } else {
                h /= 2;
                if (h < .004)
                    return false;
            }
        }
        x = q;
        T = T0;
        return true;
    };
    if (!solve(m0, l, s0, x, T, R)) {
        puts("seed fail");
        return 1;
    }
    if (!walk(fi, fj, i0, j0, x, T, R)) {
        puts("walk fail");
        return 1;
    }

    struct N {
        int i, j;
        P2 x;
        double T, R;
    };

    std::vector<char> d(nm * ns, 0);
    std::queue<N> Q;
    Q.push({i0, j0, x, T, R});
    d[i0 * ns + j0] = 1;
    while (!Q.empty()) {
        N n = Q.front();
        Q.pop();
        setp(M(n.i), l);
        printf("%.5f %g %.5f %.4f %.5f %.5f %.6f %.6f\n", M(n.i), l, S(n.j), -(g1 - g2) * (1 - 2 * S(n.j)),
               n.R, n.T, n.x[0], n.x[1]);
        int D[4][2] = {{1, 0}, {-1, 0}, {0, 1}, {0, -1}};
        for (auto &e : D) {
            int i = n.i + e[0], j = n.j + e[1];
            if (i < 0 || j < 0 || i >= nm || j >= ns || d[i * ns + j] || M(i) * l / 2 >= .5 + M(i))
                continue;
            N k = n;
            k.i = i;
            k.j = j;
            if (walk(n.i, n.j, i, j, k.x, k.T, k.R)) {
                d[i * ns + j] = 1;
                Q.push(k);
            }
        }
    }
}
