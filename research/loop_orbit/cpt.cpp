#include "sec.h"

// cpt m l s [m0 l0 s0 x p]: continue the loop orbit c from equal rods (default) to one parameter point; prints R T x p, or nan
int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]), m0 = 1, l0 = 1, s0 = .2502548;
    P2 x = {1.87463, -1.27499};
    double T, R, cl;
    if (c > 8) {
        m0 = atof(a[4]);
        l0 = atof(a[5]);
        s0 = atof(a[6]);
        x = {atof(a[7]), atof(a[8])};
    }
    auto solve = [&](double t, P2 &x, double &T, double &R) {
        setp(m0 * pow(m / m0, t), l0 * pow(l / l0, t));
        E = -(g1 - g2) * (1 - 2 * (s0 + (s - s0) * t));
        return newton(x, 1, T, R, cl);
    };
    if (!solve(0, x, T, R))
        return 1;
    double t = 0, h = .05, lt = 0, T0 = T;
    P2 ql = x;
    while (t < 1) {
        double n = fmin(1, t + h);
        P2 y = x;
        if (t > lt)
            for (int k = 0; k < 2; k++)
                y[k] += (x[k] - ql[k]) * (n - t) / (t - lt);
        P2 g = y;
        double tt, rr;
        if (solve(n, y, tt, rr) && fabs(y[0] - g[0]) < .04 && fabs(y[1] - g[1]) < .04 * (1 + fabs(g[1])) &&
            fabs(tt - T0) < .06 * T0) {
            ql = x;
            x = y;
            lt = t;
            t = n;
            T0 = tt;
            R = rr;
            h *= 1.7;
        } else {
            h /= 2;
            if (h < 1e-4) {
                puts("nan nan nan nan");
                return 0;
            }
        }
    }
    printf("%.5f %.5f %.6f %.6f\n", R, T0, x[0], x[1]);
}
