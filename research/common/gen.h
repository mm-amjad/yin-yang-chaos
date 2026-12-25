#include <cmath>
#include <vector>
#include <random>
#include <cstdio>
#include <cstdlib>
#include "dop.h"
const double PI = M_PI;
static double MA, MB, MK, g1, g2;

inline void setp(double m, double l) {
    const double g = 9.81;
    MA = 1. / 3 + m;
    MB = m * l * l / 3;
    MK = m * l / 2;
    g1 = (.5 + m) * g;
    g2 = m * l / 2 * g;
}

// n=4 or 8 (with tangent vector)
inline void rhs(const double *y, double *d, int n) {
    double s0 = sin(y[0] - y[1]), c0 = cos(y[0] - y[1]), c = MK * c0, s = MK * s0, D = MA * MB - c * c;
    double u = (MB * y[2] - c * y[3]) / D, v = (MA * y[3] - c * y[2]) / D, sa = sin(y[0]), sb = sin(y[1]);
    d[0] = u;
    d[1] = v;
    d[2] = -s * u * v - g1 * sa;
    d[3] = s * u * v - g2 * sb;
    if (n == 8) {
        double w = y[4] - y[5], dc = -s * w, ds = c * w, dD = -2 * c * dc;
        double du = (MB * y[6] - c * y[7] - dc * y[3] - u * dD) / D,
               dv = (MA * y[7] - c * y[6] - dc * y[2] - v * dD) / D;
        double q = ds * u * v + s * (du * v + u * dv);
        d[4] = du;
        d[5] = dv;
        d[6] = -q - g1 * cos(y[0]) * y[4];
        d[7] = q - g2 * cos(y[1]) * y[5];
    }
}

struct Int {
    int n;
    double tol;
    double y[8], k[13][8], h = .05, t = 0;

    void init(const double *y0) {
        for (int i = 0; i < n; i++)
            y[i] = y0[i];
        rhs(y, k[0], n);
    }

    // trial step of size H from y -> yn ; returns err norm
    double trial(double H, double *yn) {
        double z[8];
        for (int s = 1; s < 12; s++) {
            for (int i = 0; i < n; i++) {
                double a = 0;
                for (int j = 0; j < s; j++)
                    a += RA[s][j] * k[j][i];
                z[i] = y[i] + H * a;
            }
            rhs(z, k[s], n);
        }
        for (int i = 0; i < n; i++) {
            double a = 0;
            for (int j = 0; j < 12; j++)
                a += RB[j] * k[j][i];
            yn[i] = y[i] + H * a;
        }
        rhs(yn, k[12], n);
        double e5 = 0, e3 = 0;
        for (int i = 0; i < 4; i++) {
            double a = 0, b = 0;
            for (int j = 0; j < 13; j++) {
                a += E5[j] * k[j][i];
                b += E3[j] * k[j][i];
            }
            double sc = tol * (1 + fmax(fabs(y[i]), fabs(yn[i])) * (i > 1));
            a /= sc;
            b /= sc;
            e5 += a * a;
            e3 += b * b;
        }
        if (e5 == 0)
            return 0;
        return fabs(H) * e5 / sqrt((e5 + .01 * e3) * 4);
    }

    void step(double *yn, double &H) {
        for (;;) {
            H = h;
            double e = trial(H, yn);
            double fac = e == 0 ? 5 : fmin(5, fmax(.2, .9 * pow(e, -.125)));
            if (e <= 1) {
                h *= fac;
                if (fabs(h) > .12)
                    h = copysign(.12, h);
                return;
            }
            h *= fac;
        }
    }

    void accept(const double *yn, double H) {
        for (int i = 0; i < n; i++) {
            y[i] = yn[i];
            k[0][i] = k[12][i];
        }
        t += H;
    }
};
