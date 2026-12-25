#include <cmath>
#include <vector>
#include <random>
#include <cstdio>
#include <cstdlib>
#include "dop.h"
const double g = 9.81, MA = 4. / 3, MB = 1. / 3, MK = .5, PI = M_PI;
static double KS = 4;

// spring pendulum, m=l=g=1. y=(x,theta,px,pth) + tangent
inline void rhs(const double *y, double *d, int n) {
    double r = 1 + y[0], c = cos(y[1]), s = sin(y[1]), r2 = r * r, L = y[3];
    d[0] = y[2];
    d[1] = L / r2;
    d[2] = L * L / (r2 * r) + c - KS * y[0];
    d[3] = -r * s;
    if (n == 8) {
        d[4] = y[6];
        d[5] = y[7] / r2 - 2 * L * y[4] / (r2 * r);
        d[6] = 2 * L * y[7] / (r2 * r) - 3 * L * L * y[4] / (r2 * r2) - s * y[5] - KS * y[4];
        d[7] = -y[4] * s - r * c * y[5];
    }
}

inline double Ham(const double *y) {
    double r = 1 + y[0];
    return .5 * (y[2] * y[2] + y[3] * y[3] / (r * r)) - r * cos(y[1]) + .5 * KS * y[0] * y[0];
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
