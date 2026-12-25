#include <cmath>
#include <vector>
#include <random>
#include <cstdio>
#include <cstdlib>
#include "dop.h"
static const double MR = atof(getenv("MR")), LR = atof(getenv("LR"));
const double g = 9.81, MA = 1. / 3 + MR, MB = MR * LR * LR / 3, MK = MR * LR / 2, GA = .5 + MR,
             GB = MR * LR / 2, PI = M_PI;
static double Gc[12];
static int NG = 0;
static double XM = 1e9; // clamp beyond the neck: the horizontal continuation lies outside the Hill region

// G(x)=sum Gc[k] x^(2k+1)
inline double G(double x) {
    x = fmax(-XM, fmin(XM, x));
    double r = 0;
    for (int k = NG - 1; k >= 0; k--)
        r = r * x * x + Gc[k];
    return r * x;
}

inline double dG(double x) {
    if (fabs(x) > XM)
        return 0;
    double r = 0;
    for (int k = NG - 1; k >= 0; k--)
        r = r * x * x + (2 * k + 1) * Gc[k];
    return r;
}

inline void vel(const double *y, double &u, double &v) {
    double c = MK * cos(y[0] - y[1]), D = MA * MB - c * c;
    u = (MB * y[2] - c * y[3]) / D;
    v = (MA * y[3] - c * y[2]) / D;
}

inline double Ham(const double *y) {
    double u, v;
    vel(y, u, v);
    return .5 * (u * y[2] + v * y[3]) - g * (GA * cos(y[0]) + GB * cos(y[1]));
}

// n=4 or 8 (with tangent vector)
inline void rhs(const double *y, double *d, int n) {
    double s0 = sin(y[0] - y[1]), c0 = cos(y[0] - y[1]), c = MK * c0, s = MK * s0, D = MA * MB - c * c;
    double u = (MB * y[2] - c * y[3]) / D, v = (MA * y[3] - c * y[2]) / D, sa = sin(y[0]), sb = sin(y[1]);
    d[0] = u;
    d[1] = v;
    d[2] = -s * u * v - GA * g * sa;
    d[3] = s * u * v - GB * g * sb;
    if (n == 8) {
        double w = y[4] - y[5], dc = -s * w, ds = c * w, dD = -2 * c * dc;
        double du = (MB * y[6] - c * y[7] - dc * y[3] - u * dD) / D,
               dv = (MA * y[7] - c * y[6] - dc * y[2] - v * dD) / D;
        double q = ds * u * v + s * (du * v + u * dv);
        d[4] = du;
        d[5] = dv;
        d[6] = -q - GA * g * cos(y[0]) * y[4];
        d[7] = q - GB * g * cos(y[1]) * y[5];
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

inline double sec(const double *y) {
    return y[1] - PI - G(y[0]);
} // zero mod 2pi on necks

// integrate to next neck crossing. returns dir(+1/-1), T; state left exactly on the section. tmax guards
inline int next_cross(Int &I, double tmax, double &T) {
    double t0 = I.t, yn[8], H;
    I.h = .03;
    bool first = true;
    double s0 = sec(I.y) / (2 * PI);
    long c0 = lround(s0);
    { // leave section: determine side from velocity
        double u, v;
        vel(I.y, u, v);
        double sd = v - dG(I.y[0]) * u;
        s0 = c0 + (sd > 0 ? 1e-9 : -1e-9);
    }
    long cell = (long)floor(s0);
    while (I.t - t0 < tmax) {
        I.step(yn, H);
        double s1 = sec(yn) / (2 * PI);
        long c1 = (long)floor(s1);
        if (first) {
            if (fabs(s1 - c0) < 1e-9) {
                I.accept(yn, H);
                continue;
            }
            first = false;
        }
        if (c1 != cell) {
            int dir = c1 > cell ? 1 : -1;
            double tgt = 2 * PI * (dir > 0 ? c1 : cell);
            // Newton on step length
            double h = H, hs = I.h;
            double sa = sec(I.y) - tgt, sb = sec(yn) - tgt;
            double lo = 0, hi = H;
            h = H * sa / (sa - sb);
            for (int it = 0; it < 40; it++) {
                I.trial(h, yn);
                double q = sec(yn) - tgt;
                if (fabs(q) < 1e-14)
                    break;
                if ((q > 0) == (dir > 0))
                    hi = h;
                else
                    lo = h;
                double u, v;
                vel(yn, u, v);
                double nh = h - q / (v - dG(yn[0]) * u);
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                if (fabs(nh - h) < 1e-16)
                    break;
                h = nh;
            }
            I.accept(yn, h);
            I.h = hs;
            T = I.t - t0;
            return dir;
        }
        I.accept(yn, H);
    }
    T = I.t - t0;
    return 0;
}

// lift (x,ptilde) on disc to state with energy E at neck theta2=pi, direction +. false if outside
inline bool lift(double x, double P, double E, double *y) {
    double gp = dG(x), b = PI + G(x), c = MK * cos(x - b), D = MA * MB - c * c,
           K = E + g * (GA * cos(x) + GB * cos(b));
    if (K <= 0)
        return false;
    // p1=P-gp q ; (B p1^2-2c p1 q+A q^2)=2DK
    double a2 = MB * gp * gp + 2 * c * gp + MA, a1 = -2 * (MB * gp + c) * P, a0 = MB * P * P - 2 * D * K,
           d = a1 * a1 - 4 * a2 * a0;
    if (d <= 0)
        return false;
    double q = (-a1 + sqrt(d)) / (2 * a2);
    y[0] = x;
    y[1] = b;
    y[2] = P - gp * q;
    y[3] = q;
    double u, v;
    vel(y, u, v);
    if (v - gp * u <= 0) {
        q = (-a1 - sqrt(d)) / (2 * a2);
        y[2] = P - gp * q;
        y[3] = q;
        vel(y, u, v);
        if (v - gp * u <= 0)
            return false;
    }
    return true;
}

// reduce state to disc coords with symmetry; also tangent. dir=-1 -> theta->-theta
inline void reduce(double *y, int dir, int n) {
    if (dir < 0)
        for (int i = 0; i < n; i++)
            y[i] = -y[i];
    double k = floor(y[1] / (2 * PI));
    y[1] -= 2 * PI * k;
}
