// Double pendulum of uniform rods (m1=l1=1, m2=m, l2=l), with two surfaces of section:
//  neck: theta2 = pi + G(theta1)  spans the hyperbolic brake orbit h
//  mid : theta2 = F(u), u = theta1 + kap*theta2, spans the in-well brake orbit e
#include <cmath>
#include <vector>
#include <random>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include "dop.h"
const double PI = M_PI;
static double MA, MB, MK, g1, g2, En, Sh, Vol, kap, Thh;

struct Tab {
    double XM;
    std::vector<double> v, s;

    double at(double x, bool der) const {
        double sg = x < 0 ? -1 : 1;
        x = fabs(x);
        int n = (int)v.size() - 1;
        if (x >= XM)
            return der ? 0 : sg * v[n];
        double h = XM / n;
        int i = (int)(x / h);
        if (i >= n)
            i = n - 1;
        double t = x / h - i, a = v[i], b = v[i + 1], p = s[i] * h, q = s[i + 1] * h,
               c2 = 3 * (b - a) - 2 * p - q, c3 = 2 * (a - b) + p + q;
        return der ? (p + t * (2 * c2 + 3 * t * c3)) / h : sg * (a + t * (p + t * (c2 + t * c3)));
    }
};

static Tab N, Es;

inline void load(const char *fn) {
    FILE *f = fopen(fn, "r");
    double m, l;
    int n;
    if (!f || fscanf(f, "%lf%lf%lf%lf%lf%lf%lf%lf%lf%d", &m, &l, &En, &N.XM, &Sh, &Vol, &Es.XM, &kap, &Thh,
                     &n) != 10)
        exit(1);
    const double g = 9.81;
    MA = 1. / 3 + m;
    MB = m * l * l / 3;
    MK = m * l / 2;
    g1 = (.5 + m) * g;
    g2 = m * l / 2 * g;
    for (int i = 0; i <= n; i++) {
        double a, b, c, d;
        if (fscanf(f, "%lf%lf%lf%lf", &a, &b, &c, &d) != 4)
            exit(1);
        N.v.push_back(a);
        N.s.push_back(b);
        Es.v.push_back(c);
        Es.s.push_back(d);
    }
    fclose(f);
}

inline double G(double x) {
    return N.at(x, false);
}

inline double dG(double x) {
    return N.at(x, true);
}

inline void vel(const double *y, double &u, double &v) {
    double c = MK * cos(y[0] - y[1]), D = MA * MB - c * c;
    u = (MB * y[2] - c * y[3]) / D;
    v = (MA * y[3] - c * y[2]) / D;
}

inline double Ham(const double *y) {
    double u, v;
    vel(y, u, v);
    return .5 * (u * y[2] + v * y[3]) - g1 * cos(y[0]) - g2 * cos(y[1]);
}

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
               dv = (MA * y[7] - c * y[6] - dc * y[2] - v * dD) / D, q = ds * u * v + s * (du * v + u * dv);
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

inline double neck(const double *y) {
    return y[1] - PI - G(y[0]);
}

inline double mid(const double *y) {
    return y[1] - Es.at(y[0] + kap * y[1], false);
} // valid with theta2 reduced to the well

inline double dneck(const double *y) {
    double u, v;
    vel(y, u, v);
    return v - dG(y[0]) * u;
}

inline double dmid(const double *y) {
    double u, v;
    vel(y, u, v);
    return v - Es.at(y[0] + kap * y[1], true) * (u + kap * v);
}

// advance to the next event. want: 1 neck only, 2 stop at mid crossings too. Returns +-1 (neck), +-2 (mid), 0 (timeout). nm counts mid crossings.
// requires theta2 in the well: -pi+G < theta2 < pi+G (neck starting points are put on the correct side by start())
struct Ev {
    Int I;
    int side;
    int nm;
    double T;

    void start(const double *y0, int n, double tol, int sd) {
        I.n = n;
        I.tol = tol;
        I.init(y0);
        I.t = 0;
        I.h = .02;
        side = sd;
        nm = 0;
        T = 0;
    }

    template <class F, class D> void refine(double *yn, double H, double tgt, F fn, D dn, bool up) {
        double hs = I.h, sa = fn(I.y) - tgt, sb = fn(yn) - tgt, lo = 0, hi = H,
               h = sa == sb ? H / 2 : H * sa / (sa - sb);
        if (!(h >= 0 && h <= H))
            h = H / 2;
        for (int it = 0; it < 60; it++) {
            I.trial(h, yn);
            double q = fn(yn) - tgt;
            if (fabs(q) < 1e-13)
                break;
            if ((q > 0) == up)
                hi = h;
            else
                lo = h;
            double nh = h - q / dn(yn);
            if (!(nh > lo && nh < hi))
                nh = .5 * (lo + hi);
            if (fabs(nh - h) < 1e-16)
                break;
            h = nh;
        }
        I.accept(yn, h);
        I.h = hs;
    }

    int next(int want, double tmax) {
        double t0 = I.t, yn[8], H;
        bool fresh = true;
        while (I.t - t0 < tmax) {
            I.step(yn, H);
            double up = neck(yn), dn = neck(yn) + 2 * PI;
            int ms = mid(yn) > 0 ? 1 : -1;
            bool cu = up > 0, cd = dn < 0; // left through the top or bottom neck
            if (fresh && (cu || cd) && H < 1e-3) {
            }
            if (cu || cd) {
                if (ms != side && ((cu && side < 0) || (cd && side > 0))) {
                    if (want == 2 && H > 1e-6) {
                        I.h = H / 2;
                        fresh = false;
                        continue;
                    }
                    nm++;
                    side = ms;
                }
                refine(yn, H, cu ? 0 : -2 * PI, neck, dneck, cu);
                T = I.t - t0;
                return cu ? 1 : -1;
            }
            if (ms != side) {
                if (want == 2) {
                    refine(yn, H, 0, mid, dmid, ms > 0);
                    side = ms;
                    nm++;
                    T = I.t - t0;
                    return 2 * ms;
                }
                side = ms;
                nm++;
            }
            I.accept(yn, H);
            fresh = false;
        }
        T = I.t - t0;
        return 0;
    }
};

// lift (x,P) on the neck to a state with energy En crossing upward; state is returned at the bottom neck (theta2 -> theta2-2pi)
inline bool lift(double x, double P, double *y) {
    double gp = dG(x), b = PI + G(x), c = MK * cos(x - b), D = MA * MB - c * c,
           K = En + g1 * cos(x) + g2 * cos(b);
    if (K <= 0)
        return false;
    double a2 = MB * gp * gp + 2 * c * gp + MA, a1 = -2 * (MB * gp + c) * P, a0 = MB * P * P - 2 * D * K,
           d = a1 * a1 - 4 * a2 * a0;
    if (d <= 0)
        return false;
    for (int sg = 1; sg >= -1; sg -= 2) {
        double q = (-a1 + sg * sqrt(d)) / (2 * a2);
        y[0] = x;
        y[1] = b - 2 * PI;
        y[2] = P - gp * q;
        y[3] = q;
        double u, v;
        vel(y, u, v);
        if (v - gp * u > 0)
            return true;
    }
    return false;
}

// lift (u,P) on the mid section, upward crossing. P=p1+F'(u)(p2-kap p1)
inline bool liftm(double uu, double P, double *y) {
    double fp = Es.at(uu, true), b = Es.at(uu, false), x = uu - kap * b, c = MK * cos(x - b),
           D = MA * MB - c * c, K = En + g1 * cos(x) + g2 * cos(b);
    if (K <= 0)
        return false;
    // p1=(P-fp q)/(1-kap fp)
    double w = 1 - kap * fp, A0 = P / w, B0 = -fp / w;
    double a2 = MB * B0 * B0 - 2 * c * B0 + MA, a1 = 2 * MB * A0 * B0 - 2 * c * A0,
           a0 = MB * A0 * A0 - 2 * D * K, d = a1 * a1 - 4 * a2 * a0;
    if (d <= 0)
        return false;
    for (int sg = 1; sg >= -1; sg -= 2) {
        double q = (-a1 + sg * sqrt(d)) / (2 * a2);
        y[0] = x;
        y[1] = b;
        y[2] = A0 + B0 * q;
        y[3] = q;
        if (dmid(y) > 0)
            return true;
    }
    return false;
}

// after a neck crossing: turn by the symmetry so that the orbit again enters upward at the bottom neck
inline void reenter(double *y, int dir, int n) {
    if (dir < 0)
        for (int i = 0; i < n; i++)
            y[i] = -y[i];
    y[1] -= 2 * PI;
}

inline double Pn(const double *y) {
    return y[2] + dG(y[0]) * y[3];
}

inline double Pm(const double *y) {
    return y[2] + Es.at(y[0] + kap * y[1], true) * (y[3] - kap * y[2]);
}

inline double pmax(bool m) {
    double r = 0, XM = m ? Es.XM : N.XM;
    for (int i = 0; i <= 400; i++) {
        double x = XM * (i / 200. - 1), y[4];
        for (double P = 0; P < 200; P += .02)
            if (m ? liftm(x, P, y) : lift(x, P, y))
                r = fmax(r, P);
    }
    return r * 1.02;
}
