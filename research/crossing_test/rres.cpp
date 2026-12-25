#include "sec.h"

// rres m l s : all orbits through the origin that return to it at the first downward crossing (R2-symmetric, section period 1)
bool half(double w, double &f, double *mk = 0, double *T = 0) {
    double k = sqrt(2 * (E + g1 + g2)), D = sqrt(MA * MB - MK * MK), q = sqrt(MA);
    double y[4] = {0, 0, q * k * cos(w), MK / q * k * cos(w) + D / q * k * sin(w)};
    double u, v;
    vel(y, u, v);
    if (v <= 0)
        return false;
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    I.init(y);
    I.h = .02;
    double yn[8], H;
    while (I.t < 20) {
        I.step(yn, H);
        if (yn[1] > PI || yn[1] < -PI)
            return false;
        if (mk) {
            vel(yn, u, v);
            *mk = fmin(*mk, .5 * (u * yn[2] + v * yn[3]));
        }
        double a = I.y[1], b = yn[1];
        if (I.t > 0 && a > 0 && b <= 0) {
            double lo = 0, hi = H, h = H * a / (a - b);
            for (int it = 0; it < 60; it++) {
                I.trial(h, yn);
                double z = yn[1];
                if (fabs(z) < 1e-15)
                    break;
                if (z > 0)
                    lo = h;
                else
                    hi = h;
                double d[8];
                rhs(yn, d, 4);
                double nh = h - z / d[1];
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                if (fabs(nh - h) < 1e-17)
                    break;
                h = nh;
            }
            f = yn[0];
            if (T)
                *T = 2 * (I.t + h);
            return true;
        }
        I.accept(yn, H);
    }
    return false;
}

bool toPi(Int &I, double tm) {
    double yn[8], H;
    while (I.t < tm) {
        I.step(yn, H);
        if (yn[1] < -PI)
            return false;
        double a = I.y[1] - PI, b = yn[1] - PI;
        if (a < 0 && b >= 0) {
            double lo = 0, hi = H, h = H * a / (a - b);
            for (int i = 0; i < 60; i++) {
                I.trial(h, yn);
                double q = yn[1] - PI;
                if (fabs(q) < 1e-14)
                    break;
                if (q < 0)
                    lo = h;
                else
                    hi = h;
                double d[8];
                rhs(yn, d, 4);
                double nh = h - q / d[1];
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                if (fabs(nh - h) < 1e-16)
                    break;
                h = nh;
            }
            I.accept(yn, h);
            return true;
        }
        I.accept(yn, H);
    }
    return false;
}

void st(double w, double *y) {
    double k = sqrt(2 * (E + g1 + g2)), D = sqrt(MA * MB - MK * MK), q = sqrt(MA);
    y[0] = y[1] = 0;
    y[2] = q * k * cos(w);
    y[3] = MK / q * k * cos(w) + D / q * k * sin(w);
}

bool rh(double w, double &v, double &t) {
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    double y[4];
    st(w, y);
    I.init(y);
    I.h = .01;
    if (!toPi(I, 8))
        return false;
    v = I.y[0];
    t = I.t;
    return true;
}

double res(const double *y0, double T) {
    double tr = 0;
    for (int j = 0; j < 4; j++) {
        Int I;
        I.n = 8;
        I.tol = 1e-11;
        double y[8];
        for (int k = 0; k < 4; k++) {
            y[k] = y0[k];
            y[4 + k] = k == j;
        }
        I.init(y);
        double yn[8], H;
        while (1) {
            if (I.t + I.h >= T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.step(yn, H);
            if (I.t + H > T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.accept(yn, H);
        }
        tr += I.y[4 + j];
    }
    return (4 - tr) / 4;
}

bool rot(double &rR, double &rT) {
    bool ok = false;
    double pv = 0, pw = 0;
    rT = 1e9;
    for (int i = 0; i <= 800; i++) {
        double w = .9 + 1.9 * i / 800, v, t;
        bool k = rh(w, v, t);
        if (k && ok && v * pv < 0 && fabs(v - pv) < .8) {
            double lo = pw, hi = w, x, vv, tt;
            for (int q = 0; q < 48; q++) {
                x = .5 * (lo + hi);
                if (!rh(x, vv, tt))
                    break;
                if ((vv > 0) == (pv > 0))
                    lo = x;
                else
                    hi = x;
            }
            x = .5 * (lo + hi);
            if (rh(x, vv, tt) && fabs(vv) < 1e-6 && 2 * tt < rT) {
                double y[4];
                st(x, y);
                rT = 2 * tt;
                rR = res(y, rT);
            }
        }
        ok = k;
        if (k) {
            pv = v;
            pw = w;
        }
    }
    return rT < 1e8;
}

// full l nm ns part nparts : m l s E  r-residue  number of in-phase brake orbits, number elliptic, residue of the one with smallest |R|
int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]);
    setp(m, l);
    E = -(g1 - g2) * (1 - 2 * s);
    double R = NAN, T = 0;
    bool k = rot(R, T);
    printf("%g %g %g %.4f %.4f\n", m, l, s, k ? R : NAN, k ? T : 0.);
}
