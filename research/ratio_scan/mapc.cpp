#include "gen.h"
// mapc w t l nm ns : residues of the brake orbit e and the rotating orbit r on a grid of nm masses and ns energies (w t: the two numbers in seed).
// mapc w t l 0 0 m s : one point. Prints m l s E, R and T of r, R and T of e, closing error of e
double E;

// integrate to event ev(y)=y[idx]-tgt crossing (|tgt| for two-sided on theta2). returns false if t>tm
bool to(Int &I, int idx, double tgt, double tm) {
    double yn[8], H;
    while (I.t < tm) {
        I.step(yn, H);
        double a = I.y[idx] - tgt, b = yn[idx] - tgt;
        if (idx == 1 && yn[1] < -PI)
            return false;
        if (a * b < 0 || b == 0) {
            double lo = 0, hi = H, h = H * a / (a - b);
            for (int i = 0; i < 60; i++) {
                I.trial(h, yn);
                double q = yn[idx] - tgt;
                if (fabs(q) < 1e-14)
                    break;
                if ((q > 0) == (a > 0))
                    lo = h;
                else
                    hi = h;
                double d[8];
                rhs(yn, d, 4);
                double nh = h - q / d[idx];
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
            double sv = I.h;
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
            (void)sv;
        }
        tr += I.y[4 + j];
    }
    return (4 - tr) / 4;
}

bool zv(double b, double &a) {
    double x = (-E - g2 * cos(b)) / g1;
    if (fabs(x) >= 1)
        return false;
    a = acos(x);
    return true;
}

bool sh(double b, double &v, double &t) {
    double a;
    if (!zv(b, a))
        return false;
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    double y[4] = {a, b, 0, 0};
    I.init(y);
    I.h = .01;
    if (!to(I, 0, 0, 30))
        return false;
    v = I.y[1];
    t = I.t;
    return true;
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
    if (!to(I, 1, PI, 8))
        return false;
    v = I.y[0];
    t = I.t;
    return true;
}

// e as a zero (w,t) of (th1dot,th2dot) at time t from the origin: quarter period t
void vat(double w, double t, double &u, double &v) {
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    double y[4], yn[8], H;
    st(w, y);
    I.init(y);
    I.h = .02;
    while (1) {
        if (I.t + I.h >= t) {
            I.trial(t - I.t, yn);
            break;
        }
        I.step(yn, H);
        if (I.t + H > t) {
            I.trial(t - I.t, yn);
            break;
        }
        I.accept(yn, H);
    }
    double d[8];
    rhs(yn, d, 4);
    u = d[0];
    v = d[1];
}

bool newt(double &w, double &t) {
    for (int i = 0; i < 15; i++) {
        double u, v, a, b, c, d;
        vat(w, t, u, v);
        double h = 1e-6;
        vat(w + h, t, a, b);
        vat(w, t + h, c, d);
        a = (a - u) / h;
        b = (b - v) / h;
        c = (c - u) / h;
        d = (d - v) / h;
        double D = a * d - b * c;
        if (fabs(D) < 1e-9)
            return false;
        double dw = -(u * d - v * c) / D, dt = -(a * v - b * u) / D;
        double q = fmax(fabs(dw), fabs(dt) / 2);
        if (q > .05) {
            dw *= .05 / q;
            dt *= .05 / q;
        }
        w += dw;
        t += dt;
        if (t < .1 || t > 5)
            return false;
        if (fabs(dw) + fabs(dt) < 1e-10)
            return true;
    }
    return false;
}

double clos(double w, double T) {
    double y[4], yn[8], H, z = 0;
    st(w, y);
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    I.init(y);
    while (1) {
        if (I.t + I.h >= T) {
            I.trial(T - I.t, yn);
            break;
        }
        I.step(yn, H);
        if (I.t + H > T) {
            I.trial(T - I.t, yn);
            break;
        }
        I.accept(yn, H);
    }
    for (int k = 0; k < 4; k++)
        z = fmax(z, fabs(yn[k] - y[k]));
    return z;
}

double M_, L_, S_;

void par(double m, double l, double s) {
    M_ = m;
    L_ = l;
    S_ = s;
    setp(m, l);
    E = -(g1 - g2) * (1 - 2 * s);
}

// continue (w,t) from current parameters to target with adaptive steps (log m, log l, s)
bool go(double m, double l, double s, double &w, double &t) {
    double m0 = M_, l0 = L_, s0 = S_, x = 0, h = .1;
    double pw = w, pt = t, px = 0;
    while (x < 1) {
        double nx = fmin(1, x + h);
        par(m0 * pow(m / m0, nx), l0 * pow(l / l0, nx), s0 + (s - s0) * nx);
        double a = w, b = t;
        if (x > px) {
            a += (w - pw) * (nx - x) / (x - px);
            b += (t - pt) * (nx - x) / (x - px);
        }
        double ga = a, gb = b;
        if (newt(a, b) && fabs(a - ga) < .03 && fabs(b - gb) < .05) {
            pw = w;
            pt = t;
            px = x;
            w = a;
            t = b;
            x = nx;
            h *= 1.5;
        } else {
            h /= 2;
            if (h < 1e-5) {
                par(m0 * pow(m / m0, x), l0 * pow(l / l0, x), s0 + (s - s0) * x);
                return false;
            }
        }
    }
    return true;
}

bool rot(double &rR, double &rT) {
    bool ok = false;
    double pv = 0, pw = 0;
    rT = 1e9;
    for (int i = 0; i <= 120; i++) {
        double w = 1.2 + 1.4 * i / 120, v, t;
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

int main(int c, char **a) { // base: seed w from argv
    double bw = atof(a[1]), bt = atof(a[2]);
    par(1, 1, .3217);
    if (!newt(bw, bt)) {
        puts("seed fail");
        return 1;
    }
    double L = atof(a[3]);
    int nm = atoi(a[4]), ns = atoi(a[5]);
    auto out = [&](double w, double t, bool ok) {
        double y[4], R = NAN, cl = NAN, rR = NAN, rT = NAN;
        if (ok) {
            st(w, y);
            R = res(y, 4 * t);
            cl = clos(w, 4 * t);
        }
        if (!rot(rR, rT)) {
            rR = NAN;
        }
        printf("%.5f %.4f %.5f %.4f %.5f %.4f %.5f %.4f %.1e\n", M_, L_, S_, E, rR, rT, R, 4 * t, cl);
    };
    if (nm == 0) {
        double w = bw, t = bt;
        bool ok = go(atof(a[6]), L, atof(a[7]), w, t);
        out(w, t, ok);
        return 0;
    }
    double w = bw, t = bt;
    if (!go(1, L, .5, w, t)) {
        puts("l fail");
        return 1;
    }
    for (int d = -1; d <= 1; d += 2) {
        double cw = w, ct = t;
        par(1, L, .5);
        for (int j = 0; j < nm; j++) {
            int im = d < 0 ? nm / 2 - 1 - j : nm / 2 + j;
            if (im < 0 || im >= nm)
                break;
            double m = pow(10, -1 + 2. * (im + .5) / nm);
            if (m * L / 2 >= .5 + m)
                continue;
            bool ok = go(m, L, .5, cw, ct);
            if (!ok) {
                fprintf(stderr, "lost m %g l %g\n", m, L);
                break;
            }
            for (int e = -1; e <= 1; e += 2) {
                double sw = cw, sq = ct;
                par(m, L, .5);
                bool o = true;
                for (int k = 0; k < ns / 2; k++) {
                    double s = .5 + e * (k + .5) / ns;
                    if (o)
                        o = go(m, L, s, sw, sq);
                    par(m, L, s);
                    out(sw, sq, o);
                }
            }
            par(m, L, .5);
        }
    }
}
