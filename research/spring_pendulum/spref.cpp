// spref k < pairs
#include "spr.h"
#include <array>
#include <algorithm>

// spr k E N M seed: islands of the reduced return map on theta=0, p_theta>0
int ret(Int &I, double &T, int n) {
    double yn[8], H, t0 = I.t;
    int sg = I.y[3] > 0 ? 1 : -1;
    double hi = 2 * PI;
    I.h = .05; // starts at theta=0, reflected so p_th>0
    I.step(yn, H);
    I.accept(yn, H);
    while (1) {
        I.step(yn, H);
        int w = 0;
        if (yn[1] >= hi)
            w = 1;
        else if (yn[1] <= 0)
            w = -1;
        if (w) {
            double tg = w > 0 ? hi : 0, a = 0, b = H, h = H;
            for (int i = 0; i < 60; i++) {
                I.trial(h, yn);
                double q = (yn[1] - tg) * w;
                if (fabs(q) < 1e-13)
                    break;
                if (q > 0)
                    b = h;
                else
                    a = h;
                double r = 1 + yn[0], v = yn[3] / (r * r);
                double nh = h - (yn[1] - tg) / v;
                if (!(nh > a && nh < b))
                    nh = .5 * (a + b);
                h = nh;
            }
            I.accept(yn, h);
            T = I.t - t0;
            return w;
        }
        I.accept(yn, H);
    }
}

double E;

struct R1 {
    double x, p, T;
    int w;
};

bool lift(double x, double p, double *y) {
    double K = E + 1 + x - .5 * KS * x * x - .5 * p * p;
    if (K <= 0 || x <= -.98)
        return false;
    y[0] = x;
    y[1] = 0;
    y[2] = p;
    y[3] = (1 + x) * sqrt(2 * K);
    return true;
}

bool F(double x, double p, R1 &o) {
    double y[8];
    if (!lift(x, p, y))
        return false;
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    I.init(y);
    o.w = ret(I, o.T, 4);
    o.x = I.y[0];
    o.p = I.y[2];
    return true;
}

double resid(double x) {
    double tr = 0;
    for (int j = 0; j < 4; j++) {
        double y[8];
        lift(x, 0, y);
        for (int k = 0; k < 4; k++)
            y[4 + k] = k == j;
        for (int m = 0; m < 2; m++) {
            Int I;
            I.n = 8;
            I.tol = 1e-12;
            I.init(y);
            double T;
            int w = ret(I, T, 8);
            for (int k = 0; k < 8; k++)
                y[k] = I.y[k];
            y[1] = 0;
            if (w < 0) {
                y[3] = -y[3];
                y[5] = -y[5];
                y[7] = -y[7];
            }
            if (m == 0) {
                R1 q;
                lift(y[0], 0, y + 0);
            }
        }
        tr += 0;
        // full 4D return at section crossing differs from monodromy by a time shift along the flow, which does not change the trace on the quotient; use section 2x2 instead
    }
    return tr;
}

double tr2(double x) { // trace of D(F^2) on the section (x,px), tangent projected along the flow
    double M[2][2];
    for (int j = 0; j < 2; j++) {
        double y[8];
        lift(x, 0, y);
        double r = 1 + x, L = y[3];
        // tangent on H=E, theta=0: dL from dH=0
        double dx = j == 0, dp = j == 1;
        double Hx = -L * L / (r * r * r) - 1 + KS * x, HL = L / (r * r), Hp = 0;
        y[4] = dx;
        y[5] = 0;
        y[6] = dp;
        y[7] = -(Hx * dx + Hp * dp) / HL;
        for (int m = 0; m < 2; m++) {
            Int I;
            I.n = 8;
            I.tol = 1e-12;
            I.init(y);
            double T;
            int w = ret(I, T, 8);
            double d[8];
            rhs(I.y, d, 4);
            double a = I.y[5] / d[1];
            for (int k = 0; k < 8; k++)
                y[k] = I.y[k];
            for (int k = 0; k < 4; k++)
                y[4 + k] -= a * d[k];
            y[1] = 0;
            if (w < 0) {
                y[3] = -y[3];
                y[5] = -y[5];
                y[7] = -y[7];
            }
        }
        M[0][j] = y[4];
        M[1][j] = y[6];
    }
    return M[0][0] + M[1][1];
}

double area(double x, double d, const R1 &a, const R1 &b) { // orbit from x+d; 0 if leaves
    std::vector<double> X, P;
    double u = x + d, p = 0;
    R1 o;
    for (int n = 0; n < 800; n++) {
        if (!F(u, p, o) || o.w != a.w || fabs(o.T - a.T) > .7)
            return 0;
        if (!F(o.x, o.p, o) || o.w != b.w || fabs(o.T - b.T) > .7)
            return 0;
        u = o.x;
        p = o.p;
        X.push_back(u - x);
        P.push_back(p);
        if (n == 200 || n == 1000) {
        }
    }
    double sx = 0, sp = 0, xp = 0;
    size_t m = X.size();
    for (size_t i = 0; i < m; i++) {
        sx += X[i] * X[i];
        sp += P[i] * P[i];
        xp += X[i] * P[i];
    }
    double c = xp / sx, q = sqrt(fmax(sp / sx - c * c, 1e-300));
    std::vector<std::array<double, 3>> v;
    for (size_t i = 0; i < m; i++) {
        double w = (P[i] - c * X[i]) / q;
        v.push_back({atan2(w, X[i]), X[i], w});
    }
    std::sort(v.begin(), v.end());
    double A = 0;
    for (size_t j = 0; j < m; j++) {
        auto &s = v[j], &t = v[(j + 1) % m];
        A += .5 * (s[1] * t[2] - s[2] * t[1]);
    }
    return fabs(A) * q;
}

// refine: stdin lines E0 x0 E1 x1 w : bisect in E for residue target, then island area
bool root(double xg, double h, int w, double &x, R1 &u, R1 &v) {
    for (double s = h / 64; s <= h * 4; s *= 2) {
        R1 a, b;
        double l = xg - s, r = xg + s;
        if (!F(l, 0, a) || !F(r, 0, b) || a.w != w || b.w != w)
            continue;
        if (a.p * b.p > 0)
            continue;
        double pl = a.p;
        for (int k = 0; k < 60 && r - l > 2e-16; k++) {
            double m = .5 * (l + r);
            if (!F(m, 0, u))
                return false;
            if ((u.p > 0) == (pl > 0))
                l = m;
            else
                r = m;
        }
        x = .5 * (l + r);
        if (!F(x, 0, u) || fabs(u.p) > 1e-3)
            return false;
        return F(u.x, 0, v);
    }
    return false;
}

int main(int c, char **a) {
    KS = atof(a[1]);
    double A0, x0, A1, x1;
    int w;
    while (scanf("%lf%lf%lf%lf%d", &A0, &x0, &A1, &x1, &w) == 5) {
        R1 u, v;
        double h = fabs(x1 - x0) + 1e-13, x, ra, rb;
        E = A0;
        if (!root(x0, h, w, x, u, v))
            continue;
        ra = (2 - tr2(x)) / 4;
        double xa = x;
        E = A1;
        if (!root(x1, h, w, x, u, v))
            continue;
        rb = (2 - tr2(x)) / 4;
        double xb = x;
        double lo = A0, hi = A1;
        for (double tg : {.15, .4, .6}) {
            double l = lo, r = hi, xl = xa, xr = xb, fl = ra - tg, R = 0;
            if (fl * (rb - tg) > 0)
                continue;
            bool ok = true;
            for (int k = 0; k < 50; k++) {
                E = .5 * (l + r);
                if (!root(.5 * (xl + xr), fabs(xl - xr) + 1e-14, w, x, u, v)) {
                    ok = false;
                    break;
                }
                R = (2 - tr2(x)) / 4;
                if (fabs(R - tg) < .02)
                    break;
                if ((R - tg) * fl > 0) {
                    l = E;
                    xl = x;
                } else {
                    r = E;
                    xr = x;
                }
            }
            if (!ok || fabs(R - tg) > .1)
                continue;
            double best = 0, bd = 0;
            for (double q = -0.5; q > -13; q -= .08) {
                double z = area(x, pow(10, q), u, v);
                if (z > 0) {
                    best = z;
                    bd = q;
                    break;
                }
            }
            printf("%.9f %.12f %d %.4f %.4f %.5f %.4e %.1f %.6f\n", E, x, w, u.T, v.T, R, best, bd, u.x);
            fflush(stdout);
        }
    }
}
