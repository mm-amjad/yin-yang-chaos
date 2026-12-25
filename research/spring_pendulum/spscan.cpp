// spscan k E0 E1 energies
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

int main(int c, char **a) {
    KS = atof(a[1]);
    double E0 = atof(a[2]), E1 = atof(a[3]);
    int nE = atoi(a[4]);
    for (int e = 0; e < nE; e++) {
        E = E0 + (E1 - E0) * (e + .5) / nE;
        double d = sqrt(1 + 2 * KS * (1 + E)), x0 = fmax(-.97, (1 - d) / KS + 1e-9), x1 = (1 + d) / KS - 1e-9;
        std::vector<double> g;
        const int n = 500;
        for (int i = 0; i <= n; i++)
            g.push_back(x0 + (x1 - x0) * i / n);
        std::vector<double> ex;
        R1 u, v;
        for (int i = 0; i < n; i++) {
            if (!F(g[i], 0, u) || !F(g[i + 1], 0, v))
                continue;
            if (u.w != v.w) {
                double l = g[i], h = g[i + 1];
                int wl = u.w;
                for (int k = 0; k < 48; k++) {
                    double m = .5 * (l + h);
                    F(m, 0, v);
                    if (v.w == wl)
                        l = m;
                    else
                        h = m;
                }
                double s = .5 * (l + h);
                for (double q = -1.5; q > -8; q -= .03)
                    for (int z = -1; z <= 1; z += 2) {
                        double t = s + z * pow(10, q);
                        if (t > x0 && t < x1)
                            ex.push_back(t);
                    }
            }
        }
        g.insert(g.end(), ex.begin(), ex.end());
        std::sort(g.begin(), g.end());
        std::vector<R1> f(g.size());
        std::vector<char> ok(g.size());
        for (size_t i = 0; i < g.size(); i++)
            ok[i] = F(g[i], 0, f[i]);
        for (size_t i = 0; i + 1 < g.size(); i++)
            if (ok[i] && ok[i + 1] && f[i].w == f[i + 1].w && f[i].p * f[i + 1].p < 0 &&
                fabs(f[i].T - f[i + 1].T) < .5) {
                double l = g[i], h = g[i + 1], pl = f[i].p;
                for (int k = 0; k < 60 && h - l > 1e-16; k++) {
                    double m = .5 * (l + h);
                    if (!F(m, 0, u))
                        break;
                    if ((u.p > 0) == (pl > 0))
                        l = m;
                    else
                        h = m;
                }
                double x = .5 * (l + h);
                if (!F(x, 0, u) || fabs(u.p) > 1e-4)
                    continue;
                if (!F(u.x, u.p, v))
                    continue;
                double R = (2 - tr2(x)) / 4;
                printf("%.8f %.12f %d %.5f %.6e %.9f\n", E, x, u.w, u.T, R, u.x);
                continue;
                double best = 0, bd = 0;
                for (double q = -0.5; q > -12; q -= .08) {
                    double A = area(x, pow(10, q), u, v);
                    if (A > 0) {
                        best = A;
                        bd = q;
                        break;
                    }
                }
                printf("%.6f %.9f %d %.4f %.4f %.5f %.4e %.1f %.6f\n", E, x, u.w, u.T, v.T, R, best, bd, u.x);
                fflush(stdout);
            }
    }
}
