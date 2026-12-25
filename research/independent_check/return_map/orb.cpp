// orb E 0|1 : brake orbits through (0,0) or (0,pi), by shooting from the boundary of the Hill region
#include "tay.h"
double EPS = 1e-18;

// from rest at (a0,b0) integrate to a=0 crossing; return b-bstar, fill samples
double shoot(double a0, double b0, double *tq, std::vector<std::array<double, 2>> *sm) {
    double y[4] = {a0, b0, 0, 0}, t = 0;
    Jet<double> J;
    for (int k = 0; k < 100000; k++) {
        jet(y, J);
        double h = J.h;
        double a1 = ev(J.a, h);
        bool end = a1 * y[0] <= 0;
        if (end) {
            double lo = 0, hi = h;
            for (int i = 0; i < 100; i++) {
                double m = (lo + hi) / 2;
                if (ev(J.a, m) * y[0] > 0)
                    lo = m;
                else
                    hi = m;
            }
            h = lo;
        }
        if (sm)
            for (int i = 0; i < 40; i++) {
                double s = h * i / 40;
                sm->push_back({ev(J.a, s), ev(J.b, s)});
            }
        double z[4] = {ev(J.a, h), ev(J.b, h), ev(J.p, h), ev(J.q, h)};
        t += h;
        if (end) {
            *tq = t;
            return z[1];
        }
        for (int i = 0; i < 4; i++)
            y[i] = z[i];
        if (t > 20)
            return 1e9;
    }
    return 1e9;
}

int main(int c, char **v) {
    double E = atof(v[1]), bs = atof(v[2]) * M_PI;
    double pb = 0, pf = 0, tq;
    int N = 4000;
    for (int i = 1; i < N;
         i++) { // boundary param by b0 (offset d from bs), a0>0 : cos a0=-(E+.5 g cos b)/(1.5 g)
        double d = -3.1 + 6.2 * i / N;
        auto A = [&](double d) {
            double x = -(E + .5 * g0 * cos(bs + d)) / (1.5 * g0);
            return fabs(x) < 1 ? acos(x) : -1;
        };
        double a0 = A(d);
        if (a0 <= 0) {
            pb = 0;
            continue;
        }
        double f = shoot(a0, bs + d, &tq, 0) - bs;
        if (pb && pf * f < 0 && fabs(f) < 1 && fabs(pf) < 1) {
            double lo = pb, hi = d, fl = pf;
            for (int k = 0; k < 70; k++) {
                double m = (lo + hi) / 2, fm = shoot(A(m), bs + m, &tq, 0) - bs;
                if (fl * fm <= 0)
                    hi = m;
                else
                    lo = m, fl = fm;
            }
            std::vector<std::array<double, 2>> s;
            shoot(A(lo), bs + lo, &tq, &s);
            bool mono = true;
            for (size_t k = 1; k < s.size(); k++)
                if (s[k][0] >= s[k - 1][0])
                    mono = false;
            // residue via duals over full period
            Du<4> y[4] = {Du<4>(A(lo)), Du<4>(bs + lo), Du<4>(0.), Du<4>(0.)};
            for (int k = 0; k < 4; k++)
                y[k].d[k] = 1;
            double T = 4 * tq, t = 0;
            Jet<Du<4>> J;
            while (t < T - 1e-13) {
                jet(y, J);
                double h = std::min(J.h, T - t);
                Du<4> z[4] = {ev(J.a, h), ev(J.b, h), ev(J.p, h), ev(J.q, h)};
                for (int k = 0; k < 4; k++)
                    y[k] = z[k];
                t += h;
            }
            double tr = 0;
            for (int k = 0; k < 4; k++)
                tr += y[k].d[k];
            printf("%.10f %.15g %.15g %d %.10f %.8g", E, A(lo), lo, mono, T, (4 - tr) / 4);
            for (auto &z : s)
                printf(" %.15g %.15g", z[0], z[1] - bs);
            puts("");
        }
        pb = d;
        pf = f;
    }
}
