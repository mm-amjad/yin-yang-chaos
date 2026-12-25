// dp2 case.tab mode ... : each mode below lists its own arguments
#include "dp2.h"
#include <omp.h>
#include <string>
using std::string;
static double tolr = 1e-10;

static void fixE(double *y) {
    double x = y[0], P = Pn(y), w[4];
    if (lift(x, P, w))
        for (int k = 0; k < 4; k++)
            y[k] = w[k];
} // remove slow energy drift

int main(int c, char **a) {
    load(a[1]);
    string m = a[2];
    auto A = [&](int i) { return atof(a[i]); };
    if (m == "orb") { // x P M : successive neck crossings (turned by symmetry): x P T dir nm
        double y[4];
        if (!lift(A(3), A(4), y))
            return 1;
        long M = atol(a[5]);
        Ev e;
        for (long i = 0; i < M; i++) {
            e.start(y, 4, 1e-11, -1);
            int d = e.next(1, 1e5);
            if (!d)
                break;
            memcpy(y, e.I.y, 32);
            reenter(y, d, 4);
            fixE(y);
            printf("%.8f %.8f %.5f %d %d\n", y[0], Pn(y), e.T, d, e.nm);
        }
    } else if (m == "grid" || m == "rand") { // grid: nx nP tmax ; rand: N seed tmax  -> x P T dir nm x' P'
        double Pmx = pmax(false);
        bool gr = m == "grid";
        long n1 = atol(a[3]), n2 = atol(a[4]);
        double tm = A(5);
        long NN = gr ? n1 * n2 : n1;
        std::vector<string> out(NN);
        std::vector<double> X(NN), PP(NN);
        std::mt19937_64 r(gr ? 1 : n2);
        std::uniform_real_distribution<double> U(-1, 1);
        for (long i = 0; i < NN; i++) {
            if (gr) {
                X[i] = N.XM * (2 * ((i % n1) + .5) / n1 - 1);
                PP[i] = Pmx * (2 * ((i / n1) + .5) / n2 - 1);
            } else {
                double y[4];
                do {
                    X[i] = N.XM * U(r);
                    PP[i] = Pmx * U(r);
                } while (!lift(X[i], PP[i], y));
            }
        }
#pragma omp parallel for schedule(dynamic, 64)
        for (long i = 0; i < NN; i++) {
            double y[4];
            if (!lift(X[i], PP[i], y))
                continue;
            Ev e;
            e.start(y, 4, tolr, -1);
            int d = e.next(1, tm);
            memcpy(y, e.I.y, 32);
            if (d)
                reenter(y, d, 4);
            char b[200];
            snprintf(b, 200, "%.7f %.7f %.6f %d %d %.7f %.7f\n", X[i], PP[i], e.T, d, e.nm, y[0], Pn(y));
            out[i] = b;
        }
        for (auto &s : out)
            fputs(s.c_str(), stdout);
    } else if (m == "ftle") { // N seed Ttot : uniform on the neck disc -> x P lam lam2ndhalf ncross upfrac dE
        double Pmx = pmax(false);
        long NN = atol(a[3]);
        double TM = A(5);
        std::mt19937_64 r(atoi(a[4]));
        std::uniform_real_distribution<double> U(-1, 1);
        std::vector<double> X(NN), PP(NN);
        for (long i = 0; i < NN; i++) {
            double y[4];
            do {
                X[i] = N.XM * U(r);
                PP[i] = Pmx * U(r);
            } while (!lift(X[i], PP[i], y));
        }
#pragma omp parallel for schedule(dynamic, 8)
        for (long i = 0; i < NN; i++) {
            double y[8];
            lift(X[i], PP[i], y);
            y[4] = .3;
            y[5] = -.5;
            y[6] = .7;
            y[7] = .4;
            Int I;
            I.n = 8;
            I.tol = 1e-9;
            I.init(y);
            double yn[8], H, L = 0, Lh = 0;
            long cell = -1, nc = 0, up = 0;
            bool h = false;
            while (I.t < TM) {
                I.step(yn, H);
                I.accept(yn, H);
                long q = (long)floor(neck(I.y) / (2 * PI));
                if (q != cell) {
                    nc++;
                    up += q > cell;
                    cell = q;
                }
                double s = 0;
                for (int k = 4; k < 8; k++)
                    s += I.y[k] * I.y[k];
                if (s > 1e8 || s < 1e-8) {
                    s = sqrt(s);
                    L += log(s);
                    for (int k = 4; k < 8; k++) {
                        I.y[k] /= s;
                        I.k[0][k] /= s;
                    }
                }
                if (!h && I.t > TM / 2) {
                    h = true;
                    double s = 0;
                    for (int k = 4; k < 8; k++)
                        s += I.y[k] * I.y[k];
                    Lh = L + .5 * log(s);
                }
            }
            double s = 0;
            for (int k = 4; k < 8; k++)
                s += I.y[k] * I.y[k];
            L += .5 * log(s);
#pragma omp critical
            printf("%.8f %.8f %.6f %.6f %ld %ld %.1e\n", X[i], PP[i], L / TM, (L - Lh) / (TM / 2), nc, up,
                   fabs(Ham(I.y) - En));
        }
    } else if (m == "growth") { // x P T dt : log length of a rescaled small displacement
        double y[8];
        if (!lift(A(3), A(4), y))
            return 1;
        y[4] = .3;
        y[5] = -.5;
        y[6] = .7;
        y[7] = .4;
        double s0 = sqrt(.99);
        Int I;
        I.n = 8;
        I.tol = 1e-10;
        I.init(y);
        double TM = A(5), dt = A(6), L = 0, tn = 0, yn[8], H;
        while (I.t < TM) {
            double s = 0;
            for (int k = 4; k < 8; k++)
                s += I.y[k] * I.y[k];
            s = sqrt(s);
            if (I.t >= tn) {
                printf("%.4f %.6f\n", I.t, L + log(s / s0));
                tn += dt;
            }
            if (s > 1e4 || s < 1e-4) {
                L += log(s);
                for (int k = 4; k < 8; k++) {
                    I.y[k] /= s;
                    I.k[0][k] /= s;
                }
            }
            I.step(yn, H);
            I.accept(yn, H);
        }
    } else if (
        m ==
        "in") { // N seed nmax: uniform on neck disc -> successive mid crossings until exit: id k side u P (turned so that crossing is upward), last line dir=exit
        double Pmx = pmax(false);
        long NN = atol(a[3]);
        int km = atoi(a[5]);
        std::mt19937_64 r(atoi(a[4]));
        std::uniform_real_distribution<double> U(-1, 1);
        for (long i = 0; i < NN; i++) {
            double y[4], x, P;
            do {
                x = N.XM * U(r);
                P = Pmx * U(r);
            } while (!lift(x, P, y));
            Ev e;
            e.start(y, 4, 1e-11, -1);
            for (int k = 0; k < km; k++) {
                int d = e.next(2, 1e4);
                double s = d > 0 ? 1 : -1, z[4];
                for (int j = 0; j < 4; j++)
                    z[j] = s * e.I.y[j];
                if (abs(d) == 2)
                    printf("%ld %d %d %.8f %.8f %.8f %.8f\n", i, k, d, z[0] + kap * z[1], Pm(z), x, P);
                else {
                    printf("%ld %d %d 0 0 %.8f %.8f\n", i, k, d, x, P);
                    break;
                }
            }
        }
    } else if (
        m ==
        "bd") { // n eps : boundary of IN: points on neck disc a relative distance eps inside the boundary -> first mid crossing
        long n = atol(a[3]);
        double ep = A(4);
        for (long i = 0; i < n; i++) {
            double x, P, y[4], th = 2 * PI * i / n;
            double lo = 0, hi = 1;
            static double Pmx = pmax(false);
            for (int k = 0; k < 60; k++) {
                double md = .5 * (lo + hi) * 1.0;
                x = N.XM * 1.2 * md * cos(th);
                P = Pmx * 1.2 * md * sin(th);
                if (lift(x, P, y))
                    lo = md;
                else
                    hi = md;
            }
            x = N.XM * 1.2 * lo * (1 - ep) * cos(th);
            P = Pmx * 1.2 * lo * (1 - ep) * sin(th);
            if (!lift(x, P, y))
                continue;
            Ev e;
            e.start(y, 4, 1e-12, -1);
            int d = e.next(2, 1e3);
            if (d == 2)
                printf("%.6f %.10f %.10f %.5f %.10f %.10f\n", th, e.I.y[0] + kap * e.I.y[1], Pm(e.I.y), e.T,
                       x, P);
        }
    } else if (
        m ==
        "midgrid") { // nx nP : next exit through a neck without another mid crossing? u P d nm(until exit) T
        double Pmx = pmax(true);
        long n1 = atol(a[3]), n2 = atol(a[4]);
        double tm = A(5);
        std::vector<string> out(n1 * n2);
#pragma omp parallel for schedule(dynamic, 64)
        for (long i = 0; i < n1 * n2; i++) {
            double u = Es.XM * (2 * ((i % n1) + .5) / n1 - 1), P = Pmx * (2 * ((i / n1) + .5) / n2 - 1), y[4];
            if (!liftm(u, P, y))
                continue;
            Ev e;
            e.start(y, 4, tolr, 1);
            int d = e.next(1, tm);
            char b[200];
            snprintf(b, 200, "%.7f %.7f %d %d %.5f\n", u, P, d, e.nm, e.T);
            out[i] = b;
        }
        for (auto &s : out)
            fputs(s.c_str(), stdout);
    } else if (m == "midorb") { // u P M : successive upward-turned mid crossings of one orbit
        double y[4];
        if (!liftm(A(3), A(4), y))
            return 1;
        long M = atol(a[5]);
        Ev e;
        e.start(y, 4, 1e-11, 1);
        for (long i = 0; i < M;) {
            int d = e.next(2, 1e5);
            if (!d)
                break;
            if (abs(d) == 1) {
                double z[4];
                memcpy(z, e.I.y, 32);
                reenter(z, d, 4);
                double t = e.I.t;
                e.start(z, 4, 1e-11, -1);
            } else {
                double z[4];
                for (int j = 0; j < 4; j++)
                    z[j] = (d > 0 ? 1 : -1) * e.I.y[j];
                printf("%.8f %.8f\n", z[0] + kap * z[1], Pm(z));
                i++;
            }
        }
    } else if (
        m ==
        "mrand") { // N seed tmax : uniform on the e section (upward) -> u P, time to the next crossing of it in either direction, necks crossed meanwhile
        double Pmx = pmax(true);
        long NN = atol(a[3]);
        double tm = A(5);
        std::mt19937_64 r(atoi(a[4]));
        std::uniform_real_distribution<double> U(-1, 1);
        std::vector<double> X(NN), PP(NN);
        for (long i = 0; i < NN; i++) {
            double y[4];
            do {
                X[i] = Es.XM * U(r);
                PP[i] = Pmx * U(r);
            } while (!liftm(X[i], PP[i], y));
        }
        std::vector<double> T(NN);
        std::vector<int> k(NN), ok(NN);
#pragma omp parallel for schedule(dynamic, 64)
        for (long i = 0; i < NN; i++) {
            double y[4];
            liftm(X[i], PP[i], y);
            Ev e;
            e.start(y, 4, tolr, 1);
            double t = 0;
            while (t < tm) {
                int d = e.next(2, tm);
                t += e.T;
                if (abs(d) == 2) {
                    ok[i] = 1;
                    break;
                }
                if (!d)
                    break;
                double z[4];
                memcpy(z, e.I.y, 32);
                reenter(z, d, 4);
                k[i]++;
                e.start(z, 4, tolr, -1);
            }
            T[i] = t;
        }
        for (long i = 0; i < NN; i++)
            printf("%.6f %.6f %.6f %d %d\n", X[i], PP[i], T[i], k[i], ok[i]);
    } else if (m == "mftle") { // N seed Ttot : uniform on the e section -> u P lam lam2ndhalf neckcrossings
        double Pmx = pmax(true);
        long NN = atol(a[3]);
        double TM = A(5);
        std::mt19937_64 r(atoi(a[4]));
        std::uniform_real_distribution<double> U(-1, 1);
        std::vector<double> X(NN), PP(NN);
        for (long i = 0; i < NN; i++) {
            double y[4];
            do {
                X[i] = Es.XM * U(r);
                PP[i] = Pmx * U(r);
            } while (!liftm(X[i], PP[i], y));
        }
#pragma omp parallel for schedule(dynamic, 8)
        for (long i = 0; i < NN; i++) {
            double y[8];
            liftm(X[i], PP[i], y);
            y[4] = .3;
            y[5] = -.5;
            y[6] = .7;
            y[7] = .4;
            Int I;
            I.n = 8;
            I.tol = 1e-9;
            I.init(y);
            double yn[8], H, L = 0, Lh = 0;
            long cell = -1, nc = 0;
            bool h = false;
            while (I.t < TM) {
                I.step(yn, H);
                I.accept(yn, H);
                long q = (long)floor(neck(I.y) / (2 * PI));
                if (q != cell) {
                    nc++;
                    cell = q;
                }
                double s = 0;
                for (int k = 4; k < 8; k++)
                    s += I.y[k] * I.y[k];
                if (s > 1e8 || s < 1e-8) {
                    s = sqrt(s);
                    L += log(s);
                    for (int k = 4; k < 8; k++) {
                        I.y[k] /= s;
                        I.k[0][k] /= s;
                    }
                }
                if (!h && I.t > TM / 2) {
                    h = true;
                    double s = 0;
                    for (int k = 4; k < 8; k++)
                        s += I.y[k] * I.y[k];
                    Lh = L + .5 * log(s);
                }
            }
            double s = 0;
            for (int k = 4; k < 8; k++)
                s += I.y[k] * I.y[k];
            L += .5 * log(s);
#pragma omp critical
            printf("%.8f %.8f %.6f %.6f %ld\n", X[i], PP[i], L / TM, (L - Lh) / (TM / 2), nc);
        }
    }
}
