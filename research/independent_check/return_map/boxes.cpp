// Independent floating-point test of the covering boxes with the Taylor integrator. boxes file.. ; Q = -(half return to a=0)
#include "tay.h"
double EPS = 1e-18;

static bool half(double *y) {
    Jet<double> J;
    double s = 0;
    bool first = true;
    for (int it = 0; it < 4000; it++) {
        jet(y, J);
        double h = J.h;
        int M = 16;
        for (int i = 1; i <= M; i++) {
            double t = h * i / M, a = ev(J.a, t);
            if (!first && a <= 0) {
                double lo = h * (i - 1) / M, hi = t;
                for (int k = 0; k < 60; k++) {
                    double m = (lo + hi) / 2;
                    if (ev(J.a, m) > 0)
                        lo = m;
                    else
                        hi = m;
                }
                double z[4] = {0, ev(J.b, hi), ev(J.p, hi), ev(J.q, hi)};
                for (int k = 0; k < 4; k++)
                    y[k] = -z[k];
                return true;
            }
            if (a > 0)
                first = false;
        }
        double z[4] = {ev(J.a, h), ev(J.b, h), ev(J.p, h), ev(J.q, h)};
        for (int k = 0; k < 4; k++)
            y[k] = z[k];
    }
    return false;
}

int main(int c, char **v) {
    long slices = 0, badsl = 0;
    double worst = 9, wst = 0;
    std::vector<std::vector<double>> all;
    std::vector<int> ns;
    for (int f = 1; f < c; f++) {
        FILE *F = fopen(v[f], "r");
        int n;
        while (fscanf(F, "%d", &n) == 1) {
            std::vector<double> w(4 + 12 * n);
            bool ok = true;
            for (auto &x : w)
                if (fscanf(F, "%lf", &x) != 1) {
                    ok = false;
                    break;
                }
            if (!ok)
                break;
            all.push_back(w);
            ns.push_back(n);
        }
        fclose(F);
    }
#pragma omp parallel for schedule(dynamic, 4) reduction(min : worst) reduction(max : wst) reduction(+ : badsl)
    for (size_t s = 0; s < all.size(); s++) {
        auto &w = all[s];
        int n = ns[s];
        bool good = true;
        double q = w[2], E0 = w[3];
        for (int ie = 0; ie < 3; ie++) {
            double E = (w[0] + (w[1] - w[0]) * ie / 2) / q, e = E - E0;
            auto B = [&](int i) { return &w[4 + 12 * i]; };
            for (int l = -1; l < n; l++) {
                int i = l < 0 ? 0 : l, j = l < 0 ? 0 : (l + 1) % n;
                double *A = B(i), *C = B(j);
                double sd[2] = {0, 0};
                for (int u = -1; u <= 1; u++)
                    for (int k = -1; k <= 1; k++) {
                        double x = A[0] + e * (A[1] + e * A[2]) + A[6] * A[10] * u + A[8] * A[11] * k,
                               y = A[3] + e * (A[4] + e * A[5]) + A[7] * A[10] * u + A[9] * A[11] * k;
                        double co = cos(x) / 2, D = 4. / 9 - co * co, kk = E + 1.5 * g0 + .5 * g0 * cos(x),
                               p = 3 * (co * y +
                                        sqrt(co * co * y * y - (1. / 3) * (4. / 3 * y * y - 2 * D * kk)));
                        double z[4] = {0, x, p, y};
                        if (!half(z)) {
                            good = false;
                            continue;
                        }
                        double dx = z[1] - (C[0] + e * (C[1] + e * C[2])),
                               dy = z[3] - (C[3] + e * (C[4] + e * C[5])), det = C[6] * C[9] - C[8] * C[7],
                               un = (C[9] * dx - C[8] * dy) / det / C[10],
                               st = (C[6] * dy - C[7] * dx) / det / C[11];
                        wst = std::max(wst, fabs(st));
                        if (!(fabs(st) < 1))
                            good = false;
                        if (u) {
                            worst = std::min(worst, fabs(un));
                            if (!(fabs(un) > 1))
                                good = false;
                            double &r = sd[(u + 1) / 2];
                            if (r && r * un < 0)
                                good = false;
                            r = un;
                        }
                    }
                if (sd[0] * sd[1] >= 0)
                    good = false;
            }
        }
        if (!good)
            badsl++;
    }
    printf("slices %zu, failing %ld, least |unstable| on exit edges %.4f, largest |stable| %.4f\n",
           all.size(), badsl, worst, wst);
}
