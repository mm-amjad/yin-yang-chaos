#include "gen.h"

// split m l s N T tol seed [list]: uniform starts on the energy surface. Per start: index, log|v(T)|, crossings, net turns, final theta2 cell, mean |theta1| rate, energy error
// with a list file: only those indices are run
int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]);
    int N = atoi(a[4]);
    double T = atof(a[5]), tol = atof(a[6]);
    setp(m, l);
    double E = -(g1 - g2) * (1 - 2 * s);
    std::mt19937_64 r(atoi(a[7]));
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<char> want;
    if (c > 8) {
        want.assign(N, 0);
        FILE *f = fopen(a[8], "r");
        int i;
        while (fscanf(f, "%d", &i) == 1)
            want[i] = 1;
        fclose(f);
    }
    auto Kin = [&](const double *y) {
        double cc = MK * cos(y[0] - y[1]), D = MA * MB - cc * cc;
        return (MB * y[2] * y[2] - 2 * cc * y[2] * y[3] + MA * y[3] * y[3]) / (2 * D);
    };
    auto Ha = [&](const double *y) { return Kin(y) - g1 * cos(y[0]) - g2 * cos(y[1]); };
    for (int i = 0; i < N;) {
        double t1 = PI * U(r), t2 = PI * U(r), w = U(r), ph = PI * U(r), K = E + g1 * cos(t1) + g2 * cos(t2);
        // volume in (theta,p) at energy E: density sqrt(det M(theta)) where K>0
        double cc = MK * cos(t1 - t2), D = MA * MB - cc * cc;
        if (K <= 0 || fabs(w) > sqrt(D / (MA * MB)))
            continue;
        double dv[4];
        for (double &q : dv)
            q = U(r);
        int id = i++;
        if (!want.empty() && !want[id])
            continue;
        // p = sqrt(2K) L e(ph), M=LL^T
        double L11 = sqrt(MA), L21 = cc / L11, L22 = sqrt(MB - L21 * L21), q = sqrt(2 * K);
        double y[8] = {t1, t2, q * L11 * cos(ph), q * (L21 * cos(ph) + L22 * sin(ph))};
        double n = 0;
        for (int k = 0; k < 4; k++)
            n += dv[k] * dv[k];
        n = sqrt(n);
        for (int k = 0; k < 4; k++)
            y[4 + k] = dv[k] / n;
        Int I;
        I.n = 8;
        I.tol = tol;
        I.init(y);
        double yn[8], H, lg = 0;
        long cell = lround(y[1] / (2 * PI));
        bool set = cos(y[1]) > 0;
        int cr = 0;
        long c0 = cell;
        while (I.t < T) {
            I.step(yn, H);
            I.accept(yn, H);
            if (cos(yn[1]) > 0) {
                long k = lround(yn[1] / (2 * PI));
                if (set && k != cell)
                    cr += abs(k - cell);
                if (!set)
                    c0 = k;
                cell = k;
                set = true;
            }
            double v = 0;
            for (int k = 4; k < 8; k++)
                v += I.y[k] * I.y[k];
            if (v > 1e12) {
                v = sqrt(v);
                lg += log(v);
                for (int k = 4; k < 8; k++)
                    I.y[k] /= v;
                rhs(I.y, I.k[0], 8);
            }
        }
        double v = 0;
        for (int k = 4; k < 8; k++)
            v += I.y[k] * I.y[k];
        printf("%d %.4g %d %ld %.4g %.1e\n", id, lg + .5 * log(v), cr, cell - c0, I.t, Ha(I.y) - E);
    }
}
