#include "gen.h"

// gaps m l s N T tol seed [list] : the same starts as crossing_test/split. Per start: index, then the times between saddle
// crossings, each followed by the number of times theta2 passed 0 in between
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
        I.n = 4;
        I.tol = tol;
        I.init(y);
        double yn[8], H, tl = -1;
        int z = 0;
        printf("%d:", id);
        int np = 0;
        while (I.t < T && np < 14) {
            I.step(yn, H);
            double a = (I.y[1] - PI) / (2 * PI), b = (yn[1] - PI) / (2 * PI);
            double p = I.y[1] / (2 * PI), q = yn[1] / (2 * PI);
            double t0 = I.t;
            bool cr = floor(a) != floor(b);
            double fr = 0;
            if (cr) {
                double w = floor(fmax(a, b));
                fr = (w - a) / (b - a);
            }
            bool zz = floor(p) != floor(q);
            I.accept(yn, H);
            if (zz)
                z++;
            if (cr) {
                double t = t0 + fr * (I.t - t0);
                if (tl >= 0) {
                    printf(" %.2f(%d)", t - tl, z);
                    np++;
                }
                tl = t;
                z = 0;
            }
        }
        puts("");
    }
}
