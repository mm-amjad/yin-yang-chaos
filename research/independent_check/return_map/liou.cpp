// liou E N seed T : uniform (Liouville) starts on the energy surface; one tangent vector. Regular if log|v(T)|<3 log T. Early exit once log|v|>80 (chaotic)
#include "tay.h"
double EPS = 1e-15;

int main(int c, char **v) {
    double E = atof(v[1]);
    long N = atol(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    double TT = atof(v[4]);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<std::array<double, 8>> Y;
    while ((long)Y.size() < N) {
        double a = M_PI * U(r), b = M_PI * U(r), K = E + 1.5 * g0 * cos(a) + .5 * g0 * cos(b);
        if (K <= 0)
            continue;
        double cc = cos(a - b) / 2, det = 4. / 9 - cc * cc;
        if (fabs(U(r)) * (2. / 3) > sqrt(det))
            continue;
        double ph = M_PI * U(r); // velocity on the ellipse 1/2 w^T M w=K, M=LL^T, p=L e sqrt(2K)
        double l = sqrt(4. / 3), m = cc / l, n = sqrt(1. / 3 - m * m), q = sqrt(2 * K);
        std::array<double, 8> y = {a,    b,   q * l * cos(ph), q * (m * cos(ph) + n * sin(ph)), U(r), U(r),
                                   U(r), U(r)};
        Y.push_back(y);
    }
    long reg = 0, rc = 0;
#pragma omp parallel for schedule(dynamic, 16) reduction(+ : reg, rc)
    for (long i = 0; i < N; i++) {
        typedef Du<1> D;
        D y[4];
        double n0 = 0;
        for (int k = 0; k < 4; k++)
            n0 += Y[i][4 + k] * Y[i][4 + k];
        for (int k = 0; k < 4; k++) {
            y[k] = D(Y[i][k]);
            y[k].d[0] = Y[i][4 + k] / sqrt(n0);
        }
        double t = 0, lg = 0, nn = 1;
        Jet<D> J;
        long cr = 0, cell = 0;
        bool set = false;
        while (t < TT) {
            jet(y, J);
            double h = std::min(J.h, TT - t);
            D z[4] = {ev(J.a, D(h)), ev(J.b, D(h)), ev(J.p, D(h)), ev(J.q, D(h))};
            t += h;
            nn = 0;
            for (int k = 0; k < 4; k++) {
                y[k] = z[k];
                nn += y[k].d[0] * y[k].d[0];
            }
            nn = sqrt(nn);
            if (nn > 1e8) {
                lg += log(nn);
                for (auto &q : y)
                    q.d[0] /= nn;
                nn = 1;
                if (lg > 80)
                    break;
            }
            if (cos(y[1].v) > 0) {
                long k = lround(y[1].v / (2 * M_PI));
                if (set && k != cell)
                    cr++;
                cell = k;
                set = true;
            }
        }
        if (lg > 80)
            continue;
        double L = lg + log(nn);
        if (L < 3 * log(TT)) {
            reg++;
            if (cr) {
                rc++;
#pragma omp critical
                printf("regular crossing: index %ld crossings %ld log|v| %.2f turns %ld\n", i, cr, L, cell);
            }
        }
    }
    printf("E %.4f N %ld regular %ld (%.3f%%) regular and crossing %ld (%.4f%%)\n", E, N, reg, 100. * reg / N,
           rc, 100. * rc / N);
}
