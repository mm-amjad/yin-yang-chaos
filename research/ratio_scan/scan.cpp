// scan m l s N T seed
#include "gen.h"
#include <algorithm>

// scan m l s N T seed: uniform on energy surface; E=-(g1-g2)(1-2s)
int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]);
    long N = atol(a[4]);
    double TM = atof(a[5]);
    setp(m, l);
    double E = -(g1 - g2) * (1 - 2 * s);
    std::mt19937_64 r(atoi(a[6]));
    std::uniform_real_distribution<double> U(0, 1);
    double ca = (-E - g2) / g1, am = acos(fmax(-1, ca)), dm = sqrt(MA * MB), de = 0;
    std::vector<double> L;
    std::vector<int> rot;
    for (long i = 0; i < N; i++) {
        double q1, q2, D, K, C;
        do {
            q1 = am * (2 * U(r) - 1);
            q2 = 2 * PI * U(r);
            C = MK * cos(q1 - q2);
            D = sqrt(MA * MB - C * C);
            K = E + g1 * cos(q1) + g2 * cos(q2);
        } while (K <= 0 || U(r) * dm > D);
        double w = 2 * PI * U(r), R = sqrt(2 * K), q = sqrt(MA),
               y[8] = {q1, q2, q * R * cos(w), C / q * R * cos(w) + D / q * R * sin(w), .3, -.5, .7, .4};
        Int I;
        I.n = 8;
        I.tol = 1e-9;
        I.init(y);
        double yn[8], H, S = 0, lo = q2, hi = q2;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            lo = fmin(lo, I.y[1]);
            hi = fmax(hi, I.y[1]);
            double z = 0;
            for (int k = 4; k < 8; k++)
                z += I.y[k] * I.y[k];
            if (z > 1e8 || z < 1e-8) {
                z = sqrt(z);
                S += log(z);
                for (int k = 4; k < 8; k++) {
                    I.y[k] /= z;
                    I.k[0][k] /= z;
                }
            }
        }
        double z = 0, h = .5 * 0;
        for (int k = 4; k < 8; k++)
            z += I.y[k] * I.y[k];
        L.push_back((S + .5 * log(z)) / TM);
        rot.push_back(hi - lo > 2 * PI);
        double c0 = MK * cos(I.y[0] - I.y[1]), d0 = MA * MB - c0 * c0, u = (MB * I.y[2] - c0 * I.y[3]) / d0,
               v = (MA * I.y[3] - c0 * I.y[2]) / d0;
        h = .5 * (u * I.y[2] + v * I.y[3]) - g1 * cos(I.y[0]) - g2 * cos(I.y[1]) - E;
        de = fmax(de, fabs(h));
    }
    std::vector<double> q = L;
    std::sort(q.begin(), q.end());
    double md = q[N / 2], p9 = q[N * 9 / 10];
    int r0 = 0, r1 = 0, mid = 0;
    for (long i = 0; i < N; i++) {
        if (L[i] < .12 * p9)
            (rot[i] ? r1 : r0)++;
        else if (L[i] < .5 * p9)
            mid++;
    }
    printf("%g %g %g %.4f %ld %.4f %.4f %.4f %.4f %.4f %.1e\n", m, l, s, E, N, md, (double)(r0 + r1) / N,
           (double)r0 / N, (double)r1 / N, (double)mid / N, de);
}
