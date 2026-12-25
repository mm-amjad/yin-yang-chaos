#include "flow.h"

// lyap file N nret seed : FTLE per orbit starting uniform on the disc, itinerary stats
int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG);
    for (int i = 0; i < NG; i++)
        fscanf(f, "%lf", Gc + i);
    XM = xm;
    long N = atol(a[2]), M = atol(a[3]);
    std::mt19937_64 r(atoi(a[4]));
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    for (int i = 0; i <= 400; i++)
        for (int j = 0; j < 4000; j++) {
            double y[4];
            double P = j * .005;
            if (lift(xm * (i / 200. - 1), P, E, y))
                Pm = fmax(Pm, P);
        }
    Pm *= 1.02;
    for (long i = 0; i < N; i++) {
        double y[8];
        do {
        } while (!lift(xm * U(r), Pm * U(r), E, y));
        double x0 = y[0], P0 = y[2] + dG(y[0]) * y[3];
        y[4] = .3;
        y[5] = -.5;
        y[6] = .7;
        y[7] = .4;
        Int I;
        I.n = 8;
        I.tol = 1e-10;
        I.init(y);
        double L = 0, LH = 0, TT = 0, TH = 0;
        long up = 0;
        double tm = 0;
        for (long n = 0; n < M; n++) {
            double T;
            int d = next_cross(I, 1e6, T);
            if (!d) {
                break;
            }
            TT += T;
            tm = fmax(tm, T);
            up += d > 0;
            double z[8];
            for (int k = 0; k < 8; k++)
                z[k] = I.y[k];
            reduce(z, d, 8);
            double nn = 0;
            for (int k = 4; k < 8; k++)
                nn += z[k] * z[k];
            nn = sqrt(nn);
            L += log(nn);
            for (int k = 4; k < 8; k++)
                z[k] /= nn;
            I.init(z);
            if (n == M / 2) {
                LH = L;
                TH = TT;
            }
        }
        printf("%.10f %.10f %.6f %.6f %.4f %.1f %.1f %.1e\n", x0, P0, L / TT, (L - LH) / (TT - TH),
               (double)up / M, TT, tm, fabs(Ham(I.y) - E));
    }
}
