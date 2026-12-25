#include "flow.h"

// chaos file N T seed : uniform points in whole energy surface; FTLE over T/2 and T, crossings. one line each
int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG);
    for (int i = 0; i < NG; i++)
        fscanf(f, "%lf", Gc + i);
    XM = xm;
    long N = atol(a[2]);
    double TM = atof(a[3]);
    std::mt19937_64 r(atoi(a[4]));
    std::uniform_real_distribution<double> U(0, 1);
    double am = acos(fmax(-1, (-E / g - .5) / 1.5)), dm = sqrt(MA * MB);
    for (long i = 0; i < N; i++) {
        double q1, q2, D, K, C;
        do {
            q1 = am * (2 * U(r) - 1);
            q2 = 2 * PI * U(r);
            C = MK * cos(q1 - q2);
            D = sqrt(MA * MB - C * C);
            K = E + g * (1.5 * cos(q1) + .5 * cos(q2));
        } while (K <= 0 || U(r) * dm > D);
        double w = 2 * PI * U(r), R = sqrt(2 * K), l = sqrt(MA),
               y[8] = {q1, q2, l * R * cos(w), C / l * R * cos(w) + D / l * R * sin(w), .3, -.5, .7, .4};
        Int I;
        I.n = 8;
        I.tol = 1e-9;
        I.init(y);
        double yn[8], H, L = 0, Lh = 0;
        long cell = (long)floor(sec(y) / (2 * PI)), nc = 0, up = 0;
        bool h = false;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            long q = (long)floor(sec(I.y) / (2 * PI));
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
        printf("%.8f %.8f %.8f %.8f %.5f %.5f %ld %ld %.1e\n", y[0], y[1], y[2], y[3], L / TM,
               (L - Lh) / (TM / 2), nc, up, fabs(Ham(I.y) - E));
    }
}
