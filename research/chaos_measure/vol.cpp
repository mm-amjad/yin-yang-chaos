#include "flow.h"

// vol file N Tmax seed : uniform points in energy surface; forward & backward symmetric => forward only. prints fraction not yet crossed at T=Tmax/16..Tmax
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
    long n[5] = {0}, reg = 0;
    double lsum = 0;
    long nch = 0;
    bool pr = c > 5;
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
        // sectional side: put into cell and use next_cross-like loop with plain integration
        Int I;
        I.n = 4;
        I.tol = 1e-10;
        I.init(y);
        double yn[8], H;
        long cell = (long)floor(sec(y) / (2 * PI));
        double te = 1e99;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            if ((long)floor(sec(I.y) / (2 * PI)) != cell) {
                te = I.t;
                break;
            }
        }
        for (int k = 0; k < 5; k++)
            if (te > TM / (1 << k))
                n[k]++;
        if (te > TM) {
            Int J;
            J.n = 8;
            J.tol = 1e-10;
            J.init(y);
            double L = 0, L1 = 0;
            for (int m = 1; m <= 20; m++) {
                while (J.t < TM * m / 20) {
                    J.step(yn, H);
                    J.accept(yn, H);
                }
                double s = 0;
                for (int k = 4; k < 8; k++)
                    s += J.y[k] * J.y[k];
                s = sqrt(s);
                L += log(s);
                double z[8];
                for (int k = 0; k < 8; k++)
                    z[k] = k < 4 ? J.y[k] : J.y[k] / s;
                double t = J.t;
                J.init(z);
                J.t = t;
            }
            L /= TM;
            if (L < 6 * log(TM) / TM / 2)
                reg++;
            else
                nch++;
            if (pr)
                printf("%.6f %.6f %.6f %.6f %.5f\n", y[0], y[1], y[2], y[3], L);
        }
    }
    printf(
        "E %g N %ld trapped(T,T/2..T/16) %.4f %.4f %.4f %.4f %.4f +- %.4f  of-trapped: low-FTLE %ld high %ld\n",
        E, N, 1. * n[0] / N, 1. * n[1] / N, 1. * n[2] / N, 1. * n[3] / N, 1. * n[4] / N,
        sqrt(n[0] * (1. - 1. * n[0] / N)) / N, reg, nch);
}
