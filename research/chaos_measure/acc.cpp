#include "flow.h"

// acc file N seed : returns stats from uniform points on disc
int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG);
    for (int i = 0; i < NG; i++)
        fscanf(f, "%lf", Gc + i);
    XM = xm;
    long N = atol(a[2]);
    std::mt19937_64 r(atoi(a[3]));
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
    long tries = 0, up = 0, lost = 0;
    double s1 = 0, s2 = 0, dE = 0, tmx = 0;
    long h[12] = {0};
    for (long i = 0; i < N; i++) {
        double y[4];
        do {
            tries++;
        } while (!lift(xm * U(r), Pm * U(r), E, y));
        Int I;
        I.n = 4;
        I.tol = 1e-11;
        I.init(y);
        double T;
        int d = next_cross(I, 1e5, T);
        if (!d) {
            lost++;
            continue;
        }
        up += d > 0;
        s1 += T;
        s2 += T * T;
        tmx = fmax(tmx, T);
        dE = fmax(dE, fabs(Ham(I.y) - E));
        int b = (int)fmin(11, log2(fmax(T, 1)));
        h[b]++;
    }
    double m = s1 / N, se = sqrt((s2 / N - m * m) / N), area = 4 * xm * Pm * N / tries;
    printf("E %g area/S %.4f <T> %.4f+-%.4f Vacc/V %.5f+-%.5f pflip %.4f lost %ld Tmax %.0f dE %.1e | log2T:",
           E, area / S, m, se, 2 * S * m / V, 2 * S * se / V, (double)up / N, lost, tmx, dE);
    for (int i = 0; i < 12; i++)
        printf(" %ld", h[i]);
    puts("");
}
