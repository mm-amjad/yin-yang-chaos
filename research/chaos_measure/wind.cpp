#include "flow.h"

// wind file N seed : from uniform points on disc follow forward to next crossing; count theta1 zero-crossings (half turns) made while |sec|<0.4 at the approached neck before leaving it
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
    long h[12] = {0};
    for (long i = 0; i < N; i++) {
        double y[4];
        do {
        } while (!lift(xm * U(r), Pm * U(r), E, y));
        Int I;
        I.n = 4;
        I.tol = 1e-11;
        I.init(y);
        int k = 0;
        double yn[8], H;
        bool in = true;
        // half turns made after leaving disc while still within 0.4 of same neck
        while (1) {
            double x = I.y[0];
            I.step(yn, H);
            I.accept(yn, H);
            double s = sec(I.y);
            if (fabs(s) > .4)
                break;
            if (x * I.y[0] < 0)
                k++;
        }
        h[k > 11 ? 11 : k]++;
    }
    printf("E %g mu^-1/2 %.5f  frac with >=k half turns:", E, 0.);
    long q = N;
    for (int k = 0; k < 6; k++) {
        printf(" %.6f", (double)q / N);
        q -= h[k];
    }
    puts("");
}
