// bk <h file> N seed k : N uniform points; x is the start of the middle one of three blocks of k returns.
// Output: theta1 ptilde of x, stretch of the middle block, 1 if the cone condition fails at x (x in B_k)
#define main hyp_main
#include "hypk.cpp"
#undef main

int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    if (fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG) != 6)
        return 1;
    for (int i = 0; i < NG; i++)
        if (fscanf(f, "%lf", Gc + i) != 1)
            return 1;
    XM = xm;
    SC = sqrt(S / PI) / xm;
    long N = atol(a[2]);
    int K = atoi(a[4]);
    std::mt19937_64 r(atoi(a[3]));
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    {
        double y[4];
        for (int i = -50; i <= 50; i++)
            for (double P = 0; P < 40; P += .02)
                if (lift(i / 50. * xm, P, E, y))
                    Pm = fmax(Pm, P);
    }
    for (long i = 0; i < N; i++) {
        double y[4];
        while (!lift(U(r) * xm, U(r) * Pm * 1.02, E, y))
            ;
        double sg[3], u[3], s[3], x = 0, P = 0;
        bool ok = true;
        for (int q = 0; q < 3 && ok; q++) {
            if (q == 1) {
                x = y[0];
                P = y[2] + dG(y[0]) * y[3];
            }
            M p = {1, 0, 0, 1, 0};
            for (int e = 0; e < K && ok; e++) {
                M m;
                ok = ret(y, m);
                if (ok)
                    p = {m.a * p.a + m.b * p.c, m.a * p.b + m.b * p.d, m.c * p.a + m.d * p.c,
                         m.c * p.b + m.d * p.d, p.T + m.T};
            }
            if (ok)
                svd(p, sg[q], u[q], s[q]);
        }
        if (!ok) {
            puts("0 0 0 -1");
            continue;
        }
        auto an = [&](double p, double q) {
            double d = fmod(fabs(p - q), PI);
            return d > PI / 2 ? PI - d : d;
        };
        double t1 = an(u[0], s[1]), t2 = an(u[1], s[2]);
        printf("%.6f %.6f %.5g %d\n", x, P, sg[1],
               (sg[1] * sin(t1 / 2) <= 1 || sg[1] * sg[1] * tan(t1 / 2) * tan(t2 / 2) < 1));
    }
}
