// po <h file> k x P : Newton for a point of D fixed by k returns (modulo the parity symmetry); prints point, trace, residue (4-2-tr)/4, period, codes via direction
#define main hyp_main
#include "hypk.cpp"
#undef main

bool blk(double x, double P, double E, int K, M &p, double &x1, double &P1) {
    double y[4];
    if (!lift(x, P, E, y))
        return false;
    p = {1, 0, 0, 1, 0};
    for (int e = 0; e < K; e++) {
        M m;
        if (!ret(y, m))
            return false;
        p = {m.a * p.a + m.b * p.c, m.a * p.b + m.b * p.d, m.c * p.a + m.d * p.c, m.c * p.b + m.d * p.d,
             p.T + m.T};
    }
    x1 = y[0];
    P1 = y[2] + dG(y[0]) * y[3];
    return true;
}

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
    int K = atoi(a[2]);
    for (int j = 3; j + 1 < c; j += 2) {
        double x = atof(a[j]), P = atof(a[j + 1]);
        M m;
        double x1, P1, r = 0;
        for (int it = 0; it < 25; it++) {
            if (!blk(x, P, E, K, m, x1, P1)) {
                r = 9;
                break;
            }
            double X = (x1 - x) * SC, Y = (P1 - P) / SC;
            r = hypot(X, Y);
            if (r < 1e-10)
                break;
            double A = m.a - 1, D = m.d - 1, d = A * D - m.b * m.c;
            double u = -(D * X - m.b * Y) / d, v = -(A * Y - m.c * X) / d;
            double n = hypot(u, v), q = fmin(1, .3 / n);
            x += q * u / SC;
            P += q * v * SC;
        }
        double tr = m.a + m.d;
        printf("E %.5f x %.8f P %.8f err %.1e trace %.5f residue %.5f T %.5f\n", E, x, P, r, tr, (2 - tr) / 4,
               m.T);
    }
}
