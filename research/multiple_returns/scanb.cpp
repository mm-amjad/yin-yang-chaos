// scanb <h file> k N points.txt : Newton from the first N listed points (theta1 ptilde; e.g. the bad set, which every stable crossing orbit must visit) for points fixed by k returns (modulo parity); prints the different solutions with |trace| < 6
#include "poh.h"
#include <set>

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
    int K = atoi(a[2]), N = atoi(a[3]);
    FILE *q = fopen(a[4], "r");
    std::set<std::pair<long, long>> all;
    int conv = 0;
    for (int i = 0; i < N; i++) {
        double x, P;
        if (fscanf(q, "%lf%lf", &x, &P) != 2)
            break;
        M m;
        double x1, P1, rr = 9;
        for (int it = 0; it < 14; it++) {
            if (!blk(x, P, E, K, m, x1, P1) || m.T > 60 * K) {
                rr = 9;
                break;
            }
            double X = (x1 - x) * SC, Y = (P1 - P) / SC;
            rr = hypot(X, Y);
            if (rr < 1e-8)
                break;
            double A = m.a - 1, D = m.d - 1, d = A * D - m.b * m.c;
            double u = -(D * X - m.b * Y) / d, v = -(A * Y - m.c * X) / d;
            double n = hypot(u, v), q = fmin(1, .2 / n);
            x += q * u / SC;
            P += q * v * SC;
        }
        if (rr > 1e-8)
            continue;
        conv++;
        double tr = m.a + m.d;
        if (!all.insert({lround(m.T * 1e4), lround(tr * 1e2)}).second)
            continue;
        if (fabs(tr) < 6)
            printf("E %.4f k %d x %.8f P %.8f T %.5f residue %.5f\n", E, K, x, P, m.T, (2 - tr) / 4);
    }
    printf("E %.4f k %d: %d of %d starts converged, %zu orbits\n", E, K, conv, N, all.size());
}
