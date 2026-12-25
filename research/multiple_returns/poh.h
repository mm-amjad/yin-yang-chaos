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
