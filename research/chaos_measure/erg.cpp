#include "flow.h"

// erg file M x P : one orbit from (x times the width of the disc, P), M returns: print disc coords (x,P), T, dir
int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG);
    for (int i = 0; i < NG; i++)
        fscanf(f, "%lf", Gc + i);
    XM = xm;
    long M = atol(a[2]);
    double y[4];
    if (!lift(atof(a[3]) * xm, atof(a[4]), E, y))
        return 1;
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    I.init(y);
    for (long n = 0; n < M; n++) {
        double T;
        int d = next_cross(I, 1e6, T);
        double z[4];
        for (int k = 0; k < 4; k++)
            z[k] = I.y[k];
        reduce(z, d, 4);
        double P = z[2] + dG(z[0]) * z[3];
        // remove slow energy drift by re-lifting to H=E
        double w[4];
        if (lift(z[0], P, E, w))
            for (int k = 0; k < 4; k++)
                z[k] = w[k];
        I.init(z);
        printf("%.7f %.7f %.5f %d\n", z[0], P, T, d);
    }
}
