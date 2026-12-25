// cmp setup points : for each (a,P) print n T of one return, energy error, det DF at EPS
#include "ret.h"
double EPS = 1e-17;

int main(int c, char **v) {
    Set S = load(v[1]);
    if (c > 3)
        EPS = atof(v[3]);
    FILE *f = fopen(v[2], "r");
    double a, P;
    while (fscanf(f, "%lf %lf", &a, &P) == 2) {
        double y[4];
        if (!lift(S, a, P, y)) {
            puts("-9 0 0 0 0 0");
            continue;
        }
        double T;
        Du<2> z[4];
        seed(S, y, z);
        int n = ret(S, z, T);
        double w[4] = {z[0].v, z[1].v, z[2].v, z[3].v};
        Du<2> PP = z[2] + S.h.dR(z[0]) * z[3];
        double det = z[0].d[0] * PP.d[1] - z[0].d[1] * PP.d[0];
        printf("%d %.9f %.12f %.12f %.3e %.6f\n", n, T, w[0], PP.v, H(w[0], w[1], w[2], w[3]) - S.E, det);
    }
}
