#include "common.h"

// longrun T d0 d1 d2 d3 : orbit at h + displacement d (as in the original figure); every section crossing -> theta1 P dtheta2/dt sheet
int main(int c, char **a) {
    load();
    double TM = atof(a[1]);
    double y[8] = {0.9448363140203059, -2.432028621407272, 0, 0};
    for (int k = 0; k < 4; k++)
        y[k] += atof(a[2 + k]);
    Walker W;
    W.start(y, 4, 1e-11, 0);
    double H0 = Ham(y);
    while (W.I.t < TM) {
        int d = W.next(200);
        if (!d)
            continue;
        double u, v, *z = W.I.y;
        vel(z, u, v);
        if (fabs(z[0]) < XM)
            printf("%.10f %.10f %.8f %d\n", z[0], z[2] + dG(z[0]) * z[3], v, d);
    }
    fprintf(stderr, "H0 %.8f drift %.2e\n", H0, Ham(W.I.y) - H0);
}
