#include "common.h"

// launch T < "x P sheet" lines : append lyapunov exponent (first half, second half) and number of copies of the section crossed net
int main(int c, char **a) {
    load();
    double TM = atof(a[1]), x, P;
    int s;
    while (scanf("%lf%lf%d", &x, &P, &s) == 3) {
        double y[8];
        if (!lift2(x, P, s, y)) {
            printf("%.8f %.8f %d nan nan 0 0\n", x, P, s);
            continue;
        }
        y[4] = .3;
        y[5] = -.5;
        y[6] = .7;
        y[7] = .4;
        Int I;
        I.n = 8;
        I.tol = 1e-10;
        I.init(y);
        double yn[8], H, L = 0, Lh = 0, m = 0;
        bool h = false;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            m = fmax(m, fabs(I.y[1]));
            double q = 0;
            for (int k = 4; k < 8; k++)
                q += I.y[k] * I.y[k];
            if (q > 1e8) {
                q = sqrt(q);
                L += log(q);
                for (int k = 4; k < 8; k++) {
                    I.y[k] /= q;
                    I.k[0][k] /= q;
                }
            }
            if (!h && I.t > TM / 2) {
                h = true;
                q = 0;
                for (int k = 4; k < 8; k++)
                    q += I.y[k] * I.y[k];
                Lh = L + .5 * log(q);
            }
        }
        double q = 0;
        for (int k = 4; k < 8; k++)
            q += I.y[k] * I.y[k];
        L += .5 * log(q);
        printf("%.8f %.8f %d %.5f %.5f %.3f %.1e\n", x, P, s, Lh / (TM / 2), (L - Lh) / (TM / 2), m,
               Ham(I.y) - E0);
    }
}
