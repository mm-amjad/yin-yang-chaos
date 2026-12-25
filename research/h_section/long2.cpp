// long2 case.tab x P T tol
// The same, recording when it first crosses the saddle
#include "dp2.h"

int main(int c, char **a) {
    load(a[1]);
    double y[8];
    liftm(atof(a[2]), atof(a[3]), y);
    y[4] = .3;
    y[5] = -.5;
    y[6] = .7;
    y[7] = .4;
    double TM = atof(a[4]);
    Int I;
    I.n = 8;
    I.tol = atof(a[5]);
    I.init(y);
    double yn[8], H, L = 0, la = 0, tc = -1;
    int b = 1;
    while (I.t < TM) {
        I.step(yn, H);
        I.accept(yn, H);
        if (tc < 0 && fabs(I.y[1]) > 1.5 * PI)
            tc = I.t;
        double s = 0;
        for (int k = 4; k < 8; k++)
            s += I.y[k] * I.y[k];
        s = sqrt(s);
        if (I.t > b * TM / 8) {
            printf("%.3f ", (L + log(s) - la) / (TM / 8));
            la = L + log(s);
            b++;
        }
        if (s > 1e4 || s < 1e-4) {
            L += log(s);
            for (int k = 4; k < 8; k++) {
                I.y[k] /= s;
                I.k[0][k] /= s;
            }
        }
    }
    printf("first over %.0f\n", tc);
}
