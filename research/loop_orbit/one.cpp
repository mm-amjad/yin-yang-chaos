// one m l s k x p : closes after k crossings of the section
// Newton search for one periodic orbit from a given guess
#include "sec.h"

int main(int c, char **a) {
    setp(atof(a[1]), atof(a[2]));
    E = -(g1 - g2) * (1 - 2 * atof(a[3]));
    int q = atoi(a[4]);
    P2 x = {atof(a[5]), atof(a[6])};
    double T, R, cl;
    bool k = newton(x, q, T, R, cl);
    printf("%d x %.6f %.6f T %.6f R %.6f cl %.1e\n", k, x[0], x[1], T, R, cl);
    if (k) {
        Int I;
        I.n = 4;
        I.tol = 1e-11;
        double y[4];
        lift(x, y);
        I.init(y);
        I.h = .01;
        I.y[0] = 1e-300;
        double mk = 1e9;
        cross(I, -1, 99, &mk);
        printf("down %.6f %.6f minK %.4f\n", I.y[1], I.y[3], mk);
    }
}
