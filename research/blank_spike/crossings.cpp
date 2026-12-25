#include "common.h"

// crossings N < "x P sheet" lines : launch on the section and print the next N crossings (id n t x P sheet copy)
int main(int c, char **a) {
    load();
    int N = atoi(a[1]), s, id = 0;
    double x, P;
    while (scanf("%lf%lf%d", &x, &P, &s) == 3) {
        double y[8];
        if (lift2(x, P, s, y)) {
            Walker W;
            W.start(y, 4, 1e-12, s);
            printf("%d 0 0 %.12f %.12f %d 0\n", id, x, P, s);
            for (int i = 1; i <= N; i++) {
                int d = W.next(100);
                if (!d)
                    break;
                double *z = W.I.y;
                printf("%d %d %.10f %.12f %.12f %d %ld\n", id, i, W.I.t, z[0], z[2] + dG(z[0]) * z[3], d,
                       lround((sec(z)) / (2 * PI)));
            }
        }
        id++;
    }
}
