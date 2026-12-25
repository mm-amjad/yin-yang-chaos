#include "sec.h"

// chain m l E p2_guess : symmetric homoclinic orbit to a hyperbolic symmetric fixed point (0,p*) of P (section theta1=0,theta1'>0)
int main(int c, char **a) {
    setp(atof(a[1]), atof(a[2]));
    E = atof(a[3]);
    P2 x = {0, atof(a[4])};
    double T, R, cl;
    if (!newton(x, 1, T, R, cl)) {
        puts("no fp");
        return 1;
    }
    x[0] = 0;
    double J[4];
    jac(x, 1, J);
    double tr = J[0] + J[3], mu = (tr + copysign(sqrt(tr * tr - 4), tr)) / 2;
    P2 v = {J[1], mu - J[0]};
    double n = hypot(v[0], v[1] / 5);
    v[0] /= n;
    v[1] /= n;
    fprintf(stderr, "fp p2 %.12f T %.6f R %.4f mu %.4f v %.4f %.4f\n", x[1], T, R, mu, v[0], v[1]);
    for (int k = 1; k <= 6; k++)
        for (int sg = -1; sg <= 1; sg += 2) {
            double u0 = 1e-5, u1 = u0 * fabs(mu);
            int N = 4000;
            double pf = 0;
            bool ok = false;
            double pu = 0;
            int found = 0;
            for (int i = 0; i <= N && found < 3; i++) {
                double u = sg * u0 * pow(u1 / u0, (double)i / N);
                P2 y = {x[0] + u * v[0], x[1] + u * v[1]}, o;
                double t;
                bool g = Pq(y, k, o, t) && fabs(o[0]) < 3.1;
                if (g && ok && o[0] * pf < 0 && fabs(o[0] - pf) < .3) {
                    double lo = pu, hi = u;
                    for (int j = 0; j < 60; j++) {
                        double w = .5 * (lo + hi);
                        P2 z = {x[0] + w * v[0], x[1] + w * v[1]};
                        Pq(z, k, o, t);
                        if ((o[0] > 0) == (pf > 0))
                            lo = w;
                        else
                            hi = w;
                    }
                    double w = .5 * (lo + hi);
                    double h = 1e-9;
                    P2 z = {x[0] + (w + h) * v[0], x[1] + (w + h) * v[1]}, o2;
                    Pq(z, k, o2, t);
                    double dx = (o2[0] - o[0]) / h, dy = (o2[1] - o[1]) / h;
                    if (fabs(o[1] - x[1]) > 1e-2) {
                        printf("k %d u %.12g z %.10f slope dtheta/dp %.4f stretch %.3g\n", k, w, o[1],
                               dx / dy, hypot(dx, dy / 5));
                        found++;
                    }
                }
                ok = g;
                pf = o[0];
                pu = u;
            }
        }
}
