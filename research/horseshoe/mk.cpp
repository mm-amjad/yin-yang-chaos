#include "sec.h"

// mk m l E p2_guess u k : prints fixed point, frames and the symmetric homoclinic chain x_1..x_{2k-1}, with one-step growth
int main(int c, char **a) {
    setp(atof(a[1]), atof(a[2]));
    E = atof(a[3]);
    P2 x = {0, atof(a[4])};
    double T, R, cl;
    newton(x, 1, T, R, cl);
    x[0] = 0;
    double J[4];
    jac(x, 1, J);
    double tr = J[0] + J[3], mu = (tr + copysign(sqrt(tr * tr - 4), tr)) / 2;
    P2 v = {J[1], mu - J[0]};
    double n = hypot(v[0], v[1]);
    v[0] /= n;
    v[1] /= n;
    double n0 = hypot(J[1], (mu - J[0]) / 5) / n;
    double u = atof(a[5]) / n0;
    int k = atoi(a[6]);
    if (0)
        printf("%g", n0);
    P2 y = {x[0] + u * v[0], x[1] + u * v[1]};
    // refine u so that P^k(y) lies on theta2=0
    {
        double lo = u * (1 - 1e-4), hi = u * (1 + 1e-4), t;
        P2 o;
        auto f = [&](double w) {
            P2 z = {x[0] + w * v[0], x[1] + w * v[1]};
            for (int q = 0; q < k; q++) {
                if (!Pq(z, 1, o, t, 1e-13))
                    return 9.;
                z = o;
            }
            return o[0];
        };
        double best = 1e9, bl = lo, bh = hi, pw = 0, pv = 0;
        for (int j = 0; j <= 400; j++) {
            double w = u * (1 - 6e-4 + 1.2e-3 * j / 400), q = f(w);
            if (j && q * pv < 0 && fabs(q - pv) < .5 && fabs(w - u) < best) {
                best = fabs(w - u);
                bl = pw;
                bh = w;
            }
            pw = w;
            pv = q;
        }
        lo = bl;
        hi = bh;
        if (best > 1e8)
            fprintf(stderr, "bracket fail\n");
        double fl = f(lo);
        for (int j = 0; j < 60; j++) {
            double w = .5 * (lo + hi);
            if ((f(w) > 0) == (fl > 0))
                lo = w;
            else
                hi = w;
        }
        u = .5 * (lo + hi);
        y = {x[0] + u * v[0], x[1] + u * v[1]};
    }
    std::vector<P2> X = {y}, U = {v};
    std::vector<double> G;
    for (int i = 0; i < k; i++) {
        double t, Jq[4];
        P2 o;
        Pq(X[i], 1, o, t, 1e-13);
        jac(X[i], 1, Jq);
        P2 w = {Jq[0] * U[i][0] + Jq[1] * U[i][1], Jq[2] * U[i][0] + Jq[3] * U[i][1]};
        double g = hypot(w[0], w[1]);
        G.push_back(g);
        X.push_back(o);
        U.push_back({w[0] / g, w[1] / g});
    }
    // shadowing correction: move z along the unstable direction onto theta2=0 and pull the shift back along the chain
    {
        double sh = -X[k][0] / U[k][0];
        X[k][1] += sh * U[k][1];
        X[k][0] = 0;
        double d = sh;
        for (int i = k - 1; i >= 1; i--) {
            d /= G[i];
            X[i][0] += d * U[i][0];
            X[i][1] += d * U[i][1];
        }
        fprintf(stderr, "shift %g\n", sh);
    }
    for (int i = k + 1; i <= 2 * k; i++)
        X.push_back({-X[2 * k - i][0], X[2 * k - i][1]});
    for (int i = k; i < 2 * k; i++) {
        double Jq[4];
        jac(X[i], 1, Jq);
        P2 w = {Jq[0] * U[i][0] + Jq[1] * U[i][1], Jq[2] * U[i][0] + Jq[3] * U[i][1]};
        double g = hypot(w[0], w[1]);
        G.push_back(g);
        U.push_back({w[0] / g, w[1] / g});
    }
    printf("%d\n%.17g %.17g %.17g %.17g %.17g %.17g %.17g\n", 2 * k, x[0], x[1], v[0], v[1], -v[0], v[1], mu);
    for (int i = 1; i < 2 * k; i++)
        printf("%.17g %.17g %.17g %.17g %.17g %.17g %.6g\n", X[i][0], X[i][1], U[i][0], U[i][1],
               -U[2 * k - i][0], U[2 * k - i][1], G[i]);
    fprintf(stderr, "u %.6g end offset from fp %.3g %.3g\n", u, X[2 * k][0] - x[0], X[2 * k][1] - x[1]);
}
