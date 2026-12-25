#include "sec.h"

// cont m l E0 dE N p2_guess u0 k : continuation in E of the symmetric fixed point and symmetric homoclinic orbit. One line per energy:
// E p* mu v1 v2 u then for i=1..2k-1: x y u1 u2 s1 s2 growth
int main(int c, char **a) {
    setp(atof(a[1]), atof(a[2]));
    double E0 = atof(a[3]), dE = atof(a[4]);
    int N = atoi(a[5]);
    double p = atof(a[6]), u = atof(a[7]);
    int k = atoi(a[8]);
    double sl = atof(a[9]);
    double lu = log(u), lum = lu, pm = p;
    for (int s = 0; s <= N; s++) {
        E = E0 + s * dE;
        P2 x = {0, s > 1 ? 2 * p - pm : p};
        double T, R, cl;
        if (!newton(x, 1, T, R, cl)) {
            fprintf(stderr, "fp lost %g\n", E);
            return 1;
        }
        pm = p;
        p = x[1];
        x[0] = 0;
        double J[4];
        jac(x, 1, J);
        double tr = J[0] + J[3], mu = (tr + copysign(sqrt(tr * tr - 4), tr)) / 2;
        P2 v = {J[1], mu - J[0]};
        double n = hypot(v[0], v[1]);
        v[0] /= n;
        v[1] /= n;
        if (v[0] > 0) {
            v[0] = -v[0];
            v[1] = -v[1];
        }
        auto f = [&](double w, bool &ok) {
            P2 z = {x[0] + w * v[0], x[1] + w * v[1]}, o;
            double t;
            for (int q = 0; q < k; q++) {
                if (!Pq(z, 1, o, t, 1e-13)) {
                    ok = false;
                    return 0.;
                }
                z = o;
            }
            ok = true;
            return o[0];
        };
        double g = s > 1 ? 2 * lu - lum : s ? lu + sl * dE : lu;
        double best = 1e9, bl = 0, bh = 0;
        double W = s ? (s < 3 ? 3e-3 : 1.5e-3) : 2e-3;
        int M = s ? 200 : 800;
        double pw = 0, pv = 0;
        bool po = false;
        for (int j = 0; j <= M; j++) {
            double w = g - W + 2 * W * j / M;
            bool ok;
            double q = f(exp(w), ok);
            if (ok && po && q * pv <= 0 && fabs(q - pv) < .5 && fabs((w + pw) / 2 - g) < best) {
                best = fabs((w + pw) / 2 - g);
                bl = pw;
                bh = w;
            }
            pw = w;
            pv = q;
            po = ok;
        }
        if (best > 1e8) {
            fprintf(stderr, "homoclinic lost at %g\n", E);
            return 1;
        }
        bool ok;
        double fl = f(exp(bl), ok);
        for (int j = 0; j < 60; j++) {
            double w = .5 * (bl + bh);
            if ((f(exp(w), ok) > 0) == (fl > 0))
                bl = w;
            else
                bh = w;
        }
        lum = lu;
        lu = .5 * (bl + bh);
        if (s == 0)
            lum = lu;
        u = exp(lu);
        std::vector<P2> X = {{x[0] + u * v[0], x[1] + u * v[1]}}, U = {v};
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
        double sh = -X[k][0] / U[k][0];
        X[k][1] += sh * U[k][1];
        X[k][0] = 0;
        double d = sh;
        for (int i = k - 1; i >= 1; i--) {
            d /= G[i];
            X[i][0] += d * U[i][0];
            X[i][1] += d * U[i][1];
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
        printf("%.12g %.17g %.17g %.17g %.17g %.17g", E, x[1], mu, v[0], v[1], u);
        for (int i = 1; i < 2 * k; i++)
            printf(" %.17g %.17g %.17g %.17g %.17g %.17g %.6g", X[i][0], X[i][1], U[i][0], U[i][1],
                   -U[2 * k - i][0], U[2 * k - i][1], G[i]);
        puts("");
        fflush(stdout);
    }
}
