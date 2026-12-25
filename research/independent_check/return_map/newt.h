#include "ret.h"
#include <string>

struct FP {
    double a, P, T, R, err;
    std::string code;
};

#include <string>

// k returns, derivative, point
static bool Fk(const Set &S, double a, double P, int k, double *o, double &T, std::string &code) {
    double y[4];
    if (!lift(S, a, P, y))
        return false;
    Du<2> z[4];
    seed(S, y, z);
    T = 0;
    code = "";
    for (int j = 0; j < k; j++) {
        double t;
        int n = ret(S, z, t, 40.);
        if (n < 0)
            return false;
        T += t;
        code += std::to_string(n) + " ";
        double w[4] = {z[0].v, z[1].v, z[2].v, z[3].v};
        if (w[1] < 0 || w[1] > 2 * M_PI)
            return false;
    }
    Du<2> Q = z[2] + S.h.dR(z[0]) * z[3];
    o[0] = z[0].v;
    o[1] = Q.v;
    o[2] = z[0].d[0];
    o[3] = z[0].d[1];
    o[4] = Q.d[0];
    o[5] = Q.d[1];
    return true;
}

static bool newton(const Set &S, double a, double P, int k, FP &r, double cap = .1) {
    double o[6];
    for (int it = 0; it < 25; it++) {
        if (!Fk(S, a, P, k, o, r.T, r.code))
            return false;
        double X = o[0] - a, Y = o[1] - P;
        r.err = hypot(X, Y);
        if (r.err < 1e-10) {
            r.a = a;
            r.P = P;
            r.R = (2 - o[2] - o[5]) / 4;
            return true;
        }
        double A = o[2] - 1, D = o[5] - 1, d = A * D - o[3] * o[4];
        double u = -(D * X - o[3] * Y) / d, v = -(A * Y - o[4] * X) / d, n = hypot(u, v),
               q = std::min(1., cap / n);
        a += q * u;
        P += q * v;
    }
    return false;
}
