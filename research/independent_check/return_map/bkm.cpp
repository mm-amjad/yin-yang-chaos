// bkm setup N seed scalefactor : fraction of D where the cone condition for blocks of k returns fails, k=1,2,3
#include "ret.h"
double EPS = 1e-16;

struct M2 {
    double a, b, c, d;
};

static M2 mul(M2 m, M2 p) {
    return {m.a * p.a + m.b * p.c, m.a * p.b + m.b * p.d, m.c * p.a + m.d * p.c, m.c * p.b + m.d * p.d};
}

// singular data by eigenvectors of M^T M and M M^T
static double sing(M2 m, double &out, double &in) {
    double p = m.a * m.a + m.c * m.c, q = m.a * m.b + m.c * m.d, r = m.b * m.b + m.d * m.d;
    double th = .5 * atan2(2 * q, p - r); // most expanded input
    double x = cos(th), y = sin(th), X = m.a * x + m.b * y, Y = m.c * x + m.d * y;
    out = atan2(Y, X);
    in = th + M_PI / 2;
    return hypot(X, Y);
}

int main(int c, char **v) {
    Set S = load(v[1]);
    long N = atol(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    double sf = atof(v[4]);
    std::uniform_real_distribution<double> U(-1, 1);
    // area of D by quadrature of the P-extent
    double A = 0;
    int nq = 4000;
    for (int i = 0; i < nq; i++) {
        double a = S.h.am * sin(M_PI * ((i + .5) / nq - .5)),
               w = S.h.am * cos(M_PI * ((i + .5) / nq - .5)) * M_PI / nq, G = S.h.f(a), d = S.h.d(a),
               cc = cos(a - M_PI - G), V = -1.5 * g0 * cos(a) - .5 * g0 * cos(M_PI + G);
        A += w * 2 * sqrt(std::max(0., 2 * (S.E - V) * (4. / 3 + cc * d + d * d / 3)));
    }
    double sc = sqrt(A / M_PI) / S.h.am * sf;
    std::vector<std::array<double, 4>> Y(N);
    for (auto &y : Y)
        while (!lift(S, U(r) * S.h.am, U(r) * S.Pm * 1.3, y.data()))
            ;
    long bad[4] = {0, 0, 0, 0}, fail = 0;
    double T9[4] = {0, 0, 0, 0};
#pragma omp parallel for schedule(dynamic, 32) reduction(+ : bad[ : 4], fail)
    for (long i = 0; i < N; i++) {
        double y[4];
        for (int k = 0; k < 4; k++)
            y[k] = Y[i][k];
        M2 g[9];
        bool ok = true;
        for (int j = 0; j < 9; j++) {
            Du<2> z[4];
            seed(S, y, z);
            double T;
            if (ret(S, z, T) < 0) {
                ok = false;
                break;
            }
            Du<2> P = z[2] + S.h.dR(z[0]) * z[3];
            g[j] = {z[0].d[0], z[0].d[1] * sc * sc, P.d[0] / sc / sc, P.d[1]};
            for (int k = 0; k < 4; k++)
                y[k] = z[k].v;
        }
        if (!ok) {
            fail++;
            continue;
        }
        for (int k = 1; k <= 3; k++) {
            double s[3], o[3], in[3];
            for (int b = 0; b < 3; b++) {
                M2 m = g[b * k];
                for (int j = 1; j < k; j++)
                    m = mul(g[b * k + j], m);
                s[b] = sing(m, o[b], in[b]);
            }
            auto an = [](double p, double q) { return asin(std::min(1., fabs(sin(p - q)))); };
            double t1 = an(o[0], in[1]), t2 = an(o[1], in[2]);
            bool good = s[1] * sin(t1 / 2) > 1 && s[1] * s[1] * tan(t1 / 2) * tan(t2 / 2) >= 1;
            if (!good)
                bad[k]++;
        }
    }
    printf("E %.3f area D %.6f N %ld fail %ld", S.E, A, N, fail);
    for (int k = 1; k <= 3; k++) {
        double p = bad[k] / (double)(N - fail);
        printf(" B%d %.3f%% +- %.3f", k, 100 * p, 100 * sqrt(p * (1 - p) / N));
    }
    puts("");
}
