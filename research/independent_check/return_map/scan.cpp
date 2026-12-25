// scan setup k N seed Rmax: Newton from random points of D, list distinct k-return fixed points with |R|<Rmax
#include "newt.h"
#include <map>
double EPS = 1e-15;

int main(int c, char **v) {
    Set S = load(v[1]);
    int k = atoi(v[2]);
    long N = atol(v[3]);
    std::mt19937_64 r(atoi(v[4]));
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<std::array<double, 2>> p;
    double y[4];
    while ((long)p.size() < N) {
        double a = U(r) * S.h.am, P = U(r) * S.Pm * 1.3;
        if (lift(S, a, P, y))
            p.push_back({a, P});
    }
    std::map<std::pair<long, long>, FP> m;
#pragma omp parallel for schedule(dynamic, 8)
    for (long i = 0; i < N; i++) {
        FP f;
        if (newton(S, p[i][0], p[i][1], k, f)) {
#pragma omp critical
            m[{lround(f.T * 1e5), lround(f.R * 1e3)}] = f;
        }
    }
    int n = 0;
    for (auto &q : m)
        if (fabs(q.second.R) < atof(v[5])) {
            FP &f = q.second;
            printf("  a %.6f P %.6f T %.5f R %.4f code %s\n", f.a, f.P, f.T, f.R, f.code.c_str());
            n++;
        }
    printf("E %.3f k %d: %zu distinct orbits, %d listed\n", S.E, k, m.size(), n);
}
