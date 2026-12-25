// regenerate the liou starts, take given indices, print successive e-crossing numbers, return times and disc points
#include "ret.h"
double EPS = 1e-17;

int main(int c, char **v) {
    Set S = load(v[1]);
    double E = S.E;
    long N = atol(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    std::uniform_real_distribution<double> U(-1, 1);
    long id = 0;
    while (id < N) {
        double a = M_PI * U(r), b = M_PI * U(r), K = E + 1.5 * g0 * cos(a) + .5 * g0 * cos(b);
        if (K <= 0)
            continue;
        double cc = cos(a - b) / 2, det = 4. / 9 - cc * cc;
        if (fabs(U(r)) * (2. / 3) > sqrt(det))
            continue;
        double ph = M_PI * U(r), l = sqrt(4. / 3), m = cc / l, n = sqrt(1. / 3 - m * m), q = sqrt(2 * K);
        double y[4] = {a, b, q * l * cos(ph), q * (m * cos(ph) + n * sin(ph))};
        for (int k = 0; k < 4; k++)
            U(r);
        long me = id++;
        for (int j = 4; j < c; j++)
            if (atol(v[j]) == me) {
                double T;
                ret(S, y, T);
                printf("index %ld:", me);
                std::vector<std::array<double, 3>> o;
                double tt = 0;
                int nr = 0;
                for (int k = 0; k < 400; k++) {
                    int n = ret(S, y, T);
                    tt += T;
                    nr++;
                    if (k < 24)
                        printf(" %d", n);
                    if (k < 8)
                        o.push_back({y[0], Pof(S, y), T});
                }
                printf(" | mean return time %.4f\n", tt / nr);
                for (auto &z : o)
                    printf("   a %.5f P %.5f T %.4f\n", z[0], z[1], z[2]);
            }
    }
}
