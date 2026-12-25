// gen_pts setup N seed
// Random points of D
#include "ret.h"
double EPS = 1e-17;

int main(int c, char **v) {
    Set S = load(v[1]);
    int N = atoi(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    std::uniform_real_distribution<double> U(-1, 1);
    for (int i = 0; i < N;) {
        double a = U(r) * S.h.am, P = U(r) * S.Pm * 1.3, y[4];
        if (!lift(S, a, P, y))
            continue;
        i++;
        printf("%.17g %.17g\n", a, P);
    }
}
