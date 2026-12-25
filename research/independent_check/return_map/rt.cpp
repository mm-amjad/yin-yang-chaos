// rt setup N seed K : uniform points of D whose code keeps alternating 1 5 1 5.. / 5 1 5 1.. (early exit), counts after k returns
#include "ret.h"
double EPS = 1e-15;

int main(int c, char **v) {
    Set S = load(v[1]);
    long N = atol(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    int KK = atoi(v[4]);
    std::uniform_real_distribution<double> U(-1, 1);
    std::vector<std::array<double, 4>> Y(N);
    for (auto &y : Y)
        while (!lift(S, U(r) * S.h.am, U(r) * S.Pm * 1.3, y.data()))
            ;
    std::vector<int> L(N), F(N);
#pragma omp parallel for schedule(dynamic, 32)
    for (long i = 0; i < N; i++) {
        double *y = Y[i].data(), T;
        int n = ret(S, y, T, 12.);
        F[i] = n;
        L[i] = 0;
        if (n != 1 && n != 5)
            continue;
        int k = 1;
        for (; k < KK; k++) {
            int want = n == 1 ? 5 : 1;
            n = ret(S, y, T, 12.);
            if (n != want)
                break;
        }
        L[i] = k;
    }
    printf("E %.4f N %ld\n", S.E, N);
    for (int k : {1, 2, 5, 10, 15, 20, 25, 30, 40, 60, 100, 200, 300})
        if (k <= KK) {
            long a = 0, b = 0;
            for (long i = 0; i < N; i++)
                if (L[i] >= k)
                    (F[i] == 1 ? a : b)++;
            printf("k %d start1 %ld (%.5f%%) start5 %ld (%.5f%%) sum %.5f%%\n", k, a, 100. * a / N, b,
                   100. * b / N, 100. * (a + b) / N);
        }
}
