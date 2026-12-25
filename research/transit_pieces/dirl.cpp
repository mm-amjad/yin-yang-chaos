// dirl <h file> <e file> N K : of N uniform points of D, fraction whose first k returns are all direct (one crossing of the disc of e)
#include "partl.h"

int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    if (fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG) != 6)
        return 1;
    for (int i = 0; i < NG; i++)
        if (fscanf(f, "%lf", Gc + i) != 1)
            return 1;
    XM = xm;
    f = fopen(a[2], "r");
    int ne;
    if (fscanf(f, "%d", &ne) != 1)
        return 1;
    ex.resize(ne);
    ey.resize(ne);
    for (int i = 0; i < ne; i++)
        if (fscanf(f, "%lf%lf", &ex[i], &ey[i]) != 2)
            return 1;
    int N = atoi(a[3]), K = atoi(a[4]);
    std::mt19937_64 r(3);
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    {
        double y[4];
        for (int i = -50; i <= 50; i++)
            for (double P = 0; P < 40; P += .02)
                if (lift(i / 50. * xm, P, E, y))
                    Pm = fmax(Pm, P);
    }
    std::vector<int> h(K + 1, 0);
    for (int i = 0; i < N; i++) {
        double y[4];
        while (!lift(U(r) * xm, U(r) * Pm * 1.02, E, y))
            ;
        int k = 0;
        for (; k < K; k++) {
            int n = 0, d = 0;
            if (!lap(y, n, d) || n != 1)
                break;
        }
        h[k]++;
    }
    double s = N;
    printf("E %.3f", E);
    for (int k = 0; k <= K; k++) {
        if (k == 1 || k == 2 || k == 4 || k == 8 || k == 16 || k == 32 || k == 64)
            printf(" k%d %.4f", k, s / N);
        s -= h[k];
    }
    puts("");
}
