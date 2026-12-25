// isl <h file> <e file> x P half n cycles n1 n2 .. : n x n grid in a square round (x,P) (rounded coordinates, half side = half * radius of D).
// Which starts keep the code n1 n2 .. for the given number of cycles? Prints the island's share of D (one of its copies) and whether it reaches the edge.
#include "facl.h"

bool lap(double *y, int &n, int &dir) {
    Int I;
    I.n = 4;
    I.tol = 1e-9;
    I.init(y);
    I.h = .02;
    double yn[8], H;
    n = 0;
    bool left = false;
    double qa = wr(I.y[1] - fe(I.y[0]));
    while (I.t < 3000) {
        I.step(yn, H);
        double a = sec(I.y) / (2 * PI), b = sec(yn) / (2 * PI);
        if (left && floor(a) != floor(b)) {
            dir = b > a ? 1 : -1;
            double tgt = 2 * PI * (dir > 0 ? floor(b) : floor(a)), lo = 0, hi = H, h = H / 2;
            for (int it = 0; it < 50; it++) {
                I.trial(h, yn);
                double q = sec(yn) - tgt;
                if (fabs(q) < 1e-13)
                    break;
                if ((q > 0) == (dir > 0))
                    hi = h;
                else
                    lo = h;
                double u, v;
                vel(yn, u, v);
                double nh = h - q / (v - dG(yn[0]) * u);
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                h = nh;
            }
            for (int k = 0; k < 4; k++)
                y[k] = yn[k];
            reduce(y, dir, 4);
            return true;
        }
        I.accept(yn, H);
        if (fabs(b - round(b)) > 1e-3)
            left = true;
        double qb = wr(yn[1] - fe(yn[0]));
        if (qa * qb < 0 && fabs(qa - qb) < PI)
            n++;
        qa = qb;
    }
    return false;
}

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
    SC = sqrt(S / PI) / xm;
    double R0 = sqrt(S / PI), x0 = atof(a[3]), P0 = atof(a[4]), H = atof(a[5]) * R0;
    int n = atoi(a[6]), C = atoi(a[7]);
    long in = 0, edge = 0;
    for (int i = 0; i < n; i++)
        for (int j = 0; j < n; j++) {
            double y[4], u = (2 * (i + .5) / n - 1) * H, v = (2 * (j + .5) / n - 1) * H;
            if (!lift(x0 + u / SC, P0 + v * SC, E, y))
                continue;
            bool ok = true;
            for (int k = 0; k < C && ok; k++)
                for (int q = 8; q < c && ok; q++) {
                    int m = 0, d = 0;
                    ok = lap(y, m, d) && m == atoi(a[q]);
                }
            if (ok) {
                in++;
                if (i == 0 || j == 0 || i == n - 1 || j == n - 1)
                    edge++;
            }
        }
    printf("E %.4f island %ld of %d cells, share of D %.3e, edge %ld\n", E, in, n * n,
           in * 4 * H * H / (n * (double)n) / S, edge);
}
