// first_code h.txt e.txt points
// The same points with the code in multiple_returns
#include "../../multiple_returns/facl.h"
#define main fm
#undef main

bool lap(double *y, int &n, int &dir, double &T) {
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
            T = I.t + h;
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
    f = fopen(a[3], "r");
    double x, P;
    while (fscanf(f, "%lf%lf", &x, &P) == 2) {
        double y[4], T = 0;
        if (!lift(x, P, E, y)) {
            puts("-9 0 0 0");
            continue;
        }
        int n = 0, d = 0;
        if (!lap(y, n, d, T))
            n = -1;
        printf("%d %.9f %.12f %.12f\n", n, T, y[0], y[2] + dG(y[0]) * y[3]);
    }
}
