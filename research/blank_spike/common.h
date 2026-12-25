#include "flow_e.h"
static double E0;

inline void load() {
    int n;
    FILE *f = fopen("e_section.txt", "r");
    if (!f || fscanf(f, "%lf%lf%d", &E0, &XM, &n) != 3)
        exit(1);
    FV.resize(n + 1);
    FS.resize(n + 1);
    for (int i = 0; i <= n; i++)
        if (fscanf(f, "%lf%lf", &FV[i], &FS[i]) != 2)
            exit(1);
    fclose(f);
}

// state on the section at (x,P); sheet=+1: theta2-f(theta1) increasing, -1: decreasing
inline bool lift2(double x, double P, int sheet, double *y) {
    if (fabs(x) >= XM)
        return false;
    if (sheet > 0)
        return lift(x, P, E0, y);
    if (!lift(x, -P, E0, y))
        return false;
    y[2] = -y[2];
    y[3] = -y[3];
    return true;
}

// advance to the next crossing of theta2=f(theta1)+2 pi k; returns its direction (0 on timeout). If restart, the state is on the section now.
struct Walker {
    Int I;
    long cell;

    void start(const double *y, int n, double tol, int sheet) {
        I.n = n;
        I.tol = tol;
        I.init(y);
        double s = sec(y) / (2 * PI);
        cell = sheet ? (sheet > 0 ? lround(s) : lround(s) - 1) : (long)floor(s);
    }

    int next(double tmax) {
        double yn[8], H, t0 = I.t;
        while (I.t - t0 < tmax) {
            I.step(yn, H);
            long c1 = (long)floor(sec(yn) / (2 * PI));
            if (c1 != cell) {
                int dir = c1 > cell ? 1 : -1;
                double tgt = 2 * PI * (dir > 0 ? cell + 1 : cell), lo = 0, hi = H, h = H * .5, hs = I.h;
                for (int it = 0; it < 80; it++) {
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
                    if (fabs(nh - h) < 1e-15)
                        break;
                    h = nh;
                }
                I.accept(yn, h);
                I.h = hs;
                cell += dir;
                return dir;
            }
            I.accept(yn, H);
        }
        return 0;
    }
};
