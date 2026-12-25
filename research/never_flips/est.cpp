#include "sec.h"

// est m l E N tmax: uniform points of section theta1=0,theta1'>0; time to theta2=+-pi forwards / backwards, and stretch at that time
int main(int c, char **a) {
    setp(atof(a[1]), atof(a[2]));
    E = atof(a[3]);
    int N = atoi(a[4]);
    double tm = atof(a[5]);
    std::mt19937_64 r(5);
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    for (double t = -3.14; t < 3.15; t += .01)
        for (double p = 0; p < 60; p += .05) {
            double y[4];
            if (lift({t, p}, y))
                Pm = fmax(Pm, p);
        }
    for (int i = 0; i < N;) {
        P2 x = {U(r) * PI, U(r) * Pm};
        double y[4];
        if (!lift(x, y))
            continue;
        i++;
        double best[2] = {1e9, 1e9}, st[2] = {0, 0};
        for (int s = 0; s < 2; s++) {
            double G = 0;
            for (int v = 0; v < 2; v++) {
                Int I;
                I.n = 8;
                I.tol = 1e-9;
                double w[8] = {0, y[1], y[2], y[3], 0, 0, 0, 0};
                if (s) {
                    w[1] = -w[1];
                } // backwards = reversed motion: (theta1,theta2,p)->(-theta1,-theta2,p)
                double h = 1e-6;
                double y2[4];
                P2 x2 = x;
                x2[v] += h;
                if (!lift(x2, y2))
                    break;
                double sg = s ? -1 : 1;
                w[5] = sg * (y2[1] - y[1]) / h;
                w[6] = (y2[2] - y[2]) / h;
                w[7] = (y2[3] - y[3]) / h;
                I.init(w);
                double yn[8], H;
                while (I.t < tm) {
                    I.step(yn, H);
                    I.accept(yn, H);
                    if (fabs(yn[1]) > PI) {
                        best[s] = I.t;
                        break;
                    }
                }
                double q = 0;
                for (int k = 4; k < 8; k++)
                    q += I.y[k] * I.y[k] * (k < 6 ? 1 : .05);
                G = fmax(G, sqrt(q));
            }
            st[s] = G;
        }
        printf("%g %g %g %g\n", best[0], best[1], st[0], st[1]);
    }
}
