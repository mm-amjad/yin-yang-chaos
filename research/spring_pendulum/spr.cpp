// spr k E N returns seed
#include "spr.h"
#include <array>
#include <algorithm>

// spr k E N M seed: islands of the reduced return map on theta=0, p_theta>0
int ret(Int &I, double &T, int n) {
    double yn[8], H, t0 = I.t;
    int sg = I.y[3] > 0 ? 1 : -1;
    double hi = 2 * PI;
    I.h = .05; // starts at theta=0, reflected so p_th>0
    I.step(yn, H);
    I.accept(yn, H);
    while (1) {
        I.step(yn, H);
        int w = 0;
        if (yn[1] >= hi)
            w = 1;
        else if (yn[1] <= 0)
            w = -1;
        if (w) {
            double tg = w > 0 ? hi : 0, a = 0, b = H, h = H;
            for (int i = 0; i < 60; i++) {
                I.trial(h, yn);
                double q = (yn[1] - tg) * w;
                if (fabs(q) < 1e-13)
                    break;
                if (q > 0)
                    b = h;
                else
                    a = h;
                double r = 1 + yn[0], v = yn[3] / (r * r);
                double nh = h - (yn[1] - tg) / v;
                if (!(nh > a && nh < b))
                    nh = .5 * (a + b);
                h = nh;
            }
            I.accept(yn, h);
            T = I.t - t0;
            return w;
        }
        I.accept(yn, H);
    }
}

int main(int c, char **a) {
    KS = atof(a[1]);
    double E = atof(a[2]);
    long N = atol(a[3]), M = atol(a[4]);
    std::mt19937_64 r(atoi(a[5]));
    std::uniform_real_distribution<double> U(0, 1);
    // disc: px^2/2 -(1+x)+k x^2/2 <= E
    double d = sqrt(1 + 2 * KS * (1 + E)), x0 = (1 - d) / KS, x1 = (1 + d) / KS, pm = 0;
    pm = sqrt(2 * (E + 1 + 1 / (2 * KS)));
    if (x0 < -.98)
        x0 = -.98;
    for (long i = 0; i < N; i++) {
        double y[8];
        double K;
        do {
            y[0] = x0 + (x1 - x0) * U(r);
            y[2] = pm * (2 * U(r) - 1);
            K = E + 1 + y[0] - .5 * KS * y[0] * y[0] - .5 * y[2] * y[2];
        } while (K <= 0);
        y[1] = 0;
        y[3] = (1 + y[0]) * sqrt(2 * K);
        y[4] = .3;
        y[5] = .1;
        y[6] = .4;
        y[7] = -.5;
        Int I;
        I.n = 8;
        I.tol = 1e-10;
        I.init(y);
        std::vector<double> X, P;
        double L = 0, TT = 0, Tm = 0;
        long up = 0;
        for (long n = 0; n < M; n++) {
            double T;
            int w = ret(I, T, 8);
            TT += T;
            Tm = fmax(Tm, T);
            up += w > 0;
            double z[8];
            for (int k = 0; k < 8; k++)
                z[k] = I.y[k];
            z[1] = 0;
            if (w < 0) {
                z[3] = -z[3];
                z[5] = -z[5];
                z[7] = -z[7];
            }
            double s = 0;
            for (int k = 4; k < 8; k++)
                s += z[k] * z[k];
            s = sqrt(s);
            L += log(s);
            for (int k = 4; k < 8; k++)
                z[k] /= s;
            I.init(z);
            X.push_back(z[0]);
            P.push_back(z[2]);
            if (n == 60 && L / TT > .2)
                goto next;
        }
        if (L / TT <
            8 * log(TT) / TT / 2 +
                .0) { // regular: period q minimising the longest jump under F^q, area of closed curve
            int bq = 0;
            double ba = 0, bs = 1e9;
            for (int q = 1; q <= 60; q++) {
                double sp = 0;
                for (long n = 0; n + q < M && n < 400; n++)
                    sp = fmax(sp, hypot(X[n + q] - X[n], P[n + q] - P[n]));
                if (sp < .55 * bs) {
                    bs = sp;
                    bq = q;
                }
            }
            double cx = 0, cy = 0;
            long m = 0;
            for (long n = 0; n < M; n += bq) {
                cx += X[n];
                cy += P[n];
                m++;
            }
            cx /= m;
            cy /= m;
            std::vector<std::array<double, 3>> v;
            for (long n = 0; n < M; n += bq) {
                double u = X[n] - cx, w = P[n] - cy;
                v.push_back({atan2(w, u), u, w});
            }
            std::sort(v.begin(), v.end());
            double A = 0, gap = 0;
            for (size_t j = 0; j < v.size(); j++) {
                auto &p = v[j], &q = v[(j + 1) % v.size()];
                A += .5 * (p[1] * q[2] - p[2] * q[1]);
                double g = q[0] - p[0];
                if (g < 0)
                    g += 2 * PI;
                gap = fmax(gap, g);
            }
            printf("%d %.6e %.5f %.5f %.4f %.3f %.6f %.6f\n", bq, fabs(A), Tm, TT / M, (double)up / M, gap,
                   L / TT, fabs(Ham(I.y) - E));
        }
    next:;
    }
    fprintf(stderr, "k %g E %g disc area %.4f\n", KS, E, 2 * PI * (E + 1 + 1 / (2 * KS)) / sqrt(KS));
}
