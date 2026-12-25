// isl2 m l s N T seed
#include "gen.h"
#include <algorithm>
#include <array>
// isl m l s N T seed : regular in-well orbits -> periodic orbit at the centre of the island.
// section theta1=0, theta1dot>0, canonical coords (theta2,p2)
double E;
typedef std::array<double, 2> P2;

void vel(const double *y, double &u, double &v) {
    double c = MK * cos(y[0] - y[1]), D = MA * MB - c * c;
    u = (MB * y[2] - c * y[3]) / D;
    v = (MA * y[3] - c * y[2]) / D;
}

bool lift(P2 x, double *y) { // solve p1 with u>0
    double c = MK * cos(x[0]), D = MA * MB - c * c,
           K = E + g1 + g2 * cos(x[0]); // K=(MB p1^2-2c p1p2+MA p2^2)/(2D)
    double b = c * x[1], q = b * b - MB * (MA * x[1] * x[1] - 2 * D * K);
    if (q <= 0)
        return false;
    y[0] = 0;
    y[1] = x[0];
    y[2] = (b + sqrt(q)) / MB;
    y[3] = x[1];
    return true;
}

// advance to next crossing of theta1=0 in direction dir (+1/-1); mk tracks min kinetic energy
bool cross(Int &I, int dir, double tm, double *mk = 0) {
    double yn[8], H;
    while (I.t < tm) {
        I.step(yn, H);
        double a = I.y[0], b = yn[0];
        if (mk) {
            double u, v;
            for (int j = 0; j < 1; j++) {
                vel(yn, u, v);
                *mk = fmin(*mk, .5 * (u * yn[2] + v * yn[3]));
            }
        }
        if (a * dir < 0 && b * dir >= 0) {
            double lo = 0, hi = H, h = H * a / (a - b);
            for (int i = 0; i < 60; i++) {
                I.trial(h, yn);
                double q = yn[0];
                if (fabs(q) < 1e-15)
                    break;
                if ((q > 0) == (a > 0))
                    lo = h;
                else
                    hi = h;
                double d[8];
                rhs(yn, d, 4);
                double nh = h - q / d[0];
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                if (fabs(nh - h) < 1e-17)
                    break;
                h = nh;
            }
            I.accept(yn, h);
            I.y[0] = 0;
            return true;
        }
        I.accept(yn, H);
    }
    return false;
}

bool Pq(P2 x, int q, P2 &o, double &T, double tol = 1e-12) {
    Int I;
    I.n = 4;
    I.tol = tol;
    double y[4];
    if (!lift(x, y))
        return false;
    I.init(y);
    I.h = .02;
    I.y[0] = 1e-300;
    for (int i = 0; i < q; i++)
        if (!cross(I, 1, 60. * q))
            return false;
    o = {I.y[1], I.y[3]};
    T = I.t;
    return true;
}

bool jac(P2 x, int q, double J[4]) {
    double h = 1e-6, T;
    for (int j = 0; j < 2; j++) {
        P2 a = x, b = x, u, v;
        a[j] += h;
        b[j] -= h;
        if (!Pq(a, q, u, T) || !Pq(b, q, v, T))
            return false;
        J[j] = (u[0] - v[0]) / (2 * h);
        J[2 + j] = (u[1] - v[1]) / (2 * h);
    }
    return true;
}

bool newton(P2 &x, int q, double &T, double &R, double &cl) {
    for (int i = 0; i < 12; i++) {
        P2 o;
        double J[4];
        if (!Pq(x, q, o, T) || !jac(x, q, J))
            return false;
        double u = o[0] - x[0], v = o[1] - x[1], a = J[0] - 1, b = J[1], c = J[2], d = J[3] - 1,
               D = a * d - b * c;
        cl = fmax(fabs(u), fabs(v));
        if (cl < 1e-9) {
            R = (2 - J[0] - J[3]) / 4;
            return true;
        }
        double dx = -(u * d - v * b) / D, dy = -(a * v - c * u) / D,
               s = fmin(1, .1 / fmax(fabs(dx), fabs(dy) / 3));
        x[0] += s * dx;
        x[1] += s * dy;
    }
    return false;
}

int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]);
    long N = atol(a[4]);
    double TM = atof(a[5]);
    setp(m, l);
    E = -(g1 - g2) * (1 - 2 * s);
    std::mt19937_64 r(atoi(a[6]));
    std::uniform_real_distribution<double> U(0, 1);
    double ca = (-E - g2) / g1, am = acos(fmax(-1, ca)), dm = sqrt(MA * MB);
    long nch = 0;

    struct O {
        double L;
        bool rot;
        double y[4];
    };

    std::vector<O> v;
    for (long i = 0; i < N; i++) {
        double q1, q2, D, K, C;
        do {
            q1 = am * (2 * U(r) - 1);
            q2 = 2 * PI * U(r);
            C = MK * cos(q1 - q2);
            D = sqrt(MA * MB - C * C);
            K = E + g1 * cos(q1) + g2 * cos(q2);
        } while (K <= 0 || U(r) * dm > D);
        double w = 2 * PI * U(r), R = sqrt(2 * K), q = sqrt(MA),
               y[8] = {q1, q2, q * R * cos(w), C / q * R * cos(w) + D / q * R * sin(w), .3, -.5, .7, .4};
        Int I;
        I.n = 8;
        I.tol = 1e-9;
        I.init(y);
        double yn[8], H, S = 0;
        O o;
        o.rot = 0;
        double lo = q2, hi = q2;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            lo = fmin(lo, I.y[1]);
            hi = fmax(hi, I.y[1]);
            double z = 0;
            for (int k = 4; k < 8; k++)
                z += I.y[k] * I.y[k];
            if (z > 1e4 || z < 1e-4) {
                z = sqrt(z);
                S += log(z);
                for (int k = 4; k < 8; k++) {
                    I.y[k] /= z;
                    I.k[0][k] /= z;
                }
                if (S > 28)
                    break;
            }
        }
        double z = 0;
        for (int k = 4; k < 8; k++)
            z += I.y[k] * I.y[k];
        o.L = S > 28 ? 9 : (S + .5 * log(z)) / TM;
        if (o.L == 9) {
            nch++;
            continue;
        }
        o.rot = hi - lo > 2 * PI;
        double sh = 2 * PI * round(q2 / (2 * PI));
        o.y[0] = q1;
        o.y[1] = q2 - 2 * PI * (q2 > PI);
        o.y[2] = y[2];
        o.y[3] = y[3];
        (void)sh;
        v.push_back(o);
    }
    double th = 8;
    int nr = 0, nw = 0;
    for (auto &o : v)
        (o.rot ? nr : nw)++;
    printf("# m %g l %g s %g E %.4f N %ld well %d rot %d\n", m, l, s, E, N, nw, nr);
    for (auto &o : v)
        if (o.rot)
            printf("rot L %.4f y %.6f %.6f %.6f %.6f\n", o.L, o.y[0], o.y[1], o.y[2], o.y[3]);
    for (auto &o : v)
        if (!o.rot) {
            Int I;
            I.n = 4;
            I.tol = 1e-10;
            I.init(o.y);
            std::vector<P2> p;
            bool ok = true;
            for (int i = 0; i < 1200 && ok; i++) {
                ok = cross(I, 1, 1e5);
                if (ok)
                    p.push_back({I.y[1], I.y[3]});
            }
            double sx = 0, sy = 0, mx = 0, my = 0;
            for (auto &x : p) {
                mx += x[0];
                my += x[1];
            }
            mx /= p.size();
            my /= p.size();
            for (auto &x : p) {
                sx += pow(x[0] - mx, 2);
                sy += pow(x[1] - my, 2);
            }
            sx = sqrt(sx / p.size());
            sy = sqrt(sy / p.size());
            bool f = false;
            for (int q = 1; q <= 30 && !f; q++) {
                double ax = 0, ay = 0;
                int n = 0;
                for (size_t i = 0; i < p.size(); i += q) {
                    ax += p[i][0];
                    ay += p[i][1];
                    n++;
                }
                ax /= n;
                ay /= n;
                double e = 0, em = 0;
                for (size_t i = 0; i < p.size(); i += q) {
                    double d = hypot((p[i][0] - ax) / sx, (p[i][1] - ay) / sy);
                    e += d * d;
                    em = fmax(em, d);
                }
                e = sqrt(e / n);
                if (q > 1 && e > .7)
                    continue;
                P2 x = {ax, ay};
                double T, R, cl;
                if (!newton(x, q, T, R, cl))
                    continue;
                double off = hypot((x[0] - ax) / sx, (x[1] - ay) / sy);
                if (off > em || R <= 0 || R >= 1)
                    continue;
                // winding of subsequence about the centre: distances never small and angle rotates
                double wd = 0, pa = 0;
                bool st = true;
                for (size_t i = 0; i < p.size(); i += q) {
                    double A = atan2((p[i][1] - x[1]) / sy, (p[i][0] - x[0]) / sx);
                    if (i) {
                        double d = A - pa;
                        d -= 2 * PI * round(d / (2 * PI));
                        wd += fabs(d);
                    }
                    pa = A;
                }
                (void)st;
                if (wd < 6)
                    continue;
                // divisor reduction: least q
                int q0 = q;
                for (int d = 1; d < q; d++)
                    if (q % d == 0) {
                        P2 o;
                        double t;
                        Pq(x, d, o, t);
                        if (hypot(o[0] - x[0], o[1] - x[1]) < 1e-6) {
                            q0 = d;
                            break;
                        }
                    }
                Int K;
                K.n = 4;
                K.tol = 1e-11;
                double y[4];
                lift(x, y);
                K.init(y);
                K.h = .01;
                K.y[0] = 1e-300;
                double mk = 1e9;
                bool par = false;
                for (int i = 0; i < q0; i++) {
                    cross(K, -1, 1e3, &mk);
                    if (hypot(K.y[1] + x[0], K.y[3] + x[1]) < 1e-5)
                        par = true;
                    cross(K, 1, 1e3, &mk);
                }
                printf("q %d (%d) T %.5f R %.5f x %.5f %.5f par %d minK %.3f spread %.3f L %.4f\n", q, q0, T,
                       R, x[0], x[1], par, mk, e, o.L);
                f = true;
            }
            if (!f)
                printf("none L %.4f mean %.3f %.3f sx %.3f sy %.3f\n", o.L, mx, my, sx, sy);
            fflush(stdout);
        }
}
