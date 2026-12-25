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
