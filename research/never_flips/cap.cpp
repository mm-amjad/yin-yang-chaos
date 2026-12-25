// Upper bound, in interval arithmetic, for the motion in which the second rod never turns over (theta2 never reaches +-pi), uniform rods, one energy.
// Section theta1=0, theta1'>0, |theta2|<pi, coordinates (theta2,p2). usage: cap m_num m_den l_num l_den E_num E_den maxlevel part parts [grid]
// Every cell is either PROVED, meaning settled (all its orbits, forwards or backwards in time, reach theta2=+-pi: checked in interval arithmetic, CAPD),
// OUT (no point of the energy surface) or LEFT. Never-flipping orbits can only meet LEFT cells.
// Time reversal (theta1,theta2,p1,p2,t)->(-theta1,-theta2,p1,p2,-t) maps the section to itself with theta2->-theta2, so theta2>=0 suffices.
#include "sec.h"
#include <iostream>
#include "capd/capdlib.h"
using namespace capd;
using std::string;
interval iA, iB, iK, iG1, iG2, iE;

int state(const interval &t, const interval &q, interval &p, interval &dt,
          interval &dq) { // -1 outside, 0 undecided, 1 inside
    interval c = iK * cos(t), D = iA * iB - sqr(c), k = iE + iG1 + iG2 * cos(t),
             disc = sqr(c * q) - iB * (iA * sqr(q) - interval(2) * D * k);
    if (disc < 0.)
        return -1;
    if (!(disc > 0.))
        return 0;
    p = (c * q + sqrt(disc)) / iB;
    interval u = (iB * p - c * q) / D, v = (iA * q - c * p) / D;
    if (!(u > 0.))
        return 0;
    dt = -(iK * sin(t) * u * v + iG2 * sin(t)) / u;
    dq = -v / u;
    return 1;
}

double KQ = 1;
double TM = 12;

// ordinary integration from the centre: time to flip and the size of the image of the half-widths
bool scout(double x, double y, double hx, double hy, int s, double &T, double &gx, double &gy) {
    double w0[4];
    if (!lift({x, y}, w0))
        return false;
    double g[2], h[2] = {hx, hy};
    for (int v = 0; v < 2; v++) {
        double d = 1e-7, w1[4];
        P2 z = {x, y};
        z[v] += d;
        if (!lift(z, w1)) {
            return false;
        }
        double sg = s ? -1 : 1;
        Int I;
        I.n = 8;
        I.tol = 1e-7;
        double w[8] = {0,
                       sg * w0[1],
                       w0[2],
                       w0[3],
                       0,
                       sg * (w1[1] - w0[1]) / d * h[v],
                       (w1[2] - w0[2]) / d * h[v],
                       (w1[3] - w0[3]) / d * h[v]};
        I.init(w);
        double yn[8], H, q = 0;
        bool ok = false;
        while (I.t < TM) {
            I.step(yn, H);
            I.accept(yn, H);
            q = fabs(I.y[4]) + fabs(I.y[5]);
            if (fabs(I.y[1]) > PI + .3) {
                ok = true;
                break;
            }
            if (q > 5 * KQ)
                return false;
        }
        if (!ok)
            return false;
        g[v] = q;
        T = I.t;
    }
    gx = g[0];
    gy = g[1];
    return true;
}

int main(int c, char **a) {
    auto q = [&](int i) { return interval(atof(a[i])) / interval(atof(a[i + 1])); };
    interval m = q(1), l = q(3), g = interval(981) / interval(100);
    iE = q(5);
    int ml = atoi(a[7]), part = atoi(a[8]), parts = atoi(a[9]), gr = c > 10 ? atoi(a[10]) : 64;
    double kap = c > 11 ? atof(a[11]) : .5;
    KQ = kap;
    iA = interval(1) / interval(3) + m;
    iB = m * l * l / interval(3);
    iK = m * l / interval(2);
    iG1 = (interval(1) / interval(2) + m) * g;
    iG2 = m * l / interval(2) * g;
    setp(atof(a[1]) / atof(a[2]), atof(a[3]) / atof(a[4]));
    E = atof(a[5]) / atof(a[6]);
    string U = "((B*p-K*cos(x-y)*q)/(A*B-K^2*cos(x-y)^2))", V = "((A*q-K*cos(x-y)*p)/(A*B-K^2*cos(x-y)^2))";
    IMap f("par:A,B,K,G,F;var:x,y,p,q;fun:" + U + "," + V + ",-K*sin(x-y)*" + U + "*" + V +
           "-G*sin(x),K*sin(x-y)*" + U + "*" + V + "-F*sin(y);");
    f.setParameter("A", iA);
    f.setParameter("B", iB);
    f.setParameter("K", iK);
    f.setParameter("G", iG1);
    f.setParameter("F", iG2);
    IOdeSolver S(f, 8);
    S.setAbsoluteTolerance(1e-7);
    S.setRelativeTolerance(1e-7);
    double Pm = 0;
    for (double t = 0; t < 3.15; t += .01)
        for (double p = 0; p < 200; p += .05) {
            double y[4];
            if (lift({t, p}, y))
                Pm = fmax(Pm, p);
        }
    Pm += .1;
    // cells: exact dyadic fractions of [0,PIU]x[-Pm,Pm]; PIU>pi, the strip beyond pi only adds area to LEFT or PROVED, both harmless
    double PIU = 3.1415926535897936;
    interval ipi = interval::pi();
    double area[3] = {0, 0, 0};
    long cnt[3] = {0, 0, 0}, tr = 0;

    struct Cell {
        double x0, x1, y0, y1;
        int lev;
    };

    for (int k = part; k < gr * gr; k += parts) {
        int i = k % gr, j = k / gr;
        std::vector<Cell> st = {
            {PIU * i / gr, PIU * (i + 1) / gr, -Pm + 2 * Pm * j / gr, -Pm + 2 * Pm * (j + 1) / gr, 0}};
        while (!st.empty()) {
            Cell C = st.back();
            st.pop_back();
            interval X(C.x0, C.x1), Y(C.y0, C.y1), p, dt, dq;
            double ar = (C.x1 - C.x0) * (C.y1 - C.y0) / (PIU * 2 * Pm);
            int s = state(X, Y, p, dt, dq);
            if (s < 0) {
                area[0] += ar;
                cnt[0]++;
                continue;
            }
            double hx = (C.x1 - C.x0) / 2, hy = (C.y1 - C.y0) / 2, mx = (C.x0 + C.x1) / 2,
                   my = (C.y0 + C.y1) / 2, bg = 1e9, bx = 0, by = 0;
            int dir = -1;
            for (int d = 0; d < 2; d++) {
                double T, gx, gy;
                if (scout(mx, my, hx, hy, d, T, gx, gy) && gx + gy < bg) {
                    bg = gx + gy;
                    bx = gx;
                    by = gy;
                    dir = d;
                }
            }
            bool done = false;
            if (s > 0 && dir >= 0 && bg < kap) {
                tr++;
                try {
                    interval p0, t1, t2;
                    state(interval(mx), interval(my), p0, t1, t2);
                    double sg = dir ? -1 : 1;
                    IVector x0({interval(0.), interval(sg * mx), p0, interval(my)}),
                        r0({interval(0.), X - mx, Y - my, interval(0.)}), r(4);
                    IMatrix M(4, 4);
                    for (int i = 0; i < 4; i++)
                        for (int j = 0; j < 4; j++)
                            M[i][j] = 0.;
                    M[0][0] = 1.;
                    M[1][1] = sg;
                    M[2][1] = dt.mid();
                    M[2][2] = dq.mid();
                    M[3][2] = 1.;
                    M[2][3] = 1.;
                    for (int i = 0; i < 4; i++)
                        r[i] = 0.;
                    r[2] = (dt - dt.mid()) * (X - mx) + (dq - dq.mid()) * (Y - my);
                    C0Rect2Set W(x0, M, r0, r);
                    for (int n = 0; n < 4000; n++) {
                        W.move(S);
                        IVector z = IVector(W);
                        if (z[1] > ipi || z[1] < -ipi) {
                            done = true;
                            break;
                        }
                        double wd = (z[1].rightBound() - z[1].leftBound());
                        if (wd > 2.5 || W.getCurrentTime() > TM + 1)
                            break;
                    }
                } catch (std::exception &e) {
                }
            }
            if (done) {
                area[1] += ar;
                cnt[1]++;
                continue;
            }
            if (C.lev >= ml) {
                area[2] += ar;
                cnt[2]++;
                continue;
            }
            bool sx;
            if (dir >= 0)
                sx = bx > by;
            else
                sx = (C.lev % 2 == 0);
            if (sx) {
                st.push_back({C.x0, mx, C.y0, C.y1, C.lev + 1});
                st.push_back({mx, C.x1, C.y0, C.y1, C.lev + 1});
            } else {
                st.push_back({C.x0, C.x1, C.y0, my, C.lev + 1});
                st.push_back({C.x0, C.x1, my, C.y1, C.lev + 1});
            }
        }
    }
    printf("%.15g %.15g %.15g %ld %ld %ld %ld\n", area[0], area[1], area[2], cnt[0], cnt[1], cnt[2], tr);
}
