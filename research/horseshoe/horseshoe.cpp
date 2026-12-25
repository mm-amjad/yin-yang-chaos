// Interval-arithmetic check for a topological horseshoe for the uniform-rod double pendulum.
// usage: horseshoe chain.txt m_num m_den l_num l_den E_num E_den a0 b0 a b pieces
// Section theta1=0, theta1'>0, coordinates (theta2,p2); p1 is fixed by H=E. All inequalities below are checked in interval arithmetic (CAPD).
#include <iostream>
#include <fstream>
#include <iomanip>
#include "capd/capdlib.h"
using namespace capd;
using namespace std;
interval A, B, K, G1, G2, En;

// p1(theta2,p2) and its gradient on the energy surface at theta1=0 (positive root)
struct P1 {
    interval p, dt, dp;
};

P1 lift(const interval &t, const interval &q) {
    interval c = K * cos(t), D = A * B - sqr(c), k = En + G1 + G2 * cos(t);
    interval disc = sqr(c * q) - B * (A * sqr(q) - interval(2) * D * k);
    if (!(disc > 0.))
        throw runtime_error("outside energy surface");
    P1 r;
    r.p = (c * q + sqrt(disc)) / B;
    interval u = (B * r.p - c * q) / D, v = (A * q - c * r.p) / D;
    if (!(u > 0.))
        throw runtime_error("section not transverse");
    // dH=0: u dp1 + v dp2 + H_theta2 dtheta2=0, H_theta2=-p2' = -(K sin(-theta2) u v - G2 sin theta2)
    interval Ht = K * sin(t) * u * v + G2 * sin(t);
    r.dt = -Ht / u;
    r.dp = -v / u;
    return r;
}

struct HSet {
    interval x, y, u1, u2, s1, s2;
    double a, b;
};

int main(int argc, char **argv) {
    cout << setprecision(6);
    try {
        auto q = [&](int i) { return interval(atof(argv[i])) / interval(atof(argv[i + 1])); };
        interval m = q(2), l = q(4), g = interval(981) / interval(100);
        En = q(6);
        double a0 = atof(argv[8]), b0 = atof(argv[9]), a = atof(argv[10]), b = atof(argv[11]);
        int np = atoi(argv[12]);
        A = interval(1) / interval(3) + m;
        B = m * l * l / interval(3);
        K = m * l / interval(2);
        G1 = (interval(1) / interval(2) + m) * g;
        G2 = m * l / interval(2) * g;
        string U = "((B*p-K*cos(x-y)*q)/(A*B-K^2*cos(x-y)^2))",
               V = "((A*q-K*cos(x-y)*p)/(A*B-K^2*cos(x-y)^2))";
        IMap f("par:A,B,K,G,F;var:x,y,p,q;fun:" + U + "," + V + ",-K*sin(x-y)*" + U + "*" + V +
               "-G*sin(x),K*sin(x-y)*" + U + "*" + V + "-F*sin(y);");
        f.setParameter("A", A);
        f.setParameter("B", B);
        f.setParameter("K", K);
        f.setParameter("G", G1);
        f.setParameter("F", G2);
        IOdeSolver solver(f, 20);
        solver.setAbsoluteTolerance(1e-16);
        solver.setRelativeTolerance(1e-16);
        ICoordinateSection sec(4, 0);
        IPoincareMap P(solver, sec, poincare::MinusPlus);
        ifstream in(argv[1]);
        int n;
        in >> n;
        vector<HSet> N(n);
        for (int i = 0; i < n; i++) {
            double v[7];
            for (double &w : v)
                in >> w;
            N[i] = {v[0], v[1], v[2], v[3], v[4], v[5], i ? a : a0, i == 1 ? 1.5 * b : i ? b : b0};
        }
        // image of the piece X x Y (coordinates in [-1,1]^2) of N[i] in the coordinates of N[j]:
        // P(c + v) lies in P(c) + DP(piece) v (mean value theorem), c = centre of the piece
        auto image = [&](int i, int j, interval X, interval Y) {
            const HSet &s = N[i];
            const HSet &t = N[j];
            interval mx = X.mid(), my = Y.mid();
            interval cx = s.x + s.u1 * s.a * mx + s.s1 * s.b * my,
                     cy = s.y + s.u2 * s.a * mx + s.s2 * s.b * my;
            interval rx = (X - mx) * s.a, ry = (Y - my) * s.b;
            interval tx = cx + s.u1 * rx + s.s1 * ry, ty = cy + s.u2 * rx + s.s2 * ry;
            P1 c = lift(cx, cy), w = lift(tx, ty);
            interval T;
            IVector pc({interval(0.), cx, c.p, cy});
            C0HOTripletonSet Sc(pc);
            IVector o = P(Sc, T, 1);
            IVector full({interval(0.), tx, intervalHull(w.p, w.p), ty});
            C1Rect2Set S1(full);
            IMatrix Mon(4, 4);
            IVector y = P(S1, Mon, T, 1);
            IMatrix D = P.computeDP(y, Mon, T);
            // tangent vectors of the energy surface along the unstable and stable frame directions
            interval lu = w.dt * s.u1 + w.dp * s.u2, ls = w.dt * s.s1 + w.dp * s.s2;
            auto col = [&](int r, interval e1, interval l1, interval e2) {
                return D(r, 2) * e1 + D(r, 3) * l1 + D(r, 4) * e2;
            };
            interval a11 = col(2, s.u1, lu, s.u2), a12 = col(2, s.s1, ls, s.s2), a21 = col(4, s.u1, lu, s.u2),
                     a22 = col(4, s.s1, ls, s.s2);
            interval det = t.u1 * t.s2 - t.s1 * t.u2, dx = o[1] - t.x, dy = o[3] - t.y;
            interval U =
                ((t.s2 * dx - t.s1 * dy) + (t.s2 * a11 - t.s1 * a21) * rx + (t.s2 * a12 - t.s1 * a22) * ry) /
                det / t.a;
            interval W =
                ((t.u1 * dy - t.u2 * dx) + (t.u1 * a21 - t.u2 * a11) * rx + (t.u1 * a22 - t.u2 * a12) * ry) /
                det / t.b;
            return make_pair(U, W);
        };
        // N[i] => N[j]: whole image inside |stable|<1 and the two exit edges mapped to opposite sides |unstable|>1
        auto covers = [&](int i, int j) {
            bool ok = true;
            interval full(-1, 1);
            interval wy(0), L(0), R(0);
            bool first = true;
            for (int k = 0; k < np; k++) {
                interval X = interval(-1) + interval(2) * interval(k, k + 1) / interval(np);
                auto o = image(i, j, X, full);
                ok = ok && o.second < 1. && o.second > -1.;
                if (first)
                    wy = o.second;
                else
                    wy = intervalHull(wy, o.second);
                first = false;
            }
            L = image(i, j, interval(-1), full).first;
            R = image(i, j, interval(1), full).first;
            bool e = (L < -1. && R > 1.) || (L > 1. && R < -1.);
            cout << "N" << i << " => N" << j << "  stable range " << wy << "  left edge " << L
                 << "  right edge " << R << "  " << (ok && e ? "VERIFIED" : "failed") << endl;
            return ok && e;
        };
        bool all = covers(0, 0);
        for (int i = 0; i < n; i++)
            all = covers(i, (i + 1) % n) && all;
        // N0 and N1 must be disjoint, so that the two loops are different
        {
            const HSet &s = N[1];
            interval f1(-1, 1);
            interval dx = s.x + s.u1 * s.a * f1 + s.s1 * s.b * f1 - N[0].x,
                     dy = s.y + s.u2 * s.a * f1 + s.s2 * s.b * f1 - N[0].y,
                     det = N[0].u1 * N[0].s2 - N[0].s1 * N[0].u2;
            interval ux = (dx * N[0].s2 - dy * N[0].s1) / det / N[0].a,
                     uy = (dy * N[0].u1 - dx * N[0].u2) / det / N[0].b;
            bool d = ux > 1. || ux < -1. || uy > 1. || uy < -1.;
            cout << "N0 and N1 disjoint: " << (d ? "VERIFIED" : "failed") << endl;
            all = all && d;
        }
        cout << (all ? "ALL VERIFIED" : "NOT VERIFIED") << endl;
        return all ? 0 : 1;
    } catch (exception &e) {
        cout << "exception: " << e.what() << endl;
        return 2;
    }
}
