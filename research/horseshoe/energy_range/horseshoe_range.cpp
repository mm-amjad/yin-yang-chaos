// Interval-arithmetic check for a topological horseshoe for the uniform-rod double pendulum, for every energy in an interval.
// usage: horseshoe_range slices.txt m_num m_den l_num l_den [pieces [verbose]]      (all inequalities are checked in interval arithmetic, CAPD)
// Section theta1=0, theta1'>0, coordinates (theta2,p2); p1 is fixed by H=E.
// slices.txt: per slice: n k1 k2 q (energies k1/q..k2/q, integers) E0, then n lines x0 x1 x2 y0 y1 y2 u1 u2 s1 s2 a b.
// Box i at energy E=E0+e has centre (x0+x1 e+x2 e^2, y0+y1 e+y2 e^2), unstable half-side a along (u1,u2), stable half-side b along (s1,s2).
// Every choice of these numbers is allowed: only the verified inequalities matter.
#include <iostream>
#include <fstream>
#include <iomanip>
#include "capd/capdlib.h"
using namespace capd;
using namespace std;
interval A, B, K, G1, G2;

struct HSet {
    interval x[3], y[3], u1, u2, s1, s2;
    double a, b;

    interval X(const interval &e) const {
        return x[0] + e * (x[1] + e * x[2]);
    }

    interval Y(const interval &e) const {
        return y[0] + e * (y[1] + e * y[2]);
    }

    interval dX(const interval &e) const {
        return x[1] + interval(2) * e * x[2];
    }

    interval dY(const interval &e) const {
        return y[1] + interval(2) * e * y[2];
    }
};

int main(int argc, char **argv) {
    cout << setprecision(5);
    auto q = [&](int i) { return interval(atof(argv[i])) / interval(atof(argv[i + 1])); };
    interval m = q(2), l = q(4), g = interval(981) / interval(100);
    int np = argc > 6 ? atoi(argv[6]) : 1;
    bool talk = argc > 7;
    A = interval(1) / interval(3) + m;
    B = m * l * l / interval(3);
    K = m * l / interval(2);
    G1 = (interval(1) / interval(2) + m) * g;
    G2 = m * l / interval(2) * g;
    string U = "((B*p-K*cos(x-y)*q)/(A*B-K^2*cos(x-y)^2))", V = "((A*q-K*cos(x-y)*p)/(A*B-K^2*cos(x-y)^2))";
    IMap f("par:A,B,K,G,F;var:x,y,p,q;fun:" + U + "," + V + ",-K*sin(x-y)*" + U + "*" + V +
               "-G*sin(x),K*sin(x-y)*" + U + "*" + V + "-F*sin(y);",
           2);
    f.setParameter("A", A);
    f.setParameter("B", B);
    f.setParameter("K", K);
    f.setParameter("G", G1);
    f.setParameter("F", G2);
    IMap f2(f);
    IOdeSolver solver(f, 14);
    IC2OdeSolver solver2(f2, 8);
    solver2.setAbsoluteTolerance(1e-7);
    solver2.setRelativeTolerance(1e-7);
    solver.setAbsoluteTolerance(1e-11);
    solver.setRelativeTolerance(1e-11);
    ICoordinateSection sec(4, 0);
    IPoincareMap P(solver, sec, poincare::PlusMinus);
    IC2PoincareMap P2(solver2, sec, poincare::PlusMinus);
    // phi(w,e,r,s) = point of the energy surface E0+e over (theta2,p2) = centre(e) + r u + s s, theta1 = w (dummy variable, always 0)
    string X = "(a0+e*(a1+a2*e)+u1*r+s1*s)", Y = "(b0+e*(b1+b2*e)+u2*r+s2*s)", c = "(K*cos(" + X + "))",
           DD = "(A*B-" + c + "^2)";
    IMap phi("par:A,B,K,G,F,E0,a0,a1,a2,b0,b1,b2,u1,u2,s1,s2;var:w,e,r,s;fun:w," + X + ",(" + c + "*" + Y +
                 "+sqrt((" + c + "*" + Y + ")^2-B*(A*" + Y + "^2-2*" + DD + "*(E0+e+G+F*cos(" + X +
                 ")))))/B," + Y + ";",
             2);
    phi.setParameter("A", A);
    phi.setParameter("B", B);
    phi.setParameter("K", K);
    phi.setParameter("G", G1);
    phi.setParameter("F", G2);
    ifstream in(argv[1]);
    int n;
    double k1, k2, kq, E0;
    int bad = 0;
    while (in >> n >> k1 >> k2 >> kq >> E0) {
        bool all = true;
        string why;
        double worst = 9, wst = 0;
        vector<HSet> N(n);
        for (auto &h : N) {
            double v[12];
            for (double &w : v)
                in >> w;
            for (int j = 0; j < 3; j++) {
                h.x[j] = v[j];
                h.y[j] = v[3 + j];
            }
            h.u1 = v[6];
            h.u2 = v[7];
            h.s1 = v[8];
            h.s2 = v[9];
            h.a = v[10];
            h.b = v[11];
        }
        try {
            interval En = intervalHull(interval(k1) / interval(kq), interval(k2) / interval(kq)),
                     ee = En - interval(E0);
            if (!(ee.leftBound() <= 0 && ee.rightBound() >= 0))
                throw runtime_error("E0 outside slice");

            // g(e,r,s) = Q(phi(e,r,s)) - centre_j(e), in the frame of box j, Q = minus the half return map.
            // Taylor at the middle z of the piece: g(z+h) lies in g(z) + Dg(z) h + sum_{i<=j} H_ij h_i h_j, H = second Taylor coefficients over the whole piece.
            struct Img {
                interval lo, hi, wy;
            }; // unstable coordinate on the two ends of the piece, stable coordinate on the whole piece

            auto image = [&](int i, int j, interval X) {
                const HSet &S = N[i];
                const HSet &t = N[j];
                phi.setParameter("E0", interval(E0));
                phi.setParameter("a0", S.x[0]);
                phi.setParameter("a1", S.x[1]);
                phi.setParameter("a2", S.x[2]);
                phi.setParameter("b0", S.y[0]);
                phi.setParameter("b1", S.y[1]);
                phi.setParameter("b2", S.y[2]);
                phi.setParameter("u1", S.u1);
                phi.setParameter("u2", S.u2);
                phi.setParameter("s1", S.s1);
                phi.setParameter("s2", S.s2);
                interval mx = X.mid(), full(-1, 1), T;
                IVector z({interval(0.), interval(0.), S.a * mx, interval(0.)}),
                    h({interval(0.), ee, (X - mx) * S.a, full * S.b});
                IMatrix D0(4, 4), DF(4, 4);
                IHessian H0(4, 4), HF(4, 4);
                IVector pz = phi(z, D0, H0);
                phi(z + h, DF, HF);
                C1Rect2Set::C0BaseSet c0(pz);
                C1Rect2Set::C1BaseSet d0(D0);
                C1Rect2Set S1(c0, d0);
                IMatrix M1(4, 4);
                IVector o = P(S1, M1, T, 1);
                M1 = P.computeDP(o, M1, T);
                IMatrix Cm = midMatrix(DF);
                IVector rest = (DF - Cm) * h;
                C2Rect2Set::C0BaseSet cF(pz, Cm, h, rest);
                C2Rect2Set::C1BaseSet dF(DF);
                C2Rect2Set S2(cF, dF, HF);
                IMatrix M2(4, 4), DP2(4, 4);
                IHessian H2(4, 4), HP(4, 4);
                IVector y = P2(S2, M2, H2, T, 1);
                P2.computeDP(y, M2, H2, DP2, HP, T);
                interval det = t.u1 * t.s2 - t.s1 * t.u2;
                auto fU = [&](interval a, interval b) { return (t.s2 * a - t.s1 * b) / det / t.a; };
                auto fW = [&](interval a, interval b) { return (t.u1 * b - t.u2 * a) / det / t.b; };
                auto eval = [&](IVector h, bool un) {
                    interval r = un ? fU(-o[1] - t.x[0], -o[3] - t.y[0]) : fW(-o[1] - t.x[0], -o[3] - t.y[0]);
                    for (int p = 1; p < 4; p++) {
                        interval a = -M1[1][p], b = -M1[3][p];
                        if (p == 1) {
                            a -= t.x[1];
                            b -= t.y[1];
                        }
                        r += (un ? fU(a, b) : fW(a, b)) * h[p];
                        for (int q = p; q < 4; q++) {
                            interval a = -HP(1, p, q), b = -HP(3, p, q);
                            if (p == 1 && q == 1) {
                                a -= t.x[2];
                                b -= t.y[2];
                            }
                            r += (un ? fU(a, b) : fW(a, b)) * (p == q ? sqr(h[p]) : h[p] * h[q]);
                        }
                    }
                    return r;
                };
                IVector hl = h, hr = h;
                hl[2] = (X.left() - mx) * S.a;
                hr[2] = (X.right() - mx) * S.a;
                return Img{eval(hl, true), eval(hr, true), eval(h, false)};
            };
            auto covers = [&](int i, int j) {
                bool ok = true;
                interval wy, L, R;
                for (int k = 0; k < np; k++) {
                    interval X = interval(-1) + interval(2) * interval(k, k + 1) / interval(np);
                    if (k == 0)
                        X.setLeftBound(-1.);
                    if (k == np - 1)
                        X.setRightBound(1.);
                    auto o = image(i, j, X);
                    ok = ok && o.wy < 1. && o.wy > -1.;
                    wy = k ? intervalHull(wy, o.wy) : o.wy;
                    if (k == 0)
                        L = o.lo;
                    if (k == np - 1)
                        R = o.hi;
                }
                bool e = (L < -1. && R > 1.) || (L > 1. && R < -1.);
                if (talk)
                    cout << "N" << i << " => N" << j << "  stable " << wy << "  edges " << L << " " << R
                         << "  " << (ok && e ? "ok" : "FAILED") << endl;
                auto lo = [](const interval &z) {
                    double p = z.leftBound(), q = -z.rightBound();
                    return p > q ? p : q;
                };
                auto hi = [](const interval &z) {
                    double p = -z.leftBound(), q = z.rightBound();
                    return p > q ? p : q;
                };
                double mg = fmin(lo(L), lo(R));
                worst = fmin(worst, mg);
                wst = fmax(wst, hi(wy));
                if (!(ok && e))
                    why += " " + to_string(i) + ">" + to_string(j);
                return ok && e;
            };
            all = covers(0, 0);
            for (int i = 0; i < n && (all || talk); i++)
                all = covers(i, (i + 1) % n) && all;
            {
                const HSet &s = N[1];
                const HSet &t = N[0];
                interval f1(-1, 1), det = t.u1 * t.s2 - t.s1 * t.u2, dx = s.X(ee) - t.X(ee),
                                    dy = s.Y(ee) - t.Y(ee);
                interval ux = (dx * t.s2 - dy * t.s1 + (s.u1 * t.s2 - s.u2 * t.s1) * s.a * f1 +
                               (s.s1 * t.s2 - s.s2 * t.s1) * s.b * f1) /
                              det / t.a,
                         uy = (dy * t.u1 - dx * t.u2 + (s.u2 * t.u1 - s.u1 * t.u2) * s.a * f1 +
                               (s.s2 * t.u1 - s.s1 * t.u2) * s.b * f1) /
                              det / t.b;
                if (!(ux > 1. || ux < -1. || uy > 1. || uy < -1.)) {
                    all = false;
                    why += " disjoint";
                }
            }
        } catch (exception &e) {
            all = false;
            why = e.what();
            why = why.substr(0, 80);
        }
        cout << (all ? "VERIFIED " : "FAILED ") << (long)k1 << " " << (long)k2 << " / " << (long)kq
             << "  least stretch " << worst << "  largest stable " << wst << why << endl;
        if (!all)
            bad++;
    }
    return bad ? 1 : 0;
}
