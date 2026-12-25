#include "tay.h"

struct Ev {
    double t;
    int k, dir;
}; // k=0 D (h), 1 e

// crossings of b=pi+G(a) and b=f(a) mod 2pi within one jet
template <class R> inline int events(const Set &S, const Jet<R> &J, double h, Ev *out, double skip) {
    int n = 0;
    const int M = 12;
    for (int k = 0; k < 2; k++) {
        double am = k ? S.e.am : S.h.am, sh = k ? 0 : M_PI;
        auto g = [&](double t) {
            double a = val(ev(J.a, R(t)));
            double A = fabs(a) > am ? copysign(am, a) : a;
            return val(ev(J.b, R(t))) - sh - (k ? S.e.f(A) : S.h.f(A));
        };
        auto ad = [&](double t) {
            double g1 = g(t + 1e-6), g2 = g(t - 1e-6);
            return g1 - g2;
        };
        auto add = [&](double l, double r, double gl, double gr) {
            int fl = floor(gl / (2 * M_PI)), fr = floor(gr / (2 * M_PI));
            if (fl == fr)
                return;
            double L = 2 * M_PI * std::max(fl, fr);
            int dir = fr > fl ? 1 : -1;
            for (int i = 0; i < 60 && r - l > 1e-16; i++) {
                double m = (l + r) / 2;
                if ((g(m) - L > 0) == (dir > 0))
                    r = m;
                else
                    l = m;
            }
            double t = (l + r) / 2;
            if (t <= skip)
                return;
            double a = val(ev(J.a, R(t)));
            if (fabs(a) > am)
                return;
            out[n++] = {t, k, dir};
        };
        double t0 = skip, g_0 = g(t0), d0 = ad(t0);
        for (int i = 1; i <= M; i++) {
            double t1 = skip + (h - skip) * i / M, g1 = g(t1), d1 = ad(t1);
            if (d0 * d1 < 0 && floor(g_0 / (2 * M_PI)) == floor(g1 / (2 * M_PI))) {
                double l = t0, r = t1;
                for (int j = 0; j < 40; j++) {
                    double m = (l + r) / 2;
                    if (ad(m) * d0 > 0)
                        l = m;
                    else
                        r = m;
                }
                double m = (l + r) / 2, gm = g(m);
                add(t0, m, g_0, gm);
                add(m, t1, gm, g1);
            } else
                add(t0, t1, g_0, g1);
            t0 = t1;
            g_0 = g1;
            d0 = d1;
        }
    }
    std::sort(out, out + n, [](const Ev &x, const Ev &y) { return x.t < y.t; });
    return n;
}

// one return to D; y must be on D with positive direction. On exit y on D, positive (parity applied). returns n (e crossings), T; -1 if none in tmax.
// with Du<2>: y.d are tangents; exit tangents are projected on the section.
template <class R>
int ret(const Set &S, R y[4], double &T, double tmax = 3000, int *turn = 0, double *emin = 0) {
    int n = 0;
    T = 0;
    Jet<R> J;
    bool first = true;
    while (T < tmax) {
        jet(y, J);
        Ev e[64];
        double h = J.h;
        int m = events(S, J, h, e, first ? 1e-5 : 0);
        first = false;
        for (int i = 0; i < m; i++) {
            if (e[i].k) {
                n++;
                if (turn)
                    *turn += e[i].dir;
            } else {
                R t(e[i].t);
                if constexpr (!std::is_same<R, double>::value) { // implicit event-time derivative
                    R a = ev(J.a, t), b = ev(J.b, t), gg = b - S.h.f(a);
                    double Y[4] = {a.v, b.v, ev(J.p, t).v, ev(J.q, t).v}, u, v;
                    vel(Y, u, v);
                    double gd = v - S.h.d(a.v) * u;
                    for (auto &x : t.d)
                        x = 0;
                    for (size_t k = 0; k < sizeof(t.d) / 8; k++)
                        t.d[k] = -gg.d[k] / gd;
                }
                R z[4] = {ev(J.a, t), ev(J.b, t), ev(J.p, t), ev(J.q, t)};
                double s = e[i].dir;
                for (int k = 0; k < 4; k++)
                    y[k] = s * z[k];
                double r = 2 * M_PI * std::round((val(y[1]) - M_PI - S.h.f(val(y[0]))) / (2 * M_PI));
                y[1] = y[1] - R(r);
                T += e[i].t;
                return n;
            }
        }
        R z[4] = {ev(J.a, R(h)), ev(J.b, R(h)), ev(J.p, R(h)), ev(J.q, R(h))};
        for (int k = 0; k < 4; k++)
            y[k] = z[k];
        T += h;
    }
    return -1;
}

// derivative seed on D: tangents of (a,P)->state on energy surface
inline void seed(const Set &S, const double *y, Du<2> *z) {
    double u, v;
    vel(y, u, v);
    double d = S.h.d(y[0]);
    // dd = G''(a) numerically by polynomial
    double x = y[0], dd = 0;
    for (size_t i = 1; i < S.h.c.size(); i++)
        dd += (2 * i + 1) * (2 * i) * S.h.c[i] * pow(x, 2 * i - 1.);
    double q = y[3];
    double s = sin(y[0] - y[1]);
    double Va = 1.5 * g0 * sin(y[0]), Vb = .5 * g0 * sin(y[1]);
    double Ha = .5 * s * u * v + Va, Hb = -.5 * s * u * v + Vb; // dH/da = +1/2 s u v + V_a
    // state(a,P,q)=(a,pi+G(a),P-d q,q). dH=0: Ha da+Hb d da+u(dP-dd q da-d dq)+v dq=0
    double w = v - d * u;
    for (int k = 0; k < 4; k++)
        z[k] = Du<2>(y[k]);
    double da[2] = {1, 0}, dP[2] = {0, 1};
    for (int k = 0; k < 2; k++) {
        double dq = -(Ha * da[k] + Hb * d * da[k] + u * (dP[k] - dd * q * da[k])) / w;
        z[0].d[k] = da[k];
        z[1].d[k] = d * da[k];
        z[2].d[k] = dP[k] - dd * q * da[k] - d * dq;
        z[3].d[k] = dq;
    }
}

inline double Pof(const Set &S, const double *y) {
    return y[2] + S.h.d(y[0]) * y[3];
}
