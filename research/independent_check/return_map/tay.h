// Independent code: uniform rods m=l=1, g=9.81. Taylor-series integrator (order K), own derivation:
// T = 1/2(4/3 u^2 + 1/3 v^2 + cos(a-b) u v),  V = -3/2 g cos a - 1/2 g cos b
#pragma once
#include <cmath>
#include <vector>
#include <cstdio>
#include <cstdlib>
#include <random>
#include <array>
#include <algorithm>
const double g0 = 9.81;

template <int N> struct Du {
    double v;
    double d[N];

    Du() {}

    Du(double x) : v(x) {
        for (int i = 0; i < N; i++)
            d[i] = 0;
    }
};

template <int N> inline Du<N> operator+(Du<N> a, const Du<N> &b) {
    a.v += b.v;
    for (int i = 0; i < N; i++)
        a.d[i] += b.d[i];
    return a;
}

template <int N> inline Du<N> operator-(Du<N> a, const Du<N> &b) {
    a.v -= b.v;
    for (int i = 0; i < N; i++)
        a.d[i] -= b.d[i];
    return a;
}

template <int N> inline Du<N> operator*(const Du<N> &a, const Du<N> &b) {
    Du<N> r;
    r.v = a.v * b.v;
    for (int i = 0; i < N; i++)
        r.d[i] = a.v * b.d[i] + a.d[i] * b.v;
    return r;
}

template <int N> inline Du<N> operator/(const Du<N> &a, const Du<N> &b) {
    Du<N> r;
    r.v = a.v / b.v;
    for (int i = 0; i < N; i++)
        r.d[i] = (a.d[i] - r.v * b.d[i]) / b.v;
    return r;
}

template <int N> inline Du<N> operator*(double s, Du<N> a) {
    a.v *= s;
    for (int i = 0; i < N; i++)
        a.d[i] *= s;
    return a;
}

template <int N> inline Du<N> &operator+=(Du<N> &a, const Du<N> &b) {
    a.v += b.v;
    for (int i = 0; i < N; i++)
        a.d[i] += b.d[i];
    return a;
}

inline double val(double x) {
    return x;
}

template <int N> inline double val(const Du<N> &x) {
    return x.v;
}

inline double Sin(double x) {
    return std::sin(x);
}

inline double Cos(double x) {
    return std::cos(x);
}

template <int N> Du<N> Sin(const Du<N> &x) {
    Du<N> r;
    r.v = std::sin(x.v);
    double c = std::cos(x.v);
    for (int i = 0; i < N; i++)
        r.d[i] = c * x.d[i];
    return r;
}

template <int N> Du<N> Cos(const Du<N> &x) {
    Du<N> r;
    r.v = std::cos(x.v);
    double c = -std::sin(x.v);
    for (int i = 0; i < N; i++)
        r.d[i] = c * x.d[i];
    return r;
}

const int K = 22;
extern double EPS;

template <class R> struct Jet {
    R a[K + 2], b[K + 2], p[K + 2], q[K + 2];
    double h;
};

template <class R> inline R cv(const R *x, const R *y, int n) {
    R s = x[0] * y[n];
    for (int i = 1; i <= n; i++)
        s += x[i] * y[n - i];
    return s;
}

// fills the jet at state y=(a,b,p,q), returns step
template <class R> void jet(const R y[4], Jet<R> &J) {
    R sa[K + 1], ca[K + 1], sb[K + 1], cb[K + 1], s[K + 1], c[K + 1], D[K + 1], n1[K + 1], n2[K + 1],
        u[K + 1], v[K + 1], w[K + 1], sw[K + 1], ka[K + 1], kb[K + 1];
    J.a[0] = y[0];
    J.b[0] = y[1];
    J.p[0] = y[2];
    J.q[0] = y[3];
    for (int n = 0; n <= K; n++) {
        if (!n) {
            sa[0] = Sin(y[0]);
            ca[0] = Cos(y[0]);
            sb[0] = Sin(y[1]);
            cb[0] = Cos(y[1]);
        } else {
            R s1(0.), s2(0.), s3(0.), s4(0.);
            for (int i = 1; i <= n; i++) {
                s1 += ka[i] * ca[n - i];
                s2 += ka[i] * sa[n - i];
                s3 += kb[i] * cb[n - i];
                s4 += kb[i] * sb[n - i];
            }
            sa[n] = (1. / n) * s1;
            ca[n] = (-1. / n) * s2;
            sb[n] = (1. / n) * s3;
            cb[n] = (-1. / n) * s4;
        }
        c[n] = cv(ca, cb, n) + cv(sa, sb, n);
        s[n] = cv(sa, cb, n) - cv(ca, sb, n);
        D[n] = (-.25) * cv(c, c, n);
        if (!n)
            D[0] = D[0] + R(4. / 9);
        n1[n] = (1. / 3) * J.p[n] - .5 * cv(c, J.q, n);
        n2[n] = (4. / 3) * J.q[n] - .5 * cv(c, J.p, n);
        R t1 = n1[n], t2 = n2[n];
        for (int i = 1; i <= n; i++) {
            t1 = t1 - D[i] * u[n - i];
            t2 = t2 - D[i] * v[n - i];
        }
        u[n] = t1 / D[0];
        v[n] = t2 / D[0];
        w[n] = cv(u, v, n);
        sw[n] = cv(s, w, n);
        double k = 1. / (n + 1);
        J.a[n + 1] = k * u[n];
        J.b[n + 1] = k * v[n];
        J.p[n + 1] = k * ((-.5) * sw[n] - (1.5 * g0) * sa[n]);
        J.q[n + 1] = k * (.5 * sw[n] - (.5 * g0) * sb[n]);
        if (n < K) {
            ka[n + 1] = (double)(n + 1) * J.a[n + 1];
            kb[n + 1] = (double)(n + 1) * J.b[n + 1];
        }
    }
    double h = 1e9;
    for (int n = K - 1; n <= K; n++) {
        double m = std::max({fabs(val(J.a[n])), fabs(val(J.b[n])), fabs(val(J.p[n])), fabs(val(J.q[n]))});
        h = std::min(h, pow(EPS / (m + 1e-300), 1. / n));
    }
    J.h = std::min(h, .3);
}

template <class R, class S> inline R ev(const R *x, S t) {
    R s = x[K];
    for (int i = K - 1; i >= 0; i--)
        s = s * R(t) + x[i];
    return s;
}

inline double H(double a, double b, double p, double q) {
    double c = cos(a - b), D = 4. / 9 - c * c / 4;
    return .5 * (p * p / 3 - c * p * q + 4. / 3 * q * q) / D - 1.5 * g0 * cos(a) - .5 * g0 * cos(b);
}

inline void vel(const double *y, double &u, double &v) {
    double c = cos(y[0] - y[1]), D = 4. / 9 - c * c / 4;
    u = (y[2] / 3 - c * y[3] / 2) / D;
    v = (4. / 3 * y[3] - c * y[2] / 2) / D;
}

// odd polynomial curve c(a)=sum c_k a^(2k+1)
struct Cur {
    std::vector<double> c;
    double am;

    template <class R> R f(R x) const {
        R z = x * x, s = R(c.back());
        for (int i = (int)c.size() - 2; i >= 0; i--)
            s = s * z + R(c[i]);
        return s * x;
    }

    double d(double x) const {
        double z = x * x, s = 0;
        for (int i = c.size() - 1; i >= 0; i--)
            s = s * z + (2 * i + 1) * c[i];
        return s;
    }

    template <class R> R dR(R x) const {
        R z = x * x, s = R(0.);
        for (int i = (int)c.size() - 1; i >= 0; i--)
            s = s * z + R((2 * i + 1) * c[i]);
        return s;
    }
};

struct Tab {
    std::vector<double> x, y, s;
    double am;

    double f(double t) const {
        double g = t < 0 ? -1 : 1;
        t = fabs(t);
        if (t >= am)
            return g * y.back();
        int i = std::upper_bound(x.begin(), x.end(), t) - x.begin();
        if (i >= (int)x.size())
            i = x.size() - 1;
        double h = x[i] - x[i - 1], r = (t - x[i - 1]) / h, q = 1 - r;
        return g * (q * q * (1 + 2 * r) * y[i - 1] + r * r * (3 - 2 * r) * y[i] +
                    h * (q * q * r * s[i - 1] - r * r * q * s[i]));
    }
};

struct Set {
    double E;
    Cur h;
    Tab e;
    double Pm;
};

inline Set load(const char *fn) {
    Set s;
    FILE *f = fopen(fn, "r");
    if (!f)
        exit(1);
    int n;
    auto rd = [&](Cur &c) {
        if (fscanf(f, "%lf %d", &c.am, &n) != 2)
            exit(2);
        c.c.resize(n);
        for (auto &x : c.c)
            if (fscanf(f, "%lf", &x) != 1)
                exit(3);
    };
    if (fscanf(f, "%lf", &s.E) != 1)
        exit(4);
    rd(s.h);
    if (fscanf(f, "%lf %d", &s.e.am, &n) != 2)
        exit(5);
    s.e.x.resize(n);
    s.e.y.resize(n);
    s.e.s.resize(n);
    for (int i = 0; i < n; i++)
        if (fscanf(f, "%lf %lf %lf", &s.e.x[i], &s.e.y[i], &s.e.s[i]) != 3)
            exit(6);
    fclose(f);
    // extent of P at a=0: P=p+G'q ; max on H=E. ellipse: maximise linear form l=(1,G') : K=E-V, max = sqrt(2K l^T M l)
    double G = s.h.d(0), Kn = s.E + 1.5 * g0 - .5 * g0; // V(0,pi)
    s.Pm = sqrt(2 * Kn * (4. / 3 - 1 * G + G * G / 3)); // M=[[4/3,cos/2],[cos/2,1/3]], cos(0-pi)=-1
    return s;
}

// lift (a,P) on D to state with positive crossing direction; false if outside
inline bool lift(const Set &S, double a, double P, double *y, bool pos = true) {
    double G = S.h.f(a), d = S.h.d(a), b = M_PI + G, c = cos(a - b), D = 4. / 9 - c * c / 4,
           V = -1.5 * g0 * cos(a) - .5 * g0 * cos(b);
    // p=P-d q : 1/2/D (p^2/3 - c p q +4/3 q^2)=E-V
    double A = d * d / 3 + c * d + 4. / 3, B = -2 * P * d / 3 - c * P, C = P * P / 3 - 2 * D * (S.E - V),
           q2 = B * B - 4 * A * C;
    if (q2 <= 0 || S.E < V)
        return false;
    for (int k = 0; k < 2; k++) {
        double q = (-B + (k ? -1 : 1) * sqrt(q2)) / 2 / A;
        y[0] = a;
        y[1] = b;
        y[2] = P - d * q;
        y[3] = q;
        double u, v;
        vel(y, u, v);
        if ((v - d * u > 0) == pos)
            return true;
    }
    return false;
}
