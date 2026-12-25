// hypt file N seed : prints 0, return time, three stretching factors, two angles, determinant error
#include "flow.h"

// Uniform points of the saddle disc D; derivative of the return map F (reduced by parity) in area-preserving, rounded coordinates.
double ddG(double x) {
    double r = 0;
    for (int k = NG - 1; k >= 1; k--)
        r = r * x * x + (2 * k + 1) * (2 * k) * Gc[k];
    return r * x;
}

double SC; // X=SC*theta1, Y=ptilde/SC

void grad(const double *y, double *d) {
    rhs(y, d, 4);
} // d=(q',p') ; dH = -p'.dq + q'.dp

// tangent (dX,dY) on D -> 4-vector in energy surface, tangent to section
void up(const double *y, double a, double b, double *v) {
    double f[8];
    grad(y, f);
    double dx = a / SC, dP = b * SC, gp = dG(y[0]);
    v[0] = dx;
    v[1] = gp * dx;
    double k = dP - ddG(y[0]) * y[3] * dx; // dp1+gp dp2=k ; f0 dp1+f1 dp2 = f2 dq1+f3 dq2
    double r = f[2] * v[0] + f[3] * v[1];
    double D = f[1] - gp * f[0];
    double q = (r - f[0] * k) / D;
    v[3] = q;
    v[2] = k - gp * q;
}

void down(const double *y, const double *w, double &a, double &b) {
    double f[8], v[4];
    grad(y, f);
    double gp = dG(y[0]), s = (w[1] - gp * w[0]) / (f[1] - gp * f[0]);
    for (int i = 0; i < 4; i++)
        v[i] = w[i] - s * f[i];
    a = SC * v[0];
    b = (v[2] + gp * v[3] + ddG(y[0]) * y[3] * v[0]) / SC;
}

struct M {
    double a, b, c, d, T;
};

bool ret(double *y, M &m) {
    double z[4];
    for (int j = 0; j < 2; j++) {
        Int I;
        I.n = 8;
        I.tol = 1e-11;
        double w[8];
        for (int k = 0; k < 4; k++)
            w[k] = y[k];
        up(y, j == 0, j == 1, w + 4);
        I.init(w);
        double T;
        int d = next_cross(I, 1e4, T);
        if (!d)
            return false;
        reduce(I.y, d, 8);
        double A, B;
        down(I.y, I.y + 4, A, B);
        if (j == 0) {
            m.a = A;
            m.c = B;
        } else {
            m.b = A;
            m.d = B;
        }
        m.T = T;
        for (int k = 0; k < 4; k++)
            z[k] = I.y[k];
    }
    for (int k = 0; k < 4; k++)
        y[k] = z[k];
    return true;
}

// singular data: sigma, angle of most expanded output u, angle of most contracted input s
void svd(const M &m, double &sg, double &u, double &s) {
    double E = (m.a + m.d) / 2, F = (m.a - m.d) / 2, G = (m.c + m.b) / 2, H = (m.c - m.b) / 2;
    double Q = hypot(E, H), R = hypot(F, G);
    sg = Q + R;
    double a1 = atan2(G, F), a2 = atan2(H, E);
    double ph = (a2 + a1) / 2, th = (a2 - a1) / 2;
    u = ph;
    s = -th + PI / 2;
}

int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    if (fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG) != 6)
        return 1;
    for (int i = 0; i < NG; i++)
        if (fscanf(f, "%lf", Gc + i) != 1)
            return 1;
    XM = xm;
    long N = atol(a[2]);
    std::mt19937_64 r(atoi(a[3]));
    std::uniform_real_distribution<double> U(-1, 1);
    SC = sqrt(S / PI) / xm;
    double Pm = 0;
    {
        double y[4];
        for (int i = -50; i <= 50; i++)
            for (double P = 0; P < 40; P += .02)
                if (lift(i / 50. * xm, P, E, y))
                    Pm = fmax(Pm, P);
    }
    for (long i = 0; i < N; i++) {
        double y[4];
        while (!lift(U(r) * xm, U(r) * Pm * 1.02, E, y))
            ;
        int kk = 1;
        double tt[3], sg[3], u[3], s[3];
        bool ok = true;
        double de = 0;
        for (int q = 0; q < 3 && ok; q++) {
            M p = {1, 0, 0, 1, 0};
            for (int e = 0; e < kk && ok; e++) {
                M m;
                ok = ret(y, m);
                if (!ok)
                    break;
                de = fmax(de,
                          fabs(m.a * m.d - m.b * m.c - 1) / (m.a * m.a + m.b * m.b + m.c * m.c + m.d * m.d));
                p = {m.a * p.a + m.b * p.c, m.a * p.b + m.b * p.d, m.c * p.a + m.d * p.c,
                     m.c * p.b + m.d * p.d, p.T + m.T};
            }
            tt[q] = p.T;
            if (ok)
                svd(p, sg[q], u[q], s[q]);
        }
        if (!ok) {
            printf("fail\n");
            continue;
        }
        auto an = [&](double p, double q) {
            double d = fmod(fabs(p - q), PI);
            return d > PI / 2 ? PI - d : d;
        };
        printf("0 %.4g %.5g %.5g %.5g %.5g %.5g %.1e\n", tt[1], sg[0], sg[1], sg[2], an(u[0], s[1]),
               an(u[1], s[2]), de);
    }
}
