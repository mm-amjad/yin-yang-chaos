// esc file N seed k blocks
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

static double sg0 = 0;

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
        int kk = atoi(a[4]), NB = atoi(a[5]);
        bool ok = true;
        auto an = [&](double p, double q) {
            double d = fmod(fabs(p - q), PI);
            return d > PI / 2 ? PI - d : d;
        };
        double u0 = 0, th0 = 0, lg = 0;
        int q = 0, fl = 0;
        for (; q < NB; q++) {
            M p = {1, 0, 0, 1, 0};
            for (int e = 0; e < kk && ok; e++) {
                M m;
                ok = ret(y, m);
                if (!ok)
                    break;
                p = {m.a * p.a + m.b * p.c, m.a * p.b + m.b * p.d, m.c * p.a + m.d * p.c,
                     m.c * p.b + m.d * p.d, p.T + m.T};
            }
            if (!ok)
                break;
            double sg, u, ss;
            svd(p, sg, u, ss);
            if (q) {
                double th = an(u0, ss);
                if (q > 1 && sg0 * sg0 * tan(th0 / 2) * tan(th / 2) < 1) {
                    fl = 1;
                    break;
                }
                if (sg * sin(th / 2) <= 1) {
                    fl = 2;
                    break;
                }
                lg += log(sg * sin(th));
                th0 = th;
            }
            u0 = u;
            sg0 = sg;
        }
        printf("%d %d %.4f\n", q, fl, q > 1 ? lg / (q - (fl ? 1 : 1)) : 0.);
    }
}
