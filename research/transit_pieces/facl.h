// fac <h file> <e file> N seed : uniform points of D. For the middle one of three returns: crossings of the disc of e, times, growth of the unstable vector in each piece, cone test
#define main hyp_main
#include "hypk.cpp"
#undef main
#include <algorithm>
std::vector<double> ex, ey;

double fe(double x) {
    double s = x < 0 ? -1 : 1;
    x = fabs(x);
    if (x >= ex.back())
        return s * ey.back();
    int i = std::upper_bound(ex.begin(), ex.end(), x) - ex.begin();
    return s * (ey[i - 1] + (ey[i] - ey[i - 1]) * (x - ex[i - 1]) / (ex[i] - ex[i - 1]));
}

double wr(double a) {
    return a - 2 * PI * floor((a + PI) / (2 * PI));
}

// size of a tangent vector modulo the flow direction (kinetic-energy metric)
double nrm(const double *y, const double *v) {
    double f[8];
    rhs(y, f, 4);
    double W[4] = {MA * g, MB * g, 1 / MA * 1., 1 / MB * 1.};
    double a = 0, b = 0, c = 0;
    for (int i = 0; i < 4; i++) {
        double w = W[i];
        a += w * v[i] * v[i];
        b += w * v[i] * f[i];
        c += w * f[i] * f[i];
    }
    return sqrt(fmax(0, a - b * b / c));
}

struct Tr {
    int n;
    double T, ti, to, gi, gl, go;
    int dir;
};

// follow y (on D, going up) with tangent v to the next neck crossing
bool trace(double *y, Tr &r) {
    Int I;
    I.n = 8;
    I.tol = 1e-10;
    I.init(y);
    I.h = .02;
    double t0 = 0, g0 = nrm(I.y, I.y + 4), gp = 0, tl = 0, gl = 0;
    r.n = 0;
    double yn[8], H;
    double off = floor(y[1] / (2 * PI)) * 2 * PI;
    double s0 = (I.y[1] - PI - G(I.y[0]) - off);
    bool left = false;
    double qa = wr(I.y[1] - fe(I.y[0]));
    while (I.t < 5000) {
        I.step(yn, H);
        double a = sec(I.y) / (2 * PI), b = sec(yn) / (2 * PI);
        if (left && floor(a) != floor(b)) {
            r.dir = b > a ? 1 : -1;
            I.accept(yn, H);
            double g = nrm(I.y, I.y + 4);
            if (r.n == 0) {
                r.gi = log(g / g0);
                r.gl = r.go = 0;
                r.ti = I.t;
                r.to = 0;
            } else {
                r.go = log(g / gl);
                r.to = I.t - tl;
            }
            r.T = I.t;
            return true;
        }
        I.accept(yn, H);
        if (fabs(b - round(b)) > 1e-3)
            left = true;
        double qb = wr(yn[1] - fe(yn[0]));
        if (qa * qb < 0 && fabs(qa - qb) < PI) {
            double g = nrm(I.y, I.y + 4);
            if (r.n == 0) {
                r.gi = log(g / g0);
                r.ti = I.t;
                r.gl = 0;
            } else
                r.gl += log(g / gl);
            gl = g;
            tl = I.t;
            r.n++;
        }
        qa = qb;
    }
    return false;
}

int main_fac(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    if (fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG) != 6)
        return 1;
    for (int i = 0; i < NG; i++)
        if (fscanf(f, "%lf", Gc + i) != 1)
            return 1;
    XM = xm;
    SC = sqrt(S / PI) / xm;
    f = fopen(a[2], "r");
    int ne;
    if (fscanf(f, "%d", &ne) != 1)
        return 1;
    ex.resize(ne);
    ey.resize(ne);
    for (int i = 0; i < ne; i++)
        if (fscanf(f, "%lf%lf", &ex[i], &ey[i]) != 2)
            return 1;
    long N = atol(a[3]);
    std::mt19937_64 r(atoi(a[4]));
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    {
        double y[4];
        for (int i = -50; i <= 50; i++)
            for (double P = 0; P < 40; P += .02)
                if (lift(i / 50. * xm, P, E, y))
                    Pm = fmax(Pm, P);
    }
    for (long i = 0; i < N; i++) {
        double y[4], z[3][4];
        while (!lift(U(r) * xm, U(r) * Pm * 1.02, E, y))
            ;
        double sg[3], u[3], s[3];
        M m[3];
        bool ok = true;
        for (int q = 0; q < 3 && ok; q++) {
            for (int k = 0; k < 4; k++)
                z[q][k] = y[k];
            ok = ret(y, m[q]);
            if (ok)
                svd(m[q], sg[q], u[q], s[q]);
        }
        if (!ok)
            continue;
        auto an = [&](double p, double q) {
            double d = fmod(fabs(p - q), PI);
            return d > PI / 2 ? PI - d : d;
        };
        double t1 = an(u[0], s[1]), t2 = an(u[1], s[2]);
        // unstable direction at z[1]: most expanded output direction of the first return
        double w[8];
        for (int k = 0; k < 4; k++)
            w[k] = z[1][k];
        up(z[1], cos(u[0]), sin(u[0]), w + 4);
        Tr t;
        if (!trace(w, t))
            continue;
        double c1 = sg[1] * sin(t1 / 2), c2 = sg[1] * sg[1] * tan(t1 / 2) * tan(t2 / 2);
        printf("%d %.4f %.4f %.4f %.4f %.4f %.4f %d %.5g %.4g %.4g %d %.4f %.6f %.6f\n", t.n, t.T, t.ti, t.to,
               t.gi, t.gl, t.go, t.dir, sg[1], t1, t2, (c1 <= 1 || c2 < 1), m[1].T, z[1][0],
               z[1][2] + dG(z[1][0]) * z[1][3]);
    }
}
