// ent m l s Nw Tmax [all] : periodic orbits with time-reversal symmetry that cross the saddle.
// Such an orbit meets two symmetry lines, half a period apart: O (theta=0,0), S (theta1=0, theta2=pi) or Z (at rest).
// Shoot from each line (one parameter w), look for hits on O or S within Tmax, compute the residue over the full period. Prints stable ones, or all.
#include "sec.h"

struct Hit {
    double f, t;
    int k;
};

bool start(int L, double w, double *y) {
    double D = sqrt(MA * MB - MK * MK), q = sqrt(MA);
    y[0] = 0;
    y[1] = 0;
    y[2] = y[3] = 0;
    if (L == 0) {
        double k = sqrt(2 * (E + g1 + g2));
        y[2] = q * k * cos(PI * w);
        y[3] = MK / q * k * cos(PI * w) + D / q * k * sin(PI * w);
        return true;
    }
    if (L == 1) {
        double k = sqrt(2 * (E + g1 - g2));
        y[1] = PI;
        y[2] = q * k * cos(PI * w);
        y[3] = -MK / q * k * cos(PI * w) + D / q * k * sin(PI * w);
        return true;
    }
    // zero-velocity curve g1 cos a + g2 cos b = -E, by theta2 in (-pi,pi); between the saddles theta2 runs over the whole circle
    double b = 2 * PI * w, c = (-E - g2 * cos(b)) / g1;
    if (fabs(c) >= 1)
        return false;
    y[0] = acos(c);
    y[1] = b;
    return true;
}

// all passages through theta2 = 0 or pi (mod 2 pi) up to tmax: theta1 there, time, index in units of pi
int shoot(int L, double w, double tmax, std::vector<Hit> &h, double skip) {
    h.clear();
    double y[4];
    if (!start(L, w, y))
        return 0;
    Int I;
    I.n = 4;
    I.tol = 1e-11;
    I.init(y);
    I.h = .01;
    double yn[8], H;
    while (I.t < tmax) {
        I.step(yn, H);
        double a = I.y[1] / PI, b = yn[1] / PI;
        if (I.t > 0 || L == 2) {
            for (int s = 0; s < 1; s++) {
                double fa = floor(a), fb = floor(b);
                if (fa != fb) {
                    double tg = PI * fmax(fa, fb), lo = 0, hi = H, x = H * (tg - I.y[1]) / (yn[1] - I.y[1]);
                    bool up = yn[1] > I.y[1];
                    double z[8];
                    for (int it = 0; it < 50; it++) {
                        I.trial(x, z);
                        double q = z[1] - tg;
                        if (fabs(q) < 1e-13)
                            break;
                        if ((q > 0) == up)
                            hi = x;
                        else
                            lo = x;
                        double d[8];
                        rhs(z, d, 4);
                        double nx = x - q / d[1];
                        if (!(nx > lo && nx < hi))
                            nx = .5 * (lo + hi);
                        if (fabs(nx - x) < 1e-17)
                            break;
                        x = nx;
                    }
                    if (I.t + x > skip)
                        h.push_back({z[0], I.t + x, (int)lround(tg / PI)});
                }
            }
        }
        I.accept(yn, H);
    }
    return 1;
}

double res(const double *y0, double T) {
    double tr = 0;
    for (int j = 0; j < 4; j++) {
        Int I;
        I.n = 8;
        I.tol = 1e-11;
        double y[8];
        for (int k = 0; k < 4; k++) {
            y[k] = y0[k];
            y[4 + k] = k == j;
        }
        I.init(y);
        double yn[8], H;
        while (1) {
            if (I.t + I.h >= T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.step(yn, H);
            if (I.t + H > T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.accept(yn, H);
        }
        tr += I.y[4 + j];
    }
    return (4 - tr) / 4;
}

// half-route matrix N in (f,g): f along the symmetry line, g across it; canonical, f*g areas. O,S: f=p1,g=theta1 on theta2=0,pi. Z: f=displacement along the zero-velocity curve, g=momentum along it
double Sg = 1; // scale of theta1

void half(int L, const double *y0, double T, double N[4], double &err) {
    double V[2][4] = {{0}};
    double d[8];
    double x[8] = {0};
    for (int k = 0; k < 4; k++)
        x[k] = y0[k];
    auto energy = [&](const double *y, double *v) {
        double e[8], z[8] = {0};
        for (int k = 0; k < 4; k++)
            z[k] = y[k];
        rhs(z, e, 4);
        v[3] = -(-e[2] * v[0] - e[3] * v[1] + e[0] * v[2]) / e[1];
    }; // dH=0, theta-gradient=-pdot
    if (L < 2) {
        V[0][2] = 1 / Sg;
        energy(y0, V[0]);
        V[1][0] = Sg;
        energy(y0, V[1]);
    } else {
        rhs(x, d, 4);
        double u = -d[3], v = d[2], n = hypot(u, v);
        u /= n;
        v /= n;
        V[0][0] = Sg * u;
        V[0][1] = Sg * v;
        V[1][2] = u / Sg;
        V[1][3] = v / Sg;
    }
    double o[2][4];
    err = 0;
    for (int j = 0; j < 2; j++) {
        Int I;
        I.n = 8;
        I.tol = 1e-11;
        double y[8];
        for (int k = 0; k < 4; k++) {
            y[k] = y0[k];
            y[4 + k] = V[j][k];
        }
        I.init(y);
        double yn[8], H;
        while (1) {
            if (I.t + I.h >= T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.step(yn, H);
            if (I.t + H > T) {
                I.trial(T - I.t, yn);
                I.accept(yn, T - I.t);
                break;
            }
            I.accept(yn, H);
        }
        rhs(I.y, d, 4);
        double r = I.y[5] / d[1];
        for (int k = 0; k < 4; k++)
            o[j][k] = I.y[4 + k] - r * d[k];
        err = fmax(err, fabs(I.y[0]));
    }
    // N=[[a,b],[c,d]] acting on (f,g): columns = images
    N[0] = o[0][2] * Sg;
    N[1] = o[1][2] * Sg;
    N[2] = o[0][0] / Sg;
    N[3] = o[1][0] / Sg;
}

int main(int c, char **a) {
    double m = atof(a[1]), l = atof(a[2]), s = atof(a[3]);
    int N = atoi(a[4]);
    double T = atof(a[5]);
    bool all = c > 6;
    setp(m, l);
    E = -(g1 - g2) * (1 - 2 * s);
    int found = 0;
    {
        double S = acos(std::max(-1., (-E - g2) / g1)), K = sqrt(2 * MA * (E + g1 + g2));
        Sg = sqrt(S / K);
    }
    for (int L = 0; L < 3; L++) {
        std::vector<Hit> p, q, r;
        double wp = 0;
        for (int i = 0; i <= N; i++) {
            double w = (L == 2 ? -.5 : 0) + (i + .137) / N;
            if (!shoot(L, w, T, q, .02)) {
                p.clear();
                continue;
            }
            size_t n = std::min(p.size(), q.size());
            bool crossed = false;
            for (size_t j = 0; j < n; j++) {
                if (p[j].k != q[j].k)
                    break;
                if (abs(q[j].k) % 2)
                    crossed = true;
                if (L == 1)
                    crossed = true;
                if (L == 2 && !crossed)
                    continue;
                if (!crossed)
                    continue;
                if (p[j].f * q[j].f < 0 && fabs(p[j].f - q[j].f) < .6) {
                    double lo = wp, hi = w, fl = p[j].f;
                    Hit z;
                    bool ok = true;
                    for (int it = 0; it < 46 && ok; it++) {
                        double x = .5 * (lo + hi);
                        if (!shoot(L, x, p[j].t + .3, r, .02) || r.size() <= j || r[j].k != q[j].k) {
                            ok = false;
                            break;
                        }
                        z = r[j];
                        if ((z.f > 0) == (fl > 0))
                            lo = x;
                        else
                            hi = x;
                    }
                    if (!ok || fabs(z.f) > 1e-7)
                        continue;
                    double y[4];
                    start(L, .5 * (lo + hi), y);
                    double R = res(y, 2 * z.t);
                    if (L == 2)
                        R = 2 -
                            R; // from rest: closes only up to theta -> -theta, which is minus the identity on tangent vectors, so the trace changes sign
                    found++;
                    if (all || (R > 0 && R < 1)) {
                        printf("%g %g %.6f E %.5f line %c to %c w %.10f T %.5f R %.5f turns %d swings", m, l,
                               s, E, "OSZ"[L], abs(z.k) % 2 ? 'S' : 'O', .5 * (lo + hi), 2 * z.t, R, z.k);
                        for (size_t u = 0; u <= j; u++)
                            printf(" %d", r[u].k);
                        {
                            double N[4], er;
                            half(L, y, z.t, N, er);
                            printf(" N %.7g %.7g %.7g %.7g", N[0], N[1], N[2], N[3]);
                        }
                        puts("");
                    }
                }
            }
            p = q;
            wp = w;
        }
    }
    fprintf(stderr, "%g %g %g: %d orbits\n", m, l, s, found);
}
