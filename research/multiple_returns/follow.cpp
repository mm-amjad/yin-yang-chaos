// follow <h file> <e file> N seed K thr [out] : N uniform points of D, one return at a time, on all cores. After each return, points whose code
// (numbers of crossings of the disc of e, n1..nk) is shared by fewer than thr*N points are dropped, so every code with share >= thr is followed.
// Prints, per number of returns, how many codes are left, their total share and the largest ones.  out: start points with the most common final code
#include "facl.h"

bool lap(double *y, int &n, int &dir) {
    Int I;
    I.n = 4;
    I.tol = 1e-9;
    I.init(y);
    I.h = .02;
    double yn[8], H;
    n = 0;
    bool left = false;
    double qa = wr(I.y[1] - fe(I.y[0]));
    while (I.t < 3000) {
        I.step(yn, H);
        double a = sec(I.y) / (2 * PI), b = sec(yn) / (2 * PI);
        if (left && floor(a) != floor(b)) {
            dir = b > a ? 1 : -1;
            double tgt = 2 * PI * (dir > 0 ? floor(b) : floor(a)), lo = 0, hi = H, h = H / 2;
            for (int it = 0; it < 50; it++) {
                I.trial(h, yn);
                double q = sec(yn) - tgt;
                if (fabs(q) < 1e-13)
                    break;
                if ((q > 0) == (dir > 0))
                    hi = h;
                else
                    lo = h;
                double u, v;
                vel(yn, u, v);
                double nh = h - q / (v - dG(yn[0]) * u);
                if (!(nh > lo && nh < hi))
                    nh = .5 * (lo + hi);
                h = nh;
            }
            for (int k = 0; k < 4; k++)
                y[k] = yn[k];
            reduce(y, dir, 4);
            return true;
        }
        I.accept(yn, H);
        if (fabs(b - round(b)) > 1e-3)
            left = true;
        double qb = wr(yn[1] - fe(yn[0]));
        if (qa * qb < 0 && fabs(qa - qb) < PI)
            n++;
        qa = qb;
    }
    return false;
}

#include <map>
#include <string>

int main(int c, char **a) {
    FILE *f = fopen(a[1], "r");
    double E, xm, S, V, Th;
    if (fscanf(f, "%lf%lf%lf%lf%lf%d", &E, &xm, &S, &V, &Th, &NG) != 6)
        return 1;
    for (int i = 0; i < NG; i++)
        if (fscanf(f, "%lf", Gc + i) != 1)
            return 1;
    XM = xm;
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
    int K = atoi(a[5]);
    double thr = atof(a[6]);
    std::uniform_real_distribution<double> U(-1, 1);
    double Pm = 0;
    {
        double y[4];
        for (int i = -50; i <= 50; i++)
            for (double P = 0; P < 40; P += .02)
                if (lift(i / 50. * xm, P, E, y))
                    Pm = fmax(Pm, P);
    }

    struct Pt {
        double y[4], x, P;
        int code;
    };

    std::vector<Pt> p(N);
    for (auto &q : p) {
        double x, P;
        do {
            x = U(r) * xm;
            P = U(r) * Pm * 1.02;
        } while (!lift(x, P, E, q.y));
        q.x = x;
        q.P = P;
        q.code = 0;
    }
    std::vector<std::string> name = {""};
    printf("E %.4f J, %ld points, threshold %g\n", E, N, thr);
    for (int k = 1; k <= K && !p.empty(); k++) {
        std::vector<int> nn(p.size());
#pragma omp parallel for schedule(dynamic, 64)
        for (size_t i = 0; i < p.size(); i++) {
            int n = 0, d = 0;
            nn[i] = lap(p[i].y, n, d) ? n : -1;
        }
        std::map<std::pair<int, int>, long> cnt;
        for (size_t i = 0; i < p.size(); i++)
            cnt[{p[i].code, nn[i]}]++;
        std::map<std::pair<int, int>, int> id;
        std::vector<std::string> nw;
        std::vector<std::pair<long, int>> o;
        long kept = 0;
        for (auto &q : cnt)
            if (q.second >= thr * N) {
                id[q.first] = nw.size();
                o.push_back({q.second, (int)nw.size()});
                nw.push_back(name[q.first.first] +
                             (q.first.second < 0 ? "?" : std::to_string(q.first.second)) + " ");
                kept += q.second;
            }
        std::vector<Pt> z;
        for (size_t i = 0; i < p.size(); i++) {
            auto it = id.find({p[i].code, nn[i]});
            if (it != id.end() && nn[i] >= 0) {
                Pt q = p[i];
                q.code = it->second;
                z.push_back(q);
            }
        }
        p.swap(z);
        name = nw;
        std::sort(o.rbegin(), o.rend());
        printf("%d: %zu codes, share %.5f |", k, o.size(), kept / (double)N);
        for (size_t i = 0; i < o.size() && i < 5; i++)
            printf(" %s%.6f;", name[o[i].second].c_str(), o[i].first / (double)N);
        puts("");
        fflush(stdout);
        if (k == K && c > 7 && !o.empty()) {
            FILE *g = fopen(a[7], "w");
            for (auto &q : p)
                if (q.code == o[0].second)
                    fprintf(g, "%.8f %.8f\n", q.x, q.P);
        }
    }
}