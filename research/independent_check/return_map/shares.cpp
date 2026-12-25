// shares setup N seed K thr : codes of successive returns, uniform points; drop codes rarer than thr
#include "ret.h"
#include <map>
#include <string>
double EPS = 1e-15;

int main(int c, char **v) {
    Set S = load(v[1]);
    long N = atol(v[2]);
    std::mt19937_64 r(atoi(v[3]));
    int KK = atoi(v[4]);
    double thr = atof(v[5]);
    std::uniform_real_distribution<double> U(-1, 1);

    struct Pt {
        double y[4];
        std::string s;
    };

    std::vector<Pt> p(N);
    for (auto &q : p)
        while (!lift(S, U(r) * S.h.am, U(r) * S.Pm * 1.3, q.y))
            ;
    for (int k = 1; k <= KK && p.size(); k++) {
#pragma omp parallel for schedule(dynamic, 64)
        for (size_t i = 0; i < p.size(); i++) {
            double T;
            int n = ret(S, p[i].y, T);
            p[i].s += (n < 0 ? std::string("?") : std::to_string(n)) + " ";
        }
        std::map<std::string, long> m;
        for (auto &q : p)
            m[q.s]++;
        std::vector<Pt> z;
        for (auto &q : p)
            if (m[q.s] >= thr * N && q.s.find('?') == std::string::npos)
                z.push_back(q);
        std::vector<std::pair<long, std::string>> o;
        double kept = 0;
        int nc = 0;
        for (auto &q : m)
            if (q.second >= thr * N) {
                o.push_back({q.second, q.first});
                kept += q.second;
                nc++;
            }
        std::sort(o.rbegin(), o.rend());
        std::string d, a1, a5;
        for (int i = 1; i <= k; i++) {
            d += "1 ";
            a1 += i % 2 ? "1 " : "5 ";
            a5 += i % 2 ? "5 " : "1 ";
        }
        auto g = [&](const std::string &s) {
            auto it = m.find(s);
            return it == m.end() ? 0L : it->second;
        };
        printf("%d: %d codes kept %.5f | direct %ld (%.5f) | 1 5.. %ld 5 1.. %ld sum %.6f | top", k, nc,
               kept / N, g(d), g(d) / (double)N, g(a1), g(a5), (g(a1) + (k > 0 ? g(a5) : 0)) / (double)N);
        for (size_t i = 0; i < o.size() && i < 3; i++)
            printf(" [%s] %.5f", o[i].second.c_str(), o[i].first / (double)N);
        puts("");
        fflush(stdout);
        p.swap(z);
    }
}
