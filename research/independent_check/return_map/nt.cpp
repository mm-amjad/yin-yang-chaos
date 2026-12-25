// nt setup x P k
// Periodic orbit from a guess
#include "newt.h"
double EPS = 1e-17;

int main(int c, char **v) {
    Set S = load(v[1]);
    FP r;
    if (newton(S, atof(v[2]), atof(v[3]), atoi(v[4]), r, .03))
        printf("%.6f %.10f %.10f %.6f %.6f %s\n", S.E, r.a, r.P, r.T, r.R, r.code.c_str());
    else
        puts("none");
}
