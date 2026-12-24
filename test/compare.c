/* New kernels against the original C, over many dates.  Prints the largest difference seen for each function. */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "erfa.h"
#include "erfam.h"
#include "../src/erfasm.h"
void eraNut00a_c(double,double,double*,double*); void eraNut00b_c(double,double,double*,double*); void eraNut80_c(double,double,double*,double*); void eraXy06_c(double,double,double*,double*);
double eraS06_c(double,double,double,double); double eraS00_c(double,double,double,double); int eraEpv00_c(double,double,double[2][3],double[2][3]); double eraDtdb_c(double,double,double,double,double,double);
static unsigned long long s = 88172645463325252ULL;
static double rnd(void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (double)(s >> 11) / 9007199254740992.0; }
#define UP(m, a, b) do { double e_ = fabs((a) - (b)); if (!(e_ <= m)) m = e_; } while (0)
int main(int argc, char **argv)
{
    int n = argc > 1 ? atoi(argv[1]) : 20000, bad = 0; double spans[] = { 100.0, 1000.0 }; printf("kernels: %s, %d random dates per span\n", erfasmKernels(), n);
    for (int q = 0; q < 2; q++) {
        double y = spans[q], m[8] = { 0 }, mv = 0;
        for (int i = 0; i < n; i++) {
            double d = (rnd() * 2 - 1) * y * 365.25, a, b, c, e, h1[2][3], b1[2][3], h2[2][3], b2[2][3], ut = rnd(), el = rnd() * 6 - 3;
            eraNut00a(ERFA_DJ00, d, &a, &b); eraNut00a_c(ERFA_DJ00, d, &c, &e); UP(m[0], a, c); UP(m[0], b, e);
            eraNut00b(ERFA_DJ00, d, &a, &b); eraNut00b_c(ERFA_DJ00, d, &c, &e); UP(m[1], a, c); UP(m[1], b, e);
            eraNut80(ERFA_DJ00, d, &a, &b); eraNut80_c(ERFA_DJ00, d, &c, &e); UP(m[2], a, c); UP(m[2], b, e);
            eraXy06(ERFA_DJ00, d, &a, &b); eraXy06_c(ERFA_DJ00, d, &c, &e); UP(m[3], a, c); UP(m[3], b, e);
            UP(m[4], eraS06(ERFA_DJ00, d, 1e-3, 1e-4), eraS06_c(ERFA_DJ00, d, 1e-3, 1e-4)); UP(m[5], eraS00(ERFA_DJ00, d, 1e-3, 1e-4), eraS00_c(ERFA_DJ00, d, 1e-3, 1e-4));
            int j1 = eraEpv00(ERFA_DJ00, d, h1, b1), j2 = eraEpv00_c(ERFA_DJ00, d, h2, b2); bad += j1 != j2;
            for (int k = 0; k < 3; k++) { UP(m[6], h1[0][k], h2[0][k]); UP(m[6], b1[0][k], b2[0][k]); UP(mv, h1[1][k], h2[1][k]); UP(mv, b1[1][k], b2[1][k]); }
            UP(m[7], eraDtdb(ERFA_DJ00, d, ut, el, 5000., 3000.), eraDtdb_c(ERFA_DJ00, d, ut, el, 5000., 3000.));
        }
        const char *nm[] = { "nut00a (rad)", "nut00b (rad)", "nut80  (rad)", "xy06   (rad)", "s06    (rad)", "s00    (rad)", "epv00  (au)", "dtdb   (s)" };
        double lim[] = { 1e-16, 1e-16, 1e-16, 1e-15, 1e-18, 1e-18, 1e-12, 1e-15 };
        printf("  +-%.0f years:", y); for (int k = 0; k < 8; k++) { int ok = m[k] <= lim[k] * (q ? 10 : 1); bad += !ok; printf("\n    %-13s max difference %.1e  %s", nm[k], m[k], ok ? "ok" : "TOO BIG"); } printf("\n    epv00  (au/d) max difference %.1e\n", mv);
    }
    printf(bad ? "FAILED (%d)\n" : "all within limits\n", bad); return bad != 0;
}
