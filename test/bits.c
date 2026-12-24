/* Hash every bit that comes back from each function over many random dates.
 * The kernels do the same arithmetic in the same order everywhere, so all CPUs must print the same table.
 * (Inputs are written so that a compiler that fuses a*b+c cannot change them.) */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "erfa.h"
#include "erfam.h"
#include "../src/erfasm.h"
static unsigned long long s = 88172645463325252ULL;
static double rnd(void) { s ^= s << 13; s ^= s >> 7; s ^= s << 17; return (double)(s >> 11) / 9007199254740992.0; }
static unsigned long long h[8];
static void mix(int f, double x) { unsigned long long b; memcpy(&b, &x, 8); h[f] = (h[f] ^ b) * 1099511628211ULL; h[f] ^= h[f] >> 29; }
int main(int argc, char **argv)
{
    int n = argc > 1 ? atoi(argv[1]) : 100000; const char *nm[] = { "nut00a", "nut00b", "nut80", "xy06", "s06", "s00", "epv00", "dtdb" };
    for (int f = 0; f < 8; f++) h[f] = 14695981039346656037ULL;
    for (int i = 0; i < n; i++) {
        double d = (rnd() * 2 - 1) * (i % 10 ? 36525.0 : 365250.0), ut = rnd(), el = (rnd() * 2 - 1) * 3, a, b, p[2][3], q[2][3];
        eraNut00a(ERFA_DJ00, d, &a, &b); mix(0, a); mix(0, b);
        eraNut00b(ERFA_DJ00, d, &a, &b); mix(1, a); mix(1, b);
        eraNut80(ERFA_DJ00, d, &a, &b); mix(2, a); mix(2, b);
        eraXy06(ERFA_DJ00, d, &a, &b); mix(3, a); mix(3, b);
        mix(4, eraS06(ERFA_DJ00, d, 0, 0)); mix(5, eraS00(ERFA_DJ00, d, 0, 0));
        eraEpv00(ERFA_DJ00, d, p, q); for (int k = 0; k < 6; k++) { mix(6, p[k / 3][k % 3]); mix(6, q[k / 3][k % 3]); }
        mix(7, eraDtdb(ERFA_DJ00, d, ut, el, 5000.0, 3000.0));
    }
    fprintf(stderr, "%s\n", erfasmKernels());
    for (int f = 0; f < 8; f++) printf("%-7s %016llx\n", nm[f], h[f]);
    return 0;
}
