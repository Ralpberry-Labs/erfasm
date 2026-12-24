/*
 * The ERFA functions that erfasm replaces.
 *
 * Each one does what the original does before and after its series, and hands the series itself to an
 * assembly kernel.  The original C stays in the library under the name eraXxx_c.  It runs when the CPU
 * lacks the needed instructions, when a date is outside the kernels' range (thousands of years away, or
 * not a number), and when asked for with ERFASM=0.
 */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "erfa.h"
#include "erfam.h"
#include "erfasm.h"

typedef void pair_fn(double t, double *a, double *b);
typedef double one_fn(double t);
typedef double dtdb_fn(double t, double ut, double elong, double u, double v);
typedef struct { const char *name; pair_fn *nut00a, *nut00b, *nut80, *xy06, *epv00; one_fn *s06, *s00; dtdb_fn *dtdb; } kernels;

#define KERNELS(v) \
    pair_fn erfasm_nut00a_##v, erfasm_nut00b_##v, erfasm_nut80_##v, erfasm_xy06_##v, erfasm_epv00_##v; \
    one_fn erfasm_s06_##v, erfasm_s00_##v; dtdb_fn erfasm_dtdb_##v; \
    static const kernels k_##v = { #v, erfasm_nut00a_##v, erfasm_nut00b_##v, erfasm_nut80_##v, erfasm_xy06_##v, \
                                   erfasm_epv00_##v, erfasm_s06_##v, erfasm_s00_##v, erfasm_dtdb_##v };

#if defined(__aarch64__)
KERNELS(neon)
KERNELS(fcma)
# if defined(__linux__)
#  include <sys/auxv.h>
static int have_fcma(void) { return (getauxval(AT_HWCAP) >> 14) & 1; }          /* HWCAP_FCMA */
# elif defined(__APPLE__)
static int have_fcma(void) { return 1; }                                        /* every Apple silicon Mac */
# else
static int have_fcma(void) { return 0; }
# endif
static const kernels *find(const char *name)
{
    if (have_fcma() && (!name || !strcmp(name, "fcma"))) return &k_fcma;
    return !name || !strcmp(name, "neon") ? &k_neon : NULL;
}
#elif defined(__x86_64__) && defined(ERFASM_X86)
KERNELS(avx2)
static const kernels *find(const char *name)
{
    __builtin_cpu_init();
    return __builtin_cpu_supports("avx2") && __builtin_cpu_supports("fma") && (!name || !strcmp(name, "avx2")) ? &k_avx2 : NULL;
}
#else
static const kernels *find(const char *name) { (void)name; return NULL; }
#endif

static const kernels *k;                                                        /* NULL: run the original C */

int erfasmUse(const char *name)
{
    if (name && !strcmp(name, "0")) { k = NULL; return 0; }
    const kernels *f = find(name);
    if (!f && name) return -1;
    k = f; return 0;
}
const char *erfasmKernels(void) { return k ? k->name : "none (original C)"; }

__attribute__((constructor)) static void start(void)
{
    const char *e = getenv("ERFASM");
    if (!e || !*e || erfasmUse(e)) erfasmUse(NULL);
}

void eraNut00a_c(double, double, double *, double *);
void eraNut00b_c(double, double, double *, double *);
void eraNut80_c(double, double, double *, double *);
void eraXy06_c(double, double, double *, double *);
double eraS06_c(double, double, double, double);
double eraS00_c(double, double, double, double);
int eraEpv00_c(double, double, double[2][3], double[2][3]);
double eraDtdb_c(double, double, double, double, double, double);

/* Inside these limits every reduction in the kernels is exact.  A NaN fails the test too. */
#define IN(t, limit) (k && fabs(t) <= (limit))

#define PAIR(Name, name) \
void era##Name(double date1, double date2, double *a, double *b) \
{ \
    double t = ((date1 - ERFA_DJ00) + date2) / ERFA_DJC;                        /* centuries */ \
    if (IN(t, 100.0)) k->name(t, a, b); else era##Name##_c(date1, date2, a, b); \
}
PAIR(Nut00a, nut00a)
PAIR(Nut00b, nut00b)
PAIR(Nut80, nut80)
PAIR(Xy06, xy06)

#define CIO(Name, name) \
double era##Name(double date1, double date2, double x, double y) \
{ \
    double t = ((date1 - ERFA_DJ00) + date2) / ERFA_DJC; \
    return IN(t, 100.0) ? k->name(t) - x * y / 2.0 : era##Name##_c(date1, date2, x, y); \
}
CIO(S06, s06)
CIO(S00, s00)

int eraEpv00(double date1, double date2, double pvh[2][3], double pvb[2][3])
{
    double t = ((date1 - ERFA_DJ00) + date2) / ERFA_DJY;                        /* years */
    if (!IN(t, 1000.0)) return eraEpv00_c(date1, date2, pvh, pvb);
    k->epv00(t, &pvh[0][0], &pvb[0][0]);
    return fabs(t) <= 100.0 ? 0 : 1;
}

double eraDtdb(double date1, double date2, double ut, double elong, double u, double v)
{
    double t = ((date1 - ERFA_DJ00) + date2) / ERFA_DJM;                        /* millennia */
    if (!IN(t, 1.0) || !(fabs(ut) <= 1e6) || !(fabs(elong) <= 1e3)) return eraDtdb_c(date1, date2, ut, elong, u, v);
    return k->dtdb(t, ut, elong, u, v);
}
