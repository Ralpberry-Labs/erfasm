/* One call at a time with nothing in the caches: the median of single calls, each made after 96 MB of other data went by. */
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>
#include "erfa.h"
#include "../src/erfasm.h"
#ifdef __APPLE__
#include <pthread.h>
#endif
#define J 2451545.0
#define N 101
static double pv[2][3], pb[2][3], a, b, c, e, f, g;
static double nut00a(double d) { eraNut00a(J, d, &a, &b); return a; }
static double xy06(double d) { eraXy06(J, d, &a, &b); return a; }
static double epv00(double d) { eraEpv00(J, d, pv, pb); return pv[0][0]; }
static double dtdb(double d) { return eraDtdb(J, d, 0.3, 1.2, 5000.0, 3000.0); }
static double s06(double d) { return eraS06(J, d, 1e-4, 1e-5); }
static double atco13(double d) { eraAtco13(1.1, 0.3, 1e-6, 1e-6, 0.1, 10.0, J, d, 0.1, -1.2, 0.5, 2000.0, 1e-7, 1e-7, 800.0, 10.0, 0.5, 0.55, &a, &b, &c, &e, &f, &g); return a; }
static const struct { const char *name; double (*f)(double); } list[] = { { "nut00a", nut00a }, { "xy06", xy06 }, { "epv00", epv00 }, { "dtdb", dtdb }, { "s06", s06 }, { "atco13", atco13 } };
/* CLOCK_MONOTONIC counts whole microseconds on a Mac, too coarse for a single call. */
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC_RAW, &t); return t.tv_sec * 1e9 + t.tv_nsec; }
static int up(const void *p, const void *q) { double x = *(const double *)p, y = *(const double *)q; return (x > y) - (x < y); }
static volatile double sink;
int main(void)
{
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);                /* keep off the efficiency cores */
#endif
    size_t size = 96u << 20; char *junk = malloc(size); memset(junk, 1, size); static double t[2][N];
    printf("%-8s %14s %14s %8s\n", "one call", "original C", "assembly", "faster");
    for (size_t i = 0; i < sizeof list / sizeof *list; i++) {
        for (int k = 0; k < N; k++) for (int q = 0; q < 2; q++) {
            erfasmUse(q ? NULL : "0"); long s = 0; for (size_t j = 0; j < size; j += 64) s += junk[j]++; sink = s;
            double t0 = now(); sink = list[i].f(k * 7.31 + 0.123); t[q][k] = now() - t0;
        }
        qsort(t[0], N, sizeof(double), up); qsort(t[1], N, sizeof(double), up);
        printf("%-8s %11.2f us %11.2f us %7.1fx\n", list[i].name, t[0][N / 2] / 1e3, t[1][N / 2] / 1e3, t[0][N / 2] / t[1][N / 2]);
    }
    free(junk); return 0;
}
