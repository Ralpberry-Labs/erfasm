/* Time ERFA functions with the original C and with the assembly, turn about in one process.  Best of many short runs.
 * Dates are a week apart: neighbouring dates suit the original, whose sin and cos are easier to predict then. */
#include <stdio.h>
#include <string.h>
#include <time.h>
#include "erfa.h"
#include "../src/erfasm.h"
#ifdef __APPLE__
#include <pthread.h>
#endif
#define J 2451545.0
#define SITE 0.1, -1.2, 0.5, 2000.0, 1e-7, 1e-7, 800.0, 10.0, 0.5, 0.55          /* UT1-UTC, place, polar motion, weather, wavelength */
typedef double fn(double d);
static double pv[2][3], pb[2][3], m[3][3], a, b, c, e, f, g; static eraASTROM as;
static double nut00a(double d) { eraNut00a(J, d, &a, &b); return a; }
static double nut00b(double d) { eraNut00b(J, d, &a, &b); return a; }
static double nut80(double d) { eraNut80(J, d, &a, &b); return a; }
static double xy06(double d) { eraXy06(J, d, &a, &b); return a; }
static double s06(double d) { return eraS06(J, d, 1e-4, 1e-5); }
static double s00(double d) { return eraS00(J, d, 1e-4, 1e-5); }
static double epv00(double d) { eraEpv00(J, d, pv, pb); return pv[0][0]; }
static double dtdb(double d) { return eraDtdb(J, d, 0.3, 1.2, 5000.0, 3000.0); }
static double pnm06a(double d) { eraPnm06a(J, d, m); return m[0][0]; }
static double xys06a(double d) { eraXys06a(J, d, &a, &b, &c); return a; }
static double gst06a(double d) { return eraGst06a(J, d, J, d); }
static double apci13(double d) { eraApci13(J, d, &as, &a); return a; }
static double apco13(double d) { eraApco13(J, d, SITE, &as, &a); return a; }
static double atco13(double d) { eraAtco13(1.1, 0.3, 1e-6, 1e-6, 0.1, 10.0, J, d, SITE, &a, &b, &c, &e, &f, &g); return a; }
static double atoc13(double d) { eraAtoc13("R", 1.1, 0.3, J, d, SITE, &a, &b); return a; }
static double moon98(double d) { eraMoon98(J, d, pv); return pv[0][0]; }
static const struct { const char *name, *what; fn *f; } list[] = {
    { "nut00a", "nutation, full model", nut00a }, { "nut00b", "nutation, short model", nut00b }, { "nut80", "nutation, 1980 model", nut80 }, { "xy06", "celestial pole X, Y from series", xy06 },
    { "s06", "CIO locator", s06 }, { "s00", "CIO locator, 2000", s00 }, { "epv00", "Earth position and velocity", epv00 }, { "dtdb", "TDB-TT clock correction", dtdb },
    { "pnm06a", "precession-nutation matrix", pnm06a }, { "xys06a", "pole and CIO locator", xys06a }, { "gst06a", "apparent sidereal time", gst06a }, { "apci13", "star setup, no observer", apci13 },
    { "apco13", "star setup, ground observer", apco13 }, { "atco13", "star to telescope angles", atco13 }, { "atoc13", "telescope angles to star", atoc13 }, { "moon98", "Moon (left in C)", moon98 } };
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec * 1e9 + t.tv_nsec; }
static volatile double sink;
int main(void)
{
    int n = sizeof list / sizeof *list; double best[32][2]; for (int i = 0; i < 32; i++) best[i][0] = best[i][1] = 1e30;
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);                /* keep off the efficiency cores */
#endif
    erfasmUse(NULL); const char *name = erfasmKernels();
    for (int round = 0; round < 25; round++) for (int i = 0; i < n; i++) for (int q = 0; q < 2; q++) {
        erfasmUse(q ? NULL : "0"); int calls = 0; double t0 = now(), t;
        do { for (int j = 0; j < 10; j++, calls++) sink = list[i].f(calls % 4096 * 7.31 + 0.123); t = now() - t0; } while (t < 2e6);
        if (t / calls < best[i][q]) best[i][q] = t / calls;
    }
    printf("%-8s %-34s %12s %12s %8s\n", "function", "", "original C", name, "faster");
    for (int i = 0; i < n; i++) printf("%-8s %-34s %9.0f ns %9.0f ns %7.1fx\n", list[i].name, list[i].what, best[i][0], best[i][1], best[i][0] / best[i][1]);
    return 0;
}
