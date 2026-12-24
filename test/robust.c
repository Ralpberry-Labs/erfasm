/* What ordinary results do not show: registers and stack restored, many threads at once, dates at and beyond the limits. */
#include <math.h>
#include <pthread.h>
#include <stdio.h>
#include <string.h>
#include "erfa.h"
#include "erfam.h"
#include "../src/erfasm.h"
void abi_call(void *fn, const unsigned long long *before, unsigned long long *after, const double *d, void *p, void *q);
#ifdef __aarch64__
#define SAVED 18
#define EACH(X) X(nut00a, fcma) X(nut00b, fcma) X(nut80, fcma) X(xy06, fcma) X(s06, fcma) X(s00, fcma) X(epv00, fcma) X(dtdb, fcma) X(nut00a, neon) X(nut00b, neon) X(nut80, neon) X(xy06, neon) X(s06, neon) X(s00, neon) X(epv00, neon) X(dtdb, neon)
#else
#define SAVED 6
#define EACH(X) X(nut00a, avx2) X(nut00b, avx2) X(nut80, avx2) X(xy06, avx2) X(s06, avx2) X(s00, avx2) X(epv00, avx2) X(dtdb, avx2)
#endif
#define DECLARE(f, v) void erfasm_##f##_##v(void);
EACH(DECLARE)
#define ENTRY(f, v) { #f "_" #v, (void *)erfasm_##f##_##v },
static const struct { const char *name; void *fn; } all[] = { EACH(ENTRY) };
static int runs_here(const char *name) { return erfasmUse(strrchr(name, '_') + 1) == 0; }       /* does this CPU have the instructions? */
static int bad;
#define CHECK(ok, ...) do { if (!(ok)) { bad++; printf("FAILED: " __VA_ARGS__); puts(""); } } while (0)
static void answers(double d, double *o)
{
    eraNut00a(ERFA_DJ00, d, o, o + 1); eraXy06(ERFA_DJ00, d, o + 2, o + 3); eraEpv00(ERFA_DJ00, d, (double (*)[3])(o + 4), (double (*)[3])(o + 10));
    o[16] = eraDtdb(ERFA_DJ00, d, 0.3, 1.2, 5000.0, 3000.0); o[17] = eraS06(ERFA_DJ00, d, 0, 0); eraNut80(ERFA_DJ00, d, o + 18, o + 19); eraNut00b(ERFA_DJ00, d, o + 20, o + 21);
}
static double want[64][22];
static void *worker(void *p) { long wrong = 0; for (int r = 0; r < 300; r++) for (int i = 0; i < 64; i++) { double o[22]; answers(i * 311.7 - 9000, o); wrong += memcmp(o, want[i], sizeof o) != 0; } *(long *)p = wrong; return NULL; }
int main(void)
{
    double guard[40];
    for (size_t i = 0; i < sizeof all / sizeof *all; i++) {
        if (!runs_here(all[i].name)) { printf("%s: skipped, this CPU does not have the instructions\n", all[i].name); continue; }
        unsigned long long in[20], out[20]; for (int j = 0; j < 20; j++) { in[j] = 0x3FF1234500000000ULL + 0x1111 * j; out[j] = 0; }
        for (int j = 0; j < 40; j++) guard[j] = -7; const double d[5] = { 0.0731, 0.3, 1.2, 5000, 3000 };
        abi_call(all[i].fn, in, out, d, guard + 10, guard + 25);
        for (int j = 0; j < SAVED; j++) CHECK(in[j] == out[j], "%s changes preserved register %d", all[i].name, j);
        CHECK(out[18] == 0, "%s moves the stack pointer", all[i].name);
        int two = strstr(all[i].name, "epv") ? 6 : strstr(all[i].name, "s0") == all[i].name || strstr(all[i].name, "dtdb") ? 0 : 1;
        for (int j = 0; j < 40; j++) CHECK((j >= 10 && j < 10 + two) || (j >= 25 && j < 25 + two) ? guard[j] != -7 : guard[j] == -7, "%s writes the wrong memory (%d)", all[i].name, j);
    }
    erfasmUse(NULL); for (int i = 0; i < 64; i++) answers(i * 311.7 - 9000, want[i]);
    pthread_t t[16]; long wrong[16]; for (int i = 0; i < 16; i++) pthread_create(&t[i], NULL, worker, &wrong[i]);
    for (int i = 0; i < 16; i++) { pthread_join(t[i], NULL); CHECK(!wrong[i], "thread %d got %ld different answers", i, wrong[i]); }
    const double odd[] = { NAN, INFINITY, -INFINITY, 1e300, 3652500.0, 3652500.1, -3652500.0, 365250.0, 365250.1, 0.0, -0.0, 1e-300 };
    for (int i = 0; i < 12; i++) {
        double x[22], y[22]; erfasmUse(NULL); answers(odd[i], x); erfasmUse("0"); answers(odd[i], y); erfasmUse(NULL);
        for (int j = 0; j < 22; j++) CHECK(isnan(x[j]) == isnan(y[j]) && !(fabs(x[j] - y[j]) > 1e-9 * (1 + fabs(y[j]))), "date %g, value %d: %g instead of %g", odd[i], j, x[j], y[j]);
    }
    puts(bad ? "FAILED" : "registers, stack, memory, 16 threads and odd dates all fine"); return bad != 0;
}
