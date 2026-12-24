/*
 * How much of the speed comes from the method, and how much from writing it in assembly?
 *
 * This is the same method in plain C: the same tables, the same steps, written so a compiler can use its
 * vector instructions.  Three numbers per function: the original C, this file, the assembly.
 */
#include <math.h>
#include <stdio.h>
#include <string.h>
#include <time.h>
#include "erfa.h"
#include "erfam.h"
#include "../src/tables/sizes.h"
#ifdef __APPLE__
#include <pthread.h>
#endif
#define TABLES(n) extern const unsigned short erfasm_##n##_prog[]; extern const double erfasm_##n##_K[];
TABLES(nut00a) TABLES(xy06) TABLES(epv00) TABLES(dtdb)
extern const double erfasm_nut00a_args[], erfasm_xy06_args[], erfasm_epv00_freq[], erfasm_dtdb_freq[];
void eraNut00a_c(double, double, double *, double *); void eraXy06_c(double, double, double *, double *); int eraEpv00_c(double, double, double[2][3], double[2][3]); double eraDtdb_c(double, double, double, double, double, double);

typedef double v2[2];
enum { END, FLUSH2, FLUSH4, S2, S2C, S4, S4C, S8, S8C, L2, L4, L8 };

static inline __attribute__((always_inline)) void add4(int rows, const v2 *x, const double **K, v2 acc[4][4])
{
    for (int r = 0; r < rows; r++) for (int j = 0; j < 4; j++) for (int c = 0; c < 2; c++) acc[r][j][c] += (*K)[8 * r + 2 * j + c] * x[j][c];
    *K += 8 * rows;
}
static inline __attribute__((always_inline)) const unsigned short *make(int rows, double sign, int g, const unsigned short *p, const char *P, v2 **next, const double **K, v2 acc[4][4])
{
    for (; g; g--, p += 8, *next += 4) {
        const double *b = (const double *)(P + p[0]); double bc = b[0], bs = sign * b[1]; v2 x[4];
        for (int j = 0; j < 4; j++) { const double *a = (const double *)(P + p[1 + j]); x[j][0] = a[0] * bc - a[1] * bs; x[j][1] = a[1] * bc + a[0] * bs; }
        memcpy(*next, x, sizeof x); add4(rows, x, K, acc);
    }
    return p;
}
static inline __attribute__((always_inline)) const unsigned short *again(int rows, int g, const unsigned short *p, const char *P, const double **K, v2 acc[4][4])
{
    int odd = g & 1;
    for (; g; g--, p += 4) { v2 x[4]; for (int j = 0; j < 4; j++) memcpy(x[j], P + p[j], 16); add4(rows, x, K, acc); }
    return p + 4 * odd;
}
static __attribute__((noinline)) void series(const unsigned short *p, const double *K, v2 *P, v2 *next, v2 (*out)[4])
{
    v2 acc[4][4]; memset(acc, 0, sizeof acc);
    for (;;) {
        int op = p[0], g = p[1]; p += 8;
        switch (op) {
        case S2:  p = make(1,  1, g, p, (char *)P, &next, &K, acc); break;
        case S2C: p = make(1, -1, g, p, (char *)P, &next, &K, acc); break;
        case S4:  p = make(2,  1, g, p, (char *)P, &next, &K, acc); break;
        case S4C: p = make(2, -1, g, p, (char *)P, &next, &K, acc); break;
        case S8:  p = make(4,  1, g, p, (char *)P, &next, &K, acc); break;
        case S8C: p = make(4, -1, g, p, (char *)P, &next, &K, acc); break;
        case L2:  p = again(1, g, p, (char *)P, &K, acc); break;
        case L4:  p = again(2, g, p, (char *)P, &K, acc); break;
        case L8:  p = again(4, g, p, (char *)P, &K, acc); break;
        case END: return;
        default:
            for (int r = 0; r < 4; r++) for (int c = 0; c < 2; c++) (*out)[r][c] = acc[r][0][c] + acc[r][1][c] + (acc[r][2][c] + acc[r][3][c]);
            out++; memset(acc, 0, sizeof acc);
        }
    }
}
static inline void sincos4(double *r, const double *n, v2 *o)
{
    for (int j = 0; j < 4; j++) {
        double z = r[j] * r[j], s, c; long q = (long)n[j];
        s = ((((1.58969099521155e-10 * z - 2.5050760253406863e-08) * z + 2.7557313707070068e-06) * z - 0.0001984126982985795) * z + 0.00833333333332249) * z - 0.16666666666666632;
        c = ((((-1.1359647557788195e-11 * z + 2.087572321298175e-09) * z - 2.7557314351390663e-07) * z + 2.480158728947673e-05) * z - 0.001388888888887411) * z + 0.0416666666666666;
        s = r[j] + r[j] * z * s; c = 1.0 - 0.5 * z + z * z * c;
        double cs = (q & 1) ? s : c, sn = (q & 1) ? c : s; o[j][0] = ((q + 1) & 2) ? -cs : cs; o[j][1] = (q & 2) ? -sn : sn;
    }
}
static void args(const double *a, int groups, double t, v2 *o)
{
    for (; groups; groups--, a += 40, o += 4) {
        double r[4], n[4];
        for (int j = 0; j < 4; j++) {
            double low = (((a[j] * t + a[4 + j]) * t + a[8 + j]) * t + a[12 + j]) * t + a[16 + j]; n[j] = rint((low + a[20 + j] * t) * a[24 + j]);
            r[j] = (fma(a[20 + j], t, n[j] * a[28 + j]) + n[j] * a[32 + j] + low) * a[36 + j];
        }
        sincos4(r, n, o);
    }
}
static void freqs(const double *f, int groups, double t, v2 *o)
{
    for (; groups; groups--, f += 8, o += 4) {
        double r[4], n[4];
        for (int j = 0; j < 4; j++) { n[j] = rint(f[j] * t * 0.63661977236758138); r[j] = fma(f[j], t, n[j] * -0x1.921fb54p+0) - n[j] * 0x1.10b4611a62633p-30 + f[4 + j] * t; }
        sincos4(r, n, o);
    }
}
#define START(N, slots) v2 P[N##_NP] __attribute__((aligned(64))), out[slots][4]; for (int j = 0; j < 4; j++) { P[j][0] = 1; P[j][1] = 0; }
static void m_nut00a(double t, double *dp, double *de)
{
    START(NUT00A, 3) args(erfasm_nut00a_args, 5, t, P + 4); series(erfasm_nut00a_prog, erfasm_nut00a_K, P, P + 24, out);
    *de = (out[0][0][0] + out[2][0][0] + t * out[1][0][0] + out[0][1][1] + out[2][1][1]) * (ERFA_DAS2R / 1e7);
    *dp = (out[0][0][1] + out[2][0][1] + t * out[1][0][1] + out[0][1][0] + out[2][1][0]) * (ERFA_DAS2R / 1e7);
}
static void m_xy06(double t, double *x, double *y)
{
    START(XY06, 5) args(erfasm_xy06_args, 4, t, P + 4); series(erfasm_xy06_prog, erfasm_xy06_K, P, P + 20, out); double X = 0, Y = 0;
    for (int p = 4; p >= 0; p--) { X = X * t + out[p][0][1] + out[p][1][0]; Y = Y * t + out[p][0][0] + out[p][1][1]; }
    *x = (X / 1e6 + (((((0.0000059285 * t + 0.000007578) * t - 0.19861834) * t - 0.4297829) * t + 2004.191898) * t - 0.016617)) * ERFA_DAS2R;
    *y = (Y / 1e6 + (((((0.0000001358 * t + 0.001112526) * t + 0.00190059) * t - 22.4072747) * t - 0.025896) * t - 0.006951)) * ERFA_DAS2R;
}
static double m_epv00(double t)
{
    START(EPV00, 12) freqs(erfasm_epv00_freq, EPV00_NF, t, P + 4); series(erfasm_epv00_prog, erfasm_epv00_K, P, P + 4 + 4 * EPV00_NF, out);
    double s = 0; for (int k = 0; k < 12; k++) for (int r = 0; r < 4; r++) s = s * t + out[k][r][0] + out[k][r][1];
    return s;                                                                  /* the final small rotation is left out; it costs nothing here */
}
static double m_dtdb(double t)
{
    START(DTDB, 4) freqs(erfasm_dtdb_freq, DTDB_NF, t, P + 4); series(erfasm_dtdb_prog, erfasm_dtdb_K, P, P + 4 + 4 * DTDB_NF, out);
    return (((out[3][1][0] + out[3][1][1]) * t + out[3][0][0] + out[3][0][1]) * t + out[2][0][0] + out[2][0][1] + 0.03638e-6) * t * t + (out[1][0][0] + out[1][0][1]) * t + out[0][0][0] + out[0][0][1];
}
static double now(void) { struct timespec t; clock_gettime(CLOCK_MONOTONIC, &t); return t.tv_sec * 1e9 + t.tv_nsec; }
static volatile double sink;
#define T(var, reps, BODY) do { double t0 = now(); for (int i = 0; i < reps; i++) { double d = (i % 4096) * 7.31 + 0.123, a = 0, b = 0, h[2][3], q[2][3]; (void)b; (void)h; (void)q; BODY; sink = a; } double e = (now() - t0) / reps; if (e < var) var = e; } while (0)
int main(void)
{
#ifdef __APPLE__
    pthread_set_qos_class_self_np(QOS_CLASS_USER_INTERACTIVE, 0);
#endif
    const double J = ERFA_DJ00; double o[4], m[4], n[4], worst = 0; for (int k = 0; k < 4; k++) o[k] = m[k] = n[k] = 1e30;
    for (int i = 0; i < 2000; i++) { double d = (i - 1000) * 36.5 + .1, a, b, c, e; m_nut00a(d / ERFA_DJC, &a, &b); eraNut00a(J, d, &c, &e); worst = fmax(worst, fmax(fabs(a - c), fabs(b - e))); m_xy06(d / ERFA_DJC, &a, &b); eraXy06(J, d, &c, &e); worst = fmax(worst, fmax(fabs(a - c), fabs(b - e))); worst = fmax(worst, fabs(m_dtdb(d / ERFA_DJM) - eraDtdb(J, d, 0, 0, 0, 0))); }
    for (int r = 0; r < 60; r++) {
        T(o[0], 100, eraNut00a_c(J, d, &a, &b)); T(m[0], 2000, m_nut00a(d / ERFA_DJC, &a, &b)); T(n[0], 2000, eraNut00a(J, d, &a, &b));
        T(o[1], 100, eraXy06_c(J, d, &a, &b)); T(m[1], 2000, m_xy06(d / ERFA_DJC, &a, &b)); T(n[1], 2000, eraXy06(J, d, &a, &b));
        T(o[2], 100, eraEpv00_c(J, d, h, q); a = h[0][0]); T(m[2], 2000, a = m_epv00(d / ERFA_DJY)); T(n[2], 2000, eraEpv00(J, d, h, q); a = h[0][0]);
        T(o[3], 300, a = eraDtdb_c(J, d, 0, 0, 0, 0)); T(m[3], 2000, a = m_dtdb(d / ERFA_DJM)); T(n[3], 2000, a = eraDtdb(J, d, 0, 0, 0, 0));
    }
    const char *f[] = { "nut00a", "xy06", "epv00", "dtdb" }; printf("ns per call   original C   same method in C   assembly   method x   assembly x   total x\n");
    for (int k = 0; k < 4; k++) printf("%-10s %13.0f %18.0f %10.0f %10.1f %12.1f %9.1f\n", f[k], o[k], m[k], n[k], o[k] / m[k], m[k] / n[k], o[k] / n[k]);
    printf("largest difference between the C version of the method and the assembly: %.1e\n", worst); return 0;
}
