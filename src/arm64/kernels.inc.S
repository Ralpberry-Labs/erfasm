/*
 * erfasm: ERFA's harmonic series, hand-written for ARM64.
 *
 * A phasor is one 128-bit register holding (cos x, sin x).  Each series is a small program (built by
 * tools/gen_tables.py) that makes a new phasor from two older ones with a single complex multiply and
 * adds it, weighted, to running sums.  Included twice: with FCMA complex-multiply instructions, and with
 * plain ARMv8.0 NEON for older cores.
 *
 * series_run   x0 program  x1 weights  x2 phasors  x3 sums out  x4 next free phasor     clobbers v0-v31
 * args_run     d0 time     x5 table    x6 groups   x4 phasors out                       clobbers v1-v31
 * freq_run     d0 time     x5 table    x6 groups   x4 phasors out                       clobbers v1-v31
 */
#ifdef __APPLE__
.macro LEA r, sym
    adrp    \r, _\sym@PAGE
    add     \r, \r, _\sym@PAGEOFF
.endm
#else
.macro LEA r, sym
    adrp    \r, \sym
    add     \r, \r, :lo12:\sym
.endm
#endif

/* Set up factor b (always v12), then  d = a * b  (rot 90)  or  a * conj(b)  (rot 270). */
.macro FACTOR
#ifndef FCMA
    fmul    v13.2d, v15.2d, v12.d[1]            /* v15 = (-1, 1), so v13 = (-sin b, sin b) */
#endif
.endm
.macro TIMESB d, a, rot
    fmul    \d\().2d, \a\().2d, v12.d[0]
#ifdef FCMA
    fcmla   \d\().2d, v12.2d, \a\().2d, #\rot
#else
    ext     v14.16b, \a\().16b, \a\().16b, #8
  .if \rot == 90
    fmla    \d\().2d, v14.2d, v13.2d
  .else
    fmls    \d\().2d, v14.2d, v13.2d
  .endif
#endif
.endm

    .text
/* ------------------------------------------------------------------ the series engine */
/*
 * The program format is described in tools/gen_tables.py.  The cores this was tuned on do three 128-bit
 * loads and about 3.5 multiply-adds per cycle, and nothing else limits the loops below.  So a group's
 * five 16-bit offsets arrive in one paired load and are split with shifts, which are nearly free, and
 * four products share one factor, which leaves loads and arithmetic in balance.
 */
.macro NEXT
    ldrh    w5, [x0]
    ldrh    w6, [x0, #2]                        /* groups of four phasors */
    add     x0, x0, #16
    ldrsw   x5, [x10, x5, lsl #2]
    add     x5, x10, x5
    br      x5
.endm
.macro ROW off, s0, s1, s2, s3, a, b, c, d      /* add four phasors with one row of weights */
    ldp     q8, q9, [x1, #\off]
    ldp     q10, q11, [x1, #\off+32]
    fmla    \s0\().2d, v8.2d,  \a\().2d
    fmla    \s1\().2d, v9.2d,  \b\().2d
    fmla    \s2\().2d, v10.2d, \c\().2d
    fmla    \s3\().2d, v11.2d, \d\().2d
.endm
.macro ADD4 rows, a, b, c, d
    ROW     0,   v16, v17, v18, v19, \a, \b, \c, \d
  .if \rows > 1
    ROW     64,  v20, v21, v22, v23, \a, \b, \c, \d
  .endif
  .if \rows > 2
    ROW     128, v24, v25, v26, v27, \a, \b, \c, \d
    ROW     192, v28, v29, v30, v31, \a, \b, \c, \d
  .endif
    add     x1, x1, #(64 * \rows)
.endm
.macro MAKE name, rot, rows                     /* four new phasors a*b, kept and added */
    .p2align 5
\name:
1:  ldp     x9, x14, [x0], #16                  /* b a0 a1 a2 | a3 */
    and     x11, x9, #0xffff
    ubfx    x12, x9, #16, #16
    ubfx    x13, x9, #32, #16
    lsr     x9, x9, #48
    ldr     q12, [x2, x11]
    ldr     q0, [x2, x12]
    ldr     q1, [x2, x13]
    ldr     q2, [x2, x9]
    ldr     q3, [x2, x14]
    FACTOR
    TIMESB  v4, v0, \rot
    TIMESB  v5, v1, \rot
    TIMESB  v6, v2, \rot
    TIMESB  v7, v3, \rot
    ADD4    \rows, v4, v5, v6, v7
    stp     q4, q5, [x4]
    stp     q6, q7, [x4, #32]
    add     x4, x4, #64
    subs    w6, w6, #1
    b.ne    1b
    NEXT
.endm
.macro AGAIN name, rows                         /* finished phasors, other weights */
    .p2align 5
\name:
1:  ldr     x9, [x0], #8
    and     x11, x9, #0xffff
    ubfx    x12, x9, #16, #16
    ubfx    x13, x9, #32, #16
    lsr     x9, x9, #48
    ldr     q0, [x2, x11]
    ldr     q1, [x2, x12]
    ldr     q2, [x2, x13]
    ldr     q3, [x2, x9]
    ADD4    \rows, v0, v1, v2, v3
    subs    w6, w6, #1
    b.ne    1b
    add     x0, x0, #15
    and     x0, x0, #~15
    NEXT
.endm
.macro TOTAL d, a, b, c, e
    fadd    \a\().2d, \a\().2d, \b\().2d
    fadd    \c\().2d, \c\().2d, \e\().2d
    fadd    \d\().2d, \a\().2d, \c\().2d
.endm

    .p2align 6
series_run:
    adr     x10, 8f
#ifndef FCMA
    fmov    v15.2d, #1.0
    fneg    d14, d15
    mov     v15.d[0], v14.d[0]
#endif
    b       zero4
op_flush4:                                      /* four sums of two lanes each */
    TOTAL   v2, v24, v25, v26, v27
    TOTAL   v3, v28, v29, v30, v31
    stp     q2, q3, [x3, #32]
    TOTAL   v0, v16, v17, v18, v19
    TOTAL   v1, v20, v21, v22, v23
    stp     q0, q1, [x3], #64
zero4:
    .irp    r, 24,25,26,27,28,29,30,31
    movi    v\r\().2d, #0
    .endr
    b       zero2
op_flush2:                                      /* two sums */
    TOTAL   v0, v16, v17, v18, v19
    TOTAL   v1, v20, v21, v22, v23
    stp     q0, q1, [x3], #64
zero2:
    .irp    r, 16,17,18,19,20,21,22,23
    movi    v\r\().2d, #0
    .endr
    NEXT
    MAKE    op_s2,  90,  1
    MAKE    op_s2c, 270, 1
    MAKE    op_s4,  90,  2
    MAKE    op_s4c, 270, 2
    MAKE    op_s8,  90,  4
    MAKE    op_s8c, 270, 4
    AGAIN   op_l2, 1
    AGAIN   op_l4, 2
    AGAIN   op_l8, 4
op_end:
    ret
    .p2align 4
8:  .long   op_end-8b, op_flush2-8b, op_flush4-8b, op_s2-8b, op_s2c-8b, op_s4-8b, op_s4c-8b, op_s8-8b, op_s8c-8b
    .long   op_l2-8b, op_l4-8b, op_l8-8b

/* ------------------------------------------------------------------ sine and cosine, two at a time */
/* v17-v22 S1..S6   v23-v28 C1..C6   v29 1.0   v30 sign bit   v31 integer 1   v12 0.5   v13 rounding shift */
.macro SINCOS r, q                              /* r in [-pi/4, pi/4], low bits of q = quadrant; appends two phasors */
    fmul    v1.2d, \r\().2d, \r\().2d
    mov     v2.16b, v21.16b
    mov     v4.16b, v27.16b
    fmla    v2.2d, v1.2d, v22.2d
    fmla    v4.2d, v1.2d, v28.2d
    mov     v3.16b, v20.16b
    mov     v5.16b, v26.16b
    fmla    v3.2d, v2.2d, v1.2d
    fmla    v5.2d, v4.2d, v1.2d
    mov     v2.16b, v19.16b
    mov     v4.16b, v25.16b
    fmla    v2.2d, v3.2d, v1.2d
    fmla    v4.2d, v5.2d, v1.2d
    mov     v3.16b, v18.16b
    mov     v5.16b, v24.16b
    fmla    v3.2d, v2.2d, v1.2d
    fmla    v5.2d, v4.2d, v1.2d
    mov     v2.16b, v17.16b
    mov     v4.16b, v23.16b
    fmla    v2.2d, v3.2d, v1.2d
    fmla    v4.2d, v5.2d, v1.2d
    mov     v6.16b, v29.16b
    fmul    v3.2d, \r\().2d, v1.2d
    fmul    v5.2d, v1.2d, v1.2d
    fmls    v6.2d, v1.2d, v12.2d
    fmla    \r\().2d, v3.2d, v2.2d              /* sin r */
    fmla    v6.2d, v5.2d, v4.2d                 /* cos r */
    cmtst   v1.2d, \q\().2d, v31.2d             /* odd quadrant: swap */
    add     v3.2d, \q\().2d, v31.2d
    shl     v4.2d, \q\().2d, #62
    shl     v3.2d, v3.2d, #62
    mov     v2.16b, v1.16b
    and     v4.16b, v4.16b, v30.16b
    and     v3.16b, v3.16b, v30.16b
    bsl     v2.16b, v6.16b, \r\().16b
    bsl     v1.16b, \r\().16b, v6.16b
    eor     v2.16b, v2.16b, v4.16b              /* sin x */
    eor     v1.16b, v1.16b, v3.16b              /* cos x */
    zip1    v3.2d, v1.2d, v2.2d
    zip2    v4.2d, v1.2d, v2.2d
    stp     q3, q4, [x4], #32
.endm
.macro SINCOS_CONSTANTS
    adr     x9, sincos_k
    ld1r    {v17.2d}, [x9], #8
    ld1r    {v18.2d}, [x9], #8
    ld1r    {v19.2d}, [x9], #8
    ld1r    {v20.2d}, [x9], #8
    ld1r    {v21.2d}, [x9], #8
    ld1r    {v22.2d}, [x9], #8
    ld1r    {v23.2d}, [x9], #8
    ld1r    {v24.2d}, [x9], #8
    ld1r    {v25.2d}, [x9], #8
    ld1r    {v26.2d}, [x9], #8
    ld1r    {v27.2d}, [x9], #8
    ld1r    {v28.2d}, [x9], #8
    ld1r    {v13.2d}, [x9], #8
    ld1r    {v30.2d}, [x9], #8
    ld1r    {v31.2d}, [x9], #8
    fmov    v29.2d, #1.0
    fmov    v12.2d, #0.5
.endm
    .p2align 4
sincos_k:
    .quad   0xBFC5555555555549, 0x3F8111111110F8A6, 0xBF2A01A019C161D5, 0x3EC71DE357B1FE7D
    .quad   0xBE5AE5E68A2B9CEB, 0x3DE5D93A5ACFD57C, 0x3FA555555555554C, 0xBF56C16C16C15177
    .quad   0x3EFA01A019CB1590, 0xBE927E4F809C52AD, 0x3E21EE9EBDB4B1C4, 0xBDA8FAE9BE8838D4
    .quad   0x4338000000000000, 0x8000000000000000, 1
freq_k:                                         /* 2/pi, -(pi/2 to 30 bits), -(the rest) */
    .quad   0x3FE45F306DC9C883, 0xBFF921FB54000000, 0xBE110B4611A62633

/*
 * Fundamental arguments: low + c1 t, where low = c0 + c1' t + c2 t^2 + c3 t^3 + c4 t^4 and c1' is the digits of
 * c1 that did not fit.  Whole quarter turns come off c1 t inside one fused step, so nothing is lost there.
 */
.macro ARGS2 o
    ldr     q0, [x5, #\o]
    ldr     q1, [x5, #\o+32]
    fmla    v1.2d, v0.2d, v16.2d
    ldr     q0, [x5, #\o+64]
    fmla    v0.2d, v1.2d, v16.2d
    ldr     q1, [x5, #\o+96]
    fmla    v1.2d, v0.2d, v16.2d
    ldr     q4, [x5, #\o+128]
    fmla    v4.2d, v1.2d, v16.2d                /* low */
    ldr     q3, [x5, #\o+160]                   /* c1 */
    mov     v5.16b, v4.16b
    fmla    v5.2d, v3.2d, v16.2d
    ldr     q2, [x5, #\o+192]
    mov     v7.16b, v13.16b
    fmla    v7.2d, v5.2d, v2.2d
    fsub    v2.2d, v7.2d, v13.2d                /* quarter turns */
    ldr     q0, [x5, #\o+224]
    fmul    v0.2d, v2.2d, v0.2d
    fmla    v0.2d, v3.2d, v16.2d
    ldr     q1, [x5, #\o+256]
    fmla    v0.2d, v2.2d, v1.2d
    fadd    v0.2d, v0.2d, v4.2d
    ldr     q3, [x5, #\o+288]
    fmul    v0.2d, v0.2d, v3.2d
    SINCOS  v0, v7
.endm
    .p2align 6
args_run:
    dup     v16.2d, v0.d[0]
    SINCOS_CONSTANTS
1:  ARGS2   0
    ARGS2   16
    add     x5, x5, #320
    subs    x6, x6, #1
    b.ne    1b
    ret

/* Real frequencies: x = c t + c' t, c' being the digits of c that did not fit.  Reduced the same way. */
.macro FREQ2 o
    ldr     q1, [x5, #\o]
    mov     v7.16b, v13.16b
    fmul    v2.2d, v1.2d, v16.2d
    fmla    v7.2d, v2.2d, v9.2d
    fsub    v2.2d, v7.2d, v13.2d
    fmul    v0.2d, v2.2d, v10.2d
    fmla    v0.2d, v1.2d, v16.2d
    ldr     q1, [x5, #\o+32]
    fmla    v0.2d, v2.2d, v11.2d
    fmla    v0.2d, v1.2d, v16.2d
    SINCOS  v0, v7
.endm
    .p2align 6
freq_run:
    dup     v16.2d, v0.d[0]
    SINCOS_CONSTANTS
    adr     x9, freq_k
    ld1r    {v9.2d}, [x9], #8
    ld1r    {v10.2d}, [x9], #8
    ld1r    {v11.2d}, [x9]
1:  FREQ2   0
    FREQ2   16
    add     x5, x5, #64
    subs    x6, x6, #1
    b.ne    1b
    ret

/* ------------------------------------------------------------------ frames */
/* x19 = sums, x20 = phasors, x21/x22 = result pointers, d8 is free for the caller's time after ENTER */
.macro ENTER np, slots
    .cfi_startproc
    stp     x29, x30, [sp, #-160]!
    .cfi_def_cfa_offset 160
    .cfi_offset w29, -160
    .cfi_offset w30, -152
    mov     x29, sp
    .cfi_def_cfa w29, 160
    stp     x19, x20, [sp, #16]
    stp     x21, x22, [sp, #32]
    stp     d8,  d9,  [sp, #48]
    stp     d10, d11, [sp, #64]
    stp     d12, d13, [sp, #80]
    stp     d14, d15, [sp, #96]
    .cfi_offset w19, -144
    .cfi_offset w20, -136
    .cfi_offset w21, -128
    .cfi_offset w22, -120
    .set    room, (\np*16 + \slots*64 + 127) & ~63
    .rept   room / 4096                         /* touch each page in order so a guard page is never skipped */
    sub     sp, sp, #4096
    str     xzr, [sp]
    .endr
    sub     x9, sp, #(room & 4095)
    and     sp, x9, #~63
    mov     x19, sp
    add     x20, sp, #(\slots*64)
    str     d0, [x29, #112]                     /* keep t */
    fmov    d31, #1.0                           /* four copies of the constant phasor (1, 0); v0-v7 hold arguments */
    stp     q31, q31, [x20]
    stp     q31, q31, [x20, #32]
    add     x4, x20, #64
.endm
.macro LEAVE
    mov     sp, x29
    ldp     d14, d15, [sp, #96]
    ldp     d12, d13, [sp, #80]
    ldp     d10, d11, [sp, #64]
    ldp     d8,  d9,  [sp, #48]
    ldp     x21, x22, [sp, #32]
    ldp     x19, x20, [sp, #16]
    ldp     x29, x30, [sp], #160
    ret
    .cfi_endproc
.endm
.macro RUN name
    LEA     x0, erfasm_\name\()_prog
    LEA     x1, erfasm_\name\()_K
    mov     x2, x20
    mov     x3, x19
    bl      series_run
    ldr     d31, [x29, #112]                    /* t again */
.endm
.macro ARGS name, groups
    LEA     x5, erfasm_\name\()_args
    mov     x6, #\groups
    bl      args_run
.endm
.macro SWAPADD d, a, b                          /* d = a + (b with halves exchanged) */
    ext     \b\().16b, \b\().16b, \b\().16b, #8
    fadd    \d\().2d, \a\().2d, \b\().2d
.endm

/* ------------------------------------------------------------------ void nut00a(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut00a)
    ENTER   NUT00A_NP, 3
    mov     x21, x0
    mov     x22, x1
    ARGS    nut00a, 5
    RUN     nut00a
    ldp     q0, q1, [x19]                       /* luni-solar: (deps, dpsi) and, from the out-of-phase weights, (dpsi, deps) */
    ldr     q2, [x19, #64]                      /* its (deps, dpsi) per century */
    ldp     q3, q4, [x19, #128]                 /* planetary, laid out like the first pair */
    fadd    v1.2d, v1.2d, v4.2d
    fadd    v0.2d, v0.2d, v3.2d
    fmla    v0.2d, v2.2d, v31.d[0]
    SWAPADD v0, v0, v1
    adr     x9, unit_k
    ldr     d3, [x9]
    fmul    v0.2d, v0.2d, v3.d[0]
    st1     {v0.d}[1], [x21]
    st1     {v0.d}[0], [x22]
    LEAVE
    ENDFUNC(FN(erfasm_nut00a))
    .p2align 4
unit_k:                                         /* 0.1 uas, 0.1 mas, 1e6, arcsec in radians; nut00b planetary bias (deps, dpsi) */
    .double 4.848136811095359935899141e-13, 4.848136811095359935899141e-10, 1.0e6, 4.848136811095359935899141e-6
bias_k:
    .double 1.88107708270499965513e-9, -6.54498469497873591346e-10

/* ------------------------------------------------------------------ void nut00b(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut00b)
    ENTER   NUT00B_NP, 2
    mov     x21, x0
    mov     x22, x1
    ARGS    nut00b, 2
    RUN     nut00b
    ldp     q0, q1, [x19]
    ldr     q2, [x19, #64]
    fmla    v0.2d, v2.2d, v31.d[0]
    SWAPADD v0, v0, v1
    adr     x9, unit_k
    ldr     d3, [x9]
    adr     x9, bias_k
    ldr     q4, [x9]
    fmla    v4.2d, v0.2d, v3.d[0]
    st1     {v4.d}[1], [x21]
    st1     {v4.d}[0], [x22]
    LEAVE
    ENDFUNC(FN(erfasm_nut00b))

/* ------------------------------------------------------------------ void nut80(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut80)
    ENTER   NUT80_NP, 2
    mov     x21, x0
    mov     x22, x1
    ARGS    nut80, 2
    RUN     nut80
    ldr     q0, [x19]
    ldr     q2, [x19, #64]
    fmla    v0.2d, v2.2d, v31.d[0]
    adr     x9, unit_k
    ldr     d3, [x9, #8]
    fmul    v0.2d, v0.2d, v3.d[0]
    st1     {v0.d}[1], [x21]
    st1     {v0.d}[0], [x22]
    LEAVE
    ENDFUNC(FN(erfasm_nut80))

/* ------------------------------------------------------------------ void xy06(t, *x, *y) */
    FUNC FN(erfasm_xy06)
    ENTER   XY06_NP, 5
    mov     x21, x0
    mov     x22, x1
    ARGS    xy06, 4
    RUN     xy06
    ldp     q0, q1, [x19, #256]                 /* t^4 down to t^0, each (Y, X) and (X, Y) */
    SWAPADD v5, v0, v1
    .irp    o, 192, 128, 64, 0
    ldp     q0, q1, [x19, #\o]
    SWAPADD v0, v0, v1
    fmla    v0.2d, v5.2d, v31.d[0]
    mov     v5.16b, v0.16b
    .endr
    adr     x9, unit_k
    ldp     d6, d7, [x9, #16]
    dup     v6.2d, v6.d[0]
    fdiv    v5.2d, v5.2d, v6.2d
    adr     x9, xy_poly
    ldp     q0, q1, [x9]
    fmla    v1.2d, v0.2d, v31.d[0]
    ldp     q0, q2, [x9, #32]
    fmla    v0.2d, v1.2d, v31.d[0]
    fmla    v2.2d, v0.2d, v31.d[0]
    ldp     q0, q1, [x9, #64]
    fmla    v0.2d, v2.2d, v31.d[0]
    fmla    v1.2d, v0.2d, v31.d[0]
    fadd    v1.2d, v1.2d, v5.2d
    fmul    v1.2d, v1.2d, v7.d[0]
    st1     {v1.d}[1], [x21]
    st1     {v1.d}[0], [x22]
    LEAVE
    ENDFUNC(FN(erfasm_xy06))
    .p2align 4
xy_poly:                                        /* (Y, X) t^5 .. t^0, arcsec */
    .double 0.0000001358, 0.0000059285, 0.001112526, 0.000007578, 0.00190059, -0.19861834
    .double -22.4072747, -0.4297829, -0.025896, 2004.191898, -0.006951, -0.016617

/* ------------------------------------------------------------------ double s06(t), s00(t): the CIO locator without its -xy/2 */
.macro CIO sym, name, np
    FUNC    \sym
    ENTER   \np, 2
    ARGS    \name, 2
    RUN     \name
    LEA     x9, erfasm_\name\()_sp
    ldr     q0, [x19]                           /* t^0 */
    ldp     q1, q2, [x19, #64]                  /* t^1 .. t^4 */
    ldp     q3, q4, [x19, #96]
    faddp   d0, v0.2d
    faddp   v1.2d, v1.2d, v2.2d
    faddp   v3.2d, v3.2d, v4.2d
    ldr     d5, [x9]
    ldur    q6, [x9, #8]
    ldur    q7, [x9, #24]
    ldr     d16, [x9, #40]
    fadd    d0, d0, d5
    fadd    v1.2d, v1.2d, v6.2d
    fadd    v3.2d, v3.2d, v7.2d
    mov     d2, v1.d[1]
    mov     d4, v3.d[1]
    fmadd   d4, d16, d31, d4
    fmadd   d3, d4, d31, d3
    fmadd   d2, d3, d31, d2
    fmadd   d1, d2, d31, d1
    fmadd   d0, d1, d31, d0
    adr     x9, unit_k
    ldr     d1, [x9, #24]
    fmul    d0, d0, d1
    LEAVE
.endm
    CIO     FN(erfasm_s06), s06, S06_NP
    ENDFUNC(FN(erfasm_s06))
    CIO     FN(erfasm_s00), s00, S00_NP
    ENDFUNC(FN(erfasm_s00))

.macro FREQS name, groups
    LEA     x5, erfasm_\name\()_freq
    mov     x6, #\groups
    bl      freq_run
.endm

/* ------------------------------------------------------------------ void epv00(t, pvh[2][3], pvb[2][3]) */
.macro COORD d, a, b, c                         /* \a, \b, \c: this coordinate's sums for t^0, t^1, t^2 */
    ldp     q0, q1, [x19, #\a]
    ldp     q2, q3, [x19, #\b]
    ldp     q4, q5, [x19, #\c]
    faddp   \d\().2d, v0.2d, v1.2d              /* (position, velocity) */
    faddp   v2.2d, v2.2d, v3.2d
    faddp   v4.2d, v4.2d, v5.2d
    fmla    v2.2d, v4.2d, v31.d[0]
    fmla    \d\().2d, v2.2d, v31.d[0]
    fmla    v2.2d, v4.2d, v31.d[0]              /* d/dt of the powers of t themselves */
    zip1    v2.2d, v30.2d, v2.2d
    fadd    \d\().2d, \d\().2d, v2.2d
.endm
.macro BCRS x, y, z, out                        /* per day, ecliptic to equatorial, store as pv[2][3] */
    fdiv    \x\().2d, \x\().2d, v29.2d
    fdiv    \y\().2d, \y\().2d, v29.2d
    fdiv    \z\().2d, \z\().2d, v29.2d
    fmul    v1.2d, \x\().2d, v27.d[0]
    fmul    v2.2d, \y\().2d, v28.d[0]
    fmla    \x\().2d, \y\().2d, v26.d[0]
    fmla    v1.2d, \y\().2d, v27.d[1]
    fmla    \x\().2d, \z\().2d, v26.d[1]
    fmls    v1.2d, \z\().2d, v28.d[0]
    fmla    v2.2d, \z\().2d, v27.d[1]
    zip1    v3.2d, \x\().2d, v1.2d
    zip2    v4.2d, \x\().2d, v1.2d
    str     q3, [\out]
    str     d2, [\out, #16]
    stur    q4, [\out, #24]
    add     x9, \out, #40
    st1     {v2.d}[1], [x9]
.endm
    FUNC FN(erfasm_epv00)
    ENTER   EPV00_NP, 12
    mov     x21, x0
    mov     x22, x1
    FREQS   epv00, EPV00_NF
    RUN     epv00
    movi    v30.2d, #0
    adr     x9, epv_k
    ldp     q26, q27, [x9]
    ldp     q28, q29, [x9, #32]
    COORD   v16, 0,   128, 256                  /* Sun to Earth */
    COORD   v17, 32,  160, 288
    COORD   v18, 64,  192, 320
    COORD   v19, 384, 512, 640                  /* barycentre to Sun */
    COORD   v20, 416, 544, 672
    COORD   v21, 448, 576, 704
    fadd    v19.2d, v19.2d, v16.2d
    fadd    v20.2d, v20.2d, v17.2d
    fadd    v21.2d, v21.2d, v18.2d
    BCRS    v16, v17, v18, x21
    BCRS    v19, v20, v21, x22
    LEAVE
    ENDFUNC(FN(erfasm_epv00))
    .p2align 4
epv_k:                                          /* am12 am13 | am21 am22=am33 | am32=-am23 . | 1 day, days per year */
    .double 0.000000211284, -0.000000091603, -0.000000230286, 0.917482137087, 0.397776982902, 0.0, 1.0, 365.25

/* ------------------------------------------------------------------ double dtdb(t, ut, elong, u, v) */
    FUNC FN(erfasm_dtdb)
    ENTER   DTDB_NP, 4
    stp     d1, d2, [x29, #120]
    stp     d3, d4, [x29, #136]
    FREQS   dtdb, DTDB_NF
    RUN     dtdb
    ldr     q0, [x19]
    ldr     q1, [x19, #64]
    ldr     q2, [x19, #128]
    ldp     q3, q4, [x19, #192]
    faddp   v0.2d, v0.2d, v1.2d                 /* (w0, w1) */
    faddp   v3.2d, v3.2d, v4.2d                 /* (w3, w4) */
    faddp   d2, v2.2d
    mov     d1, v0.d[1]
    mov     d4, v3.d[1]
    adr     x9, dtdb_k
    ldr     d5, [x9]
    fadd    d2, d2, d5                          /* 0.03638e-6 t^2 rides along */
    fmadd   d3, d4, d31, d3
    fmadd   d2, d3, d31, d2
    fmadd   d1, d2, d31, d1
    fmadd   d0, d1, d31, d0
    ldp     d3, d4, [x29, #136]
    movi    d6, #0
    fcmp    d3, d6
    fccmp   d4, d6, #0, eq
    b.eq    1f                                  /* geocentre: no topocentric part */
    str     d0, [x29, #152]
    ldp     d1, d2, [x29, #120]
    frintz  d3, d1
    fsub    d1, d1, d3
    ldr     d4, [x9, #8]
    fmadd   d0, d1, d4, d2                      /* local solar time, radians */
    add     x4, x20, #64
    adr     x5, dtdb_k + 32
    mov     x6, #1
    bl      freq_run
    ldr     d0, [x29, #112]
    ARGS    dtopo, 2
    RUN     dtopo
    ldr     q1, [x19]
    ldp     d3, d4, [x29, #136]
    ldr     d0, [x29, #152]
    mov     d2, v1.d[1]
    fmadd   d0, d2, d3, d0
    fmadd   d0, d1, d4, d0
1:  LEAVE
    ENDFUNC(FN(erfasm_dtdb))
    .p2align 4
dtdb_k:
    .double 0.03638e-6, 6.283185307179586476925287, 0.0, 0.0
    .double 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0
    NOEXECSTACK
