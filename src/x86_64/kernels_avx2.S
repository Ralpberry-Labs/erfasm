/*
 * erfasm: ERFA's harmonic series, hand-written for x86-64 with AVX2 and FMA (Intel since 2013, AMD since 2015).
 *
 * Same programs, same tables and the same order of arithmetic as src/arm64/kernels.inc.S, so both give the
 * same bits.  A 256-bit register holds two phasors (cos, sin, cos, sin).  System V calling convention.
 *
 * series_run   rsi program  rdx weights  r14 phasors  r8 sums out  rdi next free phasor   clobbers rax rcx r9-r11 r15
 * args_run     xmm0 time    rax table    ecx groups   rdi phasors out
 * freq_run     xmm0 time    rax table    ecx groups   rdi phasors out
 * All three clobber every vector register.
 */
#include "../asm.h"
#include "../tables/sizes.h"
#define FN(x) x##_avx2
#ifdef __APPLE__
# define REF(x) [rip + _##x]
#else
# define REF(x) [rip + x]
#endif
    .intel_syntax noprefix
    .text

/* ------------------------------------------------------------------ the series engine */
.macro NEXT
    movzx   eax, word ptr [rsi]
    movzx   ecx, word ptr [rsi + 2]             /* groups of four phasors */
    add     rsi, 16
    lea     r9, [rip + jump]
    movsxd  rax, dword ptr [r9 + rax*4]
    add     rax, r9
    jmp     rax
.endm
.macro ADD4 rows                                /* add the phasors in ymm0, ymm1 with their rows of weights */
    vfmadd231pd ymm8,  ymm0, ymmword ptr [rdx]
    vfmadd231pd ymm9,  ymm1, ymmword ptr [rdx + 32]
  .if \rows > 1
    vfmadd231pd ymm10, ymm0, ymmword ptr [rdx + 64]
    vfmadd231pd ymm11, ymm1, ymmword ptr [rdx + 96]
  .endif
  .if \rows > 2
    vfmadd231pd ymm12, ymm0, ymmword ptr [rdx + 128]
    vfmadd231pd ymm13, ymm1, ymmword ptr [rdx + 160]
    vfmadd231pd ymm14, ymm0, ymmword ptr [rdx + 192]
    vfmadd231pd ymm15, ymm1, ymmword ptr [rdx + 224]
  .endif
    add     rdx, 64 * \rows
.endm
.macro MAKE name, sign, rows                    /* four new phasors a*b, kept and added */
    .p2align 5
\name:
2:  movzx   eax,  word ptr [rsi]                /* b */
    movzx   r9d,  word ptr [rsi + 2]            /* a0 to a3 */
    movzx   r10d, word ptr [rsi + 4]
    movzx   r11d, word ptr [rsi + 6]
    movzx   r15d, word ptr [rsi + 8]
    add     rsi, 16
    vbroadcastsd ymm6, qword ptr [r14 + rax]    /* cos b */
    vbroadcastsd ymm7, qword ptr [r14 + rax + 8]
    vmovapd xmm2, xmmword ptr [r14 + r9]
    vinsertf128 ymm2, ymm2, xmmword ptr [r14 + r10], 1
    vmovapd xmm3, xmmword ptr [r14 + r11]
    vinsertf128 ymm3, ymm3, xmmword ptr [r14 + r15], 1
    vxorpd  ymm7, ymm7, ymmword ptr [rip + \sign]
    vmulpd  ymm0, ymm2, ymm6
    vmulpd  ymm1, ymm3, ymm6
    vpermilpd ymm2, ymm2, 5
    vpermilpd ymm3, ymm3, 5
    vfmadd231pd ymm0, ymm2, ymm7
    vfmadd231pd ymm1, ymm3, ymm7
    vmovapd ymmword ptr [rdi], ymm0
    vmovapd ymmword ptr [rdi + 32], ymm1
    add     rdi, 64
    ADD4    \rows
    dec     ecx
    jnz     2b
    NEXT
.endm
.macro AGAIN name, rows                         /* finished phasors, other weights */
    .p2align 5
\name:
2:  movzx   r9d,  word ptr [rsi]
    movzx   r10d, word ptr [rsi + 2]
    movzx   r11d, word ptr [rsi + 4]
    movzx   r15d, word ptr [rsi + 6]
    add     rsi, 8
    vmovapd xmm0, xmmword ptr [r14 + r9]
    vinsertf128 ymm0, ymm0, xmmword ptr [r14 + r10], 1
    vmovapd xmm1, xmmword ptr [r14 + r11]
    vinsertf128 ymm1, ymm1, xmmword ptr [r14 + r15], 1
    ADD4    \rows
    dec     ecx
    jnz     2b
    add     rsi, 15
    and     rsi, -16
    NEXT
.endm
.macro TOTAL2 at, a, b, c, d                    /* (a + b) + (c + d) over the four phasor lanes, two rows at once */
    vperm2f128 ymm0, \a, \b, 0x20
    vperm2f128 ymm1, \a, \b, 0x31
    vaddpd  ymm0, ymm0, ymm1
    vperm2f128 ymm2, \c, \d, 0x20
    vperm2f128 ymm3, \c, \d, 0x31
    vaddpd  ymm2, ymm2, ymm3
    vperm2f128 ymm1, ymm0, ymm2, 0x20
    vperm2f128 ymm3, ymm0, ymm2, 0x31
    vaddpd  ymm0, ymm1, ymm3
    vmovapd ymmword ptr [r8 + \at], ymm0
.endm

    .p2align 5
minus_plus:                                     /* times b */
    .quad   0x8000000000000000, 0, 0x8000000000000000, 0
plus_minus:                                     /* times conj(b) */
    .quad   0, 0x8000000000000000, 0, 0x8000000000000000
    .p2align 6
series_run:
    jmp     zero4
op_flush4:                                      /* four sums of two lanes each */
    TOTAL2  32, ymm12, ymm13, ymm14, ymm15
    TOTAL2  0,  ymm8, ymm9, ymm10, ymm11
    add     r8, 64
zero4:
    vxorpd  xmm12, xmm12, xmm12
    vxorpd  xmm13, xmm13, xmm13
    vxorpd  xmm14, xmm14, xmm14
    vxorpd  xmm15, xmm15, xmm15
    jmp     zero2
op_flush2:                                      /* two sums */
    TOTAL2  0,  ymm8, ymm9, ymm10, ymm11
    add     r8, 64
zero2:
    vxorpd  xmm8,  xmm8,  xmm8
    vxorpd  xmm9,  xmm9,  xmm9
    vxorpd  xmm10, xmm10, xmm10
    vxorpd  xmm11, xmm11, xmm11
    NEXT
    MAKE    op_s2,  minus_plus, 1
    MAKE    op_s2c, plus_minus, 1
    MAKE    op_s4,  minus_plus, 2
    MAKE    op_s4c, plus_minus, 2
    MAKE    op_s8,  minus_plus, 4
    MAKE    op_s8c, plus_minus, 4
    AGAIN   op_l2, 1
    AGAIN   op_l4, 2
    AGAIN   op_l8, 4
op_end:
    ret
    .p2align 4
jump:
    .long   op_end-jump, op_flush2-jump, op_flush4-jump, op_s2-jump, op_s2c-jump, op_s4-jump, op_s4c-jump
    .long   op_s8-jump, op_s8c-jump, op_l2-jump, op_l4-jump, op_l8-jump

/* ------------------------------------------------------------------ sine and cosine, four at a time */
.macro FOURQ v
    .quad   \v, \v, \v, \v
.endm
    .p2align 6
sincos_k:
    .irp    v, 0xBFC5555555555549, 0x3F8111111110F8A6, 0xBF2A01A019C161D5, 0x3EC71DE357B1FE7D, 0xBE5AE5E68A2B9CEB, 0x3DE5D93A5ACFD57C
    FOURQ   \v
    .endr
    .irp    v, 0x3FA555555555554C, 0xBF56C16C16C15177, 0x3EFA01A019CB1590, 0xBE927E4F809C52AD, 0x3E21EE9EBDB4B1C4, 0xBDA8FAE9BE8838D4
    FOURQ   \v
    .endr
k_one:
    FOURQ   0x3FF0000000000000
k_half:
    FOURQ   0x3FE0000000000000
k_int1:
    FOURQ   1
k_sign:
    FOURQ   0x8000000000000000
k_shift:
    FOURQ   0x4338000000000000
freq_k:                                         /* 2/pi, -(pi/2 to 30 bits), -(the rest) */
    FOURQ   0x3FE45F306DC9C883
    FOURQ   0xBFF921FB54000000
    FOURQ   0xBE110B4611A62633

.macro SINCOS                                   /* ymm0 in [-pi/4, pi/4], low bits of ymm7 = quadrant; appends four phasors */
    vmulpd  ymm1, ymm0, ymm0
    vmovapd ymm2, ymmword ptr [rip + sincos_k + 160]
    vmovapd ymm4, ymmword ptr [rip + sincos_k + 352]
    .irp    o, 128, 96, 64, 32, 0
    vfmadd213pd ymm2, ymm1, ymmword ptr [rip + sincos_k + \o]
    vfmadd213pd ymm4, ymm1, ymmword ptr [rip + sincos_k + 192 + \o]
    .endr
    vmovapd ymm6, ymmword ptr [rip + k_one]
    vmulpd  ymm3, ymm0, ymm1
    vmulpd  ymm5, ymm1, ymm1
    vfnmadd231pd ymm6, ymm1, ymmword ptr [rip + k_half]
    vfmadd231pd ymm0, ymm3, ymm2                /* sin r */
    vfmadd231pd ymm6, ymm5, ymm4                /* cos r */
    vpaddq  ymm3, ymm7, ymmword ptr [rip + k_int1]
    vpsllq  ymm1, ymm7, 63                      /* odd quadrant: swap */
    vpsllq  ymm4, ymm7, 62
    vpsllq  ymm3, ymm3, 62
    vandpd  ymm4, ymm4, ymmword ptr [rip + k_sign]
    vandpd  ymm3, ymm3, ymmword ptr [rip + k_sign]
    vblendvpd ymm2, ymm0, ymm6, ymm1
    vblendvpd ymm5, ymm6, ymm0, ymm1
    vxorpd  ymm2, ymm2, ymm4                    /* sin x */
    vxorpd  ymm5, ymm5, ymm3                    /* cos x */
    vunpcklpd ymm0, ymm5, ymm2
    vunpckhpd ymm1, ymm5, ymm2
    vperm2f128 ymm3, ymm0, ymm1, 0x20
    vperm2f128 ymm4, ymm0, ymm1, 0x31
    vmovapd ymmword ptr [rdi], ymm3
    vmovapd ymmword ptr [rdi + 32], ymm4
    add     rdi, 64
.endm

/*
 * Fundamental arguments: low + c1 t, where low = c0 + c1' t + c2 t^2 + c3 t^3 + c4 t^4 and c1' is the digits of
 * c1 that did not fit.  Whole quarter turns come off c1 t inside one fused step, so nothing is lost there.
 */
    .p2align 6
args_run:
    vbroadcastsd ymm8, xmm0
    vmovapd ymm9, ymmword ptr [rip + k_shift]
2:  vmovapd ymm4, ymmword ptr [rax]
    .irp    o, 32, 64, 96, 128
    vfmadd213pd ymm4, ymm8, ymmword ptr [rax + \o]
    .endr                                       /* low */
    vmovapd ymm3, ymmword ptr [rax + 160]       /* c1 */
    vmovapd ymm5, ymm4
    vfmadd231pd ymm5, ymm3, ymm8
    vmovapd ymm7, ymm9
    vfmadd231pd ymm7, ymm5, ymmword ptr [rax + 192]
    vsubpd  ymm2, ymm7, ymm9                    /* quarter turns */
    vmulpd  ymm0, ymm2, ymmword ptr [rax + 224]
    vfmadd231pd ymm0, ymm3, ymm8
    vfmadd231pd ymm0, ymm2, ymmword ptr [rax + 256]
    vaddpd  ymm0, ymm0, ymm4
    vmulpd  ymm0, ymm0, ymmword ptr [rax + 288]
    SINCOS
    add     rax, 320
    dec     ecx
    jnz     2b
    ret

/* Real frequencies: x = c t + c' t, c' being the digits of c that did not fit.  Reduced the same way. */
    .p2align 6
freq_run:
    vbroadcastsd ymm8, xmm0
    vmovapd ymm9, ymmword ptr [rip + k_shift]
2:  vmovapd ymm1, ymmword ptr [rax]
    vmovapd ymm7, ymm9
    vmulpd  ymm2, ymm1, ymm8
    vfmadd231pd ymm7, ymm2, ymmword ptr [rip + freq_k]
    vsubpd  ymm2, ymm7, ymm9
    vmulpd  ymm0, ymm2, ymmword ptr [rip + freq_k + 32]
    vfmadd231pd ymm0, ymm1, ymm8
    vfmadd231pd ymm0, ymm2, ymmword ptr [rip + freq_k + 64]
    vfmadd231pd ymm0, ymm8, ymmword ptr [rax + 32]
    SINCOS
    add     rax, 64
    dec     ecx
    jnz     2b
    ret

/* ------------------------------------------------------------------ frames */
/* rbx = sums, r14 = phasors, r12/r13 = result pointers, the double arguments are kept at [rbp - 48] downwards */
.macro ENTER np, slots
    .cfi_startproc
    push    rbp
    .cfi_def_cfa_offset 16
    .cfi_offset rbp, -16
    mov     rbp, rsp
    .cfi_def_cfa_register rbp
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    .cfi_offset rbx, -24
    .cfi_offset r12, -32
    .cfi_offset r13, -40
    .cfi_offset r14, -48
    .cfi_offset r15, -56
    sub     rsp, 56
    vmovsd  qword ptr [rbp - 48], xmm0
    mov     r12, rdi
    mov     r13, rsi
    .rept   (\np*16 + \slots*64 + 64) / 4096     /* touch each page in order so a guard page is never skipped */
    sub     rsp, 4096
    or      dword ptr [rsp], 0
    .endr
    sub     rsp, ((\np*16 + \slots*64 + 64) & 4095)
    and     rsp, -64
    mov     rbx, rsp
    lea     r14, [rsp + \slots*64]
    vmovapd ymm15, ymmword ptr [rip + unit_phasors]
    vmovapd ymmword ptr [r14], ymm15
    vmovapd ymmword ptr [r14 + 32], ymm15
    lea     rdi, [r14 + 64]
.endm
.macro LEAVE
    lea     rsp, [rbp - 40]
    vzeroupper
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rbp
    ret
    .cfi_endproc
.endm
#define RUN(name) \
    lea     rsi, REF(erfasm_##name##_prog); \
    lea     rdx, REF(erfasm_##name##_K); \
    mov     r8, rbx; \
    call    series_run; \
    vmovddup xmm15, qword ptr [rbp - 48]        /* t again, in both lanes */
#define ARGS(name, groups) \
    lea     rax, REF(erfasm_##name##_args); \
    mov     ecx, groups; \
    call    args_run
#define FREQS(name, groups) \
    lea     rax, REF(erfasm_##name##_freq); \
    mov     ecx, groups; \
    call    freq_run
.macro SWAPADD d, a, b                          /* d = a + (b with halves exchanged) */
    vpermilpd \b, \b, 1
    vaddpd  \d, \a, \b
.endm
.macro RESULTS v                                /* second half to the first pointer, first half to the second */
    vmovhpd qword ptr [r12], \v
    vmovlpd qword ptr [r13], \v
.endm
    .p2align 5
unit_phasors:
    .double 1.0, 0.0, 1.0, 0.0
unit_k:                                         /* 0.1 uas, 0.1 mas, 1e6, arcsec in radians; nut00b planetary bias (deps, dpsi) */
    .double 4.848136811095359935899141e-13, 4.848136811095359935899141e-10, 1.0e6, 4.848136811095359935899141e-6
bias_k:
    .double 1.88107708270499965513e-9, -6.54498469497873591346e-10

/* ------------------------------------------------------------------ void nut00a(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut00a)
    ENTER   NUT00A_NP, 3
    ARGS(nut00a, 5)
    RUN(nut00a)
    vmovapd xmm0, xmmword ptr [rbx]             /* luni-solar: (deps, dpsi) and, from the out-of-phase weights, (dpsi, deps) */
    vmovapd xmm1, xmmword ptr [rbx + 16]
    vaddpd  xmm1, xmm1, xmmword ptr [rbx + 144] /* planetary, laid out like the first pair */
    vaddpd  xmm0, xmm0, xmmword ptr [rbx + 128]
    vfmadd231pd xmm0, xmm15, xmmword ptr [rbx + 64]     /* luni-solar per century */
    SWAPADD xmm0, xmm0, xmm1
    vmovddup xmm3, qword ptr [rip + unit_k]
    vmulpd  xmm0, xmm0, xmm3
    RESULTS xmm0
    LEAVE
    ENDFUNC(FN(erfasm_nut00a))

/* ------------------------------------------------------------------ void nut00b(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut00b)
    ENTER   NUT00B_NP, 2
    ARGS(nut00b, 2)
    RUN(nut00b)
    vmovapd xmm0, xmmword ptr [rbx]
    vmovapd xmm1, xmmword ptr [rbx + 16]
    vfmadd231pd xmm0, xmm15, xmmword ptr [rbx + 64]
    SWAPADD xmm0, xmm0, xmm1
    vmovddup xmm3, qword ptr [rip + unit_k]
    vmovapd xmm4, xmmword ptr [rip + bias_k]
    vfmadd231pd xmm4, xmm0, xmm3
    RESULTS xmm4
    LEAVE
    ENDFUNC(FN(erfasm_nut00b))

/* ------------------------------------------------------------------ void nut80(t, *dpsi, *deps) */
    FUNC FN(erfasm_nut80)
    ENTER   NUT80_NP, 2
    ARGS(nut80, 2)
    RUN(nut80)
    vmovapd xmm0, xmmword ptr [rbx]
    vfmadd231pd xmm0, xmm15, xmmword ptr [rbx + 64]
    vmovddup xmm3, qword ptr [rip + unit_k + 8]
    vmulpd  xmm0, xmm0, xmm3
    RESULTS xmm0
    LEAVE
    ENDFUNC(FN(erfasm_nut80))

/* ------------------------------------------------------------------ void xy06(t, *x, *y) */
    .p2align 4
xy_poly:                                        /* (Y, X) t^5 .. t^0, arcsec */
    .double 0.0000001358, 0.0000059285, 0.001112526, 0.000007578, 0.00190059, -0.19861834
    .double -22.4072747, -0.4297829, -0.025896, 2004.191898, -0.006951, -0.016617
    FUNC FN(erfasm_xy06)
    ENTER   XY06_NP, 5
    ARGS(xy06, 4)
    RUN(xy06)
    vmovapd xmm0, xmmword ptr [rbx + 256]       /* t^4 down to t^0, each (Y, X) and (X, Y) */
    vmovapd xmm1, xmmword ptr [rbx + 272]
    SWAPADD xmm5, xmm0, xmm1
    .irp    o, 192, 128, 64, 0
    vmovapd xmm0, xmmword ptr [rbx + \o]
    vmovapd xmm1, xmmword ptr [rbx + \o + 16]
    SWAPADD xmm0, xmm0, xmm1
    vfmadd213pd xmm5, xmm15, xmm0
    .endr
    vmovddup xmm6, qword ptr [rip + unit_k + 16]
    vdivpd  xmm5, xmm5, xmm6
    vmovapd xmm0, xmmword ptr [rip + xy_poly]
    .irp    o, 16, 32, 48, 64, 80
    vfmadd213pd xmm0, xmm15, xmmword ptr [rip + xy_poly + \o]
    .endr
    vaddpd  xmm0, xmm0, xmm5
    vmovddup xmm7, qword ptr [rip + unit_k + 24]
    vmulpd  xmm0, xmm0, xmm7
    RESULTS xmm0
    LEAVE
    ENDFUNC(FN(erfasm_xy06))

/* ------------------------------------------------------------------ double s06(t), s00(t): the CIO locator without its -xy/2 */
.macro CIO_SUM                                  /* xmm0 = everything, from the sums and the polynomial at rax */
    vmovapd xmm0, xmmword ptr [rbx]             /* t^0 */
    vmovapd xmm1, xmmword ptr [rbx + 64]        /* t^1 .. t^4 */
    vmovapd xmm3, xmmword ptr [rbx + 96]
    vhaddpd xmm0, xmm0, xmm0
    vhaddpd xmm1, xmm1, xmmword ptr [rbx + 80]
    vhaddpd xmm3, xmm3, xmmword ptr [rbx + 112]
    vaddsd  xmm0, xmm0, qword ptr [rax]
    vmovupd xmm6, xmmword ptr [rax + 8]
    vmovupd xmm7, xmmword ptr [rax + 24]
    vaddpd  xmm1, xmm1, xmm6
    vaddpd  xmm3, xmm3, xmm7
    vunpckhpd xmm2, xmm1, xmm1
    vunpckhpd xmm4, xmm3, xmm3
    vfmadd231sd xmm4, xmm15, qword ptr [rax + 40]
    vfmadd213sd xmm4, xmm15, xmm3
    vfmadd213sd xmm4, xmm15, xmm2
    vfmadd213sd xmm4, xmm15, xmm1
    vfmadd213sd xmm4, xmm15, xmm0
    vmulsd  xmm0, xmm4, qword ptr [rip + unit_k + 24]
.endm
    FUNC FN(erfasm_s06)
    ENTER   S06_NP, 2
    ARGS(s06, 2)
    RUN(s06)
    lea     rax, REF(erfasm_s06_sp)
    CIO_SUM
    LEAVE
    ENDFUNC(FN(erfasm_s06))
    FUNC FN(erfasm_s00)
    ENTER   S00_NP, 2
    ARGS(s00, 2)
    RUN(s00)
    lea     rax, REF(erfasm_s00_sp)
    CIO_SUM
    LEAVE
    ENDFUNC(FN(erfasm_s00))

/* ------------------------------------------------------------------ void epv00(t, pvh[2][3], pvb[2][3]) */
    .p2align 4
epv_k:                                          /* am12, am13, am21, am22 = am33, am32 = -am23, 0 | 1 day, days per year */
    .double 0.000000211284, -0.000000091603, -0.000000230286, 0.917482137087, 0.397776982902, 0.0, 1.0, 365.25
.macro COORD d, a, b, c                         /* \a, \b, \c: this coordinate's sums for t^0, t^1, t^2; xmm14 = 0 */
    vmovapd \d, xmmword ptr [rbx + \a]
    vmovapd xmm2, xmmword ptr [rbx + \b]
    vmovapd xmm4, xmmword ptr [rbx + \c]
    vhaddpd \d, \d, xmmword ptr [rbx + \a + 16] /* (position, velocity) */
    vhaddpd xmm2, xmm2, xmmword ptr [rbx + \b + 16]
    vhaddpd xmm4, xmm4, xmmword ptr [rbx + \c + 16]
    vfmadd231pd xmm2, xmm4, xmm15
    vfmadd231pd \d, xmm2, xmm15
    vfmadd231pd xmm2, xmm4, xmm15               /* d/dt of the powers of t themselves */
    vunpcklpd xmm2, xmm14, xmm2
    vaddpd  \d, \d, xmm2
.endm
.macro BCRS x, y, z, out                        /* per day, ecliptic to equatorial, store as pv[2][3] */
    vdivpd  \x, \x, xmmword ptr [rip + epv_k + 48]
    vdivpd  \y, \y, xmmword ptr [rip + epv_k + 48]
    vdivpd  \z, \z, xmmword ptr [rip + epv_k + 48]
    vmovddup xmm0, qword ptr [rip + epv_k + 32]
    vmovddup xmm3, qword ptr [rip + epv_k + 24]
    vmovddup xmm4, qword ptr [rip + epv_k + 16]
    vmovddup xmm5, qword ptr [rip + epv_k]
    vmovddup xmm6, qword ptr [rip + epv_k + 8]
    vmulpd  xmm1, \x, xmm4
    vmulpd  xmm2, \y, xmm0
    vfmadd231pd \x, \y, xmm5
    vfmadd231pd xmm1, \y, xmm3
    vfmadd231pd \x, \z, xmm6
    vfnmadd231pd xmm1, \z, xmm0
    vfmadd231pd xmm2, \z, xmm3
    vmovlpd qword ptr [\out], \x
    vmovlpd qword ptr [\out + 8], xmm1
    vmovlpd qword ptr [\out + 16], xmm2
    vmovhpd qword ptr [\out + 24], \x
    vmovhpd qword ptr [\out + 32], xmm1
    vmovhpd qword ptr [\out + 40], xmm2
.endm
    FUNC FN(erfasm_epv00)
    ENTER   EPV00_NP, 12
    FREQS(epv00, EPV00_NF)
    RUN(epv00)
    vxorpd  xmm14, xmm14, xmm14
    COORD   xmm8,  0,   128, 256                /* Sun to Earth */
    COORD   xmm9,  32,  160, 288
    COORD   xmm10, 64,  192, 320
    COORD   xmm11, 384, 512, 640                /* barycentre to Sun */
    COORD   xmm12, 416, 544, 672
    COORD   xmm13, 448, 576, 704
    vaddpd  xmm11, xmm11, xmm8
    vaddpd  xmm12, xmm12, xmm9
    vaddpd  xmm13, xmm13, xmm10
    BCRS    xmm8, xmm9, xmm10, r12
    BCRS    xmm11, xmm12, xmm13, r13
    LEAVE
    ENDFUNC(FN(erfasm_epv00))

/* ------------------------------------------------------------------ double dtdb(t, ut, elong, u, v) */
    .p2align 5
dtdb_k:
    .double 1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.03638e-6, 6.283185307179586476925287
    FUNC FN(erfasm_dtdb)
    ENTER   DTDB_NP, 4
    vmovsd  qword ptr [rbp - 56], xmm1          /* ut */
    vmovsd  qword ptr [rbp - 64], xmm2          /* elong */
    vmovsd  qword ptr [rbp - 72], xmm3          /* u */
    vmovsd  qword ptr [rbp - 80], xmm4          /* v */
    FREQS(dtdb, DTDB_NF)
    RUN(dtdb)
    vmovapd xmm0, xmmword ptr [rbx]
    vmovapd xmm2, xmmword ptr [rbx + 128]
    vmovapd xmm3, xmmword ptr [rbx + 192]
    vhaddpd xmm0, xmm0, xmmword ptr [rbx + 64]  /* (w0, w1) */
    vhaddpd xmm3, xmm3, xmmword ptr [rbx + 208] /* (w3, w4) */
    vhaddpd xmm2, xmm2, xmm2
    vunpckhpd xmm1, xmm0, xmm0
    vunpckhpd xmm4, xmm3, xmm3
    vaddsd  xmm2, xmm2, qword ptr [rip + dtdb_k + 64]   /* 0.03638e-6 t^2 rides along */
    vfmadd213sd xmm4, xmm15, xmm3
    vfmadd213sd xmm4, xmm15, xmm2
    vfmadd213sd xmm4, xmm15, xmm1
    vfmadd213sd xmm4, xmm15, xmm0
    vmovapd xmm0, xmm4
    vxorpd  xmm6, xmm6, xmm6
    vucomisd xmm6, qword ptr [rbp - 72]
    jne     2f
    jp      2f
    vucomisd xmm6, qword ptr [rbp - 80]
    jne     2f
    jnp     3f                                  /* geocentre: no topocentric part */
2:  vmovsd  qword ptr [rbp - 88], xmm0
    vmovsd  xmm1, qword ptr [rbp - 56]
    vroundsd xmm3, xmm1, xmm1, 11
    vsubsd  xmm0, xmm1, xmm3
    vmovsd  xmm2, qword ptr [rbp - 64]
    vfmadd132sd xmm0, xmm2, qword ptr [rip + dtdb_k + 72]       /* local solar time, radians */
    lea     rdi, [r14 + 64]
    lea     rax, [rip + dtdb_k]
    mov     ecx, 1
    call    freq_run
    vmovsd  xmm0, qword ptr [rbp - 48]
    ARGS(dtopo, 2)
    RUN(dtopo)
    vmovapd xmm1, xmmword ptr [rbx]
    vmovsd  xmm0, qword ptr [rbp - 88]
    vunpckhpd xmm2, xmm1, xmm1
    vfmadd231sd xmm0, xmm2, qword ptr [rbp - 72]
    vfmadd231sd xmm0, xmm1, qword ptr [rbp - 80]
3:  LEAVE
    ENDFUNC(FN(erfasm_dtdb))
    NOEXECSTACK
