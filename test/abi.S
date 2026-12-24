/* abi_call(fn, before, after, d, x0, x1): fill every register a function must preserve, call it, and store them again. */
#ifdef __APPLE__
# define NAME _abi_call
#else
# define NAME abi_call
#endif
    .text
    .globl NAME
    .p2align 4
#ifdef __aarch64__
NAME:
    stp     x29, x30, [sp, #-176]!
    mov     x29, sp
    stp     x19, x20, [sp, #16]
    stp     x21, x22, [sp, #32]
    stp     x23, x24, [sp, #48]
    stp     x25, x26, [sp, #64]
    stp     x27, x28, [sp, #80]
    stp     d8,  d9,  [sp, #96]
    stp     d10, d11, [sp, #112]
    stp     d12, d13, [sp, #128]
    stp     d14, d15, [sp, #144]
    str     x2, [sp, #160]
    mov     x16, x0
    ldp     x19, x20, [x1]
    ldp     x21, x22, [x1, #16]
    ldp     x23, x24, [x1, #32]
    ldp     x25, x26, [x1, #48]
    ldp     x27, x28, [x1, #64]
    ldp     d8,  d9,  [x1, #80]
    ldp     d10, d11, [x1, #96]
    ldp     d12, d13, [x1, #112]
    ldp     d14, d15, [x1, #128]
    ldp     d0, d1, [x3]
    ldp     d2, d3, [x3, #16]
    ldr     d4, [x3, #32]
    mov     x0, x4
    mov     x1, x5
    blr     x16
    ldr     x2, [x29, #160]
    stp     x19, x20, [x2]
    stp     x21, x22, [x2, #16]
    stp     x23, x24, [x2, #32]
    stp     x25, x26, [x2, #48]
    stp     x27, x28, [x2, #64]
    stp     d8,  d9,  [x2, #80]
    stp     d10, d11, [x2, #96]
    stp     d12, d13, [x2, #112]
    stp     d14, d15, [x2, #128]
    mov     x3, sp                              /* the stack pointer must be back too */
    sub     x3, x3, x29
    str     x3, [x2, #144]
    ldp     x19, x20, [x29, #16]
    ldp     x21, x22, [x29, #32]
    ldp     x23, x24, [x29, #48]
    ldp     x25, x26, [x29, #64]
    ldp     x27, x28, [x29, #80]
    ldp     d8,  d9,  [x29, #96]
    ldp     d10, d11, [x29, #112]
    ldp     d12, d13, [x29, #128]
    ldp     d14, d15, [x29, #144]
    ldp     x29, x30, [sp], #176
    ret
#else
    .intel_syntax noprefix
NAME:
    push    rbp
    push    rbx
    push    r12
    push    r13
    push    r14
    push    r15
    sub     rsp, 24
    mov     [rsp], rdx
    mov     [rsp + 8], rsp
    mov     rax, rdi
    mov     rbx, [rsi]
    mov     rbp, [rsi + 8]
    mov     r12, [rsi + 16]
    mov     r13, [rsi + 24]
    mov     r14, [rsi + 32]
    mov     r15, [rsi + 40]
    movsd   xmm0, qword ptr [rcx]
    movsd   xmm1, qword ptr [rcx + 8]
    movsd   xmm2, qword ptr [rcx + 16]
    movsd   xmm3, qword ptr [rcx + 24]
    movsd   xmm4, qword ptr [rcx + 32]
    mov     rdi, r8
    mov     rsi, r9
    call    rax
    mov     rdx, [rsp]
    mov     [rdx], rbx
    mov     [rdx + 8], rbp
    mov     [rdx + 16], r12
    mov     [rdx + 24], r13
    mov     [rdx + 32], r14
    mov     [rdx + 40], r15
    mov     rax, rsp
    sub     rax, [rsp + 8]
    mov     [rdx + 144], rax
    add     rsp, 24
    pop     r15
    pop     r14
    pop     r13
    pop     r12
    pop     rbx
    pop     rbp
    ret
#endif
#ifndef __APPLE__
    .section .note.GNU-stack, "", %progbits
#endif
