/* Assembler plumbing shared by every kernel: Mach-O and ELF differences live here and nowhere else. */
#ifdef __APPLE__
# define SYM(x) _##x
.macro TABLE name
    .globl _\name
    .private_extern _\name
_\name:
.endm
.macro FUNC name
    .globl _\name
    .private_extern _\name
    .p2align 6
_\name:
.endm
# define ENDFUNC(x)
# define RODATA .section __TEXT,__const
# define NOEXECSTACK
#else
# define SYM(x) x
.macro TABLE name
    .globl \name
    .hidden \name
    .type \name, %object
\name:
.endm
.macro FUNC name
    .globl \name
    .hidden \name
    .type \name, %function
    .p2align 6
\name:
.endm
# define ENDFUNC(x) .size x, .-x
# define RODATA .section .rodata
# define NOEXECSTACK .section .note.GNU-stack, "", %progbits
#endif
