/* erfasm adds two functions to the ERFA interface.  Everything else is ERFA's own erfa.h. */
#ifndef ERFASM_H
#define ERFASM_H
#ifdef __cplusplus
extern "C" {
#endif
/* The kernels in use: "fcma" or "neon" (ARM64), "avx2" (x86-64) or "none (original C)". */
const char *erfasmKernels(void);
/* Choose kernels by name; "0" is the original C, NULL the best this CPU has.  Returns 0, or -1 if the CPU lacks them.
   The environment variable ERFASM does the same at start-up.  Do not call this while other threads use the library. */
int erfasmUse(const char *name);
#ifdef __cplusplus
}
#endif
#endif
