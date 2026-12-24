#define FCMA 1
#define FN(x) x##_fcma
#include "../asm.h"
#include "../tables/sizes.h"
#ifndef __APPLE__
    .arch armv8.3-a+simd
#endif
#include "kernels.inc.S"
