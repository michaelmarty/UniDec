//
// udfastmath.h
//
// Single-precision base-2 logarithm and exponential for the UniDec C core.
//
// Platform math libraries round log and exp differently, and those differences
// grow over the iterations. These versions use only basic float and integer
// operations, so every compiler gives the same bits, and they vectorize.
// Include them only in files built with precise floating point and without
// contraction (see CMakeLists.txt).
//
// Also controls how the current thread treats subnormal floats (below about
// 1.2e-38). Intel-built programs flush them to zero by default and others do not,
// which is enough to change some results.
//

#ifndef UDFASTMATH_H
#define UDFASTMATH_H

#include <math.h>
#include <stdint.h>

#if defined(__x86_64__) || defined(_M_X64)
#include <xmmintrin.h>
#elif defined(_M_ARM64)
#include <intrin.h>
#endif

#define UD_LOG2E 1.44269504f

typedef union {
    float value;
    int32_t bits;
} UdFloatBits;

// Absolute error is within float rounding of log2(x). Zero, negative, subnormal,
// and non-finite values return -INFINITY, whether or not subnormals are flushed.
static inline float ud_log2(const float x) {
    const int32_t sqrt_half = 0x3f3504f3;
    UdFloatBits input, mantissa;
    input.value = x;
    const int32_t shifted = input.bits - sqrt_half;
    const int32_t exponent = shifted >> 23;
    mantissa.bits = (shifted & 0x7fffff) + sqrt_half;
    const float f = mantissa.value - 1.0f;
    float p = 1.261484659e-01f;
    p = p * f - 2.074210351e-01f;
    p = p * f + 2.156698591e-01f;
    p = p * f - 2.389203398e-01f;
    p = p * f + 2.879183245e-01f;
    p = p * f - 3.607048281e-01f;
    p = p * f + 4.809106099e-01f;
    p = p * f - 7.213473334e-01f;
    p = p * f + 1.442695004e+00f;
    const float result = (float) exponent + f * p;
    return input.bits >= 0x00800000 && input.bits < 0x7f800000 ? result : -INFINITY;
}

// Relative error is about 1e-7. Results below the normal float range return 0,
// and inputs above 127 are limited to 2^127.
static inline float ud_exp2(const float x) {
    const float limited = x > -126.0f ? (x < 127.0f ? x : 127.0f) : -126.0f;
    const int32_t whole = (int32_t) (limited + 1024.0f) - 1024;
    const float f = limited - (float) whole;
    UdFloatBits scale;
    scale.bits = (whole + 127) * (1 << 23);
    float p = 2.187750477e-04f;
    p = p * f + 1.238782148e-03f;
    p = p * f + 9.684580453e-03f;
    p = p * f + 5.548042633e-02f;
    p = p * f + 2.402305020e-01f;
    p = p * f + 6.931469287e-01f;
    p = p * f + 1.000000003e+00f;
    return x >= -126.0f ? p * scale.value : 0.0f;
}

// Floating-point control register of the current thread.
static inline uint64_t ud_get_fp_mode(void) {
#if defined(__x86_64__) || defined(_M_X64)
    return _mm_getcsr();
#elif defined(_M_ARM64)
    return (uint64_t) _ReadStatusReg(0x5A20); // FPCR
#elif defined(__aarch64__)
    uint64_t mode;
    __asm__ __volatile__("mrs %0, fpcr" : "=r"(mode));
    return mode;
#else
    return 0;
#endif
}

static inline void ud_set_fp_mode(const uint64_t mode) {
#if defined(__x86_64__) || defined(_M_X64)
    _mm_setcsr((unsigned int) mode);
#elif defined(_M_ARM64)
    _WriteStatusReg(0x5A20, (__int64) mode);
#elif defined(__aarch64__)
    __asm__ __volatile__("msr fpcr, %0" : : "r"(mode));
#else
    (void) mode;
#endif
}

// The same mode with subnormal inputs and results treated as zero.
static inline uint64_t ud_flush_subnormals(const uint64_t mode) {
#if defined(__x86_64__) || defined(_M_X64)
    return mode | 0x8040; // flush to zero, denormals are zero
#else
    return mode | (UINT64_C(1) << 24); // FPCR.FZ
#endif
}

#endif //UDFASTMATH_H
