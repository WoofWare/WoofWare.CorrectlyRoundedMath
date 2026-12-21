// Measures the C library's log10 against MPFR's correctly rounded values on random positive doubles: uniformly random
// bit patterns, [1, 2), within 2^40 ulps of 1 on either side, and subnormals, a quarter each.
// Usage: probe double <samples> <seed>
#include <stdio.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>
#include "args.h"

static uint64_t state;
// SplitMix64: each draw is a well-mixed function of the whole state, so that consecutive draws are independent.
static uint64_t next(void) {
    uint64_t z = (state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}
static double bits_to_double(uint64_t b) { double d; memcpy(&d, &b, 8); return d; }
static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static int64_t ordered64(double d) { int64_t b = (int64_t)double_to_bits(d); return b < 0 ? INT64_MIN - b : b; }

// A uniformly random bit pattern among the non-negative finite doubles, zero included: drawn by rejection, since
// masking would clear an exponent bit along with the sign.
static double nonnegative_finite(void) {
    uint64_t b;
    do { b = next() & 0x7FFFFFFFFFFFFFFFULL; } while (b >= 0x7FF0000000000000ULL);
    return bits_to_double(b);
}

// MPFR's correctly rounded double log10 of a positive finite double. Every such result is zero or at least about 2^-53
// in magnitude, and at most about 745, so the double exponent range needs no subnormalising.
static double correct_double(double x, mpfr_t y, mpfr_t mx) {
    mpfr_set_d(mx, x, MPFR_RNDN);
    mpfr_log10(y, mx, MPFR_RNDN);
    return mpfr_get_d(y, MPFR_RNDN);
}

// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(int argc, char **argv) {
    atexit(check_stdout);
#ifdef __GLIBC__
    printf("glibc %s\n", gnu_get_libc_version());
#else
    printf("not glibc\n");
#endif
#if defined(__x86_64__)
    printf("x86_64\n");
#elif defined(__aarch64__)
    printf("aarch64\n");
#endif
    if (argc != 4 || strcmp(argv[1], "double") != 0) { fprintf(stderr, "usage: probe double <samples> <seed>\n"); return 2; }
    long samples = arg_long("samples", argv[2], 1, LONG_MAX);
    state = arg_u64("seed", argv[3]) | 1;
    mpfr_t y, mx; mpfr_init2(y, 53); mpfr_init2(mx, 53);
    long hist[8] = {0}; long maxDist = 0; double worst = 0; int shown = 0;
    for (long i = 0; i < samples; i++) {
        double x;
        switch (i % 4) {
        case 0: x = nonnegative_finite(); if (x == 0) x = 1; break; // any positive finite
        case 1: x = bits_to_double(0x3FF0000000000000ULL | (next() & 0xFFFFFFFFFFFFFULL)); break; // [1, 2)
        case 2: { // within 2^40 ulps of 1, either side
            int mag = next() % 41; uint64_t steps = 1 + (next() & ((1ULL << mag) - 1));
            uint64_t one = 0x3FF0000000000000ULL; x = bits_to_double((next() & 1) ? one + steps : one - steps); break; }
        default: x = bits_to_double(1 + (next() & 0xFFFFFFFFFFFFFULL) % 0xFFFFFFFFFFFFFULL); break; // subnormal
        }
        // Through a volatile, so that the compiler cannot evaluate the host's function at compile time.
        volatile double vx = x;
        double host = log10(vx), ref = correct_double(x, y, mx);
        long d = labs((long)(ordered64(host) - ordered64(ref)));
        hist[d < 7 ? d : 7]++;
        if (d > 0 && shown < 6) { printf("double disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
        if (d > maxDist) { maxDist = d; worst = x; }
    }
    for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
    printf("double max %ld at %a\n", maxDist, worst);
    return 0;
}
