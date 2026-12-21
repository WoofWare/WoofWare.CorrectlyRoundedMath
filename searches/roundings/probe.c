// Compares the C library's sqrtf, ceilf, floorf, truncf, rintf (round to nearest, ties to even, in the default mode) (and modff's integral part) with exact
// bit-level references on every float32 bit pattern, and prints every disagreement class with witnesses.
// Usage: probe [stride]   (stride 1 = all 2^32 patterns)
#define _GNU_SOURCE
#include <math.h>
#include <stdint.h>
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <string.h>
#include "args.h"

#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif

static float f_of(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t b_of(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }

enum Mode { CEIL, FLOOR, TRUNC, EVEN };

// roundToIntegral in `mode`, exactly, from bits. A NaN comes back quieted with its sign and payload.
static uint32_t ref_round(uint32_t b, enum Mode mode) {
    uint32_t sign = b & 0x80000000u, mag = b & 0x7FFFFFFFu;
    if (mag > 0x7F800000u) return b | 0x00400000u;
    if (mag == 0x7F800000u || mag == 0) return b;
    int e = (int)(mag >> 23) - 127;
    if (e >= 23) return b;
    const uint32_t one = 0x3F800000u;
    if (e < 0) {
        switch (mode) {
        case TRUNC: return sign;
        case CEIL: return sign ? sign : one;
        case FLOOR: return sign ? (sign | one) : 0;
        case EVEN: return (mag > 0x3F000000u) ? (sign | one) : sign;
        }
    }
    uint32_t mask = (1u << (23 - e)) - 1u;
    uint32_t frac = mag & mask, t = mag & ~mask;
    if (frac == 0) return b;
    int up; // whether the magnitude goes up to the next integer
    switch (mode) {
    case TRUNC: up = 0; break;
    case CEIL: up = !sign; break;
    case FLOOR: up = sign != 0; break;
    default: {
        uint32_t half = 1u << (22 - e);
        up = frac > half || (frac == half && ((mag >> (23 - e)) & 1u));
    }
    }
    return sign | (up ? t + mask + 1u : t);
}

static uint64_t isqrt64(uint64_t n) {
    uint64_t r = (uint64_t)sqrt((double)n);
    while (r * r > n) r--;
    while ((r + 1) * (r + 1) <= n) r++;
    return r;
}

// squareRoot, correctly rounded from an exact integer root and its remainder. `negative_nan` is what a negative
// non-zero argument gives (the platform's default NaN); it is reported separately.
static uint32_t ref_sqrt(uint32_t b, int *domain) {
    *domain = 0;
    uint32_t mag = b & 0x7FFFFFFFu;
    if (mag > 0x7F800000u) return b | 0x00400000u;
    if (mag == 0) return b;
    if (b & 0x80000000u) { *domain = 1; return 0; }
    if (mag == 0x7F800000u) return b;
    int be = (int)(mag >> 23);
    uint64_t m = be ? ((mag & 0x7FFFFFu) | 0x800000u) : mag;
    int e = be ? be - 150 : -149;
    if (e & 1) { m <<= 1; e -= 1; }
    // Widen m by an even shift to 61 or 62 bits, so that its root has 31 and the rounding below has guard bits to
    // spare. root = floor(sqrt(m 2^s)), and sqrt x = sqrt(m 2^s) 2^((e - s) / 2).
    int s = (62 - (64 - __builtin_clzll(m))) & ~1;
    uint64_t n = m << s, r = isqrt64(n);
    int sticky = r * r != n;
    // Round (2r + sticky) * 2^((e - s) / 2 - 1) to 24 significant bits.
    uint64_t v = (r << 1) | (uint64_t)sticky;
    int ve = (e - s) / 2 - 1;
    int len = 64 - __builtin_clzll(v);
    int shift = len - 24;
    uint64_t q = v >> shift, rem = v & ((1ull << shift) - 1), half = 1ull << (shift - 1);
    if (rem > half || (rem == half && (q & 1))) q++;
    int qe = ve + shift;
    if (q == (1ull << 24)) { q >>= 1; qe++; }
    // q * 2^qe, q in [2^23, 2^24): biased exponent qe + 23 + 127.
    int biased = qe + 150;
    if (biased <= 0 || biased >= 255) { fprintf(stderr, "sqrt out of normal range at %08x\n", b); exit(2); }
    return ((uint32_t)biased << 23) | ((uint32_t)q & 0x7FFFFFu);
}

struct Tally { const char *name; uint64_t bad_number, bad_nan, bad_snan; int shown; };

static void report(struct Tally *t, uint32_t x, uint32_t got, uint32_t want) {
    uint32_t mag = x & 0x7FFFFFFFu;
    int nan = mag > 0x7F800000u, snan = nan && !(x & 0x00400000u);
    if (snan) t->bad_snan++; else if (nan) t->bad_nan++; else t->bad_number++;
    if (t->shown < 12) { t->shown++; printf("  %s(%08x) = %08x, exact %08x\n", t->name, x, got, want); }
}

// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(int argc, char **argv) {
    atexit(check_stdout);
    setvbuf(stdout, NULL, _IOLBF, 0);
    if (argc > 2) { fprintf(stderr, "usage: probe [stride]\n"); return 2; }
    // A zero stride would check +0 forever.
    uint64_t stride = argc == 2 ? (uint64_t)arg_long("stride", argv[1], 1, 0xFFFFFFFFL) : 1;
#ifdef __GLIBC__
    printf("glibc %s\n", gnu_get_libc_version());
#elif defined(__APPLE__)
    printf("Apple libm\n");
#endif
    struct Tally t[6] = { { "ceilf" }, { "floorf" }, { "truncf" }, { "rintf" }, { "modff-integral" }, { "sqrtf" } };
    uint64_t domain_counts[4] = { 0 }; uint32_t domain_values[4] = { 0 }; int domain_kinds = 0;
    for (uint64_t i = 0; i <= 0xFFFFFFFFull; i += stride) {
        uint32_t x = (uint32_t)i;
        float f = f_of(x);
        uint32_t w;
        if ((w = ref_round(x, CEIL)) != b_of(ceilf(f))) report(&t[0], x, b_of(ceilf(f)), w);
        if ((w = ref_round(x, FLOOR)) != b_of(floorf(f))) report(&t[1], x, b_of(floorf(f)), w);
        if ((w = ref_round(x, TRUNC)) != b_of(truncf(f))) report(&t[2], x, b_of(truncf(f)), w);
        if ((w = ref_round(x, EVEN)) != b_of(rintf(f))) report(&t[3], x, b_of(rintf(f)), w);
        float ip; modff(f, &ip);
        if (w = ref_round(x, TRUNC), w != b_of(ip)) report(&t[4], x, b_of(ip), w);
        int domain;
        w = ref_sqrt(x, &domain);
        uint32_t s = b_of(sqrtf(f));
        if (domain) {
            int k;
            for (k = 0; k < domain_kinds && domain_values[k] != s; k++) {}
            if (k == domain_kinds && k < 4) { domain_values[k] = s; domain_kinds++; }
            if (k < 4) domain_counts[k]++;
        } else if (w != s) report(&t[5], x, s, w);
    }
    for (int k = 0; k < 6; k++)
        printf("%s: %llu numbers, %llu quiet NaNs, %llu signalling NaNs disagree\n", t[k].name,
               (unsigned long long)t[k].bad_number, (unsigned long long)t[k].bad_nan, (unsigned long long)t[k].bad_snan);
    for (int k = 0; k < domain_kinds; k++)
        printf("sqrtf of a negative non-zero number gave %08x on %llu arguments\n", domain_values[k],
               (unsigned long long)domain_counts[k]);
    return 0;
}
