// Compares the C library's combined sine-and-cosine (glibc's sincos/sincosf, Apple's __sincos/__sincosf, which
// CoreCLR's SinCos FCall calls) with its separate sin/cos and sinf/cosf, bit for bit, and measures every disagreement
// against MPFR's correctly rounded values.
// Every libm function is called through a volatile function pointer, so that the compiler cannot fuse a sin and a cos
// of the same argument into a sincos call and so compare sincos with itself.
// Usage: probe float <workers>        every float32 bit pattern
//        probe double <count> <seed>  pseudorandom doubles, half uniform over finite bit patterns, half with a
//                                      uniform exponent in [-30, 1023]
//        probe special
#define _GNU_SOURCE
#include <stdio.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <sys/wait.h>
#include <unistd.h>
#include "args.h"

#ifdef __APPLE__
static void sincos_d(double x, double *s, double *c) { __sincos(x, s, c); }
static void sincos_f(float x, float *s, float *c) { __sincosf(x, s, c); }
#define LIB "apple __sincos"
#else
static void sincos_d(double x, double *s, double *c) { sincos(x, s, c); }
static void sincos_f(float x, float *s, float *c) { sincosf(x, s, c); }
#define LIB "glibc sincos"
#endif
static void (*volatile p_sincos)(double, double *, double *) = sincos_d;
static void (*volatile p_sincosf)(float, float *, float *) = sincos_f;
static double (*volatile p_sin)(double) = sin;
static double (*volatile p_cos)(double) = cos;
static float (*volatile p_sinf)(float) = sinf;
static float (*volatile p_cosf)(float) = cosf;

static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t float_to_bits(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
static double bits_to_double(uint64_t b) { double d; memcpy(&d, &b, 8); return d; }
static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static int64_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? (int64_t)INT32_MIN - b : b; }
static __int128 ordered64(double d) { int64_t b = (int64_t)double_to_bits(d); return b < 0 ? (__int128)INT64_MIN - b : b; }

static uint64_t rng;
// SplitMix64: each draw is a well-mixed function of the whole state, so that consecutive draws are independent.
static uint64_t next(void) {
    uint64_t z = (rng += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// Starts a worker, and stops if it cannot: a search missing a worker would report on only part of its range.
static pid_t start_worker(void) {
    pid_t pid = fork();
    if (pid < 0) { perror("fork"); exit(1); }
    return pid;
}

// Ends a worker: cleanly only if everything it printed reached its output, so that a failed write cannot pass for a
// search that found nothing.
static void finish_worker(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
    _exit(0);
}

// Waits for every worker, and fails unless each exited cleanly, so that a crashed or killed worker, or one that found
// a broken invariant, cannot pass for a completed search.
static void wait_for_workers(void) {
    int status, failed = 0;
    while (wait(&status) > 0) {
        if (!WIFEXITED(status) || WEXITSTATUS(status) != 0) failed = 1;
    }
    if (failed) { fprintf(stderr, "a worker did not exit cleanly\n"); exit(1); }
}

// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(int argc, char **argv) {
    atexit(check_stdout);
    // The forked workers share stdout: written a whole line at a time, one worker's output cannot tear another's.
    setvbuf(stdout, NULL, _IOLBF, 0);
#ifdef __GLIBC__
    printf("glibc %s, %s\n", gnu_get_libc_version(), LIB);
#else
    printf("not glibc, %s\n", LIB);
#endif
#if defined(__x86_64__)
    printf("x86_64 fma-hw %d\n", __builtin_cpu_supports("fma"));
#elif defined(__aarch64__)
    printf("aarch64\n");
#endif
    fflush(stdout);
    if (argc >= 2 && strcmp(argv[1], "float") == 0) {
        args_count(argc, argv, 1, 1);
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_set_emin(-148); mpfr_set_emax(128);
                mpfr_t y, mx; mpfr_init2(y, 24); mpfr_init2(mx, 24);
                long sinDiff = 0, cosDiff = 0, shown = 0, nanDiff = 0; long distHist[2][3] = {{0}};
                for (uint64_t b = w; b <= 0xFFFFFFFFULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    float s, c; p_sincosf(x, &s, &c);
                    float s1 = p_sinf(x), c1 = p_cosf(x);
                    int ds = float_to_bits(s) != float_to_bits(s1), dc = float_to_bits(c) != float_to_bits(c1);
                    if (!ds && !dc) continue;
                    if (isnan(x)) { nanDiff++; if (shown++ < 20) printf("nan x bits %08x: sincosf %08x %08x, sinf %08x cosf %08x\n", (uint32_t)b, float_to_bits(s), float_to_bits(c), float_to_bits(s1), float_to_bits(c1)); continue; }
                    sinDiff += ds; cosDiff += dc;
                    float rs = NAN, rc = NAN;
                    if (isfinite(x)) {
                        mpfr_set_flt(mx, x, MPFR_RNDN);
                        int inex = mpfr_sin(y, mx, MPFR_RNDN); mpfr_subnormalize(y, inex, MPFR_RNDN); rs = mpfr_get_flt(y, MPFR_RNDN);
                        inex = mpfr_cos(y, mx, MPFR_RNDN); mpfr_subnormalize(y, inex, MPFR_RNDN); rc = mpfr_get_flt(y, MPFR_RNDN);
                    }
                    if (ds) { int64_t d = llabs(ordered32(s) - ordered32(rs)); distHist[0][d < 2 ? d : 2]++; }
                    if (dc) { int64_t d = llabs(ordered32(c) - ordered32(rc)); distHist[1][d < 2 ? d : 2]++; }
                    if (shown++ < 20) printf("x %a (bits %08x): sincosf %a %a, sinf %a cosf %a, mpfr %a %a\n", x, (uint32_t)b, s, c, s1, c1, rs, rc);
                }
                printf("worker %d: sin differs %ld, cos differs %ld, NaN arguments differing %ld; differing sincosf sines 0/1/2+ ulp from mpfr %ld/%ld/%ld, cosines %ld/%ld/%ld\n",
                       w, sinDiff, cosDiff, nanDiff, distHist[0][0], distHist[0][1], distHist[0][2], distHist[1][0], distHist[1][1], distHist[1][2]);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "double") == 0) {
        args_count(argc, argv, 2, 2);
        long count = arg_long("count", argv[2], 1, LONG_MAX); rng = arg_u64("seed", argv[3]) | 1;
        mpfr_t y, mx; mpfr_init2(y, 53); mpfr_init2(mx, 53);
        long sinDiff = 0, cosDiff = 0, shown = 0, tested = 0; long sincosHist[2][3] = {{0}}, sepHist[2][3] = {{0}};
        for (long i = 0; i < count; i++) {
            double x;
            if (i & 1) {
                uint64_t r = next();
                int e = (int)(r % 1054) - 30;
                x = ldexp(1.0 + (double)(next() >> 12) * 0x1p-52, e);
                if (r & (1ULL << 40)) x = -x;
            } else {
                do { x = bits_to_double(next()); } while (!isfinite(x));
            }
            tested++;
            double s, c; p_sincos(x, &s, &c);
            double s1 = p_sin(x), c1 = p_cos(x);
            int ds = double_to_bits(s) != double_to_bits(s1), dc = double_to_bits(c) != double_to_bits(c1);
            if (!ds && !dc) continue;
            sinDiff += ds; cosDiff += dc;
            mpfr_set_d(mx, x, MPFR_RNDN);
            mpfr_sin(y, mx, MPFR_RNDN); double rs = mpfr_get_d(y, MPFR_RNDN);
            mpfr_cos(y, mx, MPFR_RNDN); double rc = mpfr_get_d(y, MPFR_RNDN);
            if (ds) { __int128 d = ordered64(s) - ordered64(rs); if (d < 0) d = -d; sincosHist[0][d < 2 ? (int)d : 2]++; d = ordered64(s1) - ordered64(rs); if (d < 0) d = -d; sepHist[0][d < 2 ? (int)d : 2]++; }
            if (dc) { __int128 d = ordered64(c) - ordered64(rc); if (d < 0) d = -d; sincosHist[1][d < 2 ? (int)d : 2]++; d = ordered64(c1) - ordered64(rc); if (d < 0) d = -d; sepHist[1][d < 2 ? (int)d : 2]++; }
            if (shown++ < 20) printf("x %a: sincos %a %a, sin %a cos %a, mpfr %a %a\n", x, s, c, s1, c1, rs, rc);
        }
        printf("tested %ld: sin differs %ld, cos differs %ld; where they differ, sincos's sine 0/1/2+ ulp from mpfr %ld/%ld/%ld, sin's %ld/%ld/%ld; sincos's cosine %ld/%ld/%ld, cos's %ld/%ld/%ld\n",
               tested, sinDiff, cosDiff, sincosHist[0][0], sincosHist[0][1], sincosHist[0][2], sepHist[0][0], sepHist[0][1], sepHist[0][2],
               sincosHist[1][0], sincosHist[1][1], sincosHist[1][2], sepHist[1][0], sepHist[1][1], sepHist[1][2]);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        uint64_t d[] = {0x0ULL, 0x8000000000000000ULL, 0x7FF0000000000000ULL, 0xFFF0000000000000ULL, 0x3E10000000000000ULL,
                        0x7FF8000000000000ULL, 0xFFF8000000000000ULL, 0x7FF8000000000123ULL, 0xFFF8000000000123ULL,
                        0x7FF0000000000123ULL, 0xFFF0000000000123ULL, 0x7FF0000000000001ULL, 0x1ULL, 0x7FEFFFFFFFFFFFFFULL};
        for (unsigned i = 0; i < sizeof d / sizeof d[0]; i++) {
            double x = bits_to_double(d[i]), s, c; p_sincos(x, &s, &c);
            printf("sincos %016llx -> %016llx %016llx (sin %016llx cos %016llx)\n", (unsigned long long)d[i], (unsigned long long)double_to_bits(s), (unsigned long long)double_to_bits(c),
                   (unsigned long long)double_to_bits(p_sin(x)), (unsigned long long)double_to_bits(p_cos(x)));
        }
        uint32_t f[] = {0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0x00000001u,0x7F7FFFFFu,0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u};
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            float x = bits_to_float(f[i]), s, c; p_sincosf(x, &s, &c);
            printf("sincosf %08x -> %08x %08x (sinf %08x cosf %08x)\n", f[i], float_to_bits(s), float_to_bits(c), float_to_bits(p_sinf(x)), float_to_bits(p_cosf(x)));
        }
        return 0;
    }
    return 2;
}
