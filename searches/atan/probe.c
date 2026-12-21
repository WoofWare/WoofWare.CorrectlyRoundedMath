// Measures the C library's atan and atanf against MPFR's correctly rounded values, searches every positive
// float32 for a double-rounding witness (narrowing the correctly rounded double atan to float32 differing
// from the correctly rounded float32 atan), and prints the special cases.
// Usage: probe double <samples> <seed>
//        probe float <workers>
//        probe special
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
static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t float_to_bits(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
static int64_t ordered64(double d) { int64_t b = (int64_t)double_to_bits(d); return b < 0 ? INT64_MIN - b : b; }
static int32_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? INT32_MIN - b : b; }

// A uniformly random bit pattern among the non-negative finite doubles, zero included: drawn by rejection, since
// masking would clear an exponent bit along with the sign.
static double nonnegative_finite(void) {
    uint64_t b;
    do { b = next() & 0x7FFFFFFFFFFFFFFFULL; } while (b >= 0x7FF0000000000000ULL);
    return bits_to_double(b);
}

// With the exponent range set to binary64's, so that a subnormal result is rounded once.
static double correct_double(double x, mpfr_t y, mpfr_t mx) {
    mpfr_set_d(mx, x, MPFR_RNDN);
    int inex = mpfr_atan(y, mx, MPFR_RNDN);
    mpfr_subnormalize(y, inex, MPFR_RNDN);
    return mpfr_get_d(y, MPFR_RNDN);
}

// A magnitude with binary exponent uniform in [lo, hi] (unbiased, normal range) and a uniform significand.
static double log_uniform(int lo, int hi) {
    uint64_t e = (uint64_t)(1023 + lo + (int)(next() % (uint64_t)(hi - lo + 1)));
    return bits_to_double((e << 52) | (next() & 0xFFFFFFFFFFFFFULL));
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
    printf("glibc %s\n", gnu_get_libc_version());
#else
    printf("not glibc\n");
#endif
#if defined(__x86_64__)
    printf("x86_64\n");
#elif defined(__aarch64__)
    printf("aarch64\n");
#endif
    fflush(stdout);
    if (argc >= 2 && strcmp(argv[1], "double") == 0) {
        args_count(argc, argv, 2, 2);
        mpfr_set_emin(-1073); mpfr_set_emax(1024);
        long samples = arg_long("samples", argv[2], 1, LONG_MAX);
        state = arg_u64("seed", argv[3]) | 1;
        mpfr_t y, mx; mpfr_init2(y, 53); mpfr_init2(mx, 53);
        long hist[8] = {0}; long maxDist = 0; double worst = 0; int shown = 0; long notOdd = 0;
        for (long i = 0; i < samples; i++) {
            double x;
            switch (i % 7) {
            case 0: x = bits_to_double(next() & 0xFFFFFFFFFFFFFULL); break; // subnormal
            case 1: x = log_uniform(-1022, -31); break; // first term only
            case 2: x = log_uniform(-30, -24); break; // leaving the first term
            case 3: x = log_uniform(-23, 5); break; // small to moderate, around 1
            case 4: x = log_uniform(6, 30); break; // large
            case 5: x = log_uniform(31, 1023); break; // near pi/2
            default: x = nonnegative_finite(); break; // any finite
            }
            if (next() & 1) x = -x;
            double host = atan(x), ref = correct_double(x, y, mx);
            if (double_to_bits(atan(-x)) != (double_to_bits(host) ^ 0x8000000000000000ULL)) notOdd++;
            long d = labs((long)(ordered64(host) - ordered64(ref)));
            hist[d < 7 ? d : 7]++;
            if (d > 0 && shown < 6) { printf("double disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
            if (d > maxDist) { maxDist = d; worst = x; }
        }
        for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
        printf("double max %ld at %a; not odd on %ld\n", maxDist, worst, notOdd);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "float") == 0) {
        args_count(argc, argv, 1, 1);
        // Only 53-bit values are computed, and none is below 2^-149, so binary32's exponent range does no harm.
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                long notOdd = 0, midpoints = 0, witnesses = 0;
                for (uint64_t b = 1 + w; b < 0x7F800000ULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    mpfr_atan(y, mx, MPFR_RNDN);
                    double crDouble = mpfr_get_d(y, MPFR_RNDN);
                    float narrowed = (float)crDouble, ref;
                    if (fabs(crDouble) < 0x1p-126) {
                        // Only a subnormal float32 argument gets here, and its atan rounds to itself at either width.
                        if (crDouble != (double)x) { printf("unexpected tiny result at %a: %a\n", x, crDouble); }
                        ref = x;
                    } else {
                        // crDouble is a binary32 midpoint when its low 29 bits are exactly 1 followed by 28 zeros.
                        uint64_t low = double_to_bits(crDouble) & 0x1FFFFFFFULL;
                        if (low == 0x10000000ULL) {
                            // A tie at binary32, which narrowing breaks to even: round the exact value once instead.
                            midpoints++;
                            mpfr_atan(yf, mx, MPFR_RNDN);
                            ref = mpfr_get_flt(yf, MPFR_RNDN);
                            printf("midpoint x=%a (bits %08x): crDouble %a (%016llx), once %a (%08x), narrowed %a (%08x)\n",
                                   x, (uint32_t)b, crDouble, (unsigned long long)double_to_bits(crDouble), ref,
                                   float_to_bits(ref), narrowed, float_to_bits(narrowed));
                        } else {
                            ref = narrowed;
                        }
                    }
                    if (float_to_bits(ref) != float_to_bits(narrowed)) {
                        witnesses++;
                        printf("witness x=%a (bits %08x): correct %a, double-rounded %a\n", x, (uint32_t)b, ref, narrowed);
                    }
                    float host = atanf(x);
                    if (float_to_bits(atanf(-x)) != (float_to_bits(host) ^ 0x80000000u)) notOdd++;
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    hist[d < 2 ? d : 2]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
                    if (d > maxDist) { maxDist = d; worst = (uint32_t)b; }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x; not odd %ld; midpoints %ld witnesses %ld\n",
                       w, hist[0], hist[1], hist[2], maxDist, worst, notOdd, midpoints, witnesses);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        mpfr_set_emin(-1073); mpfr_set_emax(1024);
        mpfr_t y, mx; mpfr_init2(y, 53); mpfr_init2(mx, 53);
        uint64_t d[] = {0x0000000000000000ULL,0x8000000000000000ULL,0x7FF0000000000000ULL,0xFFF0000000000000ULL,
                        0x0000000000000001ULL,0x8000000000000001ULL,0x0010000000000000ULL,0x7FEFFFFFFFFFFFFFULL,0xFFEFFFFFFFFFFFFFULL,
                        0x3FF0000000000000ULL,0xBFF0000000000000ULL,0x3E40000000000000ULL,0x3E50000000000000ULL,
                        0x4340000000000000ULL,0x4350000000000000ULL,0x3FF921FB54442D18ULL,0x400921FB54442D18ULL,
                        0xFFF8000000000000ULL,0x7FF8000000000000ULL,0x7FF8000000000123ULL,0xFFF8000000000123ULL,0x7FF0000000000123ULL,0xFFF0000000000123ULL,0x7FF0000000000001ULL};
        uint32_t f[] = {0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0x00000001u,0x80000001u,0x00800000u,0x7F7FFFFFu,0xFF7FFFFFu,0x3F800000u,
                        0xBF800000u,0x39800000u,0x3A000000u,0x4B800000u,0x4C000000u,0x3FC90FDBu,0x40490FDBu,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        for (unsigned i = 0; i < sizeof d / sizeof d[0]; i++) {
            volatile double x; memcpy((void*)&x, &d[i], 8); double h = atan(x);
            double r = isnan(x) ? NAN : correct_double(x, y, mx);
            printf("atan %016llx -> %016llx (mpfr %016llx)\n", (unsigned long long)d[i], (unsigned long long)double_to_bits(h), (unsigned long long)double_to_bits(r));
        }
        mpfr_set_emin(-148); mpfr_set_emax(128);
        mpfr_t yf; mpfr_init2(yf, 24);
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = atanf(x);
            float r = NAN;
            if (!isnan(x)) { mpfr_set_flt(mx, x, MPFR_RNDN); int inex = mpfr_atan(yf, mx, MPFR_RNDN); mpfr_subnormalize(yf, inex, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("atanf %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    return 2;
}
