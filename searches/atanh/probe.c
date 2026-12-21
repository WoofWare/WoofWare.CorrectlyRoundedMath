// Measures the C library's atanh and atanhf against MPFR's correctly rounded values, searches every finite float32 in
// (-1, 1) for a double-rounding witness (narrowing the correctly rounded double atanh to float32 differing from the
// correctly rounded float32 atanh), printing every binary32 midpoint and every witness, tallies the NaN each gives for
// a domain error (|x| > 1) and for a NaN argument, and prints the special cases.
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

static double correct_double(double x, mpfr_t y, mpfr_t mx) {
    mpfr_set_d(mx, x, MPFR_RNDN);
    int inex = mpfr_atanh(y, mx, MPFR_RNDN);
    mpfr_subnormalize(y, inex, MPFR_RNDN);
    return mpfr_get_d(y, MPFR_RNDN);
}

// A double of magnitude in [2^lo, 2^(hi + 1)), positive.
static double log_uniform(int lo, int hi) {
    uint64_t e = (uint64_t)(1023 + lo + (int)(next() % (uint64_t)(hi - lo + 1)));
    return bits_to_double((e << 52) | (next() & 0xFFFFFFFFFFFFFULL));
}

// Whether the double d is exactly halfway between two adjacent float32s.
static int is_binary32_midpoint(double d) {
    float f = (float)d;
    if ((double)f == d || isinf(f)) return 0;
    float lower = fabs((double)f) < fabs(d) ? f : nextafterf(f, 0.0f);
    float upper = nextafterf(lower, d > 0 ? INFINITY : -INFINITY);
    return ((double)lower + (double)upper) / 2 == d;
}

// Distinct NaN results seen, with counts.
#define MAXNANS 8
static uint64_t nanBits[MAXNANS]; static long nanCount[MAXNANS]; static int nanKinds; static long nanOther;
static void tally_nan(uint64_t bits) {
    for (int i = 0; i < nanKinds; i++) if (nanBits[i] == bits) { nanCount[i]++; return; }
    if (nanKinds < MAXNANS) { nanBits[nanKinds] = bits; nanCount[nanKinds++] = 1; } else nanOther++;
}
static void print_nans(const char *what, int width) {
    for (int i = 0; i < nanKinds; i++)
        printf("%s result %0*llx: %ld\n", what, width, (unsigned long long)nanBits[i], nanCount[i]);
    if (nanOther) printf("%s other: %ld\n", what, nanOther);
    nanKinds = 0; nanOther = 0;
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
        long hist[8] = {0}; long maxDist = 0; double worst = 0; int shown = 0;
        for (long i = 0; i < samples; i++) {
            double x;
            switch (i % 8) {
            case 0: x = bits_to_double(0x3FEFFFFFFFFFFFFFULL - (next() % 4096)); break; // next to 1
            case 1: x = 1.0 - log_uniform(-53, -2); break; // near 1
            case 2: x = (double)(next() >> 11) / 9007199254740992.0; break; // uniform in [0, 1)
            case 3: x = log_uniform(-27, -2); break; // small
            case 4: x = log_uniform(-1022, -28); break; // tiny
            case 5: x = bits_to_double(next() % 0x0010000000000000ULL); break; // subnormal
            case 6: x = log_uniform(-30, -24); break; // where x^3/3 nears half an ulp
            default: x = bits_to_double(next() % 0x3FF0000000000000ULL); break; // any in [0, 1)
            }
            if (next() & 1) x = -x;
            double host = atanh(x), ref = correct_double(x, y, mx);
            long d = labs((long)(ordered64(host) - ordered64(ref)));
            hist[d < 7 ? d : 7]++;
            if (d > 0 && shown < 6) { printf("double disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
            if (d > maxDist) { maxDist = d; worst = x; }
        }
        for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
        printf("double max %ld at %a\n", maxDist, worst);
        // Domain errors: beyond 1 in magnitude, either sign, infinities included.
        for (long i = 0; i < samples / 10; i++) {
            double x;
            switch (i % 4) {
            case 0: x = bits_to_double(0x3FF0000000000001ULL + next() % (0x7FF0000000000000ULL - 0x3FF0000000000000ULL)); break; // (1, inf]
            case 1: x = bits_to_double(0x3FF0000000000001ULL + next() % 4096); break; // just above 1
            case 2: x = log_uniform(1, 1023); break;
            default: x = INFINITY; break;
            }
            if (i & 8) x = -x;
            volatile double vx = x;
            tally_nan(double_to_bits(atanh(vx)));
        }
        print_nans("double domain error", 16);
        // NaN arguments with random payloads, both signs, quiet and signalling.
        long nanMismatch = 0; int nanShown = 0;
        for (long i = 0; i < samples / 10; i++) {
            uint64_t payload = next() & 0xFFFFFFFFFFFFFULL;
            if (payload == 0) continue;
            uint64_t b = 0x7FF0000000000000ULL | payload | ((next() & 1) ? 0x8000000000000000ULL : 0);
            volatile double vx = bits_to_double(b);
            uint64_t r = double_to_bits(atanh(vx));
            if (r != (b | 0x0008000000000000ULL)) {
                nanMismatch++;
                if (nanShown++ < 4) printf("double NaN %016llx -> %016llx\n", (unsigned long long)b, (unsigned long long)r);
            }
        }
        printf("double NaN arguments not returned quieted with sign and payload: %ld\n", nanMismatch);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "float") == 0) {
        args_count(argc, argv, 1, 1);
        mpfr_set_emin(-148); mpfr_set_emax(128);
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                long midpoints = 0, witnesses = 0;
                // Every finite float32 in [0, 1); the host is checked at both signs against the negated reference.
                for (uint64_t m = w; m < 0x3F800000ULL; m += workers) {
                    uint32_t b = (uint32_t)m;
                    float x = bits_to_float(b);
                    // The double exponent range must hold the double result's subnormals too.
                    mpfr_set_emin(-1073); mpfr_set_emax(1024);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    int inex = mpfr_atanh(y, mx, MPFR_RNDN);
                    mpfr_subnormalize(y, inex, MPFR_RNDN);
                    double crDouble = mpfr_get_d(y, MPFR_RNDN);
                    float narrowed = (float)crDouble, ref;
                    if (is_binary32_midpoint(crDouble)) {
                        midpoints++;
                        mpfr_set_emin(-148); mpfr_set_emax(128);
                        mpfr_set_flt(mx, x, MPFR_RNDN);
                        int inexf = mpfr_atanh(yf, mx, MPFR_RNDN);
                        mpfr_subnormalize(yf, inexf, MPFR_RNDN);
                        ref = mpfr_get_flt(yf, MPFR_RNDN);
                        printf("midpoint x=%a (bits %08x): crDouble %a (%016llx), once %a (%08x), narrowed %a (%08x)\n",
                               x, b, crDouble, (unsigned long long)double_to_bits(crDouble), ref,
                               float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    } else {
                        ref = narrowed;
                    }
                    if (float_to_bits(ref) != float_to_bits(narrowed)) {
                        witnesses++;
                        printf("witness x=%a (bits %08x): correct %a (%08x), double-rounded %a (%08x)\n", x, b, ref,
                               float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    }
                    for (int sign = 0; sign < 2; sign++) {
                        volatile float vx = sign ? -x : x;
                        float host = atanhf(vx);
                        float r = sign ? -ref : ref;
                        int32_t d = ordered32(host) - ordered32(r); if (d < 0) d = -d;
                        hist[d < 2 ? d : 2]++;
                        if (d > 0 && shown < 3) { printf("float disagreement at %a: host %a ref %a\n", (float)vx, host, r); shown++; }
                        if (d > maxDist) { maxDist = d; worst = float_to_bits(vx); }
                    }
                }
                // Every domain error: every pattern above 1 in magnitude, infinities included.
                for (uint64_t m = 0x3F800001ULL + w; m <= 0x7F800000ULL; m += workers) {
                    volatile float vx = bits_to_float((uint32_t)m);
                    tally_nan(float_to_bits(atanhf(vx)));
                    vx = bits_to_float((uint32_t)m | 0x80000000u);
                    tally_nan(float_to_bits(atanhf(vx)));
                }
                // Every NaN argument.
                long nanMismatch = 0;
                for (uint64_t m = 0x7F800001ULL + w; m < 0x80000000ULL; m += workers) {
                    for (int sign = 0; sign < 2; sign++) {
                        uint32_t b = (uint32_t)m | (sign ? 0x80000000u : 0);
                        volatile float vx = bits_to_float(b);
                        uint32_t r = float_to_bits(atanhf(vx));
                        if (r != (b | 0x00400000u)) {
                            if (nanMismatch++ < 2) printf("worker %d: float NaN %08x -> %08x\n", w, b, r);
                        }
                    }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x; midpoints %ld witnesses %ld; NaN mismatches %ld\n",
                       w, hist[0], hist[1], hist[2], maxDist, worst, midpoints, witnesses, nanMismatch);
                char label[64]; snprintf(label, sizeof label, "worker %d: float domain error", w);
                print_nans(label, 8);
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
        uint64_t d[] = {0x0000000000000000ULL,0x8000000000000000ULL,0x0000000000000001ULL,0x8000000000000001ULL,
                        0x000FFFFFFFFFFFFFULL,0x0010000000000000ULL,0x3E40000000000000ULL,0x3FC0000000000000ULL,
                        0x3FE0000000000000ULL,0xBFE0000000000000ULL,0x3FEFFFFFFFFFFFFFULL,0xBFEFFFFFFFFFFFFFULL,
                        0x3FEFFFFFFFFFFFFEULL,
                        0x3FF0000000000000ULL,0xBFF0000000000000ULL,0x3FF0000000000001ULL,0xBFF0000000000001ULL,
                        0x4000000000000000ULL,0xC000000000000000ULL,0x7FEFFFFFFFFFFFFFULL,0xFFEFFFFFFFFFFFFFULL,
                        0x7FF0000000000000ULL,0xFFF0000000000000ULL,
                        0xFFF8000000000000ULL,0x7FF8000000000000ULL,0x7FF8000000000123ULL,0xFFF8000000000123ULL,
                        0x7FF0000000000123ULL,0xFFF0000000000123ULL,0x7FF0000000000001ULL};
        uint32_t f[] = {0x00000000u,0x80000000u,0x00000001u,0x80000001u,0x007FFFFFu,0x00800000u,0x39800000u,0x3E000000u,
                        0x3F000000u,0xBF000000u,0x3F7FFFFFu,0xBF7FFFFFu,0x3F7FFFFEu,
                        0x3F800000u,0xBF800000u,0x3F800001u,0xBF800001u,0x40000000u,0xC0000000u,0x7F7FFFFFu,0xFF7FFFFFu,
                        0x7F800000u,0xFF800000u,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        for (unsigned i = 0; i < sizeof d / sizeof d[0]; i++) {
            volatile double x; memcpy((void*)&x, &d[i], 8); double h = atanh(x);
            double r = isnan(x) || fabs(x) > 1 ? NAN : correct_double(x, y, mx);
            printf("atanh %016llx -> %016llx (mpfr %016llx)\n", (unsigned long long)d[i], (unsigned long long)double_to_bits(h), (unsigned long long)double_to_bits(r));
        }
        mpfr_set_emin(-148); mpfr_set_emax(128);
        mpfr_t yf; mpfr_init2(yf, 24);
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = atanhf(x);
            float r = NAN;
            if (!isnan(x) && fabsf(x) <= 1) { mpfr_set_flt(mx, x, MPFR_RNDN); int inex = mpfr_atanh(yf, mx, MPFR_RNDN); mpfr_subnormalize(yf, inex, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("atanhf %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    return 2;
}
