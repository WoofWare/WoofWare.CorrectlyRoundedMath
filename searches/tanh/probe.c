// Measures the C library's tanhf against MPFR's correctly rounded values on every non-negative finite float32,
// searches them for a double-rounding witness (narrowing the correctly rounded double tanh to float32 differing from
// the correctly rounded float32 tanh), lists the float32s whose tanh lies nearest a binary32 midpoint, finds where the
// correctly rounded binary32 tanh is the argument itself and where it is 1, and prints the special cases.
// Usage: probe float <workers>
//        probe hard <workers> <log2 of the window, in ulps> [<lo hex> <hi hex>]
//        probe thresholds
//        probe table <workers> <lo hex> <hi hex> <file>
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

static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t float_to_bits(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static int32_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? INT32_MIN - b : b; }

// The correctly rounded binary32 tanh of a non-negative finite float32, as the cosf probe computes it: the correctly
// rounded double narrowed, unless that double is a binary32 midpoint, when the exact value is rounded once instead.
// Sets *midpoint when it was one, and *crDouble to the correctly rounded double.
static float reference(float x, mpfr_t y, mpfr_t mx, mpfr_t yf, int *midpoint, double *crDouble) {
    mpfr_set_flt(mx, x, MPFR_RNDN);
    mpfr_tanh(y, mx, MPFR_RNDN);
    double d = mpfr_get_d(y, MPFR_RNDN);
    *crDouble = d;
    *midpoint = 0;
    if (fabs(d) < 0x1p-126) {
        // tanh x = x (1 - x^2/3 + ...) with x^2 under 2^-252, so the correctly rounded double is x itself, a float32.
        if (d != (double)x) printf("unexpected: below 2^-126 the double tanh of %a is %a\n", x, d);
        return (float)d;
    }
    // d is a binary32 midpoint when its low 29 bits are exactly 1 followed by 28 zeros.
    if ((double_to_bits(d) & 0x1FFFFFFFULL) == 0x10000000ULL) {
        *midpoint = 1;
        mpfr_tanh(yf, mx, MPFR_RNDN);
        return mpfr_get_flt(yf, MPFR_RNDN);
    }
    return (float)d;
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
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                long notOdd = 0, midpoints = 0, witnesses = 0;
                for (uint64_t b = w; b < 0x7F800000ULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    int midpoint; double crDouble;
                    float ref = reference(x, y, mx, yf, &midpoint, &crDouble);
                    float narrowed = (float)crDouble;
                    if (midpoint) {
                        midpoints++;
                        printf("midpoint x=%a (bits %08x): double %a (bits %016llx), correct %a (bits %08x), narrowed %a (bits %08x)\n", x, (uint32_t)b, crDouble, (unsigned long long)double_to_bits(crDouble), ref, float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    }
                    if (float_to_bits(ref) != float_to_bits(narrowed)) {
                        witnesses++;
                        printf("witness x=%a (bits %08x): correct %a (bits %08x), double-rounded %a (bits %08x)\n", x, (uint32_t)b, ref, float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    }
                    float host = tanhf(x);
                    if (float_to_bits(tanhf(-x)) != (float_to_bits(host) ^ 0x80000000u)) notOdd++;
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    hist[d < 2 ? d : 2]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at %a (bits %08x): host %a (bits %08x) ref %a (bits %08x)\n", x, (uint32_t)b, host, float_to_bits(host), ref, float_to_bits(ref)); shown++; }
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
    if (argc >= 2 && strcmp(argv[1], "hard") == 0) {
        args_count(argc, argv, 2, 4);
        // For each non-negative finite float32 x, tanh x at 120 bits, and its distance from the nearest binary32
        // midpoint in binary32 ulps of the result; prints every x within 2^-window ulps, and each worker's nearest.
        // A result below 2^-126 is the argument itself at 120 bits, and so 1/2 ulp from every midpoint whatever ulp
        // is taken.
        int workers = parse_workers(argv[2]);
        int window = (int)arg_long("window", argv[3], 1, 62);
        // Optionally only the bit patterns in [lo, hi).
        if (argc == 5) { fprintf(stderr, "mode hard takes a range of two bounds, or none\n"); return 2; }
        uint64_t lo = argc == 6 ? arg_hex32("lower bound", argv[4]) : 0;
        uint64_t hi = argc == 6 ? arg_hex32("upper bound", argv[5]) : 0x7F800000ULL;
        if (lo >= hi) { fprintf(stderr, "empty range\n"); return 2; }
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, t; mpfr_init2(y, 120); mpfr_init2(mx, 24); mpfr_init2(t, 120);
                double best = 1.0; uint32_t bestBits = 0; long count = 0;
                for (uint64_t b = lo + w; b < hi; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    if (b == 0) continue;
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    mpfr_tanh(y, mx, MPFR_RNDN);
                    // |y| = m 2^E with m in [1/2, 1); the binary32 ulp is 2^(E - 24). Scale so the ulp is 1, take the
                    // fractional part, and measure its distance from one half.
                    long E = mpfr_get_exp(y);
                    mpfr_mul_2si(t, y, 24 - E, MPFR_RNDN);
                    mpfr_frac(t, t, MPFR_RNDN);
                    mpfr_sub_d(t, t, 0.5, MPFR_RNDN);
                    double dist = fabs(mpfr_get_d(t, MPFR_RNDN));
                    if (dist < ldexp(1.0, -window)) {
                        count++;
                        mpfr_printf("near x=%a (bits %08x): tanh %.30Ra, %.3g ulp from a midpoint\n", x, (uint32_t)b, y, dist);
                    }
                    if (dist < best) { best = dist; bestBits = (uint32_t)b; }
                }
                printf("worker %d: %ld within 2^-%d ulp; nearest at bits %08x, %.3g ulp\n", w, count, window, bestBits, best);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "thresholds") == 0) {
        args_count(argc, argv, 0, 0);
        // Where the correctly rounded binary32 tanh of a positive float32 is the argument itself: every maximal run of
        // such float32s, scanned from the smallest subnormal up to 2^-10. And where it is 1: every maximal run from 4
        // to the largest finite float32. tanh is odd, so a negative argument mirrors its magnitude.
        mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
        int inRun = 0; uint32_t runStart = 0;
        long notX = 0;
        for (uint32_t b = 1; b <= 0x3A800000u; b++) {
            float x = bits_to_float(b); int midpoint; double crDouble;
            int isX = float_to_bits(reference(x, y, mx, yf, &midpoint, &crDouble)) == b;
            if (isX && !inRun) { inRun = 1; runStart = b; }
            if (!isX && inRun) { inRun = 0; printf("tanh is x on bits [%08x, %08x] = [%a, %a]\n", runStart, b - 1, bits_to_float(runStart), bits_to_float(b - 1)); }
            if (!isX) notX++;
        }
        if (inRun) printf("tanh is x on bits [%08x, 3a800000] and continues\n", runStart);
        printf("up to 2^-10, %ld positive float32s whose tanh is not x\n", notX);
        inRun = 0;
        for (uint32_t b = 0x40800000u; b < 0x7F800000u; b++) {
            float x = bits_to_float(b); int midpoint; double crDouble;
            int isOne = float_to_bits(reference(x, y, mx, yf, &midpoint, &crDouble)) == 0x3F800000u;
            if (isOne && !inRun) { inRun = 1; runStart = b; }
            if (!isOne && inRun) { inRun = 0; printf("tanh is 1 on bits [%08x, %08x] = [%a, %a]\n", runStart, b - 1, bits_to_float(runStart), bits_to_float(b - 1)); }
            if (b == 0x41A00000u) { printf("at 20 (bits 41a00000) tanh is %s1\n", isOne ? "" : "not "); }
        }
        if (inRun) printf("tanh is 1 on bits [%08x, 7f7fffff] = [%a, %a]\n", runStart, bits_to_float(runStart), bits_to_float(0x7F7FFFFFu));
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "table") == 0) {
        args_count(argc, argv, 4, 4);
        // Writes the correctly rounded binary32 tanh of every float32 with bit pattern in [lo, hi), as little-endian
        // 32-bit patterns, to <file>, which must not exist.
        int workers = parse_workers(argv[2]);
        uint32_t lo = arg_hex32("lower bound", argv[3]), hi = arg_hex32("upper bound", argv[4]);
        if (lo >= hi) { fprintf(stderr, "empty range\n"); return 2; }
        FILE *f = fopen(argv[5], "wx");
        if (!f) { perror("fopen"); return 1; }
        fclose(f);
        uint64_t per = ((uint64_t)hi - lo + workers - 1) / workers;
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                uint64_t start = lo + per * w, end = start + per; if (end > hi) end = hi;
                FILE *out = fopen(argv[5], "r+b");
                if (!out || fseeko(out, (off_t)(start - lo) * 4, SEEK_SET) != 0) { perror("worker open"); _exit(1); }
                for (uint64_t b = start; b < end; b++) {
                    int midpoint; double crDouble;
                    uint32_t r = float_to_bits(reference(bits_to_float((uint32_t)b), y, mx, yf, &midpoint, &crDouble));
                    if (fwrite(&r, 4, 1, out) != 1) { perror("fwrite"); _exit(1); }
                }
                // A buffered write can fail only when flushed, so the close must succeed too.
                if (fclose(out) != 0) { perror("fclose"); _exit(1); }
                printf("worker %d wrote [%08llx, %08llx)\n", w, (unsigned long long)start, (unsigned long long)end);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        mpfr_set_emin(-148); mpfr_set_emax(128);
        mpfr_t yf, mx; mpfr_init2(yf, 24); mpfr_init2(mx, 24);
        uint32_t f[] = {0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0x00000001u,0x80000001u,0x00800000u,0x80800000u,0x7F7FFFFFu,0xFF7FFFFFu,
                        0x30800000u,0xB0800000u,0x397FFFFFu,0x39800000u,0xB9800000u,0x39800001u,0x3F000000u,0x3F800000u,0xBF800000u,
                        0x41100000u,0x41200000u,0xC1200000u,0x41A00000u,0xC1A00000u,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = tanhf(x);
            float r = NAN;
            if (!isnan(x)) { mpfr_set_flt(mx, x, MPFR_RNDN); int inex = mpfr_tanh(yf, mx, MPFR_RNDN); mpfr_subnormalize(yf, inex, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("tanhf %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    return 2;
}
