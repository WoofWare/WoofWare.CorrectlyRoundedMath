// Measures the C library's log10f against MPFR's correctly rounded values on every positive finite float32, searches
// them for a double-rounding witness (narrowing the correctly rounded double log10 to float32 differing from
// the correctly rounded float32 log10), lists the float32s whose log10 lies nearest a binary32 midpoint, writes a table of
// correctly rounded results, and prints the special cases.
// Usage: probe float <workers>
//        probe hard <workers> <log2 of the window, in ulps> [<lo hex> <hi hex>]
//        probe table <workers> <lo hex> <hi hex> <file> [<stride>]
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

// The correctly rounded binary32 log10 of a positive finite float32: the correctly rounded double narrowed, unless that
// double is a binary32 midpoint, when the exact value is rounded once instead. Sets *midpoint when it was one, and
// *crDouble to the correctly rounded double. Every result is 0 (at x = 1) or at least about 2^-25.3 in magnitude, far
// above binary32's subnormals, and at most about 45, so neither format's range is a concern. At an exact power of
// ten the result is an integer, which MPFR returns exactly.
static float reference(float x, mpfr_t y, mpfr_t mx, mpfr_t yf, int *midpoint, double *crDouble) {
    mpfr_set_flt(mx, x, MPFR_RNDN);
    mpfr_log10(y, mx, MPFR_RNDN);
    double d = mpfr_get_d(y, MPFR_RNDN);
    *crDouble = d;
    *midpoint = 0;
    if (d != 0 && fabs(d) < 0x1p-27) printf("unexpected: the double log10 of %a is %a\n", x, d);
    // d is a binary32 midpoint when its low 29 bits are exactly 1 followed by 28 zeros.
    if ((double_to_bits(d) & 0x1FFFFFFFULL) == 0x10000000ULL) {
        *midpoint = 1;
        mpfr_log10(yf, mx, MPFR_RNDN);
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
    // Line-buffered, so that each worker writes whole lines and their output does not interleave mid-line.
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
                long midpoints = 0, witnesses = 0;
                for (uint64_t b = 1 + w; b < 0x7F800000ULL; b += workers) {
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
                    float host = log10f(x);
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    hist[d < 2 ? d : 2]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at %a (bits %08x): host %a (bits %08x) ref %a (bits %08x)\n", x, (uint32_t)b, host, float_to_bits(host), ref, float_to_bits(ref)); shown++; }
                    if (d > maxDist) { maxDist = d; worst = (uint32_t)b; }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x; midpoints %ld witnesses %ld\n",
                       w, hist[0], hist[1], hist[2], maxDist, worst, midpoints, witnesses);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "hard") == 0) {
        args_count(argc, argv, 2, 4);
        // For each positive finite float32 x other than 1, log10 x at 160 bits, and its distance from the nearest
        // binary32 midpoint in binary32 ulps of the result; prints every x within 2^-window ulps, and each worker's
        // nearest. |log10 x| is at least about 2^-25.3, so 160 bits put the distance within about 2^-135 ulp.
        int workers = parse_workers(argv[2]);
        int window = (int)arg_long("window", argv[3], 1, 62);
        if (argc == 5) { fprintf(stderr, "mode hard takes a range of two bounds, or none\n"); return 2; }
        uint64_t lo = argc == 6 ? arg_hex32("lower bound", argv[4]) : 1;
        uint64_t hi = argc == 6 ? arg_hex32("upper bound", argv[5]) : 0x7F800000ULL;
        if (lo >= hi) { fprintf(stderr, "empty range\n"); return 2; }
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, t, yf; mpfr_init2(y, 160); mpfr_init2(mx, 24); mpfr_init2(t, 160); mpfr_init2(yf, 24);
                double best = 1.0; uint32_t bestBits = 0; long count = 0, below = 0, above = 0;
                for (uint64_t b = lo + w; b < hi; b += workers) {
                    if (b == 0 || b == 0x3F800000ULL) continue;
                    float x = bits_to_float((uint32_t)b);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    mpfr_log10(y, mx, MPFR_RNDN);
                    // |y| = m 2^E with m in [1/2, 1); the binary32 ulp is 2^(E - 24). Scale so the ulp is 1, take the
                    // fractional part, and measure its distance from one half. An exact power of ten has fractional part 0 and
                    // distance one half.
                    long E = mpfr_get_exp(y);
                    mpfr_abs(t, y, MPFR_RNDN);
                    mpfr_mul_2si(t, t, 24 - E, MPFR_RNDN);
                    mpfr_frac(t, t, MPFR_RNDN);
                    mpfr_sub_d(t, t, 0.5, MPFR_RNDN);
                    double dist = fabs(mpfr_get_d(t, MPFR_RNDN));
                    if (dist < ldexp(1.0, -window)) {
                        count++;
                        if (b < 0x3F800000ULL) below++; else above++;
                        mpfr_log10(yf, mx, MPFR_RNDN);
                        float cr = mpfr_get_flt(yf, MPFR_RNDN);
                        mpfr_printf("near x=%a (bits %08x): log10 %.40Ra, %.3g ulp from a midpoint; correctly rounded %a (bits %08x)\n", x, (uint32_t)b, y, dist, cr, float_to_bits(cr));
                    }
                    if (dist < best) { best = dist; bestBits = (uint32_t)b; }
                }
                printf("worker %d: %ld within 2^-%d ulp (%ld below 1, %ld above); nearest at bits %08x, %.3g ulp\n", w, count, window, below, above, bestBits, best);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "table") == 0) {
        args_count(argc, argv, 4, 5);
        // Writes the correctly rounded binary32 log10 of every float32 with bit pattern lo + k stride in [lo, hi), all
        // positive and finite, in order of k, as little-endian 32-bit patterns, to <file>, which must not exist. The
        // stride defaults to 1.
        int workers = parse_workers(argv[2]);
        uint32_t lo = arg_hex32("lower bound", argv[3]), hi = arg_hex32("upper bound", argv[4]);
        uint64_t stride = argc == 7 ? (uint64_t)arg_long("stride", argv[6], 1, LONG_MAX) : 1;
        if (lo == 0 || hi > 0x7F800000u || lo >= hi) { fprintf(stderr, "bad range\n"); return 2; }
        FILE *f = fopen(argv[5], "wx");
        if (!f) { perror("fopen"); return 1; }
        fclose(f);
        uint64_t count = ((uint64_t)hi - lo) / stride + (((uint64_t)hi - lo) % stride != 0);
        uint64_t per = (count + workers - 1) / workers;
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                uint64_t start = per * w, end = start + per; if (end > count) end = count;
                FILE *out = fopen(argv[5], "r+b");
                if (!out || fseeko(out, (off_t)start * 4, SEEK_SET) != 0) { perror("worker open"); _exit(1); }
                for (uint64_t k = start; k < end; k++) {
                    int midpoint; double crDouble;
                    uint32_t r = float_to_bits(reference(bits_to_float((uint32_t)(lo + k * stride)), y, mx, yf, &midpoint, &crDouble));
                    if (fwrite(&r, 4, 1, out) != 1) { perror("fwrite"); _exit(1); }
                }
                // A buffered write can fail only when flushed, so the close must succeed too.
                if (fclose(out) != 0) { perror("fclose"); _exit(1); }
                printf("worker %d wrote entries [%llu, %llu)\n", w, (unsigned long long)start, (unsigned long long)end);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        mpfr_t yf, mx; mpfr_init2(yf, 24); mpfr_init2(mx, 24);
        uint32_t f[] = {0x3F800000u,0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0xBF800000u,0xC1200000u,0x80000001u,0xFF7FFFFFu,
                        0x00000001u,0x00800000u,0x7F7FFFFFu,0x3F7FFFFFu,0x3F800001u,0x3DCCCCCDu,0x3C23D70Au,0x40000000u,0x40490FDBu,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        // Every power of ten that is a float32, 10^0 to 10^10, and its two neighbours.
        for (int k = 0; k <= 10; k++) {
            double p = 1; for (int j = 0; j < k; j++) p *= 10;
            float pf = (float)p;
            if ((double)pf != p) { printf("10^%d is not a float32\n", k); continue; }
            for (int o = -1; o <= 1; o++) {
                uint32_t b = float_to_bits(pf) + o; volatile float x = bits_to_float(b); float h = log10f(x);
                mpfr_set_flt(mx, x, MPFR_RNDN); mpfr_log10(yf, mx, MPFR_RNDN); float r = mpfr_get_flt(yf, MPFR_RNDN);
                printf("log10f 10^%d%+d ulp: %08x -> %08x (mpfr %08x)%s\n", k, o, b, float_to_bits(h), float_to_bits(r), float_to_bits(h) == float_to_bits(r) ? "" : " DIFFERS");
            }
        }
        { double p = 1e11; float pf = (float)p; printf("10^11 as float32 %a is %s\n", pf, (double)pf == p ? "exact" : "inexact"); }
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = log10f(x);
            float r = NAN;
            if (!isnan(x)) { mpfr_set_flt(mx, x, MPFR_RNDN); mpfr_log10(yf, mx, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("log10f %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    return 2;
}
