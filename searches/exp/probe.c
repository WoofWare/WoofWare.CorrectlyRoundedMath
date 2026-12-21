// Measures the C library's exp and expf against MPFR's correctly rounded values.
// Usage: probe double <samples> <seed>     -- random doubles over the interesting ranges
//        probe float <workers>             -- every finite float32, split over forked workers
// stdio.h first: glibc defines __GLIBC__ in its headers, so the test below needs one of them included already.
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

static double correct_double(double x, mpfr_t y, mpfr_t mx) {
    mpfr_set_d(mx, x, MPFR_RNDN);
    int inex = mpfr_exp(y, mx, MPFR_RNDN);
    inex = mpfr_subnormalize(y, inex, MPFR_RNDN);
    return mpfr_get_d(y, MPFR_RNDN);
}

static float correct_float(float x, mpfr_t y, mpfr_t mx) {
    mpfr_set_flt(mx, x, MPFR_RNDN);
    int inex = mpfr_exp(y, mx, MPFR_RNDN);
    inex = mpfr_subnormalize(y, inex, MPFR_RNDN);
    return mpfr_get_flt(y, MPFR_RNDN);
}

static int64_t ordered64(double d) { int64_t b = (int64_t)double_to_bits(d); return b < 0 ? INT64_MIN - b : b; }
static int32_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? INT32_MIN - b : b; }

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
    printf("x86_64 fma=%d avx2=%d\n", __builtin_cpu_supports("fma"), __builtin_cpu_supports("avx2"));
#endif
    printf("cpus %ld\n", sysconf(_SC_NPROCESSORS_ONLN));
    fflush(stdout);
    if (argc >= 2 && strcmp(argv[1], "double") == 0) {
        args_count(argc, argv, 2, 2);
        long samples = arg_long("samples", argv[2], 1, LONG_MAX);
        state = arg_u64("seed", argv[3]) | 1;
        mpfr_set_emin(-1073); mpfr_set_emax(1024);
        mpfr_t y, mx; mpfr_init2(y, 53); mpfr_init2(mx, 53);
        long hist[8] = {0}; long maxDist = 0; double worst = 0;
        for (long i = 0; i < samples; i++) {
            double x;
            switch (i % 3) {
            case 0: x = -746.0 + (double)(next() >> 11) / 9007199254740992.0 * 1456.0; break;
            case 1: { // log-uniform magnitude over [2^-60, 2^10), random sign
                uint64_t e = 1023 - 60 + next() % 70; uint64_t f = next() & 0xFFFFFFFFFFFFFULL;
                x = bits_to_double((e << 52) | f); if (next() & 1) x = -x; break; }
            default: x = -746.0 + (double)(next() >> 11) / 9007199254740992.0 * 50.0; // subnormal results
                if (next() & 1) x = 700.0 + (double)(next() >> 11) / 9007199254740992.0 * 10.0; break;
            }
            double host = exp(x), ref = correct_double(x, y, mx);
            long d = labs((long)(ordered64(host) - ordered64(ref)));
            if (isinf(host) != isinf(ref)) d = 1000000;
            hist[d < 7 ? d : 7]++;
            if (d > maxDist) { maxDist = d; worst = x; }
        }
        for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
        printf("double max %ld at %.17g\n", maxDist, worst);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "float") == 0) {
        args_count(argc, argv, 1, 1);
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_set_emin(-148); mpfr_set_emax(128);
                mpfr_t y, mx; mpfr_init2(y, 24); mpfr_init2(mx, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                for (uint64_t b = w; b < 0x100000000ULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    if (!isfinite(x)) continue;
                    float host = expf(x), ref = correct_float(x, y, mx);
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    if (isinf(host) != isinf(ref)) d = 1000000;
                    hist[d < 2 ? d : 2]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
                    if (d > maxDist) { maxDist = d; worst = (uint32_t)b; }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x\n", w, hist[0], hist[1], hist[2], maxDist, worst);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    return 2;
}
