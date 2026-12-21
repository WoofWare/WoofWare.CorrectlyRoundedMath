// Measures the C library's cosf against MPFR's correctly rounded values on every non-negative finite float32,
// searches them for a double-rounding witness (narrowing the correctly rounded double cos to float32 differing from
// the correctly rounded float32 cos), lists the float32s whose cosine lies nearest a binary32 midpoint, and prints
// the special cases.
// Usage: probe float <workers>
//        probe hard <workers> <log2 of the window, in ulps>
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
        // cos of a float32 is never subnormal (it is at least about 2^-30 in magnitude), so the 53-bit value is a
        // normal double and its narrowing a normal float32.
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                long notEven = 0, midpoints = 0, witnesses = 0; double smallest = 1.0; uint32_t smallestBits = 0;
                for (uint64_t b = w; b < 0x7F800000ULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    mpfr_cos(y, mx, MPFR_RNDN);
                    double crDouble = mpfr_get_d(y, MPFR_RNDN);
                    float narrowed = (float)crDouble, ref;
                    if (fabs(crDouble) < smallest) { smallest = fabs(crDouble); smallestBits = (uint32_t)b; }
                    // crDouble is a binary32 midpoint when its low 29 bits are exactly 1 followed by 28 zeros.
                    uint64_t low = double_to_bits(crDouble) & 0x1FFFFFFFULL;
                    if (fabs(crDouble) < 0x1p-126) { printf("unexpected subnormal result at %a: %a\n", x, crDouble); }
                    if (low == 0x10000000ULL) {
                        // A tie at binary32, which narrowing breaks to even: round the exact value once instead.
                        midpoints++;
                        mpfr_cos(yf, mx, MPFR_RNDN);
                        ref = mpfr_get_flt(yf, MPFR_RNDN);
                        printf("midpoint x=%a (bits %08x): double %a (bits %016llx), correct %a (bits %08x), narrowed %a\n", x, (uint32_t)b, crDouble, (unsigned long long)double_to_bits(crDouble), ref, float_to_bits(ref), narrowed);
                    } else {
                        ref = narrowed;
                    }
                    if (float_to_bits(ref) != float_to_bits(narrowed)) {
                        witnesses++;
                        printf("witness x=%a (bits %08x): correct %a (bits %08x), double-rounded %a (bits %08x)\n", x, (uint32_t)b, ref, float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    }
                    float host = cosf(x);
                    if (float_to_bits(cosf(-x)) != float_to_bits(host)) notEven++;
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    hist[d < 2 ? d : 2]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at %a (bits %08x): host %a (bits %08x) ref %a (bits %08x)\n", x, (uint32_t)b, host, float_to_bits(host), ref, float_to_bits(ref)); shown++; }
                    if (d > maxDist) { maxDist = d; worst = (uint32_t)b; }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x; not even %ld; midpoints %ld witnesses %ld; smallest |cos| %a at bits %08x\n",
                       w, hist[0], hist[1], hist[2], maxDist, worst, notEven, midpoints, witnesses, smallest, smallestBits);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "hard") == 0) {
        args_count(argc, argv, 2, 2);
        // For each non-negative finite float32 x, cos x at 120 bits, and its distance from the nearest binary32
        // midpoint in binary32 ulps of the result; prints every x within 2^-window ulps, and each worker's nearest.
        int workers = parse_workers(argv[2]);
        int window = (int)arg_long("window", argv[3], 1, 62);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, t; mpfr_init2(y, 120); mpfr_init2(mx, 24); mpfr_init2(t, 120);
                double best = 1.0; uint32_t bestBits = 0; long count = 0;
                for (uint64_t b = w; b < 0x7F800000ULL; b += workers) {
                    float x = bits_to_float((uint32_t)b);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    mpfr_cos(y, mx, MPFR_RNDN);
                    mpfr_abs(y, y, MPFR_RNDN);
                    // |y| = m 2^E with m in [1/2, 1); the binary32 ulp is 2^(E - 24). Scale so the ulp is 1, take the
                    // fractional part, and measure its distance from one half.
                    long E = mpfr_get_exp(y);
                    mpfr_mul_2si(t, y, 24 - E, MPFR_RNDN);
                    mpfr_frac(t, t, MPFR_RNDN);
                    mpfr_sub_d(t, t, 0.5, MPFR_RNDN);
                    double dist = fabs(mpfr_get_d(t, MPFR_RNDN));
                    if (dist < ldexp(1.0, -window)) {
                        count++;
                        mpfr_set_flt(mx, x, MPFR_RNDN);
                        mpfr_cos(y, mx, MPFR_RNDN);
                        mpfr_printf("near x=%a (bits %08x): cos %.30Ra, %.3g ulp from a midpoint\n", x, (uint32_t)b, y, dist);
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
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        mpfr_set_emin(-148); mpfr_set_emax(128);
        mpfr_t yf, mx; mpfr_init2(yf, 24); mpfr_init2(mx, 24);
        uint32_t f[] = {0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0x00000001u,0x80000001u,0x00800000u,0x7F7FFFFFu,0xFF7FFFFFu,
                        0x39800000u,0xB9800000u,0x39800001u,0xB9800001u,0x397FFFFFu,
                        0x3F800000u,0xBF800000u,0x3FC90FDBu,0xBFC90FDBu,0x40490FDBu,0x40C90FDBu,0x4096CBE4u,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = cosf(x);
            float r = NAN;
            if (!isnan(x)) { mpfr_set_flt(mx, x, MPFR_RNDN); int inex = mpfr_cos(yf, mx, MPFR_RNDN); mpfr_subnormalize(yf, inex, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("cosf %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    return 2;
}
