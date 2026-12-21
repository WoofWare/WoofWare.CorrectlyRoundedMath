// Measures the C library's atan2 and atan2f against MPFR's correctly rounded values, searches for float32 pairs
// whose correctly rounded double atan2 is a binary32 midpoint (where narrowing it to float32 can differ from the
// correctly rounded float32), and prints the special cases.
// Usage: probe double <samples> <seed>
//        probe float <workers> <samples per worker> <seed>
//        probe cfsearch <workers> <trials per worker> <seed>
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
static long rand_in(long lo, long hi) { return lo + (long)(next() % (uint64_t)(hi - lo + 1)); }

// The correctly rounded double atan2(y, x), MPFR's exponent range set to binary64's (emin -1073, emax 1024).
static double cr_double(double y, double x, mpfr_t r, mpfr_t my, mpfr_t mx) {
    mpfr_set_d(my, y, MPFR_RNDN); mpfr_set_d(mx, x, MPFR_RNDN);
    int inex = mpfr_atan2(r, my, mx, MPFR_RNDN);
    mpfr_subnormalize(r, inex, MPFR_RNDN);
    return mpfr_get_d(r, MPFR_RNDN);
}

// The correctly rounded float32 atan2(y, x), computed once at 24 bits under binary32's exponent range.
static float cr_float(float y, float x, mpfr_t r24, mpfr_t my, mpfr_t mx) {
    mpfr_exp_t emin = mpfr_get_emin(), emax = mpfr_get_emax();
    mpfr_set_emin(-148); mpfr_set_emax(128);
    mpfr_set_flt(my, y, MPFR_RNDN); mpfr_set_flt(mx, x, MPFR_RNDN);
    int inex = mpfr_atan2(r24, my, mx, MPFR_RNDN);
    mpfr_subnormalize(r24, inex, MPFR_RNDN);
    float f = mpfr_get_flt(r24, MPFR_RNDN);
    mpfr_set_emin(emin); mpfr_set_emax(emax);
    return f;
}

// A positive value of a format with `fbits` fraction bits and minimum normal exponent `emin_n`, whose floor(log2)
// is `e` (which may lie in the subnormal range, down to emin_n - fbits), with uniformly random lower bits.
static uint64_t magnitude_bits(int e, int fbits, int bias) {
    int emin_n = 1 - bias;
    uint64_t fracmask = (1ULL << fbits) - 1;
    if (e >= emin_n) return ((uint64_t)(e + bias) << fbits) | (next() & fracmask);
    int lead = e - (emin_n - fbits); // the leading bit's position in the subnormal fraction
    return (1ULL << lead) | (next() & ((1ULL << lead) - 1));
}

// Exponent-difference bands D = floor(log2|y|) - floor(log2|x|), as in the tests.
static const int bands64[][2] = {{-2097,-1077},{-1076,-1023},{-1022,-57},{-56,-50},{-49,-29},{-28,-23},{-22,-2},{-1,1},{2,49},{50,56},{57,2097}};
static const int bands32[][2] = {{-276,-151},{-150,-127},{-126,-28},{-27,-21},{-20,-15},{-14,-9},{-8,-2},{-1,1},{2,20},{21,27},{28,276}};
#define NBANDS 11

// A random pair (y, x): either uniform bit patterns of finite values, or a band's exponent difference with x's
// exponent uniform over what keeps y's in range.
static void random_pair(int fbits, int bias, const int bands[][2], uint64_t *yb, uint64_t *xb, int *band) {
    int lo = 1 - bias - fbits, hi = bias; // floor(log2) of the smallest subnormal and of the largest finite
    uint64_t signbit = 1ULL << (fbits + (fbits == 52 ? 11 : 8));
    int k = (int)(next() % (NBANDS + 1));
    *band = k;
    if (k == NBANDS) {
        uint64_t finitemask = signbit - 1;
        uint64_t inf = ((1ULL << (fbits == 52 ? 11 : 8)) - 1) << fbits;
        do { *yb = next() & finitemask; } while (*yb >= inf || *yb == 0);
        do { *xb = next() & finitemask; } while (*xb >= inf || *xb == 0);
    } else {
        int d = (int)rand_in(bands[k][0], bands[k][1]);
        int exlo = lo > lo - d ? lo : lo - d, exhi = hi < hi - d ? hi : hi - d;
        int ex = (int)rand_in(exlo, exhi), ey = ex + d;
        *xb = magnitude_bits(ex, fbits, bias); *yb = magnitude_bits(ey, fbits, bias);
    }
    if (next() & 1) *yb |= signbit;
    if (next() & 1) *xb |= signbit;
}

// A worker's starting state: SplitMix64's finaliser of the seed and the worker's number, so that the workers start at
// unrelated points of the one sequence rather than a draw apart.
static uint64_t worker_seed(uint64_t seed, int w) {
    uint64_t z = seed + 0x9E3779B97F4A7C15ULL * (uint64_t)(w + 1);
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
        mpfr_t r, my, mx; mpfr_init2(r, 53); mpfr_init2(my, 53); mpfr_init2(mx, 53);
        long hist[8] = {0}; long bandDis[NBANDS + 1] = {0}; long bandCount[NBANDS + 1] = {0};
        long maxDist = 0; double worstY = 0, worstX = 0; int shown = 0; long notOdd = 0;
        for (long i = 0; i < samples; i++) {
            uint64_t yb, xb; int band;
            random_pair(52, 1023, bands64, &yb, &xb, &band);
            double y = bits_to_double(yb), x = bits_to_double(xb);
            double host = atan2(y, x), ref = cr_double(y, x, r, my, mx);
            if (double_to_bits(atan2(-y, x)) != (double_to_bits(host) ^ 0x8000000000000000ULL)) notOdd++;
            long d = labs((long)(ordered64(host) - ordered64(ref)));
            hist[d < 7 ? d : 7]++; bandCount[band]++; if (d) bandDis[band]++;
            if (d > 0 && shown < 8) { printf("double disagreement at (%a, %a): host %a ref %a\n", y, x, host, ref); shown++; }
            if (d > maxDist) { maxDist = d; worstY = y; worstX = x; }
        }
        for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
        for (int k = 0; k <= NBANDS; k++) printf("double band %d: %ld of %ld disagree\n", k, bandDis[k], bandCount[k]);
        printf("double max %ld at (%a, %a); not odd in y on %ld\n", maxDist, worstY, worstX, notOdd);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "float") == 0) {
        args_count(argc, argv, 3, 3);
        int workers = parse_workers(argv[2]);
        long samples = arg_long("samples", argv[3], 1, LONG_MAX);
        uint64_t seed = arg_u64("seed", argv[4]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                state = worker_seed(seed, w);
                mpfr_set_emin(-1073); mpfr_set_emax(1024);
                mpfr_t r, r24, my, mx; mpfr_init2(r, 53); mpfr_init2(r24, 24); mpfr_init2(my, 53); mpfr_init2(mx, 53);
                long hist[3] = {0}; int32_t maxDist = 0; float worstY = 0, worstX = 0; long shown = 0;
                long notOdd = 0, midpoints = 0, witnesses = 0;
                long bandDis[NBANDS + 1] = {0}; long bandCount[NBANDS + 1] = {0};
                for (long i = 0; i < samples; i++) {
                    uint64_t yb, xb; int band;
                    random_pair(23, 127, bands32, &yb, &xb, &band);
                    float y = bits_to_float((uint32_t)yb), x = bits_to_float((uint32_t)xb);
                    double crDouble = cr_double(y, x, r, my, mx);
                    float narrowed = (float)crDouble, ref = narrowed;
                    // crDouble is a binary32 midpoint when it is not a float32 and narrowing it is a tie: in the normal
                    // range its low 29 bits are a one followed by 28 zeros; below, a subnormal float32's midpoint.
                    double back = (double)narrowed;
                    int tie = 0;
                    if (back != crDouble) {
                        double other = (double)nextafterf(narrowed, (back < crDouble) ? INFINITY : -INFINITY);
                        tie = (crDouble - back == other - crDouble);
                    }
                    if (tie) {
                        midpoints++;
                        ref = cr_float(y, x, r24, my, mx);
                        printf("midpoint (%a, %a) (bits %08x %08x): crDouble %a (%016llx), once %a (%08x), narrowed %a (%08x)\n",
                               y, x, (uint32_t)yb, (uint32_t)xb, crDouble, (unsigned long long)double_to_bits(crDouble), ref,
                               float_to_bits(ref), narrowed, float_to_bits(narrowed));
                    }
                    if (float_to_bits(ref) != float_to_bits(narrowed)) {
                        witnesses++;
                        printf("witness (%a, %a) (bits %08x %08x): correct %a, double-rounded %a\n", y, x, (uint32_t)yb,
                               (uint32_t)xb, ref, narrowed);
                    }
                    float host = atan2f(y, x);
                    if (float_to_bits(atan2f(-y, x)) != (float_to_bits(host) ^ 0x80000000u)) notOdd++;
                    int32_t d = ordered32(host) - ordered32(ref); if (d < 0) d = -d;
                    hist[d < 2 ? d : 2]++; bandCount[band]++; if (d) bandDis[band]++;
                    if (d > 0 && shown < 3) { printf("float disagreement at (%a, %a): host %a ref %a\n", y, x, host, ref); shown++; }
                    if (d > maxDist) { maxDist = d; worstY = y; worstX = x; }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at (%a, %a); not odd %ld; midpoints %ld witnesses %ld\n",
                       w, hist[0], hist[1], hist[2], maxDist, worstY, worstX, notOdd, midpoints, witnesses);
                for (int k = 0; k <= NBANDS; k++) printf("worker %d band %d: %ld of %ld disagree\n", w, k, bandDis[k], bandCount[k]);
                fflush(stdout);
                finish_worker();
            }
        }
        wait_for_workers();
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "cfsearch") == 0) {
        args_count(argc, argv, 3, 3);
        // For a random binary32 midpoint M in (0, pi), the continued fraction of |tan M| gives the integer pairs
        // p/q, both under 2^24 and so float32s, nearest it; atan2(p, q) (or atan2(p, -q) past pi/2) is then as near
        // M as any float32 pair's angle with that ratio can be. Each whose correctly rounded double is exactly M is
        // printed, and is a witness when rounding the exact angle once to binary32 differs from narrowing it.
        int workers = parse_workers(argv[2]);
        long trials = arg_long("trials", argv[3], 1, LONG_MAX);
        uint64_t seed = arg_u64("seed", argv[4]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                state = worker_seed(seed, w);
                mpfr_set_emin(-1073); mpfr_set_emax(1024);
                mpfr_t r, r24, my, mx, m, t, frac, one; mpfr_init2(r, 53); mpfr_init2(r24, 24); mpfr_init2(my, 53);
                mpfr_init2(mx, 53); mpfr_init2(m, 64); mpfr_init2(t, 400); mpfr_init2(frac, 400); mpfr_init2(one, 400);
                long midpoints = 0, witnesses = 0, pairs = 0;
                for (long i = 0; i < trials; i++) {
                    // M = (2k + 1) 2^(e - 24), in [2^e, 2^(e+1)), with e in [-20, 1].
                    int e = (int)rand_in(-20, 1);
                    uint64_t k = (1ULL << 23) | (next() & ((1ULL << 23) - 1));
                    mpfr_set_ui_2exp(m, 2 * k + 1, e - 24, MPFR_RNDN); // exact at 64 bits
                    if (mpfr_cmp_d(m, 3.14159265358979) >= 0) continue;
                    mpfr_tan(t, m, MPFR_RNDN);
                    int second = mpfr_sgn(t) < 0; // M past pi/2
                    mpfr_abs(t, t, MPFR_RNDN);
                    // Convergents h/k of t, while both stay under 2^24.
                    long long h0 = 1, h1 = 0, k0 = 0, k1 = 1; // h_{-1}, h_{-2}, k_{-1}, k_{-2}
                    mpfr_set(frac, t, MPFR_RNDN);
                    for (int step = 0; step < 60; step++) {
                        mpfr_t a; mpfr_init2(a, 400); mpfr_floor(a, frac);
                        if (mpfr_cmp_ui(a, 1u << 25) > 0) { mpfr_clear(a); break; }
                        long long ai = (long long)mpfr_get_ui(a, MPFR_RNDN);
                        long long h = ai * h0 + h1, kk = ai * k0 + k1;
                        mpfr_sub(frac, frac, a, MPFR_RNDN); mpfr_clear(a);
                        if (h >= (1LL << 24) || kk >= (1LL << 24)) break;
                        h1 = h0; h0 = h; k1 = k0; k0 = kk;
                        if (h > 0) {
                            pairs++;
                            float y = (float)h, x = second ? -(float)kk : (float)kk;
                            double crDouble = cr_double(y, x, r, my, mx);
                            if (mpfr_cmp_d(m, crDouble) == 0) {
                                midpoints++;
                                float once = cr_float(y, x, r24, my, mx), narrowed = (float)crDouble;
                                int witness = float_to_bits(once) != float_to_bits(narrowed);
                                if (witness) witnesses++;
                                printf("%s (%a, %a) (bits %08x %08x): crDouble %a (%016llx), once %a (%08x), narrowed %a (%08x)\n",
                                       witness ? "witness" : "midpoint", y, x, float_to_bits(y), float_to_bits(x), crDouble,
                                       (unsigned long long)double_to_bits(crDouble), once, float_to_bits(once), narrowed,
                                       float_to_bits(narrowed));
                            }
                        }
                        if (mpfr_zero_p(frac)) break;
                        mpfr_ui_div(frac, 1, frac, MPFR_RNDN);
                    }
                }
                printf("cfsearch worker %d: %ld pairs, %ld midpoints, %ld witnesses\n", w, pairs, midpoints, witnesses);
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
        mpfr_t r, r24, my, mx; mpfr_init2(r, 53); mpfr_init2(r24, 24); mpfr_init2(my, 53); mpfr_init2(mx, 53);
        uint64_t d[] = {0x0000000000000000ULL,0x8000000000000000ULL,0x7FF0000000000000ULL,0xFFF0000000000000ULL,
                        0x3FF0000000000000ULL,0xBFF0000000000000ULL,0x0000000000000001ULL,0x8000000000000001ULL,
                        0x7FEFFFFFFFFFFFFFULL,0xFFEFFFFFFFFFFFFFULL,
                        0x7FF8000000000000ULL,0xFFF8000000000000ULL,0x7FF8000000000123ULL,0xFFF8000000000456ULL,
                        0x7FF0000000000123ULL,0xFFF0000000000456ULL,0x7FF0000000000001ULL};
        uint32_t f[] = {0x00000000u,0x80000000u,0x7F800000u,0xFF800000u,0x3F800000u,0xBF800000u,0x00000001u,0x80000001u,
                        0x7F7FFFFFu,0xFF7FFFFFu,
                        0x7FC00000u,0xFFC00000u,0x7FC00123u,0xFFC00456u,0x7F800123u,0xFF800456u,0x7F800001u,0x7FBFFFFFu};
        int nd = sizeof d / sizeof d[0], nf = sizeof f / sizeof f[0];
        for (int i = 0; i < nd; i++) for (int j = 0; j < nd; j++) {
            volatile double y, x; memcpy((void*)&y, &d[i], 8); memcpy((void*)&x, &d[j], 8);
            double h = atan2(y, x);
            double c = (isnan(y) || isnan(x)) ? NAN : cr_double(y, x, r, my, mx);
            printf("atan2 %016llx %016llx -> %016llx (mpfr %016llx)\n", (unsigned long long)d[i], (unsigned long long)d[j],
                   (unsigned long long)double_to_bits(h), (unsigned long long)double_to_bits(c));
        }
        for (int i = 0; i < nf; i++) for (int j = 0; j < nf; j++) {
            volatile float y, x; memcpy((void*)&y, &f[i], 4); memcpy((void*)&x, &f[j], 4);
            float h = atan2f(y, x);
            float c = (isnan(y) || isnan(x)) ? NAN : cr_float(y, x, r24, my, mx);
            printf("atan2f %08x %08x -> %08x (mpfr %08x)\n", f[i], f[j], float_to_bits(h), float_to_bits(c));
        }
        return 0;
    }
    return 2;
}
