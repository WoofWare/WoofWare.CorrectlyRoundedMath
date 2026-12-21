// Measures the C library's cbrt and cbrtf against MPFR's correctly rounded values; searches every finite float32 for
// a double-rounding witness (narrowing the correctly rounded double cbrt to float32 differing from the correctly
// rounded float32 cbrt), printing every binary32 midpoint and every witness; checks the host is exact on exact cubes;
// checks NaN arguments; prints the special cases; and (mode sticky) lists the subnormal doubles at which an integer
// cube root carried to 64 guard bits reads exactly a binary64 midpoint with a non-zero remainder.
// Usage: probe double <samples> <seed>
//        probe float <workers>
//        probe special
//        probe sticky <limit>
#include <stdio.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <gmp.h>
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
    int inex = mpfr_cbrt(y, mx, MPFR_RNDN);
    mpfr_subnormalize(y, inex, MPFR_RNDN);
    return mpfr_get_d(y, MPFR_RNDN);
}

// A double of magnitude in [2^lo, 2^(hi + 1)), positive.
static double log_uniform(int lo, int hi) {
    uint64_t e = (uint64_t)(1023 + lo + (int)(next() % (uint64_t)(hi - lo + 1)));
    return bits_to_double((e << 52) | (next() & 0xFFFFFFFFFFFFFULL));
}

static double step(double x, int k) { return bits_to_double(double_to_bits(x) + (int64_t)k); }

// Whether the double d is exactly halfway between two adjacent float32s.
static int is_binary32_midpoint(double d) {
    float f = (float)d;
    if ((double)f == d || isinf(f)) return 0;
    float lower = fabs((double)f) < fabs(d) ? f : nextafterf(f, 0.0f);
    float upper = nextafterf(lower, d > 0 ? INFINITY : -INFINITY);
    return ((double)lower + (double)upper) / 2 == d;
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
        mpfr_t y, mx, cube; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(cube, 53);
        mpz_t z; mpz_init(z);
        long hist[8] = {0}; long maxDist = 0; double worst = 0; int shown = 0;
        long cubes = 0, cubeMisses = 0;
        for (long i = 0; i < samples; i++) {
            double x; int exactCube = 0; double cubeRoot = 0;
            switch (i % 6) {
            case 0: x = bits_to_double(next() % 0x7FF0000000000000ULL); break; // any finite
            case 1: x = bits_to_double(next() % 0x0010000000000000ULL); break; // subnormal
            case 2: x = log_uniform(-1022, 1023); break; // log-uniform normal
            case 3: { // an exact cube n^3 2^(3f), n odd with at most 17 bits
                int bits = 1 + (int)(next() % 17);
                uint64_t n = ((next() & ((1ULL << bits) - 1)) | (1ULL << (bits - 1)) | 1ULL);
                int f = -358 + (int)(next() % (324 + 358 + 1));
                x = ldexp((double)(n * n * n), 3 * f);
                cubeRoot = ldexp((double)n, f);
                exactCube = 1;
                break;
            }
            case 4: { // the double nearest the cube of a binary64 midpoint, or a neighbour
                uint64_t m = (1ULL << 53) | (next() & ((1ULL << 53) - 1)) | 1ULL;
                int f = -410 + (int)(next() % (286 + 410 + 1));
                mpz_set_ui(z, m); mpz_pow_ui(z, z, 3);
                int inex = mpfr_set_z_2exp(cube, z, 3 * f, MPFR_RNDN);
                mpfr_subnormalize(cube, inex, MPFR_RNDN);
                x = step(mpfr_get_d(cube, MPFR_RNDN), (int)(next() % 5) - 2);
                break;
            }
            default: { // a neighbour of an exact cube
                int bits = 1 + (int)(next() % 17);
                uint64_t n = ((next() & ((1ULL << bits) - 1)) | (1ULL << (bits - 1)) | 1ULL);
                int f = -350 + (int)(next() % (320 + 350 + 1));
                int k = 1 + (int)(next() % 4);
                x = step(ldexp((double)(n * n * n), 3 * f), (next() & 1) ? k : -k);
                break;
            }
            }
            if (next() & 1) { x = -x; cubeRoot = -cubeRoot; }
            double host = cbrt(x), ref = correct_double(x, y, mx);
            if (exactCube) {
                cubes++;
                if (ref != cubeRoot) { printf("BUG: MPFR cbrt(%a) = %a, not %a\n", x, ref, cubeRoot); return 1; }
                if (double_to_bits(host) != double_to_bits(ref)) {
                    if (cubeMisses++ < 8) printf("exact cube missed: cbrt(%a) host %a exact %a\n", x, host, ref);
                }
            }
            long d = labs((long)(ordered64(host) - ordered64(ref)));
            hist[d < 7 ? d : 7]++;
            if (d > 0 && shown < 6) { printf("double disagreement at %a: host %a ref %a\n", x, host, ref); shown++; }
            if (d > maxDist) { maxDist = d; worst = x; }
        }
        for (int k = 0; k < 8; k++) printf("double ulp %d%s: %ld\n", k, k == 7 ? "+" : "", hist[k]);
        printf("double max %ld at %a\n", maxDist, worst);
        printf("double exact cubes %ld, host not exact on %ld\n", cubes, cubeMisses);
        // Every exact cube of a small integer and its negation, and of a few powers of two times it.
        long smallMisses = 0;
        for (uint64_t n = 1; n <= 200000; n++) {
            for (int s = -3; s <= 3; s += 3) {
                double c = ldexp((double)(n * n * n), 3 * s * 50), r = ldexp((double)n, s * 50);
                if (double_to_bits(cbrt(c)) != double_to_bits(r) || double_to_bits(cbrt(-c)) != double_to_bits(-r)) {
                    if (smallMisses++ < 8) printf("small cube missed: cbrt(%a) host %a exact %a\n", c, cbrt(c), r);
                }
            }
        }
        printf("double small-integer cubes (n <= 200000, times 2^0, 2^150, 2^-150) host misses: %ld\n", smallMisses);
        long nanMismatch = 0; int nanShown = 0;
        for (long i = 0; i < samples / 10; i++) {
            uint64_t payload = next() & 0xFFFFFFFFFFFFFULL;
            if (payload == 0) continue;
            uint64_t b = 0x7FF0000000000000ULL | payload | ((next() & 1) ? 0x8000000000000000ULL : 0);
            volatile double vx = bits_to_double(b);
            uint64_t r = double_to_bits(cbrt(vx));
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
        int workers = parse_workers(argv[2]);
        for (int w = 0; w < workers; w++) {
            if (start_worker() == 0) {
                mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
                long hist[3] = {0}; int32_t maxDist = 0; uint32_t worst = 0; long shown = 0;
                long midpoints = 0, witnesses = 0, cubes = 0, cubeMisses = 0;
                // Every finite float32 from +0 up; the host is checked at both signs against the negated reference.
                for (uint64_t m = w; m < 0x7F800000ULL; m += workers) {
                    uint32_t b = (uint32_t)m;
                    float x = bits_to_float(b);
                    mpfr_set_emin(-1073); mpfr_set_emax(1024);
                    mpfr_set_flt(mx, x, MPFR_RNDN);
                    int inex = mpfr_cbrt(y, mx, MPFR_RNDN);
                    mpfr_subnormalize(y, inex, MPFR_RNDN);
                    double crDouble = mpfr_get_d(y, MPFR_RNDN);
                    float narrowed = (float)crDouble, ref;
                    int exact = inex == 0;
                    if (is_binary32_midpoint(crDouble)) {
                        midpoints++;
                        mpfr_set_emin(-148); mpfr_set_emax(128);
                        mpfr_set_flt(mx, x, MPFR_RNDN);
                        int inexf = mpfr_cbrt(yf, mx, MPFR_RNDN);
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
                    if (exact) {
                        cubes++;
                        if ((double)ref != crDouble) { printf("BUG: exact cube root %a of %a is not a float32\n", crDouble, x); _exit(1); }
                    }
                    for (int sign = 0; sign < 2; sign++) {
                        volatile float vx = sign ? -x : x;
                        float host = cbrtf(vx);
                        float r = sign ? -ref : ref;
                        int32_t d = ordered32(host) - ordered32(r); if (d < 0) d = -d;
                        hist[d < 2 ? d : 2]++;
                        if (d > 0 && shown < 3) { printf("float disagreement at %a: host %a ref %a\n", (float)vx, host, r); shown++; }
                        if (d > maxDist) { maxDist = d; worst = float_to_bits(vx); }
                        if (exact && d != 0 && cubeMisses++ < 4) printf("worker %d: exact cube missed: cbrtf(%a) host %a exact %a\n", w, (float)vx, host, r);
                    }
                }
                long nanMismatch = 0;
                for (uint64_t m = 0x7F800001ULL + w; m < 0x80000000ULL; m += workers) {
                    for (int sign = 0; sign < 2; sign++) {
                        uint32_t b = (uint32_t)m | (sign ? 0x80000000u : 0);
                        volatile float vx = bits_to_float(b);
                        uint32_t r = float_to_bits(cbrtf(vx));
                        if (r != (b | 0x00400000u)) {
                            if (nanMismatch++ < 2) printf("worker %d: float NaN %08x -> %08x\n", w, b, r);
                        }
                    }
                }
                printf("worker %d: 0=%ld 1=%ld 2+=%ld max %d at bits %08x; midpoints %ld witnesses %ld; exact cubes %ld, host misses %ld; NaN mismatches %ld\n",
                       w, hist[0], hist[1], hist[2], maxDist, worst, midpoints, witnesses, cubes, cubeMisses, nanMismatch);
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
                        0x0000000000000008ULL,0x000FFFFFFFFFFFFFULL,0x0010000000000000ULL,0x3FF0000000000000ULL,
                        0xBFF0000000000000ULL,0x4000000000000000ULL,0x4020000000000000ULL,0xC020000000000000ULL,
                        0x403B000000000000ULL,0x4008000000000000ULL,0x3FE0000000000000ULL,0x7FEFFFFFFFFFFFFFULL,
                        0xFFEFFFFFFFFFFFFFULL,0x7FF0000000000000ULL,0xFFF0000000000000ULL,
                        0xFFF8000000000000ULL,0x7FF8000000000000ULL,0x7FF8000000000123ULL,0xFFF8000000000123ULL,
                        0x7FF0000000000123ULL,0xFFF0000000000123ULL,0x7FF0000000000001ULL};
        uint32_t f[] = {0x00000000u,0x80000000u,0x00000001u,0x80000001u,0x00000008u,0x007FFFFFu,0x00800000u,
                        0x3F800000u,0xBF800000u,0x40000000u,0x41000000u,0xC1000000u,0x41D80000u,0x40400000u,
                        0x3F000000u,0x7F7FFFFFu,0xFF7FFFFFu,0x7F800000u,0xFF800000u,
                        0xFFC00000u,0x7FC00000u,0x7FC00123u,0xFFC00123u,0x7F800123u,0xFF800123u,0x7F800001u,0x7FBFFFFFu};
        for (unsigned i = 0; i < sizeof d / sizeof d[0]; i++) {
            volatile double x; memcpy((void*)&x, &d[i], 8); double h = cbrt(x);
            double r = isnan(x) ? NAN : correct_double(x, y, mx);
            printf("cbrt %016llx -> %016llx (mpfr %016llx)\n", (unsigned long long)d[i], (unsigned long long)double_to_bits(h), (unsigned long long)double_to_bits(r));
        }
        mpfr_set_emin(-148); mpfr_set_emax(128);
        mpfr_t yf; mpfr_init2(yf, 24);
        for (unsigned i = 0; i < sizeof f / sizeof f[0]; i++) {
            volatile float x; memcpy((void*)&x, &f[i], 4); float h = cbrtf(x);
            float r = NAN;
            if (!isnan(x)) { mpfr_set_flt(mx, x, MPFR_RNDN); int inex = mpfr_cbrt(yf, mx, MPFR_RNDN); mpfr_subnormalize(yf, inex, MPFR_RNDN); r = mpfr_get_flt(yf, MPFR_RNDN); }
            printf("cbrtf %08x -> %08x (mpfr %08x)\n", f[i], float_to_bits(h), float_to_bits(r));
        }
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "sticky") == 0) {
        args_count(argc, argv, 1, 1);
        // The subnormal double m 2^-1074 has cube root cbrt(m 2^192) 2^-422, and -1074 is a multiple of 3. R is the
        // floored integer root; keeping 53 bits of it, the bit below is the half bit, and below that the tail.
        uint64_t limit = arg_u64("limit", argv[2]);
        mpz_t n, r, cube, tail; mpz_inits(n, r, cube, tail, NULL);
        long found = 0, evenKept = 0;
        for (uint64_t m = 1; m <= limit; m++) {
            mpz_set_ui(n, m); mpz_mul_2exp(n, n, 192);
            int exact = mpz_root(r, n, 3);
            if (exact) continue;
            size_t len = mpz_sizeinbase(r, 2);
            size_t below = len - 53; // bits below the kept 53
            // tail = r mod 2^below; a witness has tail = 2^(below - 1) exactly.
            mpz_tdiv_r_2exp(tail, r, below);
            if (mpz_scan1(tail, 0) == below - 1) {
                int keptEven = mpz_tstbit(r, below) == 0;
                found++; evenKept += keptEven;
                double x = ldexp((double)m, -1074);
                printf("sticky witness m=%llu x=%a (bits %016llx) root bits %zu kept %s\n", (unsigned long long)m, x,
                       (unsigned long long)double_to_bits(x), len, keptEven ? "even" : "odd");
            }
        }
        printf("sticky witnesses %ld (kept even %ld) up to %llu\n", found, evenKept, (unsigned long long)limit);
        return 0;
    }
    return 2;
}
