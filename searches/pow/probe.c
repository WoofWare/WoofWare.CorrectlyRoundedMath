// Measures the C library's powf against MPFR, searches for (x, y) whose x^y lies near a binary32 midpoint, finds
// double-rounding witnesses (narrowing the correctly rounded double x^y to float32 differs from the correctly rounded
// float32), and checks every exact binary32 midpoint and every exact representable power.
//
// Usage: probe midpoints              -- every exact binary32 midpoint x^y (classes below), and the host on each
//        probe representable          -- every exact power x^y that is a float32, at every scale, other than the trivial
//                                        x^0, x^1 and 1^y and the bases -1 and zero: host must be exact
//        probe search <family> <workers> [<n>] [<sample stride>]
//             families: int, dyadic, pow2, near1, uniform, inrange. <n>, the pairs to draw (per base, for near1), is
//             required for the random families near1, uniform and inrange and refused for the others, which visit a
//             fixed set; <sample stride>, default 2^20, puts a `sample` line on one pair in that many.
//        probe pairs                  -- reads "xbits ybits" hex lines on stdin, prints host powf and MPFR's answer
//
// The filter: the host's double pow is within about 1 double ulp, so 2^-28 binary32 ulp, of x^y. Where it puts x^y
// further than 2^-16 binary32 ulp from every binary32 midpoint, narrowing it gives the correctly rounded float32; only
// nearer than that, and on a 1-in-2^14 sample that checks the filter itself, is MPFR consulted. Both samples, and the
// `sample` lines printed for `check.fsx`, are chosen by a hash of the pair's bits, so that they are spread over the pairs
// a search visits whatever order it visits them in.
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

static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t float_to_bits(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static int64_t ordered32(uint32_t b) { return (b & 0x80000000u) ? -(int64_t)(b & 0x7FFFFFFFu) : (int64_t)b; }
static int bitlen64(uint64_t v) { int n = 0; while (v) { n++; v >>= 1; } return n; }

static uint64_t rng_state;
static uint64_t splitmix(void) {
    uint64_t z = (rng_state += 0x9E3779B97F4A7C15ULL);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

// ---------------------------------------------------------------------------------------------------------------
// Exact rounding of c * 2^ce (c > 0) to binary32, ties to even, by integer arithmetic. c < 2^63.
static float round32(uint64_t c, int ce, int negative) {
    int bl = bitlen64(c);
    int top = bl - 1 + ce; // value in [2^top, 2^(top+1))
    float r;
    if (top >= 128) r = INFINITY;
    else if (top < -151) r = 0.0f;
    else {
        int ue = top - 23; if (ue < -149) ue = -149;
        int shift = ue - ce;
        uint64_t m;
        if (shift <= 0) m = c << -shift;
        else if (shift >= 64) m = 0; // c < 2^63 and value below half the smallest subnormal's unit
        else {
            uint64_t t = c >> shift, rem = c - (t << shift), half = 1ULL << (shift - 1);
            m = (rem > half || (rem == half && (t & 1))) ? t + 1 : t;
        }
        r = ldexpf((float)m, ue); // m <= 2^24, exact; ldexpf of an exact value in range is exact (or inf on carry)
        if (m != 0 && bitlen64(m) - 1 + ue >= 128) r = INFINITY;
    }
    return negative ? -r : r;
}

// ---------------------------------------------------------------------------------------------------------------
// MPFR's answers for one pair, from x^y at 300 bits.
typedef struct {
    float cr32;      // correctly rounded float32
    double crd;      // correctly rounded double
    int exact;       // x^y exactly representable at 300 bits
    int on_mid;      // exactly a binary32 midpoint
    double dist;     // distance from the nearest binary32 midpoint, in binary32 ulps (0.5 = on a value)
    int undecided;   // inexact at 300 bits but the 300-bit value is a binary32 or binary64 midpoint
} answer;

static mpfr_t mx, my, mr, ms, mt;
static void mp_init(void) {
    mpfr_set_emin(mpfr_get_emin_min()); mpfr_set_emax(mpfr_get_emax_max());
    mpfr_init2(mx, 64); mpfr_init2(my, 64); mpfr_init2(mr, 300); mpfr_init2(ms, 300); mpfr_init2(mt, 300);
}

// Whether the 300-bit mr is exactly a midpoint of a format with `prec` bits, smallest subnormal 2^emin_ulp and
// largest finite value below 2^emax. Above 2^emax a value rounds to infinity, so is no rounding boundary.
static int is_midpoint_of(int prec, int emin_ulp, int emax) {
    if (mpfr_zero_p(mr) || !mpfr_number_p(mr)) return 0;
    long e = mpfr_get_exp(mr); // |mr| in [2^(e-1), 2^e)
    if (e > emax) return 0;
    long ue = e - prec; if (ue < emin_ulp) ue = emin_ulp;
    mpfr_mul_2si(ms, mr, -(ue - 1), MPFR_RNDN); // in units of half an ulp: exact
    if (!mpfr_integer_p(ms)) return 0;
    mpfr_div_2ui(mt, ms, 1, MPFR_RNDN);
    return !mpfr_integer_p(mt); // an odd number of half-ulps
}

static answer mp_pow(float x, float y) {
    answer a;
    mpfr_set_flt(mx, x, MPFR_RNDN); mpfr_set_flt(my, y, MPFR_RNDN);
    int t = mpfr_pow(mr, mx, my, MPFR_RNDN);
    a.exact = t == 0;
    a.cr32 = mpfr_get_flt(mr, MPFR_RNDN);
    a.crd = mpfr_get_d(mr, MPFR_RNDN);
    a.undecided = !a.exact && (is_midpoint_of(24, -149, 128) || is_midpoint_of(53, -1074, 1024));
    a.on_mid = a.exact && is_midpoint_of(24, -149, 128);
    a.dist = 1.0;
    if (mpfr_number_p(mr) && !mpfr_zero_p(mr)) {
        mpfr_abs(ms, mr, MPFR_RNDN);
        if (mpfr_cmp_d(ms, 0x1p128) < 0) {
            long e = mpfr_get_exp(ms);
            long ue = e - 24; if (ue < -149) ue = -149;
            mpfr_mul_2si(ms, ms, -ue, MPFR_RNDN);
            mpfr_frac(mt, ms, MPFR_RNDN);
            mpfr_sub_d(mt, mt, 0.5, MPFR_RNDN);
            mpfr_abs(mt, mt, MPFR_RNDN);
            a.dist = mpfr_get_d(mt, MPFR_RNDN);
        }
    }
    return a;
}

// Distance of a positive finite double from the nearest binary32 midpoint, in binary32 ulps; exact for the double.
static double dist32(double d) {
    d = fabs(d);
    if (d >= 0x1p128 || d == 0) return 1.0;
    int e; frexp(d, &e);
    int ue = e - 24; if (ue < -149) ue = -149;
    double s = ldexp(d, -ue);
    return fabs(s - floor(s) - 0.5);
}

// ---------------------------------------------------------------------------------------------------------------
typedef struct {
    long pairs, mpfr_calls, filter_checks, filter_mismatch, undecided;
    long host_wrong, host_wrong_nan, host_max_ulps;
    long near24, near28, near32, witnesses, exact_mids, host_wrong_on_mid;
    long samples; // `sample` lines printed
    double min_dist; uint32_t min_x, min_y;
} stats;

static const double WINDOW = 0x1p-24;
static long sample_stride = 1L << 20; // one pair in this many gets a `sample` line

// SplitMix64's finaliser of the pair's bits: which pairs are sampled depends on the pair alone, never on its position in
// a loop, whose stride could otherwise line up with the sampling's.
static uint64_t pair_hash(float x, float y) {
    uint64_t z = ((uint64_t)float_to_bits(x) << 32) | float_to_bits(y);
    z = (z ^ (z >> 30)) * 0xBF58476D1CE4E5B9ULL;
    z = (z ^ (z >> 27)) * 0x94D049BB133111EBULL;
    return z ^ (z >> 31);
}

static void consider(float x, float y, stats *st) {
    st->pairs++;
    float host = powf(x, y);
    double d = pow((double)x, (double)y);
    double ed = isfinite(d) ? dist32(d) : 1.0;
    int special = !isfinite(x) || !isfinite(y) || x == 0 || y == 0 || isnan(d);
    uint64_t h = pair_hash(x, y);
    int sampled = (h >> 50) == 0; // 1 in 2^14, from bits the next line does not use
    int printed_sample = (h & ((1ULL << 50) - 1)) % (uint64_t)sample_stride == 0;
    float cr;
    if (special || ed < 0x1p-16 || sampled || printed_sample) {
        st->mpfr_calls++;
        answer a = mp_pow(x, y);
        cr = a.cr32;
        if (a.undecided) {
            st->undecided++;
            printf("undecided x=%a y=%a (bits %08x %08x)\n", x, y, float_to_bits(x), float_to_bits(y));
        }
        if (!special && ed >= 0x1p-16) {
            st->filter_checks++;
            if (float_to_bits((float)d) != float_to_bits(cr)) {
                st->filter_mismatch++;
                printf("FILTER MISMATCH x=%a y=%a d=%a cr=%a\n", x, y, d, cr);
            }
        }
        if (!special) {
            if (a.dist < st->min_dist && !a.on_mid) { st->min_dist = a.dist; st->min_x = float_to_bits(x); st->min_y = float_to_bits(y); }
            if (a.on_mid) {
                st->exact_mids++;
                if (float_to_bits(host) != float_to_bits(cr)) st->host_wrong_on_mid++;
                printf("exactmid x=%a y=%a bits %08x %08x cr %08x host %08x\n", x, y, float_to_bits(x), float_to_bits(y), float_to_bits(cr), float_to_bits(host));
            } else if (a.dist < WINDOW) {
                st->near24++;
                if (a.dist < 0x1p-28) st->near28++;
                if (a.dist < 0x1p-32) st->near32++;
                printf("near x=%a y=%a bits %08x %08x log2dist %.2f cr %08x crd %016llx narrowed %08x host %08x\n", x, y,
                       float_to_bits(x), float_to_bits(y), log2(a.dist), float_to_bits(cr),
                       (unsigned long long)double_to_bits(a.crd), float_to_bits((float)a.crd), float_to_bits(host));
            }
            if (float_to_bits((float)a.crd) != float_to_bits(cr)) {
                st->witnesses++;
                printf("witness x=%a y=%a bits %08x %08x cr %08x crd %016llx narrowed %08x exact %d\n", x, y,
                       float_to_bits(x), float_to_bits(y), float_to_bits(cr), (unsigned long long)double_to_bits(a.crd),
                       float_to_bits((float)a.crd), a.exact);
            }
        }
        if (printed_sample && !special) {
            st->samples++;
            printf("sample %08x %08x %08x\n", float_to_bits(x), float_to_bits(y), float_to_bits(cr));
        }
    } else {
        cr = (float)d;
    }
    if (isnan(cr) || isnan(host)) {
        if (isnan(cr) != isnan(host)) {
            st->host_wrong++;
            st->host_wrong_nan++;
            if (st->host_wrong_nan <= 20) printf("host nan-ness x=%a y=%a host %08x cr %08x\n", x, y, float_to_bits(host), float_to_bits(cr));
        }
        return;
    }
    if (float_to_bits(host) != float_to_bits(cr)) {
        st->host_wrong++;
        int64_t u = llabs(ordered32(float_to_bits(host)) - ordered32(float_to_bits(cr)));
        if (u > st->host_max_ulps) st->host_max_ulps = u;
        if (st->host_wrong <= 20 || u > 1)
            if (st->host_wrong <= 2000)
                printf("host x=%a y=%a bits %08x %08x host %08x cr %08x ulps %lld\n", x, y, float_to_bits(x), float_to_bits(y),
                       float_to_bits(host), float_to_bits(cr), (long long)u);
    }
}

static void report(const char *family, int worker, stats *st) {
    printf("worker %d %s: pairs %ld mpfr %ld filterchecks %ld filtermismatch %ld undecided %ld | host wrong %ld (nan-ness %ld) max %ld ulps, wrong on exact midpoints %ld | exactmid %ld near2^-24 %ld near2^-28 %ld near2^-32 %ld witnesses %ld | nearest log2dist %.2f at %08x %08x\n",
           worker, family, st->pairs, st->mpfr_calls, st->filter_checks, st->filter_mismatch, st->undecided,
           st->host_wrong, st->host_wrong_nan, st->host_max_ulps, st->host_wrong_on_mid, st->exact_mids, st->near24,
           st->near28, st->near32, st->witnesses, log2(st->min_dist), st->min_x, st->min_y);
    // How many lines of each kind this worker printed, for `check.fsx` to hold a file to.
    printf("rows worker %d: exactmid %ld near %ld witness %ld sample %ld\n", worker, st->exact_mids, st->near24,
           st->witnesses, st->samples);
}

static float random_y_for(float x) {
    // A y whose x^y lands at a uniformly drawn binary exponent in [-152, 129], with random low bits.
    double l2 = log2((double)x);
    double t = -152.0 + (double)(splitmix() % 28200) / 100.0;
    float y = (float)(t / l2);
    uint32_t b = float_to_bits(y) ^ (uint32_t)(splitmix() & 0xFF);
    return bits_to_float(b);
}

static void search(const char *family, int workers, long n) {
    for (int w = 0; w < workers; w++) {
        if (start_worker() == 0) {
            mp_init();
            stats st; memset(&st, 0, sizeof st); st.min_dist = 1.0;
            rng_state = 0x1234567ULL * (uint64_t)(w + 1);
            // This worker's part of the n pairs of a random family: the remainder goes one each to the first workers.
            long share = n / workers + (w < n % workers ? 1 : 0);
            if (!strcmp(family, "int") || !strcmp(family, "dyadic")) {
                float ys[64]; int ny = 0;
                if (!strcmp(family, "int")) {
                    for (int i = -16; i <= 16; i++) if (i != 0 && i != 1) ys[ny++] = (float)i;
                    float big[] = { 1025, 1027, 4097, 65537, 16777215, -1025, -4097, -65537, -16777215 };
                    for (int i = 0; i < 9; i++) ys[ny++] = big[i];
                } else {
                    for (int j = 1; j <= 3; j++)
                        for (int p = 1; p <= 7; p += 2) { ys[ny++] = (float)p / (float)(1 << j); ys[ny++] = -(float)p / (float)(1 << j); }
                }
                for (int i = 0; i < ny; i++) {
                    for (uint64_t b = 1 + w; b < 0x7F800000ULL; b += workers) consider(bits_to_float((uint32_t)b), ys[i], &st);
                    printf("worker %d %s y=%a done, pairs so far %ld\n", w, family, ys[i], st.pairs);
                }
            } else if (!strcmp(family, "pow2")) {
                for (int o = 1; o <= 149; o += 2) {
                    float x = ldexpf(1.0f, -o);
                    for (uint64_t b = (uint64_t)w; b <= 0xFFFFFFFFULL; b += workers) {
                        float y = bits_to_float((uint32_t)b);
                        if (!isfinite(y) || fabsf(y) * (float)o > 153.0f) continue;
                        consider(x, y, &st);
                    }
                    printf("worker %d pow2 o=%d done, pairs so far %ld\n", w, o, st.pairs);
                }
            } else if (!strcmp(family, "near1")) {
                for (int k = 1 + w; k <= 4096; k += workers) {
                    float xs[2] = { bits_to_float(0x3F800000u + k), bits_to_float(0x3F800000u - k) };
                    for (int s = 0; s < 2; s++)
                        for (long i = 0; i < n; i++) consider(xs[s], random_y_for(xs[s]), &st);
                }
            } else if (!strcmp(family, "uniform")) {
                for (long i = 0; i < share; i++) {
                    uint64_t r = splitmix();
                    consider(bits_to_float((uint32_t)r), bits_to_float((uint32_t)(r >> 32)), &st);
                }
            } else if (!strcmp(family, "inrange")) {
                for (long i = 0; i < share; i++) {
                    float x;
                    do { x = bits_to_float(1 + (uint32_t)(splitmix() % 0x7F7FFFFFULL)); } while (x == 1.0f); // 1^y is 1
                    consider(x, random_y_for(x), &st);
                }
            } else { printf("unknown family %s\n", family); exit(2); }
            report(family, w, &st);
            // A pair whose reference the probe could not settle makes the whole search's evidence suspect: fail the
            // worker, so that the search ends without its completion record.
            if (st.filter_mismatch > 0 || st.undecided > 0) { fflush(stdout); _exit(1); }
            finish_worker();
        }
    }
    wait_for_workers();
    // Only once every worker has exited cleanly: for `check.fsx`, which requires each worker's totals.
    printf("rows complete: workers %d\n", workers);
}

// ---------------------------------------------------------------------------------------------------------------
// Exact midpoints. x = X 2^ex (X odd), y; the exact x^y is c 2^ce. Each class is enumerated at every scale.
static long mid_total[8], mid_wrong[8], mid_viadouble_wrong[8];
static const char *mid_names[8] = { "nonint-normal", "nonint-subnormal", "int-normal", "int-subnormal", "pow2", "negative-odd-int", "negative-even-int", "" };

static void check_mid(int cls, float x, float y, uint64_t c, int ce, int negative) {
    float want = round32(c, ce, negative);
    float got = powf(x, y);
    double dd = pow((double)x, (double)y);
    mid_total[cls]++;
    // Sanity: the exact value really is a midpoint (MPFR), and our rounding matches MPFR's.
    answer a = mp_pow(x, y);
    if (!a.on_mid || float_to_bits(a.cr32) != float_to_bits(want))
        printf("ENUMERATION ERROR %s x=%a y=%a c=%llu ce=%d want=%a mpfr=%a onmid=%d\n", mid_names[cls], x, y, (unsigned long long)c, ce, want, a.cr32, a.on_mid);
    if (float_to_bits((float)a.crd) != float_to_bits(want)) mid_viadouble_wrong[cls]++;
    (void)dd;
    // Every pair, so that `check.fsx` can check the library on each: `wrong` marks those the host mis-rounds.
    int wrong = float_to_bits(got) != float_to_bits(want);
    if (wrong) mid_wrong[cls]++;
    printf("mid %s x=%a y=%a bits %08x %08x cr %08x host %08x%s\n", mid_names[cls], x, y, float_to_bits(x), float_to_bits(y), float_to_bits(want), float_to_bits(got), wrong ? " wrong" : "");
}

static int is_float32(uint64_t X, int ex) { int bl = bitlen64(X); return bl <= 24 && ex >= -149 && bl + ex <= 128; }

static void midpoints(void) {
    mp_init();
    // Non-integer y = p / 2^k, x = r^(2^k) 2^(2^k e), x^y = r^p 2^(p e): k from 1, r odd >= 3, p odd > 0.
    for (int k = 1; k <= 6; k++) {
        int tk = 1 << k;
        for (uint64_t r = 3;; r += 2) {
            uint64_t rk = 1; int ok = 1;
            for (int i = 0; i < tk; i++) { if (rk > (1ULL << 40)) { ok = 0; break; } rk *= r; }
            if (!ok || bitlen64(rk) > 24) break;
            uint64_t c = r;
            for (int p = 1; bitlen64(c) <= 25; p += 2) {
                int bl = bitlen64(c);
                for (int e = -200; e <= 200; e++) {
                    if (!is_float32(rk, tk * e)) continue;
                    int ce = p * e;
                    int normal = bl == 25 && ce + 24 >= -126 && ce + 24 <= 127;
                    int sub = ce == -150 && bl <= 24;
                    if (!(normal || sub)) continue;
                    check_mid(normal ? 0 : 1, ldexpf((float)rk, tk * e), (float)p / (float)tk, c, ce, 0);
                }
                if (c > (1ULL << 40)) break;
                c *= r * r;
            }
        }
    }
    // Integer y = n >= 2, x = X 2^e with X odd >= 3: x^n = X^n 2^(n e).
    for (int n = 2; n <= 200; n++) {
        for (uint64_t X = 3; X < (1ULL << 24); X += 2) {
            uint64_t c = 1; int ok = 1;
            for (int i = 0; i < n; i++) { if (c > (1ULL << 40)) { ok = 0; break; } c *= X; }
            if (!ok || bitlen64(c) > 25) break;
            int bl = bitlen64(c);
            for (int e = -200; e <= 200; e++) {
                if (!is_float32(X, e)) continue;
                int ce = n * e;
                int normal = bl == 25 && ce + 24 >= -126 && ce + 24 <= 127;
                int sub = ce == -150 && bl <= 24;
                if (!(normal || sub)) continue;
                float x = ldexpf((float)X, e);
                check_mid(normal ? 2 : 3, x, (float)n, c, ce, 0);
                if (n % 2 == 1) check_mid(5, -x, (float)n, c, ce, 1);
                else check_mid(6, -x, (float)n, c, ce, 0);
            }
        }
    }
    // Powers of two: x = 2^a, x^y = 2^(a y) = 2^-150 exactly, y = -150 / a when that is a dyadic rational.
    for (int a = -149; a <= 127; a++) {
        if (a == 0) continue;
        // y = -150 / a is a dyadic rational exactly when the odd part of a divides 150.
        int g = a < 0 ? -a : a; while (g % 2 == 0) g /= 2;
        if (150 % g != 0) continue;
        double yd = -150.0 / (double)a;
        float y = (float)yd;
        if ((double)y != yd) continue;
        float x = ldexpf(1.0f, a);
        check_mid(4, x, y, 1, -150, 0);
        // An odd integer y keeps the sign of a negative base.
        if (y == floorf(y) && fmodf(fabsf(y), 2.0f) == 1.0f) check_mid(5, -x, y, 1, -150, 1);
        else if (y == floorf(y)) check_mid(6, -x, y, 1, -150, 0);
    }
    long t = 0, w = 0;
    for (int i = 0; i < 7; i++) {
        printf("class %s: %ld pairs, host mis-rounded %ld, narrowing the correctly rounded double mis-rounds %ld\n", mid_names[i], mid_total[i], mid_wrong[i], mid_viadouble_wrong[i]);
        t += mid_total[i]; w += mid_wrong[i];
    }
    printf("midpoints: %ld pairs, host mis-rounded %ld\n", t, w);
    // For `check.fsx` to hold a file to: this enumeration is one worker's.
    printf("rows worker 0: mid %ld\n", t);
    printf("rows complete: workers 1\n");
}

// Every exact power that is a float32 (non-integer and integer y, every scale, powers of two among the bases, and negative
// bases where y is an integer), other than the trivial x^0, x^1 and 1^y and the bases -1 and zero: host must be exact.
static void representable(void) {
    long total = 0, wrong = 0;
    for (int k = 1; k <= 6; k++) {
        int tk = 1 << k;
        for (uint64_t r = 3;; r += 2) {
            uint64_t rk = 1; int ok = 1;
            for (int i = 0; i < tk; i++) { if (rk > (1ULL << 40)) { ok = 0; break; } rk *= r; }
            if (!ok || bitlen64(rk) > 24) break;
            uint64_t c = r;
            for (int p = 1; bitlen64(c) <= 24; p += 2) {
                for (int e = -200; e <= 200; e++) {
                    if (!is_float32(rk, tk * e) || !is_float32(c, p * e)) continue;
                    float x = ldexpf((float)rk, tk * e), y = (float)p / (float)tk, want = ldexpf((float)c, p * e);
                    float got = powf(x, y);
                    total++;
                    if (float_to_bits(got) != float_to_bits(want)) {
                        wrong++;
                        if (wrong <= 100) printf("repwrong x=%a y=%a want %a host %a\n", x, y, want, got);
                    }
                }
                if (c > (1ULL << 40)) break;
                c *= r * r;
            }
        }
    }
    for (int n = 2; n <= 200; n++) {
        for (uint64_t X = 3; X < (1ULL << 24); X += 2) {
            uint64_t c = 1; int ok = 1;
            for (int i = 0; i < n; i++) { if (c > (1ULL << 40)) { ok = 0; break; } c *= X; }
            if (!ok || bitlen64(c) > 24) break;
            for (int e = -200; e <= 200; e++) {
                if (!is_float32(X, e) || !is_float32(c, n * e)) continue;
                // The base of either sign: a negative one's power has the sign of (-1)^n.
                for (int neg = 0; neg < 2; neg++) {
                    float x = ldexpf(neg ? -(float)X : (float)X, e), want = ldexpf((float)c, n * e);
                    if (neg && n % 2 == 1) want = -want;
                    float got = powf(x, (float)n);
                    total++;
                    if (float_to_bits(got) != float_to_bits(want)) {
                        wrong++;
                        if (wrong <= 100) printf("repwrong x=%a y=%d want %a host %a\n", x, n, want, got);
                    }
                }
            }
        }
    }
    // Powers of two, which the odd bases above leave out: x = 2^a, and y = t / a for every t that makes 2^t a float32,
    // where that quotient is itself a float32 and neither 0 nor 1. Where y is an integer, -x too.
    for (int a = -149; a <= 127; a++) {
        if (a == 0) continue;
        for (int t = -149; t <= 127; t++) {
            if (t == 0 || t == a) continue;
            float y = (float)((double)t / (double)a);
            if (fma((double)y, (double)a, -(double)t) != 0.0) continue; // y inexact
            int integer = y == floorf(y), odd = integer && fmodf(fabsf(y), 2.0f) == 1.0f;
            for (int neg = 0; neg < (integer ? 2 : 1); neg++) {
                float x = ldexpf(neg ? -1.0f : 1.0f, a), want = ldexpf(neg && odd ? -1.0f : 1.0f, t);
                float got = powf(x, y);
                total++;
                if (float_to_bits(got) != float_to_bits(want)) {
                    wrong++;
                    if (wrong <= 100) printf("repwrong x=%a y=%a want %a host %a\n", x, y, want, got);
                }
            }
        }
    }
    printf("representable: %ld pairs, host inexact %ld\n", total, wrong);
}

static void pairs(void) {
    mp_init();
    char line[256];
    long lineno = 0;
    while (fgets(line, sizeof line, stdin)) {
        lineno++;
        // Exactly two operands a line, each one to eight hexadecimal digits, separated by whitespace: a malformed line
        // stops the probe, rather than ending the input early or measuring a different pair.
        char *rest = line, *xs = strtok_r(line, " \t\r\n", &rest), *ys = strtok_r(NULL, " \t\r\n", &rest);
        uint32_t xb, yb;
        if (!xs || !ys || strtok_r(NULL, " \t\r\n", &rest) || !hex32(xs, &xb) || !hex32(ys, &yb)) {
            fprintf(stderr, "malformed pair on line %ld\n", lineno);
            exit(2);
        }
        float x = bits_to_float(xb), y = bits_to_float(yb);
        answer a = mp_pow(x, y);
        printf("pair %08x %08x host %08x mpfr %08x\n", xb, yb, float_to_bits(powf(x, y)), float_to_bits(a.cr32));
    }
    if (ferror(stdin)) { perror("stdin"); exit(1); }
}

// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(int argc, char **argv) {
    atexit(check_stdout);
    // The forked workers share stdout: written a whole line at a time, one worker's output cannot tear another's.
    setvbuf(stdout, NULL, _IOLBF, 0);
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
    if (argc >= 2 && !strcmp(argv[1], "midpoints")) midpoints();
    else if (argc >= 2 && !strcmp(argv[1], "representable")) representable();
    else if (argc >= 2 && !strcmp(argv[1], "pairs")) pairs();
    else if (argc >= 4 && !strcmp(argv[1], "search")) {
        const char *family = argv[2];
        int counted = !strcmp(family, "near1") || !strcmp(family, "uniform") || !strcmp(family, "inrange");
        int fixed = !strcmp(family, "int") || !strcmp(family, "dyadic") || !strcmp(family, "pow2");
        if (!counted && !fixed) { fprintf(stderr, "unknown family %s\n", family); return 2; }
        int strideAt = counted ? 5 : 4;
        if (argc > strideAt + 1) { fprintf(stderr, "too many arguments\n"); return 2; }
        long n = counted ? arg_long("pair count", argc > 4 ? argv[4] : NULL, 1, LONG_MAX) : 0;
        if (argc > strideAt) sample_stride = arg_long("sample stride", argv[strideAt], 1, LONG_MAX);
        search(family, parse_workers(argv[3]), n);
    } else { fprintf(stderr, "usage\n"); return 2; }
    return 0;
}
