// Measures the C library's fma and fmaf against MPFR's correctly rounded fused multiply-add, prints special cases
// (NaN operands, invalid products, signed zeros), and searches float32 triples for double-rounding witnesses: those
// where narrowing the correctly rounded double fma to float32 differs from the correctly rounded float32 fma.
// Usage: probe double <samples> <seed>
//        probe float <samples> <seed>
//        probe dround <samples> <seed>
//        probe special
#include <stdio.h>
#include <unistd.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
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
static int64_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? (int64_t)INT32_MIN - b : b; }
static uint64_t below(uint64_t n) { return n == 0 ? 0 : next() % n; }

// The format: precision p, fraction bits p - 1, exponent bias, largest biased exponent of a finite value.
typedef struct { int p; int bias; int maxBiased; } Fmt;
static const Fmt F64 = {53, 1023, 2046};
static const Fmt F32 = {24, 127, 254};

// A value of the format from a sign, a biased exponent (0 for subnormal) and a fraction.
static double make(const Fmt *f, int negative, int biased, uint64_t fraction) {
    if (f->p == 53) {
        return bits_to_double(((uint64_t)negative << 63) | ((uint64_t)biased << 52) | (fraction & 0xFFFFFFFFFFFFFULL));
    }
    return (double)bits_to_float(((uint32_t)negative << 31) | ((uint32_t)biased << 23) | (uint32_t)(fraction & 0x7FFFFF));
}

// An odd integer of exactly `bits` bits times 2^k, as a value of the format (or nearest, which the caller avoids).
static double oddTimesPow(int bits, int k) {
    uint64_t m = bits >= 64 ? next() : (next() & ((1ULL << bits) - 1));
    m |= 1ULL << (bits - 1); m |= 1;
    return ldexp((double)m, k);
}

// A finite value of the format with its biased exponent uniform (subnormals included, as exponent 0) and then
// its fraction's bit length uniform, so that short significands are common.
static double uniformExponent(const Fmt *f) {
    int biased = (int)below((uint64_t)f->maxBiased + 1);
    int len = (int)below((uint64_t)f->p);
    uint64_t fraction = len == 0 ? 0 : (next() & ((1ULL << len) - 1)) << (f->p - 1 - len);
    if (next() & 1) fraction = next() & ((1ULL << (f->p - 1)) - 1);
    return make(f, (int)(next() & 1), biased, fraction);
}

static double anyFinite(const Fmt *f) {
    // Each draw in a statement of its own: C leaves the order of a call's arguments unspecified, so drawing in the
    // arguments would let the compiler choose which triples a seed gives.
    int negative = (int)(next() & 1);
    int biased = (int)below((uint64_t)f->maxBiased + 1);
    uint64_t fraction = next();
    return make(f, negative, biased, fraction);
}

// A normal of the format with exponent (unbiased) in [lo, hi].
static double normalIn(const Fmt *f, int lo, int hi) {
    int e = lo + (int)below((uint64_t)(hi - lo + 1));
    if (e < 1 - f->bias) e = 1 - f->bias;
    if (e > f->bias) e = f->bias;
    int negative = (int)(next() & 1); // Sequenced as in `anyFinite`.
    uint64_t fraction = next();
    return make(f, negative, e + f->bias, fraction);
}

static double stepUlps(const Fmt *f, double v, int k) {
    if (f->p == 53) { int64_t o = ordered64(v) + k; uint64_t b = o < 0 ? (uint64_t)(INT64_MIN - o) : (uint64_t)o; return bits_to_double(b); }
    int64_t o = ordered32((float)v) + k; uint32_t b = o < 0 ? (uint32_t)((int64_t)INT32_MIN - o) : (uint32_t)o; return (double)bits_to_float(b);
}

static double roundTo(const Fmt *f, double v) { return f->p == 53 ? v : (double)(float)v; }

// A triple of the format, from one of eight regions; `region` reports which.
static void triple(const Fmt *f, double *x, double *y, double *z, int *region) {
    int emin = 1 - f->bias, emax = f->bias, p = f->p;
    int r = (int)below(8); *region = r;
    switch (r) {
    case 0: *x = anyFinite(f); *y = anyFinite(f); *z = anyFinite(f); break;
    case 1: // heavy cancellation: z within a few ulps of -x*y
        *x = normalIn(f, -emax / 2, emax / 2); *y = normalIn(f, -emax / 2, emax / 2);
        *z = stepUlps(f, -roundTo(f, (*x) * (*y)), (int)below(7) - 3); break;
    case 2: { // result in or below the subnormal range
        // The product's exponent first, from 20 binades below the smallest subnormal to 3 above the subnormal range, as
        // the tests' TinyResult has it; then a split of it between two normal operands. (Drawing x's exponent first
        // left y's below the normal range, where normalIn's clamp made the product far larger than meant.)
        int pe = emin - p - 20 + (int)below((uint64_t)p + 24);
        int lo = emin > pe - emax ? emin : pe - emax, hi = emax < pe - emin ? emax : pe - emin;
        int ex = lo + (int)below((uint64_t)(hi - lo + 1)), ey = pe - ex;
        *x = normalIn(f, ex, ex); *y = normalIn(f, ey, ey);
        int k = (int)below(3);
        if (k == 0) *z = next() & 1 ? 0.0 : -0.0;
        else if (k == 1) { int negative = (int)(next() & 1); uint64_t fraction = next(); *z = make(f, negative, 0, fraction); } // Sequenced as in `anyFinite`.
        else *z = stepUlps(f, -roundTo(f, (*x) * (*y)), (int)below(7) - 3);
        break; }
    case 3: { // overflow edge
        int ex = (int)below((uint64_t)emax); int ey = emax - ex - 1 + (int)below(3);
        *x = normalIn(f, ex, ex); *y = normalIn(f, ey, ey);
        *z = next() & 1 ? normalIn(f, emax - 3, emax) : make(f, (int)(next() & 1), f->maxBiased, ~0ULL);
        break; }
    case 4: { // product exactly a midpoint or near one: odd significands whose product has p + 1 to p + 3 bits
        int bx = 1 + (int)below((uint64_t)p); int by = p + 1 - bx + (int)below(3); if (by > p) by = p; if (by < 1) by = 1;
        int kx = -(int)below(40) - bx, ky = -(int)below(40) - by;
        *x = oddTimesPow(bx, kx + (int)below(60)); *y = oddTimesPow(by, ky + (int)below(60));
        if (next() & 1) *x = -*x; if (next() & 1) *y = -*y;
        int k = (int)below(3);
        double prod = fabs(*x * *y);
        int pe = ilogb(prod == 0 ? 1.0 : prod);
        if (k == 0) *z = 0.0;
        else { double sign = next() & 1 ? 1.0 : -1.0; int below80 = (int)below(80); *z = ldexp(sign, pe - p - 2 - below80); } // Sequenced as in `anyFinite`.
        if (f->p == 24) *z = (double)(float)*z;
        break; }
    case 5: { // product far smaller than z: sticky bits only
        *z = normalIn(f, emin + 2 * p, emax);
        int ez = ilogb(*z); int target = ez - p - 1 - (int)below(3 * (uint64_t)p);
        int ex = target / 2 + (int)below(20) - 10; int ey = target - ex;
        *x = normalIn(f, ex, ex); *y = normalIn(f, ey, ey);
        break; }
    case 6: *x = uniformExponent(f); *y = uniformExponent(f); *z = uniformExponent(f); break;
    default: { // product and z of similar size: partial cancellation
        int ex = (int)below((uint64_t)emax) - emax / 2; int ey = (int)below((uint64_t)emax) - emax / 2;
        *x = normalIn(f, ex, ex); *y = normalIn(f, ey, ey);
        double prod = roundTo(f, (*x) * (*y));
        *z = isfinite(prod) && prod != 0 ? roundTo(f, -prod * (0.5 + (double)(next() >> 11) / 9007199254740992.0)) : anyFinite(f);
        break; }
    }
    if (!isfinite(*x)) *x = 1.5; if (!isfinite(*y)) *y = 1.5; if (!isfinite(*z)) *z = 0.75;
    if (f->p == 24) { *x = (double)(float)*x; *y = (double)(float)*y; *z = (double)(float)*z; }
}

static void setRange(const Fmt *f) {
    if (f->p == 53) { mpfr_set_emin(-1073); mpfr_set_emax(1024); } else { mpfr_set_emin(-148); mpfr_set_emax(128); }
}

static double correct(const Fmt *f, double x, double y, double z, mpfr_t r, mpfr_t a, mpfr_t b, mpfr_t c) {
    mpfr_set_d(a, x, MPFR_RNDN); mpfr_set_d(b, y, MPFR_RNDN); mpfr_set_d(c, z, MPFR_RNDN);
    int t = mpfr_fma(r, a, b, c, MPFR_RNDN);
    mpfr_subnormalize(r, t, MPFR_RNDN);
    return f->p == 53 ? mpfr_get_d(r, MPFR_RNDN) : (double)mpfr_get_flt(r, MPFR_RNDN);
}

// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(int argc, char **argv) {
    atexit(check_stdout);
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
    const char *tun = getenv("GLIBC_TUNABLES"); printf("GLIBC_TUNABLES=%s\n", tun ? tun : "(unset)");
    fflush(stdout);
    if (argc >= 2 && (strcmp(argv[1], "double") == 0 || strcmp(argv[1], "float") == 0)) {
        args_count(argc, argv, 2, 2);
        const Fmt *f = strcmp(argv[1], "double") == 0 ? &F64 : &F32;
        long samples = arg_long("samples", argv[2], 1, LONG_MAX); state = arg_u64("seed", argv[3]) | 1;
        setRange(f);
        mpfr_t r, a, b, c; mpfr_inits2(f->p, r, a, b, c, (mpfr_ptr)0);
        long hist[3] = {0}, perRegion[8] = {0}, badRegion[8] = {0}, signZeroBad = 0; int shown = 0;
        for (long i = 0; i < samples; i++) {
            double x, y, z; int region; triple(f, &x, &y, &z, &region);
            double ref = correct(f, x, y, z, r, a, b, c);
            double host = f->p == 53 ? fma(x, y, z) : (double)fmaf((float)x, (float)y, (float)z);
            int64_t d = f->p == 53 ? ordered64(host) - ordered64(ref) : ordered32((float)host) - ordered32((float)ref);
            if (d < 0) d = -d;
            perRegion[region]++;
            if (d == 0 && signbit(host) != signbit(ref)) signZeroBad++;
            hist[d < 2 ? d : 2]++;
            if (d > 0) { badRegion[region]++; if (shown < 8) { printf("%s disagreement region %d at (%a, %a, %a): host %a ref %a\n", argv[1], region, x, y, z, host, ref); shown++; } }
        }
        printf("%s ulp 0: %ld, 1: %ld, 2+: %ld; zero-sign mismatches %ld\n", argv[1], hist[0], hist[1], hist[2], signZeroBad);
        for (int k = 0; k < 8; k++) printf("region %d: %ld samples, %ld wrong\n", k, perRegion[k], badRegion[k]);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "dround") == 0) {
        args_count(argc, argv, 2, 2);
        long samples = arg_long("samples", argv[2], 1, LONG_MAX); state = arg_u64("seed", argv[3]) | 1;
        setRange(&F32);
        mpfr_t r, a, b, c; mpfr_inits2(24, r, a, b, c, (mpfr_ptr)0);
        mpfr_t r2, a2, b2, c2; mpfr_inits2(53, r2, a2, b2, c2, (mpfr_ptr)0);
        long witnesses = 0, perRegion[8] = {0}, witRegion[8] = {0}, shownRegion[8] = {0}, shownSubnormal = 0;
        for (long i = 0; i < samples; i++) {
            double x, y, z; int region; triple(&F32, &x, &y, &z, &region);
            perRegion[region]++;
            setRange(&F32);
            float ref = (float)correct(&F32, x, y, z, r, a, b, c);
            setRange(&F64);
            double d = correct(&F64, x, y, z, r2, a2, b2, c2);
            float narrowed = (float)d;
            if (float_to_bits(narrowed) != float_to_bits(ref)) {
                witnesses++; witRegion[region]++;
                // The first 60 witnesses, and enough of the rarer kinds, which the first 60 may not include: the first 8 of
                // each region but the commonest, 4, and the first 8 whose addend is subnormal.
                int subnormal = z != 0 && fabs(z) < 0x1p-126;
                int show = witnesses <= 60 || (region != 4 && shownRegion[region] < 8) || (subnormal && shownSubnormal < 8);
                if (region != 4 && shownRegion[region] < 8) shownRegion[region]++;
                if (subnormal && shownSubnormal < 8) shownSubnormal++;
                if (show)
                    printf("witness region %d x=%08x y=%08x z=%08x (%a, %a, %a): correct %08x, double-rounded %08x\n", region,
                           float_to_bits((float)x), float_to_bits((float)y), float_to_bits((float)z), x, y, z, float_to_bits(ref), float_to_bits(narrowed));
            }
        }
        printf("dround: %ld witnesses of %ld\n", witnesses, samples);
        for (int k = 0; k < 8; k++) printf("region %d: %ld samples, %ld witnesses\n", k, perRegion[k], witRegion[k]);
        return 0;
    }
    if (argc >= 2 && strcmp(argv[1], "special") == 0) {
        args_count(argc, argv, 0, 0);
        const uint64_t QA = 0x7FF8000000000AAAULL, QB = 0x7FF8000000000BBBULL, QC = 0xFFF8000000000CCCULL;
        const uint64_t SA = 0x7FF0000000000AAAULL, SB = 0xFFF0000000000BBBULL, SC = 0x7FF0000000000CCCULL;
        const uint64_t ONE = 0x3FF0000000000000ULL, Z = 0, NZ = 0x8000000000000000ULL, INF = 0x7FF0000000000000ULL, NINF = 0xFFF0000000000000ULL;
        struct { const char *n; uint64_t a, b, c; } cs[] = {
            {"q,1,1", QA, ONE, ONE}, {"1,q,1", ONE, QB, ONE}, {"1,1,q", ONE, ONE, QC}, {"s,1,1", SA, ONE, ONE}, {"1,s,1", ONE, SB, ONE}, {"1,1,s", ONE, ONE, SC},
            {"qa,qb,1", QA, QB, ONE}, {"qa,1,qc", QA, ONE, QC}, {"1,qb,qc", ONE, QB, QC}, {"qa,qb,qc", QA, QB, QC},
            {"sa,qb,1", SA, QB, ONE}, {"qa,sb,1", QA, SB, ONE}, {"sa,1,qc", SA, ONE, QC}, {"qa,1,sc", QA, ONE, SC}, {"1,sb,qc", ONE, SB, QC}, {"1,qb,sc", ONE, QB, SC}, {"sa,sb,sc", SA, SB, SC},
            {"0,inf,qc", Z, INF, QC}, {"inf,0,qc", INF, Z, QC}, {"0,inf,sc", Z, INF, SC}, {"0,inf,1", Z, INF, ONE}, {"inf,1,-inf", INF, ONE, NINF},
            {"0,inf,+canon", Z, INF, 0x7FF8000000000000ULL}, {"0,inf,-canon", Z, INF, 0xFFF8000000000000ULL},
            {"-0,1,-0", NZ, ONE, NZ}, {"0,1,-0", Z, ONE, NZ}, {"1,1,-1", ONE, ONE, 0xBFF0000000000000ULL},
            // A product too small for the format, so that only the rounding's sign survives: 2^-600 for fma, whose
            // narrowed operands are zeros, and 2^-80 for fmaf.
            {"2^-600,2^-600,-0", 0x1A70000000000000ULL, 0x1A70000000000000ULL, NZ}, {"-2^-600,2^-600,0", 0x9A70000000000000ULL, 0x1A70000000000000ULL, Z},
            {"2^-80,2^-80,-0", 0x3AF0000000000000ULL, 0x3AF0000000000000ULL, NZ}, {"-2^-80,2^-80,0", 0xBAF0000000000000ULL, 0x3AF0000000000000ULL, Z},
            {"2^-80,2^-80,-2^-149", 0x3AF0000000000000ULL, 0x3AF0000000000000ULL, 0xB6A0000000000000ULL},
        };
        for (unsigned i = 0; i < sizeof cs / sizeof cs[0]; i++) {
            volatile double x = bits_to_double(cs[i].a), y = bits_to_double(cs[i].b), z = bits_to_double(cs[i].c);
            double rr = fma(x, y, z);
            volatile float fx = (float)x, fy = (float)y, fz = (float)z;
            // A double NaN narrows to the float NaN with its top payload bits, which are zero for these payloads, so
            // build the float NaNs directly.
            uint32_t fb[3]; uint64_t db[3] = {cs[i].a, cs[i].b, cs[i].c};
            for (int k = 0; k < 3; k++) {
                if ((db[k] & 0x7FF0000000000000ULL) == 0x7FF0000000000000ULL && (db[k] & 0xFFFFFFFFFFFFFULL) != 0)
                    fb[k] = (uint32_t)(db[k] >> 32 & 0x80000000u) | 0x7F800000u | (uint32_t)(db[k] >> 29 & 0x400000u) | (uint32_t)(db[k] & 0xFFF);
                else { float t = (float)bits_to_double(db[k]); fb[k] = float_to_bits(t); }
            }
            fx = bits_to_float(fb[0]); fy = bits_to_float(fb[1]); fz = bits_to_float(fb[2]);
            float fr = fmaf(fx, fy, fz);
            printf("%-18s fma %016llx   fmaf(%08x,%08x,%08x) %08x\n", cs[i].n, (unsigned long long)double_to_bits(rr), fb[0], fb[1], fb[2], float_to_bits(fr));
        }
        return 0;
    }
    return 2;
}
