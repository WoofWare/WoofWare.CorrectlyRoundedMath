// Evaluates the C library's function at each of a fixed list of arguments, at binary64 or binary32, beside MPFR's
// correctly rounded answer, and prints both with how many ulps apart they are. The list holds the arguments at which
// the comments in the library and its tests say some libm misses; the random searches elsewhere need not meet them.
// Usage: probe points
#define _GNU_SOURCE
#include <stdio.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <math.h>
#include <mpfr.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>
#include <unistd.h>

#ifdef __APPLE__
extern void __sincos(double, double *, double *);
extern void __sincosf(float, float *, float *);
static void host_sincos(double x, double *s, double *c) { __sincos(x, s, c); }
static void host_sincosf(float x, float *s, float *c) { __sincosf(x, s, c); }
#else
static void host_sincos(double x, double *s, double *c) { sincos(x, s, c); }
static void host_sincosf(float x, float *s, float *c) { sincosf(x, s, c); }
#endif

static double bits_to_double(uint64_t b) { double d; memcpy(&d, &b, 8); return d; }
static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint32_t float_to_bits(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
static int64_t ordered64(double d) { int64_t b = (int64_t)double_to_bits(d); return b < 0 ? INT64_MIN - b : b; }
static int32_t ordered32(float f) { int32_t b = (int32_t)float_to_bits(f); return b < 0 ? INT32_MIN - b : b; }

typedef enum { TAN, ATAN, ASIN, ACOS, ASINH, ACOSH, ATANH, CBRT, COSH, SINH, SINCOS_SIN, SINCOS_COS } fn;
static const char *const names[] = { "tan", "atan", "asin", "acos", "asinh", "acosh", "atanh", "cbrt", "cosh", "sinh",
                                     "sincos.sin", "sincos.cos" };

// An argument: the function, the width (64 or 32), and the argument's bit pattern at that width.
typedef struct { fn f; int width; uint64_t bits; } point;

// Each group is one comment's list; most functions are odd, and their comments' lists are checked at both signs.
static const point points[] = {
    // tan: macOS/Arm's is a ulp out at 1 and at the largest double, and three ulps out at 0x1.220a77b818effp+953.
    { TAN, 64, 0x3FF0000000000000ULL }, { TAN, 64, 0x7FEFFFFFFFFFFFFFULL }, { TAN, 64, 0x7B8220A77B818EFFULL },
    // atan: macOS/Arm's at pi and, at binary32, at the largest float32; glibc 2.40's atanf at 2^25.
    { ATAN, 64, 0x400921FB54442D18ULL }, { ATAN, 32, 0x7F7FFFFFULL }, { ATAN, 32, 0x4C000000ULL },
    // asin: macOS/Arm's at 1/2.
    { ASIN, 64, 0x3FE0000000000000ULL },
    // acos: macOS/Arm's at 1/2 and -2^-54.
    { ACOS, 64, 0x3FE0000000000000ULL }, { ACOS, 64, 0xBC90000000000000ULL },
    // asinh: glibc 2.40's and macOS/Arm's at 1/8; glibc 2.40's asinhf at 1/2.
    { ASINH, 64, 0x3FC0000000000000ULL }, { ASINH, 32, 0x3F000000ULL },
    // acosh: glibc 2.40's and macOS/Arm's at 1 + 2^-52, 1 + 2^-51, 2 and 4; glibc 2.40's acoshf at 1 + 2^-23 and 3/2.
    { ACOSH, 64, 0x3FF0000000000001ULL }, { ACOSH, 64, 0x3FF0000000000002ULL }, { ACOSH, 64, 0x4000000000000000ULL },
    { ACOSH, 64, 0x4010000000000000ULL }, { ACOSH, 32, 0x3F800001ULL }, { ACOSH, 32, 0x3FC00000ULL },
    // atanh: glibc 2.40's at 1/2, and glibc 2.40's or macOS/Arm's at the rest; then the binary32 list.
    { ATANH, 64, 0x3FE0000000000000ULL }, { ATANH, 64, 0x3F71049C2741A580ULL }, { ATANH, 64, 0x3E590D7C4BF661ECULL },
    { ATANH, 64, 0x3FD7C3D3020EA0BBULL }, { ATANH, 64, 0x3FDDDB9A0E2C9196ULL },
    { ATANH, 32, 0x39800000ULL }, { ATANH, 32, 0x39B89BA2ULL }, { ATANH, 32, 0x3B21B047ULL }, { ATANH, 32, 0x33FFFFFFULL },
    { ATANH, 32, 0x357BF7D8ULL },
    // cbrt: glibc's misses on exact cubes and others, and macOS/Arm's at 0x1.4194f461e6ec3p+684, and the cube of 131073;
    // glibc 2.40's cbrtf at two subnormals.
    { CBRT, 64, 0x403B000000000000ULL }, { CBRT, 64, 0x0000000000000001ULL }, { CBRT, 64, 0x0000000000000008ULL },
    { CBRT, 64, 0x5E0B000000000000ULL }, { CBRT, 64, 0x0DB0000000000000ULL }, { CBRT, 64, 0x1825BE76FA620001ULL },
    { CBRT, 64, 0x000FFFFFFFFFFFFFULL }, { CBRT, 64, 0x4000000000000000ULL }, { CBRT, 64, 0x00064D3836C11E1DULL },
    { CBRT, 64, 0x6AB4194F461E6EC3ULL }, { CBRT, 64, 0x43200018000C0002ULL },
    { CBRT, 32, 0x00000158ULL }, { CBRT, 32, 0x00000208ULL },
    // cosh: glibc 2.40's at -0x1.631d3eb95713ap+9, and its coshf at 1 and 0x42b17fcc.
    { COSH, 64, 0xC08631D3EB95713AULL }, { COSH, 32, 0x3F800000ULL }, { COSH, 32, 0x42B17FCCULL },
    // sinh: glibc 2.40's sinhf at 0x3e648d8f.
    { SINH, 32, 0x3E648D8FULL },
    // sincos: macOS/Arm's __sincosf's cosine at 2^-12.
    { SINCOS_SIN, 32, 0x39800000ULL }, { SINCOS_COS, 32, 0x39800000ULL },
};

static int odd(fn f) { return f != ACOS && f != ACOSH && f != COSH && f != SINCOS_COS; }

static double host64(fn f, double x) {
    double s, c;
    switch (f) {
    case TAN: return tan(x);
    case ATAN: return atan(x);
    case ASIN: return asin(x);
    case ACOS: return acos(x);
    case ASINH: return asinh(x);
    case ACOSH: return acosh(x);
    case ATANH: return atanh(x);
    case CBRT: return cbrt(x);
    case COSH: return cosh(x);
    case SINH: return sinh(x);
    case SINCOS_SIN: host_sincos(x, &s, &c); return s;
    case SINCOS_COS: host_sincos(x, &s, &c); return c;
    }
    abort();
}

static float host32(fn f, float x) {
    float s, c;
    switch (f) {
    case TAN: return tanf(x);
    case ATAN: return atanf(x);
    case ASIN: return asinf(x);
    case ACOS: return acosf(x);
    case ASINH: return asinhf(x);
    case ACOSH: return acoshf(x);
    case ATANH: return atanhf(x);
    case CBRT: return cbrtf(x);
    case COSH: return coshf(x);
    case SINH: return sinhf(x);
    case SINCOS_SIN: host_sincosf(x, &s, &c); return s;
    case SINCOS_COS: host_sincosf(x, &s, &c); return c;
    }
    abort();
}

static int reference(fn f, mpfr_t y, mpfr_t x) {
    switch (f) {
    case TAN: return mpfr_tan(y, x, MPFR_RNDN);
    case ATAN: return mpfr_atan(y, x, MPFR_RNDN);
    case ASIN: return mpfr_asin(y, x, MPFR_RNDN);
    case ACOS: return mpfr_acos(y, x, MPFR_RNDN);
    case ASINH: return mpfr_asinh(y, x, MPFR_RNDN);
    case ACOSH: return mpfr_acosh(y, x, MPFR_RNDN);
    case ATANH: return mpfr_atanh(y, x, MPFR_RNDN);
    case CBRT: return mpfr_cbrt(y, x, MPFR_RNDN);
    case COSH: return mpfr_cosh(y, x, MPFR_RNDN);
    case SINH: return mpfr_sinh(y, x, MPFR_RNDN);
    case SINCOS_SIN: return mpfr_sin(y, x, MPFR_RNDN);
    case SINCOS_COS: return mpfr_cos(y, x, MPFR_RNDN);
    }
    abort();
}

// MPFR's answer at f(x) correctly rounded to the given width, with that format's exponent range, so that subnormal and
// overflowing answers round as they do in it.
static double correct(fn f, int width, double x) {
    mpfr_set_emin(width == 64 ? -1073 : -148);
    mpfr_set_emax(width == 64 ? 1024 : 128);
    mpfr_t y, mx;
    mpfr_init2(y, width == 64 ? 53 : 24);
    mpfr_init2(mx, 53);
    mpfr_set_d(mx, x, MPFR_RNDN);
    int inex = reference(f, y, mx);
    mpfr_subnormalize(y, inex, MPFR_RNDN);
    double r = mpfr_get_d(y, MPFR_RNDN);
    mpfr_clears(y, mx, (mpfr_ptr)0);
    return r;
}

static void check(fn f, int width, uint64_t bits) {
    // Through a volatile, so that the compiler cannot evaluate the host's function at compile time.
    if (width == 64) {
        volatile double vx = bits_to_double(bits);
        double x = vx, host = host64(f, x), ref = correct(f, 64, x);
        long d = labs((long)(ordered64(host) - ordered64(ref)));
        printf("%s double x=%a (bits %016llx): host %a (bits %016llx) mpfr %a (bits %016llx) ulps %ld\n", names[f], x,
               (unsigned long long)bits, host, (unsigned long long)double_to_bits(host), ref,
               (unsigned long long)double_to_bits(ref), d);
    } else {
        volatile float vx = bits_to_float((uint32_t)bits);
        float x = vx, host = host32(f, x), ref = (float)correct(f, 32, x);
        long d = labs((long)(ordered32(host) - ordered32(ref)));
        printf("%s float x=%a (bits %08x): host %a (bits %08x) mpfr %a (bits %08x) ulps %ld\n", names[f], (double)x,
               (uint32_t)bits, (double)host, float_to_bits(host), (double)ref, float_to_bits(ref), d);
    }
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
    printf("x86_64\n");
#elif defined(__aarch64__)
    printf("aarch64\n");
#endif
    if (argc != 2 || strcmp(argv[1], "points") != 0) { fprintf(stderr, "usage: probe points\n"); return 2; }
    for (size_t i = 0; i < sizeof points / sizeof points[0]; i++) {
        point p = points[i];
        check(p.f, p.width, p.bits);
        if (odd(p.f)) check(p.f, p.width, p.bits ^ (p.width == 64 ? 0x8000000000000000ULL : 0x80000000ULL));
    }
    return 0;
}
