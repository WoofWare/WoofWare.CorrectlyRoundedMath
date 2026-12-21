// Measures the C library's pow on every input whose exact result is a binary64 midpoint and whose exponent is not
// an integer: x = r^(2^k) * 2^(2^k e) with r odd >= 3, y = p / 2^k with p odd and 0 < p <= 33, so x^y = r^p 2^(p e).
// The correctly rounded answer is computed with integer arithmetic (ties to even), never with the library.
// Usage: probe family   -- x = u^2, y = 1.5, u odd, u^3 an odd 54-bit integer; prints every mis-rounded u
//        probe classes  -- every (k, r, p) at e = 0 (normal midpoints) or the one e giving a subnormal midpoint;
//                          prints every mis-rounded triple and a count per (k, p)
//        probe sweep    -- every (k, r, p, e) with x a double and x^y a midpoint; counts per (k, p) and 20 witnesses each
//        probe negative -- the same x as sweep, negated: each must give NaN
//        probe representable -- every (k, r, p) whose exact result is a double, at seven e each: each must come back exactly
// classes, sweep and negative also take the bases r = 2: x = 2^a, with y = -1075 / a whenever that is a non-integer double,
// so that x^y is 2^-1075, half the smallest subnormal, which ties to zero.
#include <stdio.h>
#include <unistd.h>
#ifdef __GLIBC__
#include <gnu/libc-version.h>
#endif
#include <math.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

static uint64_t double_to_bits(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static int bitlen(unsigned __int128 v) { int n = 0; while (v) { n++; v >>= 1; } return n; }

// c odd, value c * 2^ce, exactly a binary64 midpoint; its correct rounding, ties to even.
static double tie_to_even(uint64_t c, int ce) {
    uint64_t h = c >> 1; // c = 2h + 1, the midpoint between h and h + 1 units of 2^(ce + 1)
    uint64_t r = (h & 1) ? h + 1 : h;
    return ldexp((double)r, ce + 1); // r has at most 54 bits and is even when it has 54, so exact before scaling
}

// One input: x = rk * 2^(tk * e), y = p / tk; the exact result c * 2^(p e). Returns 1 if mis-rounded.
static int check(uint64_t rk, int tk, int p, int e, uint64_t c, double *xo, double *yo, double *got, double *want) {
    double x = ldexp((double)rk, tk * e);
    double y = (double)p / (double)tk;
    *xo = x; *yo = y;
    *got = pow(x, y);
    *want = tie_to_even(c, p * e);
    return double_to_bits(*got) != double_to_bits(*want);
}

// Calls f for every (k, r, p, c) with c = r^p, r odd >= 3, r^(2^k) < 2^53, p odd <= 33, c < 2^54.
typedef void (*visit)(int k, uint64_t r, uint64_t rk, int p, uint64_t c);
static void each(visit f) {
    for (int k = 1; k <= 5; k++) {
        int tk = 1 << k;
        for (uint64_t r = 3;; r += 2) {
            unsigned __int128 rk = 1;
            for (int i = 0; i < tk && rk < ((unsigned __int128)1 << 60); i++) rk *= r;
            if (bitlen(rk) > 53) break;
            unsigned __int128 c = r;
            for (int p = 1; p <= 33; p += 2) {
                if (bitlen(c) > 54) break;
                f(k, r, (uint64_t)rk, p, (uint64_t)c);
                c *= (unsigned __int128)r * r;
            }
        }
    }
}

static long total[6][34], wrong[6][34];
static long rep_total, rep_wrong;

// (k, r, p, e) with x a double and x^y = c 2^(p e) exactly a double: c <= 53 bits, inside the range, on the grid.
static void visit_representable(int k, uint64_t r, uint64_t rk, int p, uint64_t c) {
    int tk = 1 << k, bl = bitlen(c), rkbl = bitlen(rk);
    if (bl > 53) return;
    int elo = -(1074 / tk), ehi = (1024 - rkbl) / tk;
    // Narrowed to the e whose result c 2^(p e) is a double too, so that the ends below are ends of both ranges.
    int rlo = -(1074 / p), rhi = (1024 - bl) / p; // p e >= -1074 and p e + bl <= 1024, rounding towards zero
    if (rlo > elo) elo = rlo;
    if (rhi < ehi) ehi = rhi;
    // Every e would be 10^10 calls for p = 1 alone; the ends of that range, and around e = 0, instead.
    int es[] = { elo, elo + 1, -1, 0, 1, ehi - 1, ehi };
    for (int i = 0; i < 7; i++) {
        int e = es[i];
        if (e < elo || e > ehi || (i > 0 && e <= es[i - 1])) continue;
        int pe = p * e;
        if (pe < -1074 || pe + bl > 1024) continue;
        double x = ldexp((double)rk, tk * e), y = (double)p / (double)tk;
        double got = pow(x, y), want = ldexp((double)c, pe);
        rep_total++;
        if (double_to_bits(got) != double_to_bits(want)) {
            rep_wrong++;
            if (rep_wrong <= 40) printf("inexact k=%d r=%llu p=%d e=%d x=%a y=%a pow=%a want=%a\n", k, (unsigned long long)r, p, e, x, y, got, want);
        }
    }
}
static const char *mode;

// The e giving x a double: tk e >= -1074 and bitlen(rk) + tk e <= 1024.
static void visit_one(int k, uint64_t r, uint64_t rk, int p, uint64_t c) {
    int tk = 1 << k, bl = bitlen(c), rkbl = bitlen(rk);
    int elo = -(1074 / tk), ehi = (1024 - rkbl) / tk;
    // Only a 54-bit c is a normal midpoint, and otherwise only e = -1075 / p can give a subnormal one.
    if (bl != 54) {
        if (1075 % p != 0) return;
        elo = ehi = -1075 / p < elo ? elo - 1 : -1075 / p;
        if (elo < -(1074 / tk)) return;
    }
    for (int e = elo; e <= ehi; e++) {
        int pe = p * e;
        int normal = bl == 54 && pe + 53 >= -1022 && pe + 54 <= 1024;
        int sub = pe == -1075 && bl <= 53;
        if (!(normal || sub)) continue;
        int pick = !strcmp(mode, "sweep") || !strcmp(mode, "negative") || (normal ? e == 0 : 1);
        if (!pick) continue;
        total[k][p]++;
        if (!strcmp(mode, "negative")) {
            // The base negated, with y not an integer: the answer must be NaN, and that is what is counted.
            double x = ldexp((double)rk, tk * e), y = (double)p / (double)tk, n = pow(-x, y);
            if (!isnan(n)) {
                wrong[k][p]++;
                printf("not NaN: pow(%a, %a) = %a\n", -x, y, n);
            }
            continue;
        }
        double x, y, got, want;
        int w = check(rk, tk, p, e, c, &x, &y, &got, &want);
        if (w) {
            wrong[k][p]++;
            if (strcmp(mode, "sweep") || wrong[k][p] <= 20)
                printf("wrong k=%d r=%llu p=%d e=%d x=%a y=%a pow=%a want=%a\n", k, (unsigned long long)r, p, e, x, y, got, want);
        }
    }
}

// x = 2^a and y = -1075 / a, for every a making that a non-integer: x^y = 2^-1075 exactly, the midpoint between zero and
// the smallest subnormal, whose correct rounding is +0. Counts into pow2_total and pow2_wrong.
static long pow2_total, pow2_wrong;
static void power_of_two_bases(void) {
    for (int a = -1074; a <= 1023; a++) {
        if (a == 0 || 1075 % a == 0) continue; // y would be an integer, which the odd bases' p / 2^k never is either
        double y = -1075.0 / (double)a;
        if (fma(y, (double)a, 1075.0) != 0.0) continue; // y inexact: a's odd part does not divide 1075
        double x = ldexp(1.0, a);
        pow2_total++;
        if (!strcmp(mode, "negative")) {
            double n = pow(-x, y);
            if (!isnan(n)) {
                pow2_wrong++;
                printf("not NaN: pow(%a, %a) = %a\n", -x, y, n);
            }
            continue;
        }
        double got = pow(x, y);
        if (double_to_bits(got) != double_to_bits(0.0)) {
            pow2_wrong++;
            printf("wrong pow2 a=%d x=%a y=%a pow=%a want=0x0p+0\n", a, x, y, got);
        }
    }
    printf("pow2 bases: %ld pairs, %ld %s\n", pow2_total, pow2_wrong, strcmp(mode, "negative") ? "mis-rounded" : "not NaN");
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
    mode = argc > 1 ? argv[1] : "family";
    // A mistyped mode would otherwise run `classes`, under the mistyped name.
    if (argc > 2 || (strcmp(mode, "family") && strcmp(mode, "representable") && strcmp(mode, "classes") && strcmp(mode, "sweep")
                     && strcmp(mode, "negative"))) {
        fprintf(stderr, "usage: probe [family|representable|classes|sweep|negative]\n");
        return 2;
    }
    if (!strcmp(mode, "family")) {
        long t = 0, w = 0;
        for (uint64_t u = 208065; u <= 262143; u += 2) {
            unsigned __int128 c = (unsigned __int128)u * u * u;
            if (bitlen(c) != 54) continue;
            t++;
            double x = (double)(u * u), got = pow(x, 1.5), want = tie_to_even((uint64_t)c, 0);
            if (double_to_bits(got) != double_to_bits(want)) {
                w++;
                printf("wrong u=%llu pow=%.17g want=%.17g\n", (unsigned long long)u, got, want);
            }
        }
        printf("family: %ld pairs, %ld mis-rounded\n", t, w);
        return 0;
    }
    if (!strcmp(mode, "representable")) {
        each(visit_representable);
        printf("representable: %ld pairs, %ld inexact\n", rep_total, rep_wrong);
        return 0;
    }
    each(visit_one);
    const char *failure = strcmp(mode, "negative") ? "mis-rounded" : "not NaN";
    power_of_two_bases();
    long t = pow2_total, w = pow2_wrong;
    for (int k = 1; k <= 5; k++)
        for (int p = 1; p <= 33; p += 2)
            if (total[k][p]) {
                printf("k=%d p=%d: %ld pairs, %ld %s\n", k, p, total[k][p], wrong[k][p], failure);
                t += total[k][p]; w += wrong[k][p];
            }
    printf("%s: %ld pairs, %ld %s\n", mode, t, w, failure);
    return 0;
}
