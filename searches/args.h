// Command-line parsing shared by the probes; `run.nix` copies it beside each probe's source. Each argument is parsed
// whole, and one that does not parse, or is out of range, stops the probe with exit status 2, so that a mistyped
// invocation cannot run a different search from the one asked for and still report it complete.
#ifndef SEARCHES_ARGS_H
#define SEARCHES_ARGS_H

#include <errno.h>
#include <limits.h>
#include <stdint.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static inline void args_fail(const char *what, const char *s) {
    fprintf(stderr, "bad %s: %s\n", what, s ? s : "(missing)");
    exit(2);
}

// Stops unless the mode argv[1] was given between `min` and `max` arguments after it.
static inline void args_count(int argc, char **argv, int min, int max) {
    if (argc - 2 < min || argc - 2 > max) {
        fprintf(stderr, "mode %s takes %d to %d arguments, not %d\n", argv[1], min, max, argc - 2);
        exit(2);
    }
}

// A decimal integer in [min, max].
static inline long arg_long(const char *what, const char *s, long min, long max) {
    char *end;
    errno = 0;
    long n = s ? strtol(s, &end, 10) : 0;
    if (!s || end == s || *end != '\0' || errno == ERANGE || n < min || n > max) args_fail(what, s);
    return n;
}

// A decimal unsigned 64-bit integer, such as a seed.
static inline uint64_t arg_u64(const char *what, const char *s) {
    char *end;
    errno = 0;
    // strtoull would accept a leading minus sign, and negate.
    unsigned long long n = s && s[0] >= '0' && s[0] <= '9' ? strtoull(s, &end, 10) : 0;
    if (!s || !(s[0] >= '0' && s[0] <= '9') || *end != '\0' || errno == ERANGE) args_fail(what, s);
    return (uint64_t)n;
}

// Whether `s` is one to eight hexadecimal digits, with no prefix or sign; if so, sets *out to their value.
static inline int hex32(const char *s, uint32_t *out) {
    size_t n = s ? strlen(s) : 0;
    if (n < 1 || n > 8 || strspn(s, "0123456789abcdefABCDEF") != n) return 0;
    *out = (uint32_t)strtoul(s, NULL, 16);
    return 1;
}

// A 32-bit pattern, written as one to eight hexadecimal digits.
static inline uint32_t arg_hex32(const char *what, const char *s) {
    uint32_t v;
    if (!hex32(s, &v)) args_fail(what, s);
    return v;
}

// A worker count: since no workers would search nothing, at least one.
static inline int parse_workers(const char *s) { return (int)arg_long("worker count", s, 1, 4096); }

#endif
