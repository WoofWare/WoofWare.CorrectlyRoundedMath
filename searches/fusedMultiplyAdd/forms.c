// Which NaN each x86 FMA encoding form returns when several operands are NaN. Operands are named by their
// encoding position: d (destination and first source), s2 (VEX.vvvv) and s3 (ModRM r/m).
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
static double D(uint64_t b) { double d; memcpy(&d, &b, 8); return d; }
static uint64_t B(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
#define FORM(name) static double name(double d, double s2, double s3) { __asm__(#name " %2, %1, %0" : "+x"(d) : "x"(s2), "x"(s3)); return d; }
FORM(vfmadd132sd) FORM(vfmadd213sd) FORM(vfmadd231sd)
// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(void) {
    atexit(check_stdout);
    const uint64_t qA = 0x7FF8000000000AAAULL, qB = 0x7FF8000000000BBBULL, qC = 0x7FF8000000000CCCULL;
    const uint64_t sA = 0x7FF0000000000AAAULL, sB = 0x7FF0000000000BBBULL, sC = 0x7FF0000000000CCCULL, one = 0x3FF0000000000000ULL;
    struct { const char *n; uint64_t d, s2, s3; } c[] = {
        {"qA,qB,qC", qA, qB, qC}, {"qA,qB,1", qA, qB, one}, {"qA,1,qC", qA, one, qC}, {"1,qB,qC", one, qB, qC},
        {"sA,qB,qC", sA, qB, qC}, {"qA,sB,qC", qA, sB, qC}, {"qA,qB,sC", qA, qB, sC},
    };
    printf("operands (d, s2, s3) -> 132 (d*s3+s2), 213 (s2*d+s3), 231 (s2*s3+d)\n");
    for (unsigned i = 0; i < sizeof c / sizeof c[0]; i++)
        printf("%-10s 132 %016llx 213 %016llx 231 %016llx\n", c[i].n,
               (unsigned long long)B(vfmadd132sd(D(c[i].d), D(c[i].s2), D(c[i].s3))),
               (unsigned long long)B(vfmadd213sd(D(c[i].d), D(c[i].s2), D(c[i].s3))),
               (unsigned long long)B(vfmadd231sd(D(c[i].d), D(c[i].s2), D(c[i].s3))));
    return 0;
}
