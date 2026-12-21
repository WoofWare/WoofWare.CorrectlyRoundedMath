#include <math.h>
#include <stdio.h>
#include <unistd.h>
#include <stdlib.h>
// Run at exit: a process whose output did not all reach stdout must not report success, since the output is the result.
static void check_stdout(void) {
    if (fflush(stdout) != 0 || ferror(stdout)) _exit(1);
}

int main(void) {
    atexit(check_stdout);
    int bad = 0;
    for (int k = -1074; k <= 1023; k++) { volatile double x = ldexp(1.0, k); if (log2(x) != (double)k) { printf("log2 2^%d -> %a\n", k, log2(x)); bad++; } }
    for (int k = -149; k <= 127; k++) { volatile float x = ldexpf(1.0f, k); if (log2f(x) != (float)k) { printf("log2f 2^%d -> %a\n", k, log2f(x)); bad++; } }
    volatile double m = 0x1.fffffffffffffp+1023; volatile float mf = 0x1.fffffep+127f;
    printf("log2(max) %a log2f(max) %a bad %d\n", log2(m), log2f(mf), bad);
    return 0;
}
