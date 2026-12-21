// Prints every positive finite float32 x, with bits congruent to 4 mod 8, whose correctly rounded double tan
// is exactly a binary32 midpoint, with the correctly rounded binary32 tan and the narrowed double.
#include <mpfr.h>
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <unistd.h>
#include <sys/wait.h>
static float b2f(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
static uint64_t d2b(double d) { uint64_t b; memcpy(&b, &d, 8); return b; }
static uint32_t f2b(float f) { uint32_t b; memcpy(&b, &f, 4); return b; }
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

int main(void) {
    atexit(check_stdout);
    // The forked workers share stdout: written a whole line at a time, one worker's output cannot tear another's.
    setvbuf(stdout, NULL, _IOLBF, 0);
    int workers = 8;
    for (int w = 0; w < workers; w++) {
        if (start_worker() == 0) {
            mpfr_t y, mx, yf; mpfr_init2(y, 53); mpfr_init2(mx, 53); mpfr_init2(yf, 24);
            for (uint64_t b = 4 + 8 * (uint64_t)w; b < 0x7F800000ULL; b += 8 * (uint64_t)workers) {
                float x = b2f((uint32_t)b);
                mpfr_set_flt(mx, x, MPFR_RNDN);
                mpfr_tan(y, mx, MPFR_RNDN);
                double cr = mpfr_get_d(y, MPFR_RNDN);
                if ((d2b(cr) & 0x1FFFFFFFULL) == 0x10000000ULL && (d2b(cr) & 0x7FF0000000000000ULL) >= 0x3810000000000000ULL) {
                    mpfr_tan(yf, mx, MPFR_RNDN);
                    float once = mpfr_get_flt(yf, MPFR_RNDN);
                    printf("midpoint x=%a bits %08x crDouble %a (%016llx) once %a (%08x) narrowed %a (%08x)\n", x, (uint32_t)b, cr,
                           (unsigned long long)d2b(cr), once, f2b(once), (float)cr, f2b((float)cr));
                }
            }
            fflush(stdout);
            finish_worker();
        }
    }
    wait_for_workers();
    return 0;
}
