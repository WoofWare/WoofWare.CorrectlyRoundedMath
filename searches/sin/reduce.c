// For every positive float32 x from pi/4 up, the distance from x to the nearest non-zero multiple of pi/2; prints
// the least, with its argument, and each binade's least below 2^-26.
#include <stdio.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <math.h>
#include <mpfr.h>
#include <sys/wait.h>
#include <unistd.h>
static float bits_to_float(uint32_t b) { float f; memcpy(&f, &b, 4); return f; }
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
    int workers = 16;
    for (int w = 0; w < workers; w++) {
        if (start_worker() == 0) {
            mpfr_t twoOverPi, t, halfPi, r, x; mpfr_inits2(400, twoOverPi, t, halfPi, r, x, (mpfr_ptr)0);
            mpfr_const_pi(halfPi, MPFR_RNDN); mpfr_div_2ui(halfPi, halfPi, 1, MPFR_RNDN);
            mpfr_ui_div(twoOverPi, 1, halfPi, MPFR_RNDN);
            double best = 1.0; uint32_t bestBits = 0;
            for (uint64_t b = 0x3F490FDBULL + w; b < 0x7F800000ULL; b += workers) {
                mpfr_set_flt(x, bits_to_float((uint32_t)b), MPFR_RNDN);
                mpfr_mul(t, x, twoOverPi, MPFR_RNDN);
                mpfr_rint(t, t, MPFR_RNDN);
                if (mpfr_zero_p(t)) mpfr_set_ui(t, 1, MPFR_RNDN);
                mpfr_mul(r, t, halfPi, MPFR_RNDN);
                mpfr_sub(r, x, r, MPFR_RNDN);
                double d = fabs(mpfr_get_d(r, MPFR_RNDN));
                if (d < 0x1p-26) printf("close %08x %a\n", (uint32_t)b, d);
                if (d < best) { best = d; bestBits = (uint32_t)b; }
            }
            printf("worker %d best %08x %a (2^%.3f)\n", w, bestBits, best, log2(best));
            fflush(stdout);
            finish_worker();
        }
    }
    wait_for_workers();
    return 0;
}
