
/* denoise: blend the current sample with history by a confidence weight. */
#include <stdio.h>

/* alpha = 1/(n+1) gives a running mean */
static double running_alpha(int n) {
    if (n < 0) return -1.0;
    return 1.0 / (n + 1);
}

static double blend(double history, double current, double alpha) {
    return history * (1.0 - alpha) + current * alpha;
}

/* history is rejected when the geometry or normal changed too much */
static int history_valid(double depth_delta, double normal_dot, double dmax, double nmax) {
    if (dmax <= 0.0 || nmax < -1.0) return -1;
    if (depth_delta > dmax) return 0;
    if (normal_dot < nmax) return 0;
    return 1;
}

/* clamping the history to the local neighbourhood prevents ghosting */
static double clamp_history(double h, double lo, double hi) {
    if (lo > hi) return -1.0;
    if (h < lo) return lo;
    if (h > hi) return hi;
    return h;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("a0", running_alpha(0) == 1.0);
    check("a1", fabs(running_alpha(1) - 0.5) < 1e-9);
    check("decays", running_alpha(99) < running_alpha(9));
    check("bad", running_alpha(-1) < 0.0);

    check("blend", fabs(blend(0.0, 10.0, 0.5) - 5.0) < 1e-9);
    check("blend_all_hist", blend(4.0, 10.0, 0.0) == 4.0);

    check("valid", history_valid(0.1, 0.9, 1.0, 0.5) == 1);
    check("depth_reject", history_valid(2.0, 0.9, 1.0, 0.5) == 0);
    check("normal_reject", history_valid(0.1, 0.1, 1.0, 0.5) == 0);

    check("clamp_lo", clamp_history(0.0, 1.0, 2.0) == 1.0);
    check("clamp_hi", clamp_history(9.0, 1.0, 2.0) == 2.0);
    check("clamp_in", clamp_history(1.5, 1.0, 2.0) == 1.5);
    check("clamp_bad", clamp_history(1.0, 2.0, 1.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
