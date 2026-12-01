
/* integrator: path depth vs noise, and when to stop. */
#include <stdio.h>
#include <math.h>

/* variance of an unbiased estimator falls as 1/spp */
static double variance(double base, int spp) {
    if (base <= 0.0 || spp <= 0) return -1.0;
    return base / spp;
}

static double rms(double base, int spp) {
    double v = variance(base, spp);
    return v < 0.0 ? -1.0 : sqrt(v);
}

/* throughput of a path after k bounces with albedo a */
static double throughput(double a, int bounces) {
    if (a < 0.0 || a > 1.0 || bounces < 0) return -1.0;
    double t = 1.0;
    for (int i = 0; i < bounces; i++) t *= a;
    return t;
}

/* a bounce should be kept while its throughput exceeds a share of the noise floor */
static int keep_bounce(double a, int k, double floor) {
    if (floor <= 0.0) return -1;
    return throughput(a, k) > floor;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("var", fabs(variance(1.0, 4) - 0.25) < 1e-9);
    check("var_half", variance(1.0, 8) < variance(1.0, 4));
    check("rms", fabs(rms(1.0, 4) - 0.5) < 1e-9);
    check("var_bad", variance(0.0, 4) < 0.0);

    check("tp", fabs(throughput(0.5, 3) - 0.125) < 1e-9);
    check("tp_zero", throughput(0.5, 0) == 1.0);
    check("tp_bad", throughput(1.5, 1) < 0.0);

    check("keep", keep_bounce(0.5, 1, 0.01) == 1);
    check("drop", keep_bounce(0.5, 10, 0.01) == 0);
    check("floor_bad", keep_bounce(0.5, 1, 0.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
