
/* filter: reconstruction filter width vs blur and noise. */
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif


static double gauss(double x, double sigma) {
    if (sigma <= 0.0) return -1.0;
    return exp(-(x*x) / (2.0 * sigma * sigma));
}

/* effective samples scale with the filter area */
static double eff_spp(int spp, double sigma) {
    if (spp <= 0 || sigma <= 0.0) return -1.0;
    return spp / (2.0 * M_PI * sigma * sigma);
}

/* blur added by the filter, in pixels */
static double blur(double sigma) { return sigma > 0.0 ? sigma : -1.0; }

/* optimum width trades noise against blur */
static int best_width(const double* noise, const double* detail, int n, int* idx) {
    if (!noise || !detail || !idx || n <= 0) return -1;
    double best = 1e9; *idx = -1;
    for (int i = 0; i < n; i++) {
        double c = noise[i] + detail[i];
        if (c < best) { best = c; *idx = i; }
    }
    return 0;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("peak", fabs(gauss(0.0, 1.0) - 1.0) < 1e-9);
    check("falloff", gauss(2.0, 1.0) < 0.15);
    check("gauss_bad", gauss(1.0, 0.0) < 0.0);

    check("eff", eff_spp(100, 1.0) < 100.0);
    check("wider_fewer", eff_spp(100, 2.0) < eff_spp(100, 1.0));
    check("eff_bad", eff_spp(0, 1.0) < 0.0);

    check("blur", blur(1.5) == 1.5);
    check("blur_bad", blur(0.0) < 0.0);

    double noise[3] = {3.0, 1.0, 0.2};
    double detail[3] = {0.1, 0.5, 4.0};
    int idx = -1;
    check("best", best_width(noise, detail, 3, &idx) == 0);
    check("best_idx", idx == 1);
    check("best_bad", best_width(NULL, detail, 3, &idx) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
