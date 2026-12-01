
/* light: pick between area sampling and light sampling by variance. */
#include <stdio.h>
#include <math.h>
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif


/* variance of hitting a small light by BSDF sampling grows as 1/solid_angle */
static double bsdf_var(double solid_angle, int spp) {
    if (solid_angle <= 0.0 || spp <= 0) return -1.0;
    return (4.0 * M_PI / solid_angle) / spp;
}

/* variance of light sampling is flat but has a visibility term */
static double light_var(double visibility, int spp) {
    if (visibility < 0.0 || visibility > 1.0 || spp <= 0) return -1.0;
    if (visibility < 1e-6) return 1e9;
    return 1.0 / (visibility * spp);
}

/* the two estimators are equal at a solid angle that depends on visibility */
static double crossover(double visibility) {
    if (visibility <= 0.0 || visibility > 1.0) return -1.0;
    return 4.0 * M_PI * visibility;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("small_light_noisy", bsdf_var(0.01, 4) > 100.0);
    check("big_light_ok", bsdf_var(3.0, 4) < 2.0);
    check("bsdf_bad", bsdf_var(0.0, 4) < 0.0);

    check("light_flat", fabs(light_var(1.0, 4) - 0.25) < 1e-9);
    check("occluded", light_var(0.0, 4) > 1e8);
    check("light_bad", light_var(2.0, 4) < 0.0);

    double c = crossover(0.5);
    check("cross", c > 0.0);
    check("cross_match", fabs(bsdf_var(c, 4) - light_var(0.5, 4)) < 1.0);
    check("cross_bad", crossover(0.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
