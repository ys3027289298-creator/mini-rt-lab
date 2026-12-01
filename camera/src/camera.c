
/* camera: thin lens and depth of field. */
#include <stdio.h>
#include <math.h>

/* circle of confusion diameter for a point at distance d */
static double coc(double aperture, double focal, double focus, double d) {
    if (aperture <= 0.0 || focal <= 0.0 || focus <= 0.0 || d <= 0.0) return -1.0;
    return aperture * focal * (d - focus) / (d * focus);
}

/* sharp from near to far, given an acceptable coc */
static int dof(double aperture, double focal, double focus, double max_coc,
               double* near_d, double* far_d) {
    if (!near_d || !far_d || max_coc <= 0.0) return -1;
    double k = aperture * focal / max_coc;
    double h = focal * focal / (aperture * max_coc) + focal;   /* hyperfocal */
    *near_d = h * focus / (h + focus - focal);
    *far_d  = (focus < h) ? h * focus / (h - focus + focal) : 1e9;
    (void)k;
    return 0;
}

/* rays through the aperture must stay inside the pixel footprint */
static int samples_for(double aperture, double max_coc) {
    if (aperture <= 0.0 || max_coc <= 0.0) return -1;
    int n = (int)(aperture / max_coc);
    return n < 1 ? 1 : n;
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("at_focus", fabs(coc(2.0, 50.0, 10.0, 10.0)) < 1e-9);
    check("near_blur", coc(2.0, 50.0, 10.0, 5.0) < 0.0);
    check("far_blur", coc(2.0, 50.0, 10.0, 20.0) > 0.0);
    check("coc_bad", coc(0.0, 50.0, 10.0, 10.0) < 0.0);

    double nr = 0.0, fr = 0.0;
    check("dof", dof(2.0, 50.0, 1000.0, 0.03, &nr, &fr) == 0);
    check("near_lt_focus", nr < 1000.0);
    check("far_gt_focus", fr > 1000.0 || fr > 1e8);
    check("dof_bad", dof(2.0, 50.0, 1000.0, 0.0, &nr, &fr) == -1);

    check("spp", samples_for(10.0, 1.0) == 10);
    check("spp_min", samples_for(0.5, 1.0) == 1);
    check("spp_bad", samples_for(0.0, 1.0) == -1);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
