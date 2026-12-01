
/* mis: balance weights for two sampling strategies. */
#include <stdio.h>

/* power heuristic with exponent 2 */
static double power_heuristic(double pdf_a, double pdf_b) {
    if (pdf_a < 0.0 || pdf_b < 0.0) return -1.0;
    double a = pdf_a * pdf_a, b = pdf_b * pdf_b;
    if (a + b < 1e-12) return 0.0;
    return a / (a + b);
}

/* the two strategies' weights must sum to one */
static int weights_ok(double pdf_a, double pdf_b) {
    double wa = power_heuristic(pdf_a, pdf_b);
    double wb = power_heuristic(pdf_b, pdf_a);
    if (wa < 0.0 || wb < 0.0) return -1;
    return (wa + wb > 0.999999) ? 1 : 0;
}

/* when one pdf dominates the other strategy contributes nothing */
static double effective_one(double pdf_a, double pdf_b) {
    if (pdf_a <= 0.0 && pdf_b <= 0.0) return -1.0;
    return power_heuristic(pdf_a, pdf_b);
}

static int failures = 0;
static void check(const char* n,int ok){printf("%s=%d\n",n,ok?1:0);if(!ok)failures++;}

int main(void) {
    check("equal", fabs(power_heuristic(1.0, 1.0) - 0.5) < 1e-9);
    check("dominant", power_heuristic(10.0, 1.0) > 0.9);
    check("weak", power_heuristic(1.0, 10.0) < 0.1);
    check("zero", power_heuristic(0.0, 0.0) == 0.0);
    check("bad", power_heuristic(-1.0, 1.0) < 0.0);

    check("sum1", weights_ok(3.0, 1.0) == 1);
    check("sum1b", weights_ok(0.5, 0.5) == 1);
    check("sum_bad", weights_ok(-1.0, 1.0) == -1);

    check("eff", effective_one(5.0, 1.0) > 0.9);
    check("eff_bad", effective_one(0.0, 0.0) < 0.0);

    printf("all_ok=%d\n", failures==0);
    return failures==0?0:1;
}
