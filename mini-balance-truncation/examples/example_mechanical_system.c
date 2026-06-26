#include "balance_truncation.h"
#include "model_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* CD Player Mechanical System Model Reduction
 * Benchmark from SLICOT collection: 2-DOF mass-spring-damper system
 * representing the radial servo mechanism of a CD player.
 * Original order n=6 reduced to r=4 */

int main(void) {
    printf("=== CD Player Mechanical System Reduction ===\n\n");

    LTISystem* sys = bt_benchmark_cd_player();
    printf("Original CD player model: n=%d\n", sys->n);

    /* Check stability and minimality */
    printf("  Stable: %s\n", lti_is_stable(sys) ? "yes" : "no");
    printf("  Minimal: %s\n", lti_is_minimal(sys) ? "yes" : "no");

    /* Hankel singular values */
    HankelSVD* hsv = hankel_svd_from_system(sys);
    printf("\nHankel Singular Values:\n");
    for (int i = 0; i < hsv->n; i++)
        printf("  sigma_%d = %.6e\n", i+1, hsv->sigma[i]);
    printf("  Hankel norm = %.6e\n", hsv->hankel_norm);

    /* Try multiple reduction methods */
    printf("\nMethod Comparison:\n");
    ReductionMethod methods[] = {
        MR_BALANCED_TRUNCATION,
        MR_SINGULAR_PERTURBATION,
        MR_MODAL_TRUNCATION
    };
    int nm = 3;
    int r = 4;
    MethodComparison* mc = model_compare_methods(sys, methods, nm, r);
    printf("  %-25s %-15s %-10s\n", "Method", "Hinf Bound", "Stable");
    for (int i = 0; i < nm; i++) {
        printf("  %-25s %-15.6e %-10s\n",
               mc->methods[i] == MR_BALANCED_TRUNCATION ? "Balanced Truncation" :
               mc->methods[i] == MR_SINGULAR_PERTURBATION ? "Singular Perturbation" :
               "Modal Truncation",
               mc->results[i]->hinf_error_bound,
               mc->results[i]->stable ? "yes" : "no");
    }

    /* Step response comparison */
    printf("\nStep Response (t=0 to t=1):\n");
    StepResponse* orig_sr = lti_step_response(sys, 1.0, 10);
    StepResponse* red_sr = lti_step_response(mc->results[0]->reduced, 1.0, 10);
    printf("  %-10s %-18s %-18s\n", "t", "y_original", "y_reduced");
    for (int i = 0; i < 5 && i < orig_sr->steps; i++) {
        printf("  %-10.4f %-18.6e %-18.6e\n",
               orig_sr->t[i], orig_sr->y[i], red_sr->y[i]);
    }

    step_response_free(orig_sr);
    step_response_free(red_sr);
    method_comparison_free(mc);
    hankel_svd_free(hsv);
    lti_free(sys);
    printf("\nDone.\n");
    return 0;
}
