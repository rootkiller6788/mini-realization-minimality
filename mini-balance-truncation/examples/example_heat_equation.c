#include "balance_truncation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Heat Equation Model Reduction Example
 * 1D heat equation: u_t = u_xx on [0,1] with Dirichlet BC
 * Discretized via finite differences -> LTI system of order n=20
 * Reduced to order r=5 via balanced truncation */

int main(void) {
    printf("=== Heat Equation Model Reduction ===\n\n");

    int n = 20;
    LTISystem* sys = bt_benchmark_heat_equation(n);
    printf("Original system: n=%d, m=%d, p=%d\n", sys->n, sys->m, sys->p);

    /* Compute Hankel singular values */
    HankelSVD* hsv = hankel_svd_from_system(sys);
    printf("\nHankel Singular Values:\n");
    for (int i = 0; i < hsv->n && i < 10; i++)
        printf("  sigma_%d = %.6e\n", i+1, hsv->sigma[i]);
    if (hsv->n > 10) printf("  ... (%d more)\n", hsv->n - 10);

    /* Reduced orders and their error bounds */
    printf("\nGlover Error Bounds for various reduced orders:\n");
    printf("  %-6s %-18s %-18s\n", "r", "Upper Bound", "Relative");
    printf("  %-6s %-18s %-18s\n", "---", "-----------", "--------");
    for (int r = 1; r <= 5; r++) {
        double bound = glover_error_bound(hsv, r);
        double rel = bound / hsv->sigma[0];
        printf("  %-6d %-18.6e %-18.6f\n", r, bound, rel);
    }

    /* Perform balanced truncation to r=5 */
    int r = 5;
    BTOptions opts = bt_options_default();
    opts.r = r;
    BalancedTruncation* bt = balanced_truncation(sys, &opts);
    printf("\nBalanced Truncation (n=%d -> r=%d):\n", n, r);
    printf("  Error bound:    %.6e\n", bt->error_bound);
    printf("  Energy retained: %.2f%%\n", bt->energy_retained * 100.0);

    /* Compare frequency responses */
    printf("\nFrequency Response Comparison:\n");
    printf("  %-12s %-18s %-18s %-18s\n", "omega", "|G_orig|", "|G_red|", "|Error|");
    for (int i = 0; i < 8; i++) {
        double w = pow(10.0, -3.0 + i);
        double mo, po, mr, pr;
        lti_frequency_response(sys, w, &mo, &po);
        lti_frequency_response(bt->reduced, w, &mr, &pr);
        printf("  %-12.4f %-18.6e %-18.6e %-18.6e\n", w, mo, mr, fabs(mo-mr));
    }

    hankel_svd_free(hsv);
    bt_result_free(bt);
    lti_free(sys);
    printf("\nDone.\n");
    return 0;
}
