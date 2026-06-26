#include "balance_truncation.h"
#include "error_bound.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Building Model Reduction Example
 * N-story building vibration model (Los Angeles hospital benchmark).
 * Each floor modeled as mass-spring-damper element.
 * Earthquake input at base, displacement output at top floor.
 * Original order n=20 (10 floors) reduced to r=6 */

int main(void) {
    printf("=== Building Vibration Model Reduction ===\n\n");

    int n_floors = 10;
    LTISystem* sys = bt_benchmark_building(n_floors);
    printf("Original building model: n=%d (%d floors x 2 states/floor)\n",
           sys->n, n_floors);
    printf("  Stable: %s\n", lti_is_stable(sys) ? "yes" : "no");

    /* Compute Hankel singular values and energy distribution */
    HankelSVD* hsv = hankel_svd_from_system(sys);
    printf("\nHankel Singular Value Energy Distribution:\n");
    printf("  %-6s %-18s %-18s %-18s\n", "r", "sigma_r", "Cum. Energy", "Error Bound");
    double cum = 0.0;
    for (int i = 0; i < 10; i++) {
        cum += hsv->sigma[i];
        double energy = cum / hsv->sum_hsv;
        double bound = glover_error_bound(hsv, i+1);
        printf("  %-6d %-18.6e %-18.4f %-18.6e\n",
               i+1, hsv->sigma[i], energy, bound);
    }

    /* Auto-determine reduced order for 99% energy retention */
    int r = bt_auto_order(sys, 0.99);
    printf("\nAuto-determined reduced order: r=%d (99%% energy)\n", r);

    /* Perform balanced truncation */
    BTOptions opts = bt_options_default();
    opts.r = r;
    BalancedTruncation* bt = balanced_truncation(sys, &opts);
    printf("BT result: n=%d -> r=%d\n", bt->n, bt->r);
    printf("  Glover bound: %.6e\n", bt->error_bound);
    printf("  Energy retained: %.4f%%\n", bt->energy_retained * 100.0);

    /* Error bound analysis */
    ErrorBoundReport* ebr = error_bound_compute(hsv, r);
    printf("\nError Analysis:\n");
    printf("  Upper bound (Glover):  %.6e\n", ebr->glover_upper_bound);
    printf("  Lower bound:           %.6e\n", ebr->glover_lower_bound);
    printf("  H2 error bound:        %.6e\n", ebr->h2_error_bound);
    printf("  Relative Hinf bound:   %.6f%%\n", ebr->relative_hinf_bound * 100.0);

    /* Cumulative error bounds for increasing r */
    printf("\nCumulative error bounds (increasing r):\n");
    for (int k = 0; k < ebr->n_cumulative && k < 8; k++) {
        printf("  r=%d: %.6e\n", r + k + 1, ebr->cumulative_upper_bound[k]);
    }

    error_bound_report_free(ebr);
    bt_result_free(bt);
    hankel_svd_free(hsv);
    lti_free(sys);
    printf("\nDone.\n");
    return 0;
}
