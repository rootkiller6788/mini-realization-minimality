#include "balance_truncation.h"
#include "model_reduction.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>

/* Demonstration: Compare all reduction methods on random systems */
int main(void) {
    printf("=== Balanced Truncation Demo ===\n\n");
    srand((unsigned)time(NULL));

    int n = 15, m = 1, p = 1;
    LTISystem* sys = bt_random_stable_system(n, m, p);
    printf("Random stable system: n=%d (stable=%s, minimal=%s)\n\n",
           n, lti_is_stable(sys) ? "yes" : "no",
           lti_is_minimal(sys) ? "yes" : "no");

    /* 1. Hankel singular value distribution */
    HankelSVD* hsv = hankel_svd_from_system(sys);
    printf("Hankel Singular Values:\n");
    for (int i = 0; i < n; i++)
        printf("  sigma[%2d] = %.6e\n", i+1, hsv->sigma[i]);

    /* 2. Auto-order selection */
    for (double th = 0.90; th <= 0.999; th += 0.03) {
        int r = bt_auto_order(sys, th);
        printf("\nThreshold %.1f%%: r=%d, bound=%.4e\n",
               th*100, r, glover_error_bound(hsv, r));
    }

    /* 3. Perform reduction and compare */
    int r = bt_auto_order(sys, 0.99);
    BTOptions opts = bt_options_default();
    opts.r = r;
    BalancedTruncation* bt = balanced_truncation(sys, &opts);
    printf("\nReduced to r=%d:\n", r);
    bt_print(bt);

    /* 4. Frequency response snapshot */
    printf("\nFrequency Response (5 points):\n");
    for (int i = 0; i < 5; i++) {
        double w = pow(10.0, -2.0 + i);
        double mo, po, mr, pr;
        lti_frequency_response(sys, w, &mo, &po);
        lti_frequency_response(bt->reduced, w, &mr, &pr);
        printf("  w=%.2e: |G|=%.4e |G_r|=%.4e err=%.4e\n", w, mo, mr, fabs(mo-mr));
    }

    bt_result_free(bt);
    hankel_svd_free(hsv);
    lti_free(sys);
    printf("\nDemo complete.\n");
    return 0;
}
