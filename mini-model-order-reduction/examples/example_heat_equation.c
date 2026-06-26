/**
 * @file example_heat_equation.c
 * @brief L6 Canonical Problem: 1D Heat Equation Model Reduction
 *
 * Demonstrates balanced truncation on a finite-difference discretization
 * of the 1D heat equation with Dirichlet boundary conditions:
 *   du/dt = alpha * d^2u/dx^2 + b(x) * f(t),  u(0) = u(L) = 0
 *
 * The spatial discretization yields a stable LTI system.
 * We apply balanced truncation to reduce the model order while
 * preserving the dominant thermal dynamics.
 */

#include "../include/mor_core.h"
#include "../include/mor_balanced.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

int main(void) {
    printf("=== 1D Heat Equation Model Reduction ===\n\n");

    /* Parameters */
    double alpha = 0.01;  /* Thermal diffusivity */
    double L = 1.0;      /* Rod length */
    int N = 8;           /* Spatial discretization points -> order n = N-1 = 7 */
    int n = N - 1;
    double dx = L / N;

    /* Build system matrices */
    LTISystem *sys = mor_system_alloc(n, 1, 1);
    if (!sys) { printf("Allocation failed\n"); return 1; }

    /* A = alpha/dx^2 * tridiag(1, -2, 1) */
    double coeff = alpha / (dx * dx);
    for (int i = 0; i < n; i++) {
        sys->A[i * n + i] = -2.0 * coeff;
        if (i > 0) sys->A[i * n + i - 1] = coeff;
        if (i < n - 1) sys->A[i * n + i + 1] = coeff;
    }

    /* B: input applied at center */
    sys->B[n/2] = 1.0;

    /* C: measure temperature at midpoint */
    sys->C[n/2] = 1.0;

    printf("Original system order: n = %d\n", n);
    printf("System stable: %s\n", mor_is_stable(sys) ? "yes" : "no");

    /* Compute Hankel singular values */
    ControllabilityGramian cg; cg.n = n;
    cg.P = (double *)calloc((size_t)n * n, sizeof(double));
    ObservabilityGramian og; og.n = n;
    og.Q = (double *)calloc((size_t)n * n, sizeof(double));
    if (!cg.P || !og.Q) { printf("Gramian alloc failed\n"); return 1; }

    if (mor_gramian_controllability(sys, &cg) != 0 ||
        mor_gramian_observability(sys, &og) != 0) {
        printf("Gramian computation failed\n"); return 1;
    }

    HankelSingularValues *hsv = mor_hsv_alloc(n);
    mor_hankel_singular_values(cg.P, og.Q, n, hsv);

    printf("\nHankel Singular Values:\n");
    for (int i = 0; i < n; i++)
        printf("  sigma_%d = %.6e  (energy fraction: %.4f)\n",
               i+1, hsv->sigma[i],
               hsv->cum_energy[i] / hsv->energy_sum);

    /* Select reduced order: keep 99% energy */
    int r = mor_hsv_select_order(hsv, HSV_CRITERION_ENERGY, 0.99);
    printf("\nRecommended reduced order (99%% energy): r = %d\n", r);

    /* Perform balanced truncation */
    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    if (mor_balance(sys, &bal) != 0) {
        printf("Balancing failed\n"); return 1;
    }

    ReductionResult *res = mor_reduction_result_alloc(n, r);
    mor_balanced_truncation(&bal, r, res);

    printf("\nReduction Results:\n");
    printf("  Method: %s\n", mor_method_name(res->method));
    printf("  Original order: %d\n", res->original_order);
    printf("  Reduced order:  %d\n", res->reduced_order);
    printf("  H-inf error bound: %.6e\n", res->hinf_error_bound);
    printf("  Energy retention:  %.4f\n", res->energy_retention);
    printf("  Stability preserved: %s\n",
           res->stability_preserved ? "yes" : "no");

    /* Compare frequency responses at DC */
    double G_orig_re, G_orig_im, G_red_re, G_red_im;
    mor_transfer_eval(sys, 0.0, 0.0, &G_orig_re, &G_orig_im);
    mor_transfer_eval(res->reduced_system, 0.0, 0.0, &G_red_re, &G_red_im);

    printf("\nDC Gain Comparison:\n");
    printf("  Original: G(0) = %.6f\n", G_orig_re);
    printf("  Reduced:  Gr(0) = %.6f\n", G_red_re);
    printf("  Relative error: %.4e\n",
           fabs(G_orig_re - G_red_re) / (fabs(G_orig_re) + 1e-12));

    /* Compute H2 error norm */
    double h2_err = mor_h2_error_bound(hsv, r);
    printf("  H2 error bound: %.6e\n", h2_err);

    /* Cleanup */
    mor_reduction_result_free(res);
    mor_balanced_free(&bal);
    free(cg.P); free(og.Q);
    mor_hsv_free(hsv);
    mor_system_free(sys);

    printf("\n=== Example Complete ===\n");
    return 0;
}
