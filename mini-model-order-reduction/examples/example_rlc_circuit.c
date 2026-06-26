/**
 * @file example_rlc_circuit.c
 * @brief L6: RLC Ladder Network Model Reduction
 *
 * Demonstrates Krylov subspace reduction (moment matching) on an
 * RLC ladder network, which is a standard benchmark for MOR methods.
 * Compares balanced truncation vs. Arnoldi-based reduction.
 *
 * Application relevance: VLSI interconnect modeling, power grid analysis.
 */

#include "../include/mor_core.h"
#include "../include/mor_balanced.h"
#include "../include/mor_krylov.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

int main(void) {
    printf("=== RLC Ladder Network Model Reduction ===\n\n");

    int N = 10; /* 10-stage ladder -> n = 2*N = 20 states */
    int n = 2 * N;
    double R = 0.1, L_val = 0.01, C_val = 0.001;

    LTISystem *sys = mor_system_alloc(n, 1, 1);
    if (!sys) { printf("Alloc failed\n"); return 1; }

    /* State: [i_1, v_1, i_2, v_2, ..., i_N, v_N]
       Alternating inductor current and capacitor voltage */
    for (int i = 0; i < N; i++) {
        int ii = 2*i;      /* current state index */
        int vi = 2*i + 1;  /* voltage state index */

        /* Inductor: L * di/dt = v_{i-1} - v_i - R*i */
        sys->A[ii*n + ii] = -R / L_val;
        if (i > 0) {
            sys->A[ii*n + vi - 1] = 1.0 / L_val;
            sys->A[ii*n + vi] = -1.0 / L_val;
        } else {
            sys->A[ii*n + vi] = -1.0 / L_val;
        }

        /* Capacitor: C * dv/dt = i_i - i_{i+1} */
        if (vi < n) {
            sys->A[vi*n + ii] = 1.0 / C_val;
            if (i < N - 1 && 2*(i+1) < n)
                sys->A[vi*n + 2*(i+1)] = -1.0 / C_val;
        }
    }

    sys->B[0] = 1.0 / L_val; /* Voltage input at first stage */
    sys->C[n-1] = 1.0;        /* Output: last capacitor voltage */

    printf("Original RLC ladder order: n = %d\n", n);
    printf("System stable: %s\n", mor_is_stable(sys) ? "yes" : "no");

    /* Compare balanced truncation vs Arnoldi reduction */
    int r = 6; /* Reduce to order 6 */

    printf("\n--- Method 1: Balanced Truncation ---\n");
    BalancedRealization bal;
    memset(&bal, 0, sizeof(bal));
    if (mor_balance(sys, &bal) == 0) {
        ReductionResult *res_bt = mor_reduction_result_alloc(n, r);
        mor_balanced_truncation(&bal, r, res_bt);

        printf("  H-inf error bound: %.4e\n", res_bt->hinf_error_bound);
        printf("  Energy retention:  %.4f\n", res_bt->energy_retention);
        printf("  Stable: %s\n", res_bt->stability_preserved ? "yes" : "no");

        double G_bt_re, G_bt_im;
        mor_transfer_eval(res_bt->reduced_system, 0.0, 0.0,
                          &G_bt_re, &G_bt_im);
        printf("  DC gain: %.6f\n", G_bt_re);

        mor_reduction_result_free(res_bt);
    }
    mor_balanced_free(&bal);

    printf("\n--- Method 2: Arnoldi (Krylov) Reduction ---\n");
    ReductionResult *res_arn = mor_reduction_result_alloc(n, r);
    if (mor_arnoldi_reduction(sys, r, res_arn) == 0) {
        printf("  Reduced order: %d\n", res_arn->reduced_order);
        printf("  Stable: %s\n", res_arn->stability_preserved ? "yes" : "no");

        double G_arn_re, G_arn_im;
        mor_transfer_eval(res_arn->reduced_system, 0.0, 0.0,
                          &G_arn_re, &G_arn_im);
        printf("  DC gain: %.6f\n", G_arn_re);

        /* Verify moment matching */
        int matched = mor_verify_moment_matching(sys, res_arn->reduced_system,
                                                  r, 1e-6);
        printf("  Moments matched: %d/%d\n", matched, r);
    }
    mor_reduction_result_free(res_arn);

    /* Frequency response comparison at key points */
    printf("\n--- Frequency Response ---\n");
    double freqs[] = {0.0, 10.0, 100.0, 1000.0};
    for (int fi = 0; fi < 4; fi++) {
        double G_re, G_im;
        mor_transfer_eval(sys, 0.0, freqs[fi], &G_re, &G_im);
        double mag = sqrt(G_re*G_re + G_im*G_im);
        printf("  |G(j%.0f)| = %.6e\n", freqs[fi], mag);
    }

    mor_system_free(sys);
    printf("\n=== Example Complete ===\n");
    return 0;
}
