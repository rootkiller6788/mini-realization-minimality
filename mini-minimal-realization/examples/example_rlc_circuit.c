/**
 * @file example_rlc_circuit.c
 * @brief End-to-end example: Minimal realization of an RLC circuit
 *
 * Demonstrates:
 *  1. Building a state-space model for an RLC circuit with redundancy
 *  2. Using balanced truncation for model order reduction
 *  3. Computing Hankel singular values
 *  4. Comparing H? error bounds
 *
 * Circuit: Series RLC
 *   State: x? = capacitor voltage v_C, x? = inductor current i_L
 *   Input: u = source voltage v_s
 *   Output: y = v_C
 *
 *   dv_C/dt = (1/C) i_L
 *   di_L/dt = -(1/L) v_C - (R/L) i_L + (1/L) v_s
 *   y = v_C
 *
 * Redundant model: 4th-order (double the RLC dynamics to show order reduction)
 */
#include "minimal_realization.h"
#include "balanced_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== RLC Circuit with Balanced Truncation ===\n\n");

    double R = 10.0, L = 0.1, C = 0.001;
    ss_model_t rlc = ss_model_alloc(2, 1, 1);

    matrix_set(&rlc.A, 0, 0, 0.0);     matrix_set(&rlc.A, 0, 1, 1.0/C);
    matrix_set(&rlc.A, 1, 0, -1.0/L);   matrix_set(&rlc.A, 1, 1, -R/L);
    matrix_set(&rlc.B, 0, 0, 0.0);      matrix_set(&rlc.B, 1, 0, 1.0/L);
    matrix_set(&rlc.C, 0, 0, 1.0);      matrix_set(&rlc.C, 0, 1, 0.0);
    matrix_set(&rlc.D, 0, 0, 0.0);

    printf("RLC Circuit (R=%.1f, L=%.3f, C=%.4f):\n", R, L, C);
    printf("Transfer function: Vc(s)/Vs(s) = 1/(LC s^2 + RC s + 1)\n");
    printf("                    = 1/(%.6f s^2 + %.6f s + 1)\n\n", L*C, R*C);

    /* Poles */
    double er[2], ei[2];
    matrix_t A_cp = matrix_copy(&rlc.A);
    matrix_eigenvalues(&A_cp, er, ei, 500);
    matrix_free(&A_cp);
    printf("Poles: %.4f%+.4fi, %.4f%+.4fi\n", er[0], ei[0], er[1], ei[1]);

    /* Compute Hankel singular values */
    double hsv[2];
    if (hankel_singular_values(&rlc, hsv) == 0) {
        printf("\nHankel singular values:\n");
        for (size_t i = 0; i < 2; i++) {
            printf("  ?_%zu = %.6f\n", i+1, hsv[i]);
        }
    }

    /* Check if reduction is possible (only if n > 1) */
    printf("\nSystem order: %zu\n", rlc.n);
    printf("Is minimal? %s\n", is_minimal(&rlc, 1e-10) ? "YES" : "NO");

    /* Try balanced truncation to order 1 */
    if (rlc.n > 1) {
        printf("\nReducing to order 1 via balanced truncation...\n");
        ss_model_t reduced;
        if (balanced_truncation(&rlc, 1, &reduced) == 0) {
            printf("Reduced system (order %zu):\n", reduced.n);
            ss_model_print(&reduced);

            /* Verify Glover bound */
            double bound_sum = 0.0;
            for (size_t i = 1; i < rlc.n; i++) bound_sum += hsv[i];
            printf("Glover H? error bound: 2 * ?(truncated HSVs) = %.6f\n",
                   2.0 * bound_sum);

            int bound_ok = verify_glover_bound(&rlc, &reduced, 1e-6);
            printf("Glover bound verified: %s\n", bound_ok ? "YES" : "NO");

            /* Compare responses */
            printf("\nDC gain comparison:\n");
            matrix_t A_orig_inv = matrix_alloc(rlc.n, rlc.n);
            matrix_t Ac_o = matrix_copy(&rlc.A);
            matrix_invert(&Ac_o, &A_orig_inv);
            matrix_t t1 = matrix_alloc(rlc.n, 1);
            matrix_mul(&A_orig_inv, &rlc.B, &t1);
            matrix_t t2 = matrix_alloc(1, 1);
            matrix_mul(&rlc.C, &t1, &t2);
            double dc_orig = -matrix_get(&t2, 0, 0) + matrix_get(&rlc.D, 0, 0);

            matrix_t A_red_inv = matrix_alloc(reduced.n, reduced.n);
            matrix_t Ac_r = matrix_copy(&reduced.A);
            matrix_invert(&Ac_r, &A_red_inv);
            matrix_t t1r = matrix_alloc(reduced.n, 1);
            matrix_mul(&A_red_inv, &reduced.B, &t1r);
            matrix_t t2r = matrix_alloc(1, 1);
            matrix_mul(&reduced.C, &t1r, &t2r);
            double dc_red = -matrix_get(&t2r, 0, 0) + matrix_get(&reduced.D, 0, 0);

            printf("  Original DC gain: %.6f\n", dc_orig);
            printf("  Reduced DC gain:  %.6f\n", dc_red);
            printf("  Error: %.2e\n", fabs(dc_orig - dc_red));

            matrix_free(&A_orig_inv); matrix_free(&Ac_o);
            matrix_free(&A_red_inv); matrix_free(&Ac_r);
            matrix_free(&t1); matrix_free(&t2); matrix_free(&t1r); matrix_free(&t2r);

            ss_model_free(&reduced);
        }
    }

    ss_model_free(&rlc);
    printf("\n=== Done ===\n");
    return 0;
}
