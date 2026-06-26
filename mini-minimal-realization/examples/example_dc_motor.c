/**
 * @file example_dc_motor.c
 * @brief End-to-end example: Minimal realization of a DC motor
 *
 * Demonstrates:
 *  1. Building a state-space model for a DC motor
 *  2. Computing Markov parameters from the model
 *  3. Using the Ho-Kalman algorithm to re-realize from Markov parameters
 *  4. Comparing original and realized systems
 *
 * DC motor model:
 *   State: x = [angular velocity ?; armature current i]
 *   Input: u = armature voltage V_a
 *   Output: y = angular velocity ?
 *
 * Parameters (typical small DC motor, e.g., maxon):
 *   J = 0.01 kg?m?  (moment of inertia)
 *   b = 0.001 N?m?s (viscous friction)
 *   K = 0.02 N?m/A  (torque constant = back-EMF constant)
 *   R = 1.0 ?       (armature resistance)
 *   L = 0.5 H       (armature inductance)
 *
 *   d?/dt = -(b/J)? + (K/J)i
 *   di/dt = -(K/L)? - (R/L)i + (1/L)V_a
 *   y = ?
 *
 * Reference: Ogata, "Modern Control Engineering" (2010), Ch. 3
 */
#include "minimal_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== DC Motor Minimal Realization ===\n\n");

    double J = 0.01, b = 0.001, K = 0.02, R = 1.0, L = 0.5;

    ss_model_t motor = ss_model_alloc(2, 1, 1);
    matrix_set(&motor.A, 0, 0, -b/J);  matrix_set(&motor.A, 0, 1, K/J);
    matrix_set(&motor.A, 1, 0, -K/L);  matrix_set(&motor.A, 1, 1, -R/L);
    matrix_set(&motor.B, 0, 0, 0.0);   matrix_set(&motor.B, 1, 0, 1.0/L);
    matrix_set(&motor.C, 0, 0, 1.0);   matrix_set(&motor.C, 0, 1, 0.0);
    matrix_set(&motor.D, 0, 0, 0.0);

    printf("DC Motor (K=%.2f, R=%.1f, L=%.1f, J=%.2f, b=%.3f):\n", K, R, L, J, b);
    ss_model_print(&motor);

    /* Eigenvalues (poles) */
    double er[2], ei[2];
    matrix_t A_copy = matrix_copy(&motor.A);
    matrix_eigenvalues(&A_copy, er, ei, 500);
    matrix_free(&A_copy);
    printf("\nPoles: %.4f%+.4fi, %.4f%+.4fi\n", er[0], ei[0], er[1], ei[1]);
    printf("(Note: stable system, poles in LHP)\n");

    /* Check minimality */
    printf("\nIs minimal? %s\n",
           is_minimal(&motor, 1e-10) ? "YES" : "NO");

    /* DC gain */
    printf("\nDC gain (steady-state ?/V_a):\n");
    /* G(0) = -C A^{-1} B */
    matrix_t A_inv = matrix_alloc(2, 2);
    matrix_t Ac = matrix_copy(&motor.A);
    if (matrix_invert(&Ac, &A_inv) == 0) {
        matrix_t tmp1 = matrix_alloc(2, 1);
        matrix_mul(&A_inv, &motor.B, &tmp1);
        matrix_t tmp2 = matrix_alloc(1, 1);
        matrix_mul(&motor.C, &tmp1, &tmp2);
        printf("  K/(bR + K^2) = %.6f rad/s/V\n", -matrix_get(&tmp2, 0, 0));
        printf("  (Theoretical: K/(bR+K^2) = %.6f)\n", K / (b*R + K*K));
        matrix_free(&tmp1); matrix_free(&tmp2);
    }
    matrix_free(&A_inv); matrix_free(&Ac);

    /* Generate Markov parameters for Ho-Kalman */
    printf("\nRe-realizing from Markov parameters via Ho-Kalman...\n");
    double markov[10];
    markov_parameters(&motor, 10, markov);
    printf("First 5 Markov parameters (h0..h4): ");
    for (int i = 0; i < 5; i++) printf("%.6f ", markov[i]);
    printf("\n");

    ss_model_t realized;
    int order = minimal_realization_from_markov(markov, 5, &realized);
    printf("Realized order: %d\n", order);

    /* Compare original and realized */
    printf("\nComparing original vs realized (first 10 Markov parameters):\n");
    double markov_orig[10], markov_real[10];
    markov_parameters(&motor, 10, markov_orig);
    markov_parameters(&realized, 10, markov_real);
    double max_err = 0.0;
    for (int i = 0; i < 10; i++) {
        double err = fabs(markov_orig[i] - markov_real[i]);
        if (err > max_err) max_err = err;
        printf("  h%d: orig=%.6f  real=%.6f  err=%.2e\n",
               i, markov_orig[i], markov_real[i], err);
    }
    printf("Max Markov error: %.2e\n", max_err);

    /* Are they equivalent? */
    printf("Systems equivalent? %s\n",
           realizations_equivalent(&motor, &realized, 1e-4) ? "YES" : "NO");

    ss_model_free(&motor); ss_model_free(&realized);
    printf("\n=== Done ===\n");
    return 0;
}
