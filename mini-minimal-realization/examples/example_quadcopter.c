/**
 * @file example_quadcopter.c
 * @brief End-to-end example: Minimal realization for a quadcopter pitch axis
 *
 * Demonstrates:
 *  1. Building a simplified quadcopter pitch dynamics model
 *  2. Checking controllability/observability
 *  3. Computing similarity transform between two equivalent realizations
 *  4. Using Gilbert's partial fraction realization
 *  5. Verifying minimality
 *
 * Quadcopter pitch axis (2nd-order):
 *   J ?'' = ? (torque input)
 *   State: [?, ?']^T
 *   Input: ?
 *   Output: ? (pitch angle)
 *
 * Then create a non-minimal 3rd-order version with extra dynamics
 * and show reduction.
 *
 * Reference: Bouabdallah et al., "Design and control of an indoor
 *            micro quadrotor" (2004)
 */
#include "minimal_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <complex.h>

int main(void) {
    printf("=== Quadcopter Pitch Axis Minimal Realization ===\n\n");

    double J = 0.01; /* pitch moment of inertia */

    /* Minimal 2nd-order pitch model */
    ss_model_t pitch = ss_model_alloc(2, 1, 1);
    matrix_set(&pitch.A, 0, 0, 0.0); matrix_set(&pitch.A, 0, 1, 1.0);
    matrix_set(&pitch.A, 1, 0, 0.0); matrix_set(&pitch.A, 1, 1, 0.0);
    matrix_set(&pitch.B, 0, 0, 0.0); matrix_set(&pitch.B, 1, 0, 1.0/J);
    matrix_set(&pitch.C, 0, 0, 1.0); matrix_set(&pitch.C, 0, 1, 0.0);
    matrix_set(&pitch.D, 0, 0, 0.0);

    printf("Quadcopter pitch dynamics (J=%.3f kg.m^2):\n", J);
    ss_model_print(&pitch);
    printf("Minimal? %s\n\n", is_minimal(&pitch, 1e-10) ? "YES" : "NO");

    /* Create a non-minimal 4th-order version by adding redundant states */
    printf("Creating non-minimal 4th-order version with redundant states...\n");
    ss_model_t big = ss_model_alloc(4, 1, 1);
    /* Same pitch dynamics in states 0-1, plus isolated stable states 2-3 */
    matrix_set(&big.A, 0, 0, 0.0); matrix_set(&big.A, 0, 1, 1.0);
    matrix_set(&big.A, 1, 0, 0.0); matrix_set(&big.A, 1, 1, 0.0);
    /* Extra stable modes: x3' = -10 x3, x4' = -20 x4 */
    matrix_set(&big.A, 2, 2, -10.0);
    matrix_set(&big.A, 3, 3, -20.0);
    /* B reaches all states */
    matrix_set(&big.B, 1, 0, 1.0/J);
    matrix_set(&big.B, 2, 0, 0.5);
    matrix_set(&big.B, 3, 0, 0.3);
    /* C only observes state 0 */
    matrix_set(&big.C, 0, 0, 1.0);
    printf("4th-order model: n=%zu, minimal? %s\n\n",
           big.n, is_minimal(&big, 1e-10) ? "YES" : "NO");

    /* Reduce to minimal */
    printf("Reducing to minimal via Kalman decomposition...\n");
    ss_model_t reduced;
    if (minimal_reduce(&big, &reduced, 1e-10) == 0) {
        printf("Reduced system (order %zu):\n", reduced.n);
        ss_model_print(&reduced);
        printf("Is reduced system minimal? %s\n",
               is_minimal(&reduced, 1e-10) ? "YES" : "NO");
        printf("Reduced order matches original: %s\n",
               reduced.n == pitch.n ? "YES (perfect!)" : "NO (unexpected)");
        ss_model_free(&reduced);
    }

    /* Compare transfer functions */
    printf("\nTransfer function of original pitch model:\n");
    polynomial_t num, den;
    num = polynomial_alloc(pitch.n);
    den = polynomial_alloc(pitch.n);
    ss_to_tf_siso(&pitch, &num, &den);
    printf("G(s) = ");
    for (size_t i = 0; i <= num.degree; i++) {
        if (i > 0 && num.coeff[i] >= 0) printf("+");
        printf("%.4gs^%zu", num.coeff[i], num.degree - i);
    }
    printf(" / (");
    for (size_t i = 0; i <= den.degree; i++) {
        if (i > 0 && den.coeff[i] >= 0) printf("+");
        printf("%.4gs^%zu", den.coeff[i], den.degree - i);
    }
    printf(")\n");
    polynomial_free(&num); polynomial_free(&den);

    /* Simulate step response of both systems and compare */
    printf("\nSimulating step response (both systems)...\n");
    double x0_p[2] = {0.0, 0.0};
    double x0_b[4] = {0.0, 0.0, 0.0, 0.0};
    double u[101];
    for (size_t i = 0; i < 101; i++) u[i] = 1.0; /* 1 N?m step torque */

    matrix_t xp_traj = matrix_alloc(101, 2);
    matrix_t yp_traj = matrix_alloc(101, 1);
    ss_simulate_rk4(&pitch, x0_p, u, 0.0, 1.0, 100, &xp_traj, &yp_traj);

    matrix_t xb_traj = matrix_alloc(101, 4);
    matrix_t yb_traj = matrix_alloc(101, 1);
    ss_simulate_rk4(&big, x0_b, u, 0.0, 1.0, 100, &xb_traj, &yb_traj);

    double max_diff = 0.0;
    for (size_t i = 0; i <= 100; i++) {
        double diff = fabs(matrix_get(&yp_traj, i, 0) -
                           matrix_get(&yb_traj, i, 0));
        if (diff > max_diff) max_diff = diff;
    }
    printf("Max output difference between 2nd and 4th order: %.2e\n", max_diff);
    printf("(Should be ~0 ? the extra states are unobservable)\n");

    printf("Final pitch angle at t=1s: %.6f rad (minimal), %.6f rad (non-min)\n",
           matrix_get(&yp_traj, 100, 0), matrix_get(&yb_traj, 100, 0));

    matrix_free(&xp_traj); matrix_free(&yp_traj);
    matrix_free(&xb_traj); matrix_free(&yb_traj);
    ss_model_free(&pitch); ss_model_free(&big);

    /* Gilbert realization demo */
    printf("\n--- Gilbert Realization Demo ---\n");
    printf("G(s) = 1/(s+1) + 2/(s+2) = (3s+4)/((s+1)(s+2))\n");
    double complex poles[2] = {-1.0 + 0.0*_Complex_I, -2.0 + 0.0*_Complex_I};
    matrix_t residues[2];
    residues[0] = matrix_alloc(1, 1);
    residues[1] = matrix_alloc(1, 1);
    matrix_set(&residues[0], 0, 0, 1.0);
    matrix_set(&residues[1], 0, 0, 2.0);
    ss_model_t gilbert_sys;
    if (gilbert_realization(poles, residues, 2, &gilbert_sys) == 0) {
        printf("Gilbert realization (order %zu):\n", gilbert_sys.n);
        ss_model_print(&gilbert_sys);
        ss_model_free(&gilbert_sys);
    }
    matrix_free(&residues[0]); matrix_free(&residues[1]);

    printf("\n=== Done ===\n");
    return 0;
}
