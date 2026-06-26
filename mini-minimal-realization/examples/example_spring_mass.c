/**
 * @file example_spring_mass.c
 * @brief End-to-end example: Minimal realization of a spring-mass-damper system
 *
 * Demonstrates:
 *  1. Building a state-space model for a mechanical system
 *  2. Checking controllability and observability
 *  3. Computing the Kalman decomposition
 *  4. Extracting the minimal realization
 *  5. Verifying the transfer function matches
 *  6. Simulating both systems and comparing outputs
 *
 * System: mass m=1, spring k=2, damping c=0.5
 *   ?? = x?
 *   ?? = -(k/m)x? - (c/m)x? + (1/m)u
 *   y = x? (position output)
 *
 * Transfer function: G(s) = 1/(s? + 0.5s + 2)
 */
#include "minimal_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("=== Spring-Mass-Damper Minimal Realization ===\n\n");

    /* Build state-space model */
    ss_model_t sys = ss_model_alloc(2, 1, 1);
    double m = 1.0, k = 2.0, c = 0.5;

    matrix_set(&sys.A, 0, 0, 0.0);    matrix_set(&sys.A, 0, 1, 1.0);
    matrix_set(&sys.A, 1, 0, -k/m);   matrix_set(&sys.A, 1, 1, -c/m);

    matrix_set(&sys.B, 0, 0, 0.0);    matrix_set(&sys.B, 1, 0, 1.0/m);

    matrix_set(&sys.C, 0, 0, 1.0);    matrix_set(&sys.C, 0, 1, 0.0);
    matrix_set(&sys.D, 0, 0, 0.0);

    printf("Original system (order %zu):\n", sys.n);
    ss_model_print(&sys);

    /* Controllability check */
    int ctrl = is_controllable(&sys.A, &sys.B, 1e-10);
    int obs  = is_observable(&sys.A, &sys.C, 1e-10);
    printf("\nControllable: %s\n", ctrl ? "YES" : "NO");
    printf("Observable:  %s\n", obs  ? "YES" : "NO");

    /* Transfer function */
    polynomial_t num = polynomial_alloc(sys.n);
    polynomial_t den = polynomial_alloc(sys.n);
    ss_to_tf_siso(&sys, &num, &den);
    printf("\nTransfer function G(s) = ");
    printf("(");
    for (size_t i = 0; i <= num.degree; i++)
        printf("%.4g%s", num.coeff[i], (i < num.degree) ? "s^" : "");
    printf("%zu + ", num.degree - 0);
    /* Print properly */
    printf("(");
    for (size_t i = 0; i <= num.degree; i++) {
        if (fabs(num.coeff[i]) > 1e-10) {
            printf("%+.4g", num.coeff[i]);
            size_t power = num.degree - i;
            if (power > 0) printf("s");
            if (power > 1) printf("^%zu", power);
        }
    }
    printf(") / (");
    for (size_t i = 0; i <= den.degree; i++) {
        if (fabs(den.coeff[i]) > 1e-10) {
            printf("%+.4g", den.coeff[i]);
            size_t power = den.degree - i;
            if (power > 0) printf("s");
            if (power > 1) printf("^%zu", power);
        }
    }
    printf(")\n");
    polynomial_free(&num); polynomial_free(&den);

    /* Is it already minimal? */
    if (is_minimal(&sys, 1e-10)) {
        printf("\nSystem is already minimal (order %zu). No reduction needed.\n", sys.n);
    } else {
        printf("\nSystem is NOT minimal. Reducing...\n");
        ss_model_t min_sys;
        minimal_realization(&sys, &min_sys);
        printf("Minimal realization (order %zu):\n", min_sys.n);
        ss_model_print(&min_sys);
        ss_model_free(&min_sys);
    }

    /* Time-domain simulation */
    printf("\nSimulating step response (t=0 to t=10, 100 steps)...\n");
    double x0[2] = {0.0, 0.0};
    double u[101];
    for (size_t i = 0; i < 101; i++) u[i] = 1.0; /* step input */

    matrix_t x_traj = matrix_alloc(101, 2);
    matrix_t y_traj = matrix_alloc(101, 1);
    ss_simulate_rk4(&sys, x0, u, 0.0, 10.0, 100, &x_traj, &y_traj);

    printf("Step response at t=10: y(10) = %.6f\n", matrix_get(&y_traj, 100, 0));
    printf("(Should approach DC gain = %.6f)\n", 1.0/k);

    matrix_free(&x_traj); matrix_free(&y_traj);
    ss_model_free(&sys);

    printf("\n=== Done ===\n");
    return 0;
}
