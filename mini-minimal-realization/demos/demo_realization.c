/**
 * @file demo_realization.c
 * @brief Interactive demo: Explore minimal realization concepts
 *
 * Demonstrates the full pipeline interactively:
 *  - Build arbitrary SISO state-space models
 *  - Check controllability, observability, minimality
 *  - Perform Kalman decomposition
 *  - Reduce to minimal form
 *  - Compute transfer functions
 *  - Ho-Kalman realization from Markov parameters
 *  - Balanced truncation
 */
#include "minimal_realization.h"
#include "balanced_realization.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

static void print_separator(void) { printf("-------------------------------------------\n"); }

int main(void) {
    printf("╔══════════════════════════════════════════╗\n");
    printf("║   Minimal Realization Demo              ║\n");
    printf("╚══════════════════════════════════════════╝\n\n");

    printf("Library version: %s\n\n", mini_minimal_realization_version());

    /* Demo 1: Build a simple system and analyze */
    printf("--- Demo 1: Controllable & Observable 2nd-Order System ---\n");
    ss_model_t sys1 = ss_model_alloc(2, 1, 1);
    matrix_set(&sys1.A, 0, 0, -1); matrix_set(&sys1.A, 0, 1, 2);
    matrix_set(&sys1.A, 1, 0, 0); matrix_set(&sys1.A, 1, 1, -3);
    matrix_set(&sys1.B, 0, 0, 0); matrix_set(&sys1.B, 1, 0, 1);
    matrix_set(&sys1.C, 0, 0, 1); matrix_set(&sys1.C, 0, 1, 0);
    ss_model_print(&sys1);

    printf("Controllable: %s\n", is_controllable(&sys1.A, &sys1.B, 1e-10) ? "✓" : "✗");
    printf("Observable:  %s\n", is_observable(&sys1.A, &sys1.C, 1e-10) ? "✓" : "✗");
    printf("Minimal:     %s\n", is_minimal(&sys1, 1e-10) ? "✓" : "✗");

    /* Poles */
    double er[2], ei[2];
    matrix_t Ac = matrix_copy(&sys1.A);
    matrix_eigenvalues(&Ac, er, ei, 500);
    matrix_free(&Ac);
    printf("Poles: %.4f%+.4fi, %.4f%+.4fi\n\n", er[0], ei[0], er[1], ei[1]);

    /* Demo 2: Transfer function */
    printf("--- Demo 2: Transfer Function ---\n");
    polynomial_t num = polynomial_alloc(sys1.n);
    polynomial_t den = polynomial_alloc(sys1.n);
    ss_to_tf_siso(&sys1, &num, &den);
    printf("G(s) = num(s)/den(s)\n");
    printf("num(s) = "); for (size_t i = 0; i <= num.degree; i++) printf("%+.4gs^%zu ", num.coeff[i], num.degree-i); printf("\n");
    printf("den(s) = "); for (size_t i = 0; i <= den.degree; i++) printf("%+.4gs^%zu ", den.coeff[i], den.degree-i); printf("\n\n");
    polynomial_free(&num); polynomial_free(&den);

    /* Demo 3: Markov parameters */
    printf("--- Demo 3: Markov Parameters ---\n");
    double markov[6];
    markov_parameters(&sys1, 6, markov);
    printf("h0..h5: ");
    for (int i = 0; i < 6; i++) printf("%.6f ", markov[i]);
    printf("\n\n");

    /* Demo 4: Ho-Kalman realization */
    printf("--- Demo 4: Ho-Kalman Realization from Markov Parameters ---\n");
    ss_model_t hk_sys;
    int order = minimal_realization_from_markov(markov, 5, &hk_sys);
    printf("Realized order: %d\n", order);
    printf("Matches original? %s\n",
           realizations_equivalent(&sys1, &hk_sys, 1e-4) ? "✓" : "✗");
    ss_model_free(&hk_sys);

    /* Demo 5: Non-minimal system reduction */
    printf("\n--- Demo 5: Reducing Non-Minimal System ---\n");
    ss_model_t nonmin = ss_model_alloc(3, 1, 1);
    matrix_set(&nonmin.A, 0, 0, -1); matrix_set(&nonmin.A, 0, 1, 2);
    matrix_set(&nonmin.A, 1, 0, 0); matrix_set(&nonmin.A, 1, 1, -3);
    matrix_set(&nonmin.A, 2, 2, -5); /* isolated stable state */
    matrix_set(&nonmin.B, 0, 0, 0); matrix_set(&nonmin.B, 1, 0, 1);
    matrix_set(&nonmin.B, 2, 0, 0); /* not reachable from input */
    matrix_set(&nonmin.C, 0, 0, 1); matrix_set(&nonmin.C, 0, 1, 0);
    matrix_set(&nonmin.C, 0, 2, 0); /* does not observe state 2 */
    printf("Non-minimal system (n=3, but unreachable+unobservable state 3):\n");
    printf("Controllable: %s\n", is_controllable(&nonmin.A, &nonmin.B, 1e-10) ? "✓" : "✗");
    printf("Observable:  %s\n", is_observable(&nonmin.A, &nonmin.C, 1e-10) ? "✓" : "✗");
    printf("Minimal:     %s\n", is_minimal(&nonmin, 1e-10) ? "✓" : "✗");
    printf("Minimal order: %zu\n\n", minimal_order(&nonmin, 1e-10));

    ss_model_t reduced;
    minimal_realization(&nonmin, &reduced);
    printf("Reduced system (n=%zu):\n", reduced.n);
    ss_model_print(&reduced);
    printf("Now minimal? %s\n\n", is_minimal(&reduced, 1e-10) ? "✓" : "✗");

    /* Demo 6: Balanced truncation */
    printf("--- Demo 6: Balanced Truncation ---\n");
    double hsv[2];
    if (hankel_singular_values(&sys1, hsv) == 0) {
        printf("Hankel singular values: σ1=%.6f, σ2=%.6f\n", hsv[0], hsv[1]);
        if (hsv[1] / hsv[0] < 0.1) {
            printf("σ2 << σ1 → good candidate for reduction to order 1\n");
        } else {
            printf("σ2/σ1 = %.4f — both states important for I/O behavior\n", hsv[1]/hsv[0]);
        }
        printf("Glover bound for order-1 reduction: 2*σ2 = %.6f\n\n", 2.0*hsv[1]);
    }

    /* Cleanup */
    ss_model_free(&sys1); ss_model_free(&nonmin); ss_model_free(&reduced);

    printf("=== All Demos Complete ===\n");
    return 0;
}
