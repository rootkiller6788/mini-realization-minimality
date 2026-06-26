/*
 * example_mimo_model_reduction.c — MIMO Tangential Interpolation Demo
 *
 * Demonstrates:
 *   1. Building a MIMO state-space model (2-input, 2-output)
 *   2. Selecting dominant tangential directions from transfer matrix SVD
 *   3. Performing tangential interpolatory reduction
 *   4. Verifying tangential interpolation conditions
 *
 * The example uses a simplified 4th-order MIMO mechanical system
 * (2-DOF mass-spring-damper with force inputs and displacement outputs),
 * a canonical problem in control system design and structural dynamics (L6).
 */

#include "interpolatory_reduction.h"
#include "tangential_interpolation.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("║  MIMO Tangential Interpolation Demo                 ║\n");
    printf("║  4th-Order 2-DOF System → 2nd-Order                 ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    /* ── Build 2-DOF mechanical system ──────────────────────────
       Two masses m₁=m₂=1 connected by springs k₁=k₂=k₃=1,
       with damping c₁=c₂=c₃=0.1.

       State: x = [pos₁, pos₂, vel₁, vel₂]ᵀ
       Input: u = [force₁, force₂]ᵀ
       Output: y = [pos₁, pos₂]ᵀ

       A = [  0     0     1     0  ]
           [  0     0     0     1  ]
           [ -2     1   -0.2   0.1 ]
           [  1    -2    0.1  -0.2 ]
       B = [0 0; 0 0; 1 0; 0 1]ᵀ (in col-major)
       C = [1 0 0 0; 0 1 0 0]
       D = zeros(2,2)
    */
    int n = 4, m = 2, p = 2;
    StateSpace sys = ss_alloc(n, m, p);

    matrix_set_zero(&sys.A);
    /* Velocity = position derivatives */
    sys.A.data[2 + 0 * n] = 1.0;  /* row 2, col 0 */
    sys.A.data[3 + 1 * n] = 1.0;  /* row 3, col 1 */
    /* Acceleration = forces / mass (stiffness and damping coupling) */
    sys.A.data[0 + 2 * n] = -2.0;  sys.A.data[0 + 3 * n] = 1.0;
    sys.A.data[1 + 2 * n] = 1.0;   sys.A.data[1 + 3 * n] = -2.0;
    sys.A.data[2 + 2 * n] = -0.2;  sys.A.data[2 + 3 * n] = 0.1;
    sys.A.data[3 + 2 * n] = 0.1;   sys.A.data[3 + 3 * n] = -0.2;

    /* B: forces applied to each mass */
    sys.B.data[2 + 0 * n] = 1.0;  /* force1 → vel1 */
    sys.B.data[3 + 1 * n] = 1.0;  /* force2 → vel2 */

    /* C: positions as output */
    sys.C.data[0 + 0 * p] = 1.0;  /* pos1 */
    sys.C.data[1 + 1 * p] = 1.0;  /* pos2 */

    /* D: no direct feedthrough */
    sys.D.data[0] = 0.0; sys.D.data[2] = 0.0;
    sys.D.data[1] = 0.0; sys.D.data[3] = 0.0;

    printf("Original MIMO system: n=%d, m=%d, p=%d\n", n, m, p);
    printf("2-DOF mass-spring-damper system\n\n");

    /* ── Evaluate transfer matrix at DC ───────────────────────── */
    complex_t H_dc[4];
    transfer_function_evaluate_mimo(&sys, CMPLX(0.0, 0.0), H_dc);
    printf("DC gain H(0) =\n");
    printf("  [ %8.4f  %8.4f ]\n", creal(H_dc[0]), creal(H_dc[2]));
    printf("  [ %8.4f  %8.4f ]\n\n", creal(H_dc[1]), creal(H_dc[3]));

    /* ── Select tangential directions ─────────────────────────── */
    int r = 2;
    complex_t shifts[2] = {CMPLX(0.5, 0.0), CMPLX(3.0, 0.0)};

    TangentialData td = tangential_data_alloc(r, m, p);
    printf("Selecting dominant tangential directions at σ={0.5, 3.0}...\n");
    select_dominant_directions(&sys, shifts, r, &td);

    printf("Right tangent directions (r̂₁, r̂₂):\n");
    for (int j = 0; j < r; j++) {
        printf("  σ=%.1f: [%6.3f, %6.3f]ᵀ\n",
               creal(shifts[j]),
               creal(td.r_hat[0 + j*m]), creal(td.r_hat[1 + j*m]));
    }
    printf("Left tangent directions (ℓ̂₁, ℓ̂₂):\n");
    for (int j = 0; j < r; j++) {
        printf("  σ=%.1f: [%6.3f, %6.3f]\n",
               creal(shifts[j]),
               creal(td.l_hat[0 + j*p]), creal(td.l_hat[1 + j*p]));
    }

    /* ── Tangential Interpolatory Reduction ───────────────────── */
    ReducedModel model = reduced_model_alloc(r, m, p, n);

    printf("\nPerforming tangential interpolatory reduction...\n");
    int ret = tangential_reduce(&sys, shifts, &td, &model);
    if (ret != 0) {
        printf("Tangential reduction failed!\n");
        goto cleanup;
    }

    printf("Reduced model: r=%d\n", model.r);

    /* ── Verify tangential interpolation ──────────────────────── */
    real_t tang_err = tangential_error_check(&sys, &model, shifts, &td);
    printf("Tangential interpolation error: %.2e\n", tang_err);

    /* ── Compare full transfer matrices ───────────────────────── */
    printf("\n┌─────────────────────────────────────────────────┐\n");
    printf("│  Transfer Matrix Comparison at σ=1.0            │\n");
    printf("├─────────────────┬───────────────────────────────┤\n");
    printf("│  H(1.0) orig    │  Ĥ(1.0) reduced               │\n");
    printf("├─────────────────┼───────────────────────────────┤\n");

    complex_t H_orig[4], H_red[4];
    transfer_function_evaluate_mimo(&sys, CMPLX(1.0, 0.0), H_orig);

    StateSpace sr;
    sr.n = r; sr.m = m; sr.p = p;
    sr.A = model.Ar; sr.B = model.Br; sr.C = model.Cr; sr.D = model.Dr;
    transfer_function_evaluate_mimo(&sr, CMPLX(1.0, 0.0), H_red);

    printf("│ [%7.4f %7.4f] │ [%7.4f %7.4f]             │\n",
           creal(H_orig[0]), creal(H_orig[2]),
           creal(H_red[0]),  creal(H_red[2]));
    printf("│ [%7.4f %7.4f] │ [%7.4f %7.4f]             │\n",
           creal(H_orig[1]), creal(H_orig[3]),
           creal(H_red[1]),  creal(H_red[3]));
    printf("└─────────────────┴───────────────────────────────┘\n");

    printf("\n✓ MIMO tangential interpolation demo complete.\n");

cleanup:
    reduced_model_free(&model);
    tangential_data_free(&td);
    ss_free(&sys);
    return (ret == 0) ? 0 : 1;
}
