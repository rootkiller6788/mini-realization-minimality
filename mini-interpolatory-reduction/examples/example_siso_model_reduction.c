/*
 * example_siso_model_reduction.c — SISO Interpolatory Model Reduction Demo
 *
 * Demonstrates:
 *   1. Building a state-space model from an RLC circuit
 *   2. Performing one-sided interpolatory reduction at selected frequencies
 *   3. Comparing original vs. reduced transfer functions
 *   4. Verifying moment matching at interpolation points
 *
 * The example uses a 4th-order bandpass filter reduced to 2nd order.
 * This is a canonical problem in VLSI circuit simulation and
 * structural dynamics (L6).
 */

#include "interpolatory_reduction.h"
#include "moment_matching.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

int main(void) {
    printf("╔══════════════════════════════════════════════════════╗\n");
    printf("║  SISO Interpolatory Model Reduction Demo            ║\n");
    printf("║  4th-Order RLC Bandpass Filter → 2nd-Order          ║\n");
    printf("╚══════════════════════════════════════════════════════╝\n\n");

    /* ── Build 4th-order RLC bandpass filter ────────────────────
       State-space realization of:
         H(s) = s / (s⁴ + 2s³ + 10s² + 2s + 9)

       Using controllable canonical form:
         A = [  0   1   0   0 ]
             [  0   0   1   0 ]
             [  0   0   0   1 ]
             [ -9  -2 -10  -2 ]
         B = [0; 0; 0; 1]
         C = [0  1  0  0]
         D = [0]
    */
    int n = 4;
    StateSpace sys = ss_alloc(n, 1, 1);

    sys.A.data[0 + 0*n] = 0.0;  sys.A.data[0 + 1*n] = 1.0;  sys.A.data[0 + 2*n] = 0.0;  sys.A.data[0 + 3*n] = 0.0;
    sys.A.data[1 + 0*n] = 0.0;  sys.A.data[1 + 1*n] = 0.0;  sys.A.data[1 + 2*n] = 1.0;  sys.A.data[1 + 3*n] = 0.0;
    sys.A.data[2 + 0*n] = 0.0;  sys.A.data[2 + 1*n] = 0.0;  sys.A.data[2 + 2*n] = 0.0;  sys.A.data[2 + 3*n] = 1.0;
    sys.A.data[3 + 0*n] = -9.0; sys.A.data[3 + 1*n] = -2.0; sys.A.data[3 + 2*n] = -10.0; sys.A.data[3 + 3*n] = -2.0;

    sys.B.data[0] = 0.0; sys.B.data[1] = 0.0; sys.B.data[2] = 0.0; sys.B.data[3] = 1.0;
    sys.C.data[0] = 0.0; sys.C.data[1] = 1.0; sys.C.data[2] = 0.0; sys.C.data[3] = 0.0;
    sys.D.data[0] = 0.0;

    printf("Original system: order n=%d\n", sys.n);
    printf("Poles: roots of s⁴+2s³+10s²+2s+9\n");
    printf("  (complex conjugate pairs near ±i and −1±2i)\n\n");

    /* ── Interpolatory reduction at σ₁ = 1, σ₂ = 5 ───────────── */
    int r = 2;
    InterpConfig cfg;
    cfg.n_shifts = r;
    cfg.order = 1;
    cfg.shifts = (complex_t*)malloc((size_t)r * sizeof(complex_t));
    cfg.shifts[0] = CMPLX(1.0, 0.0);  /* low frequency */
    cfg.shifts[1] = CMPLX(5.0, 0.0);  /* mid frequency */

    ReducedModel model = reduced_model_alloc(r, 1, 1, n);

    printf("Performing interpolatory reduction at σ={1, 5}...\n");

    int ret = interpolatory_reduce_siso(&sys, &cfg, &model);
    if (ret != 0) {
        printf("Reduction failed!\n");
        goto cleanup;
    }

    printf("Reduced model: order r=%d\n", model.r);

    /* ── Compare transfer functions at several frequencies ────── */
    printf("\n┌─────────────────────────────────────────────────┐\n");
    printf("│  Frequency Response Comparison                  │\n");
    printf("├────────┬──────────────┬──────────────┬──────────┤\n");
    printf("│   ω    │   H(iω) orig │   Ĥ(iω) red  │  Error   │\n");
    printf("├────────┼──────────────┼──────────────┼──────────┤\n");

    real_t freqs[] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0};
    for (int f = 0; f < 6; f++) {
        complex_t s = CMPLX(0.0, freqs[f]);
        complex_t H_orig, H_red;

        transfer_function_evaluate(&sys, s, &H_orig);

        /* Evaluate reduced model */
        StateSpace sys_red;
        sys_red.n = model.r; sys_red.m = model.m; sys_red.p = model.p;
        sys_red.A = model.Ar; sys_red.B = model.Br;
        sys_red.C = model.Cr; sys_red.D = model.Dr;
        transfer_function_evaluate(&sys_red, s, &H_red);

        real_t err = sqrt(creal(H_orig-H_red)*creal(H_orig-H_red) +
                          cimag(H_orig-H_red)*cimag(H_orig-H_red));
        printf("│ %6.1f │ %10.4f%+10.4fi │ %10.4f%+10.4fi │ %8.2e │\n",
               freqs[f],
               creal(H_orig), cimag(H_orig),
               creal(H_red),  cimag(H_red),
               err);
    }
    printf("└────────┴──────────────┴──────────────┴──────────┘\n");

    /* ── Verify moment matching at interpolation points ───────── */
    printf("\nMoment matching verification at interpolation points:\n");
    for (int i = 0; i < r; i++) {
        complex_t sigma = cfg.shifts[i];
        real_t err = verify_moment_matching(&sys, &model, sigma, 1);
        printf("  σ=%s%.1f:  |H(σ) − Ĥ(σ)| = %.2e\n",
               (creal(sigma) >= 0 ? "+" : ""), creal(sigma), err);
    }

    printf("\n✓ Interpolatory reduction successful.\n");

cleanup:
    free(cfg.shifts);
    reduced_model_free(&model);
    ss_free(&sys);
    return (ret == 0) ? 0 : 1;
}
