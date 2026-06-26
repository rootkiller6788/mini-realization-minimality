#include "../include/krylov_core.h"
#include "../include/krylov_arnoldi.h"
#include "../include/krylov_moment_matching.h"
#include <stdio.h>
#include <stdlib.h>
#include <math.h>

/* Example 1: Model Order Reduction via Krylov Moment Matching
 *
 * Demonstrates reducing a 10th-order system to 3rd-order
 * while preserving the first 3 moments at DC.
 */

int main(void)
{
    printf("Example 1: Model Order Reduction via Moment Matching\n");
    printf("====================================================\n\n");

    /* Build a 10-state system with diverse eigenvalues */
    size_t n = 10;
    ksp_realization_t sys;
    sys.n = n; sys.m = 1; sys.p = 1;
    sys.A = ksp_matrix_alloc(n, n);
    sys.B = ksp_matrix_alloc(n, 1);
    sys.C = ksp_matrix_alloc(1, n);

    /* Create a system with eigenvalues at -1, -2, ..., -10 */
    for (size_t j = 0; j < n; j++) {
        sys.A.data[j + j * n] = -(double)(j + 1);
        if (j + 1 < n) sys.A.data[(j + 1) + j * n] = 0.5;
    }
    sys.B.data[0] = 1.0;
    sys.C.data[0] = 1.0;

    printf("Original system: %zu states\n", n);
    printf("Original eigenvalues: ");
    for (size_t j = 0; j < n && j < 5; j++)
        printf("%.1f ", sys.A.data[j + j * n]);
    printf("...\n\n");

    /* Build moment-matching subspace at sigma = 0 */
    size_t r = 3;
    ksp_matrix_t V;
    int ret = ksp_build_moment_subspace(&sys, 0.0, r, &V);
    if (ret != 0) {
        printf("Error building subspace: %d\n", ret);
        ksp_realization_free(&sys);
        return 1;
    }

    /* Compute reduced-order model */
    ksp_rom_t rom;
    ret = ksp_one_sided_reduction(&sys, &V, &rom);
    if (ret != 0) {
        printf("Error computing ROM: %d\n", ret);
        ksp_matrix_free(&V);
        ksp_realization_free(&sys);
        return 1;
    }

    printf("Reduced system: %zu states (reduction: %.0f%%)\n",
           rom.r, 100.0 * (1.0 - (double)rom.r / n));

    /* Verify moment matching */
    double moment_err;
    ksp_verify_moment_matching(&sys, &rom, 0.0, r, &moment_err);
    printf("Moment matching error (first %zu moments): %e\n", r, moment_err);

    /* Compare frequency responses */
    printf("\nFrequency response comparison:\n");
    printf("  Freq (rad/s)   |H(jw)|       |H_r(jw)|      Error\n");
    printf("  -----------   --------      ---------      -----\n");
    double test_freqs[] = {0.1, 0.5, 1.0, 2.0, 5.0, 10.0};
    for (int i = 0; i < 6; i++) {
        double w = test_freqs[i];
        double H_orig = ksp_transfer_function_eval(&sys, 0.0, w);
        ksp_realization_t rom_sys;
        rom_sys.A = rom.Ar; rom_sys.B = rom.Br; rom_sys.C = rom.Cr;
        rom_sys.n = rom.r; rom_sys.m = rom.m; rom_sys.p = rom.p;
        double H_red = ksp_transfer_function_eval(&rom_sys, 0.0, w);
        printf("  %10.1f   %10.6f   %10.6f   %10.2e\n",
               w, H_orig, H_red, fabs(H_orig - H_red));
    }

    /* Print reduced system matrices */
    printf("\nReduced A matrix (%zux%zu):\n", rom.r, rom.r);
    for (size_t i = 0; i < rom.r; i++) {
        printf("  ");
        for (size_t j = 0; j < rom.r; j++)
            printf("%8.4f ", rom.Ar.data[i + j * rom.r]);
        printf("\n");
    }

    ksp_matrix_free(&V);
    ksp_rom_free(&rom);
    ksp_realization_free(&sys);
    return 0;
}
