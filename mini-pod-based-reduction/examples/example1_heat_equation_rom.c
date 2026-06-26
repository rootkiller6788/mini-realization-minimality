#include "pod_core.h"
#include "pod_snapshot.h"
#include "pod_rom.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Example 1: 1D Heat Equation ROM via POD
 *
 * Full model:  ∂u/∂t = α ∂²u/∂x²,  u(0,t)=u(L,t)=0
 * Discretized with central finite differences on n points.
 * We collect snapshots under two initial conditions and build a POD ROM.
 *
 * Demonstrates: snapshot collection, POD decomposition, ROM construction,
 *               ROM simulation vs full-order, projection error.
 * ============================================================================ */

static void heat_rhs(double t, const double* x, double* dx, int n) {
    (void)t;
    double alpha = 0.1;  /* Thermal diffusivity */
    double h = 1.0 / (n + 1);
    double inv_h2 = 1.0 / (h * h);
    dx[0] = alpha * inv_h2 * (-2.0 * x[0] + x[1]);
    for (int i = 1; i < n - 1; i++)
        dx[i] = alpha * inv_h2 * (x[i-1] - 2.0 * x[i] + x[i+1]);
    dx[n-1] = alpha * inv_h2 * (x[n-2] - 2.0 * x[n-1]);
}

int main(void) {
    printf("==========================================\n");
    printf("  POD-ROM: 1D Heat Equation\n");
    printf("==========================================\n\n");

    int n = 50;  /* Spatial discretization points */
    double t0 = 0.0, tf = 2.0;
    int num_snaps = 80;

    /* --- Step 1: Collect snapshots from two initial conditions --- */
    SnapshotMatrix* sm = pod_snapshot_matrix_create(n, 200);

    printf("Collecting snapshots from IC1: Gaussian pulse...\n");
    double x0_1[128];
    if ((size_t)n > sizeof(x0_1)/sizeof(x0_1[0])) return 1;
    for (int i = 0; i < n; i++) {
        double xi = (i + 1) / (double)(n + 1);
        x0_1[i] = exp(-100.0 * (xi - 0.3) * (xi - 0.3));
    }
    pod_collect_uniform(sm, heat_rhs, x0_1, n, t0, tf, num_snaps,
                        POD_INTEG_RK4);

    printf("Collecting snapshots from IC2: Sinusoidal...\n");
    double x0_2[128];
    for (int i = 0; i < n; i++) {
        double xi = (i + 1) / (double)(n + 1);
        x0_2[i] = sin(2.0 * 3.1415926535 * xi);
    }
    pod_collect_uniform(sm, heat_rhs, x0_2, n, t0, tf, num_snaps,
                        POD_INTEG_RK4);

    printf("Total snapshots collected: %d\n", sm->m);

    /* --- Step 2: Compute POD --- */
    pod_snapshot_normalize(sm, POD_NORM_MEAN_CENTER);
    PODOption opt = pod_option_default();
    opt.energy_threshold = 0.9999;
    opt.verbose = false;

    PODDecomposition* pd = pod_compute(sm, &opt);
    printf("\nPOD complete:\n");
    printf("  Method: %s\n", pd->method_used ? "Method of Snapshots" : "Direct SVD");
    printf("  SVD rank: %d\n", pd->svd->rank);
    printf("  Time: %.2f ms\n", pd->computation_time_ms);
    pod_print_basis(pd->basis);

    /* --- Step 3: Build ROM --- */
    printf("\nBuilding linear ROM...\n");
    /* Construct full-order A matrix from finite differences */
    double h = 1.0 / (n + 1), alpha = 0.1;
    double** A = pod_mat_alloc(n, n);
    for (int i = 0; i < n; i++) {
        A[i][i] = -2.0 * alpha / (h * h);
        if (i > 0) A[i][i-1] = alpha / (h * h);
        if (i < n - 1) A[i][i+1] = alpha / (h * h);
    }
    double** B = pod_mat_alloc(n, 1);
    /* B is zero (no input), but need at least 1 column for ROM structure */
    B[n/2][0] = 1.0;
    double** C = pod_mat_alloc(1, n);

    LinearROM* rom = pod_build_linear_rom(pd->basis,
        (const double**)A, (const double**)B, (const double**)C, n, 1, 0);
    pod_print_rom(rom);

    /* --- Step 4: Compare ROM vs Full --- */
    printf("\n--- ROM Simulation ---\n");
    int n_steps = 50;
    double dt = tf / n_steps;
    double u_zeros[64] = {0};
    double** x_hist = pod_mat_alloc(n_steps, rom->r);
    double** y_hist = NULL;
    pod_rom_simulate(rom, u_zeros, n_steps, t0, tf, dt,
                     POD_INTEG_RK4, x_hist, y_hist, &n_steps);

    /* Compute projection error of ROM trajectory */
    double max_rel_err = 0.0;
    for (int step = 0; step < n_steps; step += 5) {
        double* full_state = (double*)malloc((size_t)n * sizeof(double));
        pod_lift_to_full(pd->basis, x_hist[step], full_state);
        double err = pod_mode_reconstruct_error(pd->basis, full_state,
                                                 pd->basis->n_modes, NULL);
        double nrm = pod_vector_l2(full_state, n);
        double rel_err = (nrm > 1e-10) ? err / nrm : 0.0;
        if (rel_err > max_rel_err) max_rel_err = rel_err;
        free(full_state);
    }
    printf("Max relative reconstruction error: %.6e\n", max_rel_err);
    printf("ROM size: %d (full: %d) — %.1f%% compression\n",
           rom->r, n, 100.0 * rom->r / (double)n);

    /* --- Step 5: Error bound --- */
    double bound = pod_projection_error(pd->svd, pd->basis->n_modes);
    printf("First neglected singular value: %.6e\n", bound);

    /* Cleanup */
    pod_mat_free(x_hist, n_steps);
    pod_linear_rom_free(rom);
    pod_mat_free(A, n); pod_mat_free(B, n); pod_mat_free(C, 1);
    pod_decomposition_free(pd);
    pod_snapshot_matrix_free(sm);

    printf("\n==========================================\n");
    printf("  Heat Equation ROM demo complete.\n");
    printf("==========================================\n");
    return 0;
}
