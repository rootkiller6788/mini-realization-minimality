#include "pod_core.h"
#include "pod_snapshot.h"
#include "pod_galerkin.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Example 2: Cylinder Wake POD (Navier-Stokes type ROM)
 *
 * Models a simplified 2D flow past a cylinder using a quadratic
 * Galerkin ROM constructed from POD modes.
 *
 * The classical POD-Galerkin model for vortex shedding:
 *   da_1/dt = σ_1 a_1 - ω_1 a_2 + Q_{111} a_1^2 + Q_{112} a_1 a_2 + ...
 *
 * Demonstrates: quadratic ROM, Navier-Stokes reduced operators,
 *               energy cascade captured by mode interactions.
 * ============================================================================ */

/* Simulated von Karman vortex street simplified dynamics */
static void cylinder_dynamics(double t, const double* x, double* dx, int n) {
    (void)t;
    /* Simplified: damped oscillators with quadratic coupling */
    double omega = 1.2;
    double damping = 0.05;
    for (int i = 0; i < n; i += 2) {
        dx[i] = -damping * x[i] + omega * x[i+1];
        dx[i+1] = -omega * x[i] - damping * x[i+1];
    }
    /* Quadratic nonlinear coupling between modes */
    for (int i = 0; i < n - 2; i += 2) {
        double coupling = 0.01;
        dx[i] += coupling * x[i+2] * x[i+3];
        dx[i+1] -= coupling * x[i+2] * x[i];
    }
}

int main(void) {
    printf("==========================================\n");
    printf("  POD-ROM: Cylinder Wake Model\n");
    printf("==========================================\n\n");

    int n = 60;           /* Spatial DOF */
    int n_snaps = 100;
    double t0 = 0.0, tf = 30.0;

    /* --- Step 1: Collect snapshots from wake dynamics --- */
    SnapshotMatrix* sm = pod_snapshot_matrix_create(n, n_snaps + 10);
    printf("Simulating wake dynamics, collecting %d snapshots...\n", n_snaps);

    double x0[128];
    if ((size_t)n > sizeof(x0)/sizeof(x0[0])) return 1;
    for (int i = 0; i < n; i++) x0[i] = (i % 2 == 0) ? 0.5 : 0.0;

    pod_collect_uniform(sm, cylinder_dynamics, x0, n, t0, tf, n_snaps,
                        POD_INTEG_RK4);
    printf("Collected %d snapshots of dimension %d\n", sm->m, n);

    /* --- Step 2: POD decomposition --- */
    pod_snapshot_normalize(sm, POD_NORM_MEAN_CENTER);
    PODOption opt = pod_option_default();
    opt.energy_threshold = 0.999;
    PODDecomposition* pd = pod_compute(sm, &opt);

    printf("\nPOD results:\n");
    printf("  Modes kept: %d (rank: %d)\n", pd->basis->n_modes, pd->svd->rank);
    printf("  Energy captured: %.2f%%\n", pd->basis->energy_ratio * 100.0);

    printf("\nMode energy distribution:\n");
    for (int i = 0; i < pd->basis->n_modes && i < 10; i++)
        printf("  Mode %2d: sigma=%.4e, energy=%.2f%%, cum=%.2f%%\n",
               i+1,
               pd->basis->modes[i].singular_value,
               pd->basis->modes[i].energy_fraction * 100.0,
               pd->basis->modes[i].cumulative_energy * 100.0);

    /* --- Step 3: Build quadratic ROM --- */
    printf("\nBuilding quadratic Galerkin ROM...\n");
    int r = pd->basis->n_modes;
    /* Construct L matrix from the linear part */
    double** L = pod_mat_alloc(n, n);
    double omega = 1.2, damp = 0.05;
    for (int i = 0; i < n; i += 2) {
        L[i][i] = -damp;   L[i][i+1] = omega;
        L[i+1][i] = -omega; L[i+1][i+1] = -damp;
    }
    QuadraticROM* qrom = pod_galerkin_quadratic(pd->basis, (const double**)L,
                                                NULL, NULL, NULL, n, 0);
    printf("Quadratic ROM built: r=%d\n", r);
    printf("  L_r trace: %.4e\n", pod_mat_trace((const double**)qrom->L_r, r));

    /* --- Step 4: Simulate quadratic ROM --- */
    printf("\nSimulating quadratic ROM...\n");
    int n_steps = 200;
    double dt = tf / n_steps;
    double* xr0 = (double*)calloc((size_t)r, sizeof(double));
    /* Project the initial condition onto the ROM */
    pod_project_snapshot(pd->basis, sm->snapshots[0], xr0);

    double** a_hist = pod_mat_alloc(n_steps, r);
    double u_empty[1] = {0};
    pod_galerkin_quadratic_simulate(qrom, u_empty, n_steps, t0, tf, dt,
                                    POD_INTEG_EULER, a_hist, &n_steps);

    /* Print trajectory summary */
    printf("ROM trajectory (first 5 steps):\n");
    for (int step = 0; step < 5 && step < n_steps; step++) {
        printf("  t=%.2f: ", step * dt);
        for (int i = 0; i < r && i < 4; i++)
            printf("a%d=%.3f ", i+1, a_hist[step][i]);
        printf("\n");
    }

    /* --- Step 5: Compute energy in ROM modes over time --- */
    printf("\nModal energy over time:\n");
    for (int step = 0; step < n_steps; step += n_steps/5) {
        double energy = 0.0;
        for (int i = 0; i < r; i++)
            energy += a_hist[step][i] * a_hist[step][i];
        printf("  t=%.1f: modal energy = %.4f\n", step * dt, energy);
    }

    /* Cleanup */
    free(xr0); pod_mat_free(a_hist, n_steps);
    pod_galerkin_quadratic_free(qrom);
    pod_mat_free(L, n);
    pod_decomposition_free(pd);
    pod_snapshot_matrix_free(sm);

    printf("\n==========================================\n");
    printf("  Cylinder wake ROM demo complete.\n");
    printf("==========================================\n");
    return 0;
}
