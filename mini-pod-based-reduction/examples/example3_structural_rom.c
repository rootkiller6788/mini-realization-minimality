#include "pod_core.h"
#include "pod_snapshot.h"
#include "pod_rom.h"
#include "pod_deim.h"
#include "pod_utility.h"
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

/* ============================================================================
 * Example 3: Structural Dynamics ROM with DEIM
 *
 * Models a cantilever beam with geometric nonlinearity.
 * Full system: M u'' + D u' + K(u) u = f(t)
 *
 * Demonstrates: DEIM for nonlinear stiffness, ROM export/import,
 *               parametric ROM interpolation, DEIM error analysis.
 * ============================================================================ */

/* Simplified forced beam: stiffness depends on displacement */
static void beam_rhs(double t, const double* x, double* dx, int n) {
    double force = (t < 5.0) ? sin(2.0 * 3.1415926535 * t) : 0.0;
    /* Damped oscillator chain with nonlinear stiffness */
    for (int i = 0; i < n; i++) {
        double k_nl = 1.0 + 0.1 * x[i] * x[i]; /* nonlinear stiffening */
        dx[i] = -0.02 * x[i] + force * exp(-(double)i * 0.1);
        if (i > 0) dx[i] -= k_nl * (x[i] - x[i-1]);
        if (i < n - 1) dx[i] += k_nl * (x[i+1] - x[i]);
    }
}

/* Nonlinear stiffness function for DEIM snapshot collection */
static void nl_stiffness(const double* x, int n, double* f_out) {
    for (int i = 0; i < n; i++)
        f_out[i] = 0.1 * x[i] * x[i] * x[i]; /* cubic nonlinearity */
}

int main(void) {
    printf("==========================================\n");
    printf("  POD-DEIM: Structural Dynamics ROM\n");
    printf("==========================================\n\n");

    int n = 64;            /* DOF */
    int n_snaps = 120;
    double t0 = 0.0, tf = 15.0;

    /* --- Step 1: Collect state snapshots --- */
    SnapshotMatrix* sm = pod_snapshot_matrix_create(n, n_snaps + 20);
    printf("Simulating nonlinear beam, collecting %d snapshots...\n", n_snaps);

    double x0[128];
    if ((size_t)n > sizeof(x0)/sizeof(x0[0])) return 1;
    for (int i = 0; i < n; i++) x0[i] = 0.0;

    pod_collect_uniform(sm, beam_rhs, x0, n, t0, tf, n_snaps, POD_INTEG_RK4);
    printf("Collected %d state snapshots\n", sm->m);

    /* --- Step 2: Collect nonlinear term snapshots for DEIM --- */
    SnapshotMatrix* nl_sm = pod_snapshot_matrix_create(n, sm->m);
    for (int j = 0; j < sm->m; j++) {
        double nl_out[128];
        nl_stiffness(sm->snapshots[j], n, nl_out);
        pod_snapshot_add(nl_sm, nl_out, n, sm->timestamps[j]);
    }

    /* --- Step 3: POD on state snapshots --- */
    pod_snapshot_normalize(sm, POD_NORM_MEAN_CENTER);
    PODOption opt = pod_option_default();
    opt.energy_threshold = 0.999;
    PODDecomposition* pd = pod_compute(sm, &opt);

    printf("\nState POD: %d modes (energy: %.2f%%)\n",
           pd->basis->n_modes, pd->basis->energy_ratio * 100.0);

    /* --- Step 4: Build DEIM for nonlinear term --- */
    printf("\nBuilding DEIM approximation...\n");
    int m_deim = 10;
    if (m_deim > pd->basis->n_modes) m_deim = pd->basis->n_modes;

    const double** nl_data = (const double**)nl_sm->snapshots;
    DEIMData* deim = pod_deim_build(nl_data, n, nl_sm->m, m_deim);
    if (!deim) {
        printf("DEIM construction failed.\n");
        pod_snapshot_matrix_free(nl_sm);
        pod_decomposition_free(pd);
        pod_snapshot_matrix_free(sm);
        return 1;
    }
    pod_deim_print(deim);

    /* --- Step 5: Build DEIM-accelerated ROM --- */
    printf("\nBuilding DEIM-accelerated ROM...\n");
    DEIMROM* drom = pod_deim_rom_build(pd->basis, deim);
    printf("DEIM-ROM: state order r=%d, DEIM order m=%d\n", drom->r, drom->m);
    printf("Online cost: O(%d) vs O(%d) for full evaluation\n", drom->m, n);
    printf("Speedup factor: ~%.1fx\n", (double)n / drom->m);

    /* --- Step 6: Compare DEIM vs full nonlinear evaluation --- */
    printf("\n--- DEIM Error Analysis ---\n");
    double test_state[128];
    for (int i = 0; i < n; i++) test_state[i] = sin(2.0 * i * 3.1415926535 / n);

    /* Full evaluation */
    double fx_full[128];
    nl_stiffness(test_state, n, fx_full);

    /* DEIM approximation */
    double fx_deim[128];
    pod_deim_evaluate(deim, test_state, n, nl_stiffness, fx_deim);

    /* Compare */
    double err_l2 = 0.0, fx_nrm = 0.0;
    for (int i = 0; i < n; i++) {
        double diff = fx_full[i] - fx_deim[i];
        err_l2 += diff * diff;
        fx_nrm += fx_full[i] * fx_full[i];
    }
    double rel_err = (fx_nrm > 1e-15) ? sqrt(err_l2 / fx_nrm) : 0.0;
    printf("DEIM relative L2 error: %.6e\n", rel_err);
    printf("DEIM error bound: %.6e\n",
           pod_deim_error_bound(deim, test_state, n, nl_stiffness));

    /* --- Step 7: ROM with DEIM --- */
    printf("\n--- ROM Step with DEIM ---\n");
    double* a = (double*)calloc((size_t)drom->r, sizeof(double));
    double* a_next = (double*)calloc((size_t)drom->r, sizeof(double));
    pod_project_snapshot(pd->basis, sm->snapshots[0], a);

    double** B_r = NULL;
    pod_deim_rom_step(drom, a, NULL, 0.01, a_next, (const double**)B_r, 0,
                      nl_stiffness, POD_INTEG_EULER);
    printf("ROM step complete: ||a_next|| = %.4e\n", pod_vector_l2(a_next, drom->r));

    /* --- Step 8: ROM export for external use --- */
    /* Build a simple linear ROM and export it */
    double** A_full = pod_mat_alloc(n, n);
    double** B_full = pod_mat_alloc(n, 1);
    double** C_full = pod_mat_alloc(1, n);
    for (int i = 0; i < n; i++) { A_full[i][i] = -0.02; C_full[0][i] = 1.0; }
    B_full[n/2][0] = 1.0;

    LinearROM* export_rom = pod_build_linear_rom(pd->basis,
        (const double**)A_full, (const double**)B_full, (const double**)C_full,
        n, 1, 1);
    pod_rom_export(export_rom, "build/structural_rom_export.txt");
    printf("\nROM exported to build/structural_rom_export.txt\n");
    pod_rom_summary(export_rom);

    /* Cleanup */
    free(a); free(a_next);
    pod_mat_free(A_full, n); pod_mat_free(B_full, n); pod_mat_free(C_full, 1);
    pod_linear_rom_free(export_rom);
    pod_deim_rom_free(drom);
    pod_deim_free(deim);
    pod_snapshot_matrix_free(nl_sm);
    pod_decomposition_free(pd);
    pod_snapshot_matrix_free(sm);

    printf("\n==========================================\n");
    printf("  Structural dynamics DEIM-ROM complete.\n");
    printf("==========================================\n");
    return 0;
}
