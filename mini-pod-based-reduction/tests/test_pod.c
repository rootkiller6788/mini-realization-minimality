#include "pod_core.h"
#include "pod_snapshot.h"
#include "pod_rom.h"
#include "pod_galerkin.h"
#include "pod_deim.h"
#include "pod_utility.h"
#include <assert.h>
#include <math.h>
#include <stdio.h>
#include <stdlib.h>

#define EPS 1e-9

static void test_ode(double t, const double* x, double* dx, int n) {
    (void)t; (void)n;
    dx[0] = -0.5 * x[0] + x[1];
    dx[1] = -x[0] - 0.5 * x[1];
}

int main(void) {
    int passed = 0;

    /* ---- pod_core: snapshot matrix ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(4, 10);
        assert(sm); assert(sm->n == 4); assert(sm->m == 0); assert(sm->capacity >= 10);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_core: snapshot allocation ---- */
    {
        Snapshot* s = pod_snapshot_alloc(8);
        assert(s); assert(s->spatial_dim == 8);
        pod_snapshot_free(s);
        passed++;
    }

    /* ---- pod_core: snapshot add ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(3, 5);
        double d[] = {1.0, 2.0, 3.0};
        pod_snapshot_add(sm, d, 3, 0.0);
        assert(sm->m == 1);
        assert(fabs(sm->snapshots[0][0] - 1.0) < EPS);
        assert(fabs(sm->snapshots[0][2] - 3.0) < EPS);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_core: normalization ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(2, 5);
        double d1[] = {1.0, 2.0}, d2[] = {3.0, 4.0};
        pod_snapshot_add(sm, d1, 2, 0.0);
        pod_snapshot_add(sm, d2, 2, 1.0);
        pod_snapshot_normalize(sm, POD_NORM_MEAN_CENTER);
        /* After mean-centering, sum of each DOF should be ~0 */
        double s0 = sm->snapshots[0][0] + sm->snapshots[1][0];
        double s1 = sm->snapshots[0][1] + sm->snapshots[1][1];
        assert(fabs(s0) < EPS); assert(fabs(s1) < EPS);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_option: defaults ---- */
    {
        PODOption opt = pod_option_default();
        assert(opt.energy_threshold > 0.999);
        assert(opt.max_modes >= 10);
        assert(opt.criterion == POD_ENERGY_RELATIVE);
        passed++;
    }

    /* ---- pod_utility: matrix alloc/free ---- */
    {
        double** A = pod_mat_alloc(5, 7);
        assert(A); assert(A[0]);
        for (int i = 0; i < 5; i++)
            for (int j = 0; j < 7; j++)
                A[i][j] = (double)(i * 7 + j);
        assert(fabs(A[0][0] - 0.0) < EPS);
        assert(fabs(A[4][6] - 34.0) < EPS);
        pod_mat_free(A, 5);
        passed++;
    }

    /* ---- pod_utility: matrix multiply ---- */
    {
        double** A = pod_mat_alloc(3, 2);
        double** B_mat = pod_mat_alloc(2, 4);
        double** C_mat = pod_mat_alloc(3, 4);
        A[0][0] = 1; A[0][1] = 2; A[1][0] = 3; A[1][1] = 4; A[2][0] = 5; A[2][1] = 6;
        B_mat[0][0] = 1; B_mat[0][1] = 2; B_mat[0][2] = 3; B_mat[0][3] = 4;
        B_mat[1][0] = 5; B_mat[1][1] = 6; B_mat[1][2] = 7; B_mat[1][3] = 8;
        pod_mat_mul((const double**)A, (const double**)B_mat, C_mat, 3, 2, 4);
        /* C = A*B, check C[0][0] = 1*1+2*5 = 11 */
        assert(fabs(C_mat[0][0] - 11.0) < EPS);
        assert(fabs(C_mat[2][3] - 68.0) < EPS);
        pod_mat_free(A, 3); pod_mat_free(B_mat, 2); pod_mat_free(C_mat, 3);
        passed++;
    }

    /* ---- pod_utility: vector operations ---- */
    {
        double v[] = {3.0, 4.0};
        double nrm = pod_vector_l2(v, 2);
        assert(fabs(nrm - 5.0) < EPS);
        double dot = pod_vector_dot(v, v, 2);
        assert(fabs(dot - 25.0) < EPS);
        passed++;
    }

    /* ---- pod_utility: identity matrix ---- */
    {
        double** I = pod_mat_alloc(4, 4);
        pod_mat_set_identity(I, 4);
        for (int i = 0; i < 4; i++)
            for (int j = 0; j < 4; j++)
                assert(fabs(I[i][j] - (i == j ? 1.0 : 0.0)) < EPS);
        pod_mat_free(I, 4);
        passed++;
    }

    /* ---- pod_utility: Gram-Schmidt ---- */
    {
        double** V = pod_mat_alloc(30, 4);
        /* Linearly independent vectors: polynomials of different degree */
        for (int i = 0; i < 30; i++) {
            double x = (double)i / 30.0;
            V[i][0] = 1.0;
            V[i][1] = x;
            V[i][2] = x * x;
            V[i][3] = x * x * x;
        }
        pod_gram_schmidt_mgs2(V, 30, 4);
        /* Check orthonormality */
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                double dot = 0.0;
                for (int k = 0; k < 30; k++)
                    dot += V[k][i] * V[k][j];
                double target = (i == j) ? 1.0 : 0.0;
                assert(fabs(dot - target) < 1e-6);
            }
        }
        pod_mat_free(V, 30);
        passed++;
    }

    /* ---- pod_core: SVD via method of snapshots ---- */
    {
        int n = 10, m = 4;
        double** X = pod_mat_alloc(m, n);
        for (int j = 0; j < m; j++)
            for (int i = 0; i < n; i++)
                X[j][i] = (double)((i + 1) * (j + 1)) * 0.1;
        SVDecomposition* svd = pod_svd_method_of_snapshots(
            (const double**)X, n, m);
        assert(svd);
        assert(svd->n == n); assert(svd->m == m);
        assert(svd->rank > 0);
        /* Singular values should be nonnegative and sorted */
        for (int i = 0; i < svd->rank - 1; i++)
            assert(svd->S[i] >= svd->S[i + 1] - EPS);
        for (int i = 0; i < svd->rank; i++)
            assert(svd->S[i] >= 0);
        pod_svd_free(svd); pod_mat_free(X, m);
        passed++;
    }

    /* ---- pod_core: basis from SVD ---- */
    {
        int n = 8, m = 5;
        double** X = pod_mat_alloc(m, n);
        for (int j = 0; j < m; j++)
            for (int i = 0; i < n; i++)
                X[j][i] = (double)((i + 1) * (j + 1)) * 0.1;
        SVDecomposition* svd = pod_svd_method_of_snapshots(
            (const double**)X, n, m);
        PODOption opt = pod_option_default();
        opt.energy_threshold = 0.90;
        PODBasis* basis = pod_basis_from_svd(svd, &opt);
        assert(basis);
        assert(basis->n_modes > 0);
        assert(basis->energy_ratio >= 0.90 - EPS);
        assert(basis->total_energy > 0);
        assert(basis->captured_energy > 0);

        /* Check orthonormality (numerical tolerance) */
        double max_dev;
        pod_basis_orthogonality_check(basis, &max_dev);
        printf("  Orthonormality max deviation: %.2e\n", max_dev);
        assert(max_dev < 1e-3);

        /* Test projection */
        double snap[] = {1.0, 0.5, 0.0, -0.5, -1.0, -0.5, 0.0, 0.5};
        double* coefs = (double*)calloc((size_t)basis->n_modes, sizeof(double));
        pod_project_snapshot(basis, snap, coefs);
        double* recon = (double*)malloc((size_t)n * sizeof(double));
        double err = pod_mode_reconstruct_error(basis, snap, basis->n_modes, recon);
        assert(err >= 0);
        free(coefs); free(recon);
        pod_basis_free(basis); pod_svd_free(svd); pod_mat_free(X, m);
        passed++;
    }

    /* ---- pod_snapshot: center and mean ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(3, 4);
        double d[] = {1.0, 2.0, 3.0};
        for (int i = 0; i < 4; i++) {
            d[0] = (double)i; pod_snapshot_add(sm, d, 3, (double)i);
        }
        pod_center_snapshots(sm);
        double* mean = (double*)malloc((size_t)3 * sizeof(double));
        pod_compute_mean(sm, mean);
        /* After centering, mean should be ~0 */
        for (int i = 0; i < 3; i++)
            assert(fabs(mean[i]) < EPS);
        free(mean);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_core: POD compute full workflow ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(6, 5);
        for (int t = 0; t < 5; t++) {
            double data[] = {cos(0.5*t), sin(0.5*t), cos(t), sin(t), exp(-0.3*t), 1.0/(1.0+t)};
            pod_snapshot_add(sm, data, 6, (double)t);
        }
        PODOption opt = pod_option_default();
        PODDecomposition* pd = pod_compute(sm, &opt);
        assert(pd);
        assert(pd->svd);
        assert(pd->svd->rank > 0);
        assert(pd->basis);
        assert(pd->basis->n_modes > 0);
        pod_print_decomposition(pd);
        pod_decomposition_free(pd);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_snapshot: LHS ---- */
    {
        double* solve_for_param(const double* param, int n, int pdim) {
            double* s = (double*)calloc((size_t)n, sizeof(double));
            for (int i = 0; i < n; i++) s[i] = param[0] + param[1] * i;
            (void)pdim;
            return s;
        }
        SnapshotMatrix* sm = pod_snapshot_matrix_create(4, 30);
        double pmin[] = {0.0, 0.0}, pmax[] = {1.0, 2.0};
        int collected = pod_collect_lhs_params(sm, solve_for_param, 4, 2, pmin, pmax, 10);
        assert(collected > 0);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_rom: linear ROM build ---- */
    {
        int n = 5, p = 2, q = 1;
        double** A = pod_mat_alloc(n, n);
        double** B = pod_mat_alloc(n, p);
        double** C = pod_mat_alloc(q, n);
        for (int i = 0; i < n; i++) { A[i][i] = -1.0; C[0][i] = 1.0; }
        B[0][0] = 1.0; B[1][1] = 1.0;

        SnapshotMatrix* sm = pod_snapshot_matrix_create(n, 10);
        for (int t = 0; t < 10; t++) {
            double data[5];
            for (int i = 0; i < n; i++) data[i] = exp(-0.5 * t) * (i + 1);
            pod_snapshot_add(sm, data, n, (double)t);
        }
        PODOption opt = pod_option_default();
        PODDecomposition* pd = pod_compute(sm, &opt);
        LinearROM* rom = pod_build_linear_rom(pd->basis,
            (const double**)A, (const double**)B, (const double**)C, n, p, q);
        assert(rom);
        assert(rom->r > 0);
        pod_print_rom(rom);
        pod_linear_rom_free(rom);
        pod_decomposition_free(pd);
        pod_snapshot_matrix_free(sm);
        pod_mat_free(A, n); pod_mat_free(B, n); pod_mat_free(C, q);
        passed++;
    }

    /* ---- pod_rom: ROM simulation ---- */
    {
        int r = 2, p = 1, n_orig = 4;
        LinearROM* rom = (LinearROM*)calloc(1, sizeof(LinearROM));
        rom->r = r; rom->p = p; rom->q = 0; rom->n_orig = n_orig;
        rom->A_r = pod_mat_alloc(r, r);
        rom->B_r = pod_mat_alloc(r, p);
        rom->A_r[0][0] = -0.5; rom->A_r[0][1] = 1.0;
        rom->A_r[1][0] = -1.0; rom->A_r[1][1] = -0.5;
        rom->B_r[0][0] = 1.0; rom->B_r[1][0] = 0.0;
        rom->x0_r = (double*)calloc((size_t)r, sizeof(double));

        double u[] = {0.0, 0.0, 0.0, 0.0, 0.0};
        double** x_hist = pod_mat_alloc(10, r);
        double** y_hist = NULL;
        int n_steps;
        pod_rom_simulate(rom, u, 5, 0.0, 0.4, 0.1, POD_INTEG_EULER, x_hist, y_hist, &n_steps);
        assert(n_steps > 0);
        pod_mat_free(x_hist, 10);
        pod_linear_rom_free(rom);
        passed++;
    }

    /* ---- pod_utility: LU solve ---- */
    {
        double** A = pod_mat_alloc(3, 3);
        A[0][0]=4; A[0][1]=-2; A[0][2]=1;
        A[1][0]=1; A[1][1]=1;  A[1][2]=1;
        A[2][0]=9; A[2][1]=3;  A[2][2]=1;
        double b[] = {3.0, 3.0, 13.0};
        double x[3];
        int ret = pod_linear_solve((const double**)A, b, x, 3);
        assert(ret == 0);
        /* Solution is [1, 1, 1] */
        assert(fabs(x[0] - 1.0) < EPS);
        assert(fabs(x[1] - 1.0) < EPS);
        assert(fabs(x[2] - 1.0) < EPS);
        pod_mat_free(A, 3);
        passed++;
    }

    /* ---- pod_snapshot: uniform time collection ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(2, 20);
        double x0[] = {1.0, 0.0};
        int collected = pod_collect_uniform(sm, test_ode, x0, 2, 0.0, 10.0, 20,
                                            POD_INTEG_RK4);
        assert(collected > 0);
        assert(sm->m >= 1);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_snapshot: coherence and condition ---- */
    {
        SnapshotMatrix* sm = pod_snapshot_matrix_create(3, 8);
        for (int t = 0; t < 8; t++) {
            double d[] = {cos(0.8*t), sin(0.8*t), t*0.1};
            pod_snapshot_add(sm, d, 3, (double)t);
        }
        double coh = pod_snapshot_coherence(sm);
        assert(coh >= 0.0 && coh <= 1.0 + EPS);
        double cond = pod_snapshot_condition(sm);
        assert(cond >= 1.0 - EPS);
        pod_snapshot_matrix_free(sm);
        passed++;
    }

    /* ---- pod_rom: stability check ---- */
    {
        LinearROM* rom = (LinearROM*)calloc(1, sizeof(LinearROM));
        rom->r = 2; rom->p = 0; rom->q = 0;
        rom->A_r = pod_mat_alloc(2, 2);
        rom->A_r[0][0] = -1.0; rom->A_r[0][1] = 0.0;
        rom->A_r[1][0] = 0.0; rom->A_r[1][1] = -2.0;
        rom->x0_r = (double*)calloc(2, sizeof(double));
        assert(pod_rom_is_stable(rom));
        double margin = pod_rom_stability_margin(rom);
        assert(margin > 0);
        pod_linear_rom_free(rom);
        passed++;
    }

    /* ---- pod_utility: rand ---- */
    {
        double r = pod_rand_uniform();
        assert(r >= 0.0 && r <= 1.0);
        double n = pod_rand_normal();
        (void)n;
        passed++;
    }

    printf("All %d tests passed.\n", passed);
    return 0;
}
